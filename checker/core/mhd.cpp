// The MHD step (docs/evidence/MHD.md). Shared with the gas step: Mesh, Medium, Conserved, the reconstruction rule (a
// copy of Flow::axialSlopes / Flow::radialProfiles' rule until they are hoisted; MHD.md section 3), the pressure
// hoop source, hllc at zero-field faces, SSPRK2 and its halving, Measurements' budgets and thrust ledger.
#include "core/mhd.hpp"
#include "core/reconstruction.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <string>

namespace crucible {
namespace {
constexpr double pi=std::numbers::pi;
double sq(double x) { return x*x; }
const double kRootMu0=std::sqrt(mhd::kMu0);
// Reconstructed variables: rho, u_z, u_r, p (Flow's order), then u_theta, b_theta, b1_z, b1_r.
constexpr int kVars=8;
using V8=std::array<double,kVars>;
V8 pack(const Mhd::Cell& c) { return {c.rho,c.uz,c.ur,c.p,c.ut,c.bt,c.bz,c.br}; }
Mhd::Cell unpack(const V8& v) { return {v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7]}; }
// Mass fractions from partial densities: the gas step's own (core/flow.hpp).
void normalise(const double* partial,std::size_t n,double* y) { normaliseFractions(partial,n,y); }
}

AppliedField appliedField(const field::Field& coils) {
    AppliedField out;
    out.flux=[&coils](double z,double r){return r*coils.potential(r,z);};
    out.field=[&coils](double z,double r){const auto b=coils.at(r,z);return std::array<double,2>{b.z,b.r};};
    return out;
}
double coulombLogarithm(double ne,double te,double z) {
    const double n=ne*1e-6;
    const double l=te>10*z*z ? 24-std::log(std::sqrt(n)/te) : 23-std::log(std::sqrt(n)*z*std::pow(te,-1.5));
    return std::max(l,2.0);
}
double spitzerResistivity(double ne,double te,double z) { return 1.03e-4*z*coulombLogarithm(ne,te,z)*std::pow(te,-1.5); }
namespace mhd {
PlasmaNumbers plasmaNumbers(double ne,double te,double b,double speed,double scale,double eta,double p,double z,double ionMass) {
    PlasmaNumbers out;
    const double n=ne*1e-6;  // cm^-3
    const double raw=te>10*z*z ? 24-std::log(std::sqrt(n)/te) : 23-std::log(std::sqrt(n)*z*std::pow(te,-1.5));
    out.coulombLog=coulombLogarithm(ne,te,z);out.coulombFloor=!(raw>2.0);
    out.collisionTime=3.44e5*std::pow(te,1.5)/(n*out.coulombLog);
    out.meanFreePath=4.19e5*std::sqrt(te)*out.collisionTime;
    out.knudsen=out.meanFreePath/scale;
    out.hallParameter=1.76e11*b*out.collisionTime;
    out.inertialLength=2.28e5/z*std::sqrt(ionMass/1.67262192e-27)/std::sqrt(n/z);
    out.hallScale=out.inertialLength/scale;
    out.magneticReynolds=eta>0 ? speed*scale/eta : std::numeric_limits<double>::infinity();
    out.beta=b>0 ? 2*kMu0*p/(b*b) : std::numeric_limits<double>::infinity();
    return out;
}
Verdict verdict(const PlasmaNumbers& x) {
    if(!(x.knudsen<=0.3) || !(x.hallScale<=1)) return Verdict::Outside;
    if(x.knudsen>0.03 || x.hallScale>0.1 || x.hallParameter>1 || x.coulombFloor) return Verdict::Marginal;
    return Verdict::Inside;
}
const char* verdictText(Verdict v) {
    switch(v) {
        case Verdict::Inside: return "inside the resistive MHD range";
        case Verdict::Marginal: return "marginal for resistive MHD";
        case Verdict::Outside: return "OUTSIDE the resistive MHD range";
    }
    return "";
}
}

// HLLD in the face frame (Miyoshi and Kusano, JCP 208, 2005), with the gas step's wave-speed form and Medium's
// thermodynamics through Thermal: e is the specific internal energy, a the frozen sound speed, floor the energy floor.
std::array<double,7> hlld(const FaceMhd& L,const Thermal& tl,const FaceMhd& R,const Thermal& tr,double bx,bool& fallback,bool forceHll) {
    fallback=false;
    auto ptot=[&](const FaceMhd& s) { return s.p+0.5*(bx*bx+s.bt1*s.bt1+s.bt2*s.bt2); };
    auto energy=[&](const FaceMhd& s,const Thermal& t) {
        return s.rho*t.e+0.5*s.rho*(s.un*s.un+s.ut1*s.ut1+s.ut2*s.ut2)+0.5*(bx*bx+s.bt1*s.bt1+s.bt2*s.bt2); };
    auto cons=[&](const FaceMhd& s,const Thermal& t) {
        return std::array<double,7>{s.rho,s.rho*s.un,s.rho*s.ut1,s.rho*s.ut2,energy(s,t),s.bt1,s.bt2}; };
    auto flux=[&](const FaceMhd& s,const Thermal& t) {
        const double pt=ptot(s),vb=s.un*bx+s.ut1*s.bt1+s.ut2*s.bt2;
        return std::array<double,7>{s.rho*s.un,s.rho*s.un*s.un+pt-bx*bx,s.rho*s.un*s.ut1-bx*s.bt1,s.rho*s.un*s.ut2-bx*s.bt2,
            (energy(s,t)+pt)*s.un-bx*vb,s.bt1*s.un-bx*s.ut1,s.bt2*s.un-bx*s.ut2}; };
    auto fast=[&](const FaceMhd& s,const Thermal& t) {
        const double a2=t.a*t.a,b2=(bx*bx+s.bt1*s.bt1+s.bt2*s.bt2)/s.rho;
        if(b2==0) return t.a;
        return std::sqrt(0.5*(a2+b2+std::sqrt(std::max(0.0,sq(a2+b2)-4*a2*bx*bx/s.rho))));
    };
    const double cl=fast(L,tl),cr=fast(R,tr);
    const double SL=std::min(L.un-cl,R.un-cr),SR=std::max(L.un+cl,R.un+cr);
    const auto UL=cons(L,tl),UR=cons(R,tr),FL=flux(L,tl),FR=flux(R,tr);
    if(SL>=0) return FL;
    if(SR<=0) return FR;
    auto hll=[&] {
        fallback=true;std::array<double,7> f{};
        for(int k=0;k<7;++k) f[k]=(SR*FL[k]-SL*FR[k]+SL*SR*(UR[k]-UL[k]))/(SR-SL);
        return f;
    };
    if(forceHll) return hll();
    const double dl=SL-L.un,dr=SR-R.un,den=dr*R.rho-dl*L.rho;
    if(!(std::abs(den)>0)) return hll();
    const double SM=(dr*R.rho*R.un-dl*L.rho*L.un-ptot(R)+ptot(L))/den;
    const double pts=(dr*R.rho*ptot(L)-dl*L.rho*ptot(R)+L.rho*R.rho*dr*dl*(R.un-L.un))/den;
    // A star total pressure at or below zero is not admissible (hllc's test on p*, which A0 found missing).
    if(!(pts>0)) return hll();
    struct Star { double rho,v,w,by,bz,e; };
    bool bad=false;
    auto star=[&](const FaceMhd& s,const Thermal& t,const std::array<double,7>& u,double S) {
        const double d=S-s.un;Star o{s.rho*d/(S-SM),s.ut1,s.ut2,s.bt1,s.bt2,0};
        const double den2=s.rho*d*(S-SM)-bx*bx;
        // The degenerate case (tangential field, switch-on): the tangential state is kept.
        if(std::abs(den2)>1e-10*(std::abs(s.rho*d*(S-SM))+bx*bx)) {
            const double f1=bx*(SM-s.un)/den2,f2=(s.rho*d*d-bx*bx)/den2;
            o.v=s.ut1-s.bt1*f1;o.w=s.ut2-s.bt2*f1;o.by=s.bt1*f2;o.bz=s.bt2*f2;
        }
        const double vb=s.un*bx+s.ut1*s.bt1+s.ut2*s.bt2,vbs=SM*bx+o.v*o.by+o.w*o.bz;
        o.e=(d*u[4]-ptot(s)*s.un+pts*SM+bx*(vb-vbs))/(S-SM);
        const double internal=(o.e-0.5*o.rho*(SM*SM+o.v*o.v+o.w*o.w)-0.5*(bx*bx+o.by*o.by+o.bz*o.bz))/o.rho;
        if(!(o.rho>0) || !(internal>t.floor) || !std::isfinite(o.e)) bad=true;
        return o;
    };
    const Star sL=star(L,tl,UL,SL),sR=star(R,tr,UR,SR);
    if(bad || !(SL<SM && SM<SR)) return hll();
    auto packStar=[&](const Star& o,double rho) { return std::array<double,7>{rho,rho*SM,rho*o.v,rho*o.w,o.e,o.by,o.bz}; };
    const auto UsL=packStar(sL,sL.rho),UsR=packStar(sR,sR.rho);
    std::array<double,7> FsL{},FsR{};
    for(int k=0;k<7;++k) { FsL[k]=FL[k]+SL*(UsL[k]-UL[k]);FsR[k]=FR[k]+SR*(UsR[k]-UR[k]); }
    const double rl=std::sqrt(sL.rho),rr=std::sqrt(sR.rho),sg=bx>=0?1:-1;
    const double SLs=SM-std::abs(bx)/rl,SRs=SM+std::abs(bx)/rr;
    if(SLs>=0) return FsL;
    if(SRs<=0) return FsR;
    Star ss{0,(rl*sL.v+rr*sR.v+(sR.by-sL.by)*sg)/(rl+rr),(rl*sL.w+rr*sR.w+(sR.bz-sL.bz)*sg)/(rl+rr),
        (rl*sR.by+rr*sL.by+rl*rr*(sR.v-sL.v)*sg)/(rl+rr),(rl*sR.bz+rr*sL.bz+rl*rr*(sR.w-sL.w)*sg)/(rl+rr),0};
    const double vbss=SM*bx+ss.v*ss.by+ss.w*ss.bz;
    const double vbL=SM*bx+sL.v*sL.by+sL.w*sL.bz,vbR=SM*bx+sR.v*sR.by+sR.w*sR.bz;
    std::array<double,7> F{};
    if(SM>=0) { Star o=ss;o.e=sL.e-rl*(vbL-vbss)*sg;const auto Uss=packStar(o,sL.rho);for(int k=0;k<7;++k) F[k]=FsL[k]+SLs*(Uss[k]-UsL[k]); }
    else      { Star o=ss;o.e=sR.e+rr*(vbR-vbss)*sg;const auto Uss=packStar(o,sR.rho);for(int k=0;k<7;++k) F[k]=FsR[k]+SRs*(Uss[k]-UsR[k]); }
    return F;
}

Mhd::Mhd(MhdDefinition d):definition_(std::move(d)),mesh_(definition_.gas),medium_(definition_.gas.medium()) {
    const auto& m=mesh_;
    if(m.nz<3) throw std::invalid_argument("Mhd: at least 3 columns.");
    if(!m.uniform) throw std::invalid_argument("Mhd: a directly built mesh (uniform columns).");
    if(definition_.closedUpstream && definition_.inflow.enabled) throw std::invalid_argument("Mhd: a closed upstream end with an inflow.");
    y_=definition_.gas.massFractions();
    gasR_=medium_.gasConstant(y_.data());ns_=medium_.size();
    const std::size_t n=m.cells.size(),nodes=static_cast<std::size_t>(m.nz+1)*(m.nr+1);
    for(auto* v:{&state_,&stage_,&next_,&rhs_}) v->assign(n,State{});
    for(auto* v:{&psi_,&psiStage_,&psiNext_,&psiRhs_}) v->assign(nodes,0.0);
    for(auto* v:{&cells_,&axialLow_,&axialHigh_,&radialLow_,&radialHigh_}) v->assign(n,Cell{});
    temperature_.assign(n,definition_.gas.totalTemperature);sound_.assign(n,0);pressureSource_.assign(n,0);
    cross_.assign(n,{0,0});etaCell_.assign(n,0);
    const std::size_t axial=static_cast<std::size_t>(m.nz+1)*m.nr,radial=static_cast<std::size_t>(m.nz)*(m.nr+1);
    axialEmf_.assign(axial,0);radialEmf_.assign(radial,0);axialArea_.assign(axial,0);radialArea_.assign(radial,0);
    b0Axial_.assign(axial,{0,0});b0Radial_.assign(radial,{0,0});b0Cell_.assign(n,{0,0});
    for(int i=0;i<=m.nz;++i) for(int j=0;j<m.nr;++j) axialArea_[static_cast<std::size_t>(i)*m.nr+j]=m.axialArea(i,j);
    for(int i=0;i<m.nz;++i) for(int j=1;j<=m.nr;++j) {
        auto ar=m.radialAreaVector(i,j);radialArea_[static_cast<std::size_t>(i)*(m.nr+1)+j]=std::hypot(ar[0],ar[1]);
    }
    if(definition_.applied.present()) {
        for(int i=0;i<=m.nz;++i) for(int j=0;j<m.nr;++j) b0Axial_[static_cast<std::size_t>(i)*m.nr+j]=applied(i*m.dz,m.ringMiddle(i,j));
        for(int i=0;i<m.nz;++i) for(int j=1;j<=m.nr;++j) b0Radial_[static_cast<std::size_t>(i)*(m.nr+1)+j]=applied((i+0.5)*m.dz,m.radialFaceMiddle(i,j));
        for(std::size_t q=0;q<n;++q) b0Cell_[q]=applied(m.cells[q].z,m.cells[q].r);
    }
    nodeK_.assign(nodes,0);nodeM_.assign(nodes,0);nodeJ_.assign(nodes,0);nodeE_.assign(nodes,0);
    for(auto* v:{&partial_,&partialStage_,&partialNext_,&partialRhs_,&fractions_,&yAxialLow_,&yAxialHigh_,&yRadialLow_,&yRadialHigh_})
        v->assign(n*ns_,0.0);
    for(auto* v:{&entropy_,&entropyStage_,&entropyNext_,&entropyRhs_}) v->assign(n,0.0);
    if(definition_.dualEnergy) {
        // One gamma for the medium: every species constant-cp (cp/R = a0 in both ranges, no T terms) with the same a0.
        double a0=0;
        for(const auto& sp:medium_.species()) {
            bool constant=sp.low[0]==sp.high[0] && sp.tLow==0;
            for(int k=1;k<5;++k) constant=constant && sp.low[k]==0 && sp.high[k]==0;
            if(!constant || (a0!=0 && sp.low[0]!=a0)) throw std::invalid_argument("Mhd: dual energy needs constant-cp species of one gamma.");
            a0=sp.low[0];
        }
        gamma_=a0/(a0-1);
    }
}
std::array<double,2> Mhd::applied(double z,double r) const {
    auto b=definition_.applied.field(z,r);
    return {b[0]/kRootMu0,b[1]/kRootMu0};
}
// psi bilinear along each edge in the variable that makes psi ~ r^2 exact (r^2 on the vertical edges, z on the
// sloped ones): the exact volume averages of b_z = (1/r) dpsi/dr and b_r = -(1/r) dpsi/dz (the spike's cellB).
std::array<double,2> Mhd::cellField(const std::vector<double>& ps,int i,int j) const {
    auto P=[&](int ii,int jj){return ps[node(ii,jj)];};
    auto r=[&](int ii,int jj){return nodeRadius(ii,jj);};
    const double dz=mesh_.dz;
    const double bz=2*pi*dz*0.5*((P(i,j+1)-P(i,j))+(P(i+1,j+1)-P(i+1,j)));
    auto column=[&](int ii) { const double ra=r(ii,j),rb=r(ii,j+1),pa=P(ii,j),pb=P(ii,j+1),h=rb-ra;
        return pa*h+(pb-pa)/((rb+ra)*h)*((rb*rb*rb-ra*ra*ra)/3-ra*ra*h); };
    const double edges=0.5*(P(i,j)+P(i+1,j))*(r(i+1,j)-r(i,j))+0.5*(P(i+1,j+1)+P(i,j+1))*(r(i,j+1)-r(i+1,j+1));
    const double br=-2*pi*(column(i+1)-column(i)+edges);
    const double v=mesh_.cells[mesh_.index(i,j)].volume;
    return {bz/v,br/v};
}
void Mhd::setInitialState(const std::vector<Primitive>& cells,const std::vector<double>& swirl,const std::vector<double>& toroidal,
                          const std::function<double(double,double)>& inducedFlux) {
    std::vector<double> fractions;
    for(std::size_t q=0;q<cells.size();++q) fractions.insert(fractions.end(),y_.begin(),y_.end());
    setInitialState(cells,swirl,toroidal,inducedFlux,fractions);
}
void Mhd::setInitialState(const std::vector<Primitive>& cells,const std::vector<double>& swirl,const std::vector<double>& toroidal,
                          const std::function<double(double,double)>& inducedFlux,const std::vector<double>& y) {
    const auto& m=mesh_;
    if(cells.size()!=state_.size() || swirl.size()!=cells.size() || toroidal.size()!=cells.size() || y.size()!=cells.size()*ns_)
        throw std::invalid_argument("Mhd: initial field does not match the mesh.");
    for(int i=0;i<=m.nz;++i) for(int j=0;j<=m.nr;++j)
        psi_[node(i,j)]=inducedFlux && nodeRadius(i,j)>0 ? inducedFlux(i*m.dz,nodeRadius(i,j))/kRootMu0 : 0.0;
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const auto& w=cells[q];
        if(!(w.rho>0) || !(w.p>0)) throw std::runtime_error("Mhd: non-admissible initial state.");
        const double* yq=y.data()+q*ns_;
        const double t=w.p/(w.rho*medium_.gasConstant(yq));
        const auto u=conservative(w,medium_.internalEnergy(t,yq));
        for(std::size_t k=0;k<ns_;++k) partial_[q*ns_+k]=w.rho*yq[k];
        if(definition_.dualEnergy) entropy_[q]=w.p/std::pow(w.rho,gamma_-1);
        const auto b=cellField(psi_,i,j);const double bt=toroidal[q]/kRootMu0;
        state_[q]={u[0],u[1],u[2],u[3]+(0.5*w.rho*sq(swirl[q])+0.5*(sq(b[0])+sq(b[1])+sq(bt))),w.rho*swirl[q],bt};
        temperature_[q]=t;
    }
    time_=dt_=0;steps_=rejected_=fallbacks_=0;sync_=0;
    massFlux_=energyFlux_=momentumSource_=momentumGross_=joule_=0;last_=integrated_={};
    initialMass_=initialEnergy_=initialMomentum_=0;
    for(std::size_t q=0;q<state_.size();++q) {
        const double v=m.cells[q].volume;
        initialMass_+=state_[q][0]*v;initialEnergy_+=state_[q][3]*v;initialMomentum_+=state_[q][1]*v;
    }
}
double Mhd::resistivityAt(const Cell& w,double t) const {
    switch(definition_.resistivity) {
        case Resistivity::Ideal: return 0;
        case Resistivity::Constant: return definition_.magneticDiffusivity;
        case Resistivity::Spitzer: {
            const double z=definition_.ionCharge,ne=z*w.rho/definition_.ionMass,te=t/11604.518;
            return spitzerResistivity(ne,te,z)/mhd::kMu0;
        }
    }
    return 0;
}
// Positive density, finite values and internal energy above the floor, without touching the temperature guesses
// (as Flow::admissible, so a rejected attempt leaves the same guesses as the gas step's).
bool Mhd::admissible(const std::vector<State>& s,const std::vector<double>& psi,const std::vector<double>& partial,
                     const std::vector<double>& entropy) const {
    const auto& m=mesh_;
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const auto& u=s[q];const double* rk=partial.data()+q*ns_;
        double sum=0;
        for(std::size_t k=0;k<ns_;++k) { if(!std::isfinite(rk[k])) return false;sum+=std::max(rk[k],0.0); }
        if(!(sum>0)) return false;
        const double floor=medium_.energyFloorOfClipped(rk)/sum;
        for(double x:u) if(!std::isfinite(x)) return false;
        if(!(u[0]>0)) return false;
        const auto b=cellField(psi,i,j);
        const double kinetic=(sq(u[1])+sq(u[2]))/(2*u[0]);
        const double e=(u[3]-kinetic-sq(u[4])/(2*u[0])-0.5*(sq(b[0])+sq(b[1])+sq(u[5])))/u[0];
        if(definition_.dualEnergy) {
            // With dual energy the pressure can come from rho s: admissible if either source is.
            if(!(u[0]*(e-floor)>definition_.dualThreshold*u[3]) && !(entropy[q]>0 && std::isfinite(entropy[q]))) return false;
            continue;
        }
        if(!(e>floor)) return false;
    }
    return true;
}
// Cell primitives and temperatures of a state, as Flow::refresh (the same arithmetic for the gas part).
void Mhd::refresh(const std::vector<State>& s,const std::vector<double>& psi,const std::vector<double>& partial,
                  const std::vector<double>& entropy) {
    const auto& m=mesh_;
    entropyCells_=0;
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const auto& u=s[q];
        double* y=fractions_.data()+q*ns_;
        normalise(partial.data()+q*ns_,ns_,y);
        const auto b=cellField(psi,i,j);
        for(double x:u) if(!std::isfinite(x)) throw std::runtime_error("Mhd: non-finite state.");
        if(!(u[0]>0)) throw std::runtime_error("Mhd: non-positive density.");
        const double kinetic=(sq(u[1])+sq(u[2]))/(2*u[0]);
        const double e=(u[3]-kinetic-sq(u[4])/(2*u[0])-0.5*(sq(b[0])+sq(b[1])+sq(u[5])))/u[0];
        const double floor=medium_.energyFloor(y);
        if(definition_.dualEnergy && !(u[0]*(e-floor)>definition_.dualThreshold*u[3])) {
            // The pressure from rho s (MHD.md section 20).
            if(!(entropy[q]>0)) throw std::runtime_error("Mhd: neither the energy nor the entropy gives a pressure.");
            const double p=entropy[q]*std::pow(u[0],gamma_-1),t=p/(u[0]*medium_.gasConstant(y));
            const auto props=medium_.properties(t,y);
            temperature_[q]=t;sound_[q]=std::sqrt((props.cv+props.r)/props.cv*props.r*t);
            cells_[q]={u[0],u[1]/u[0],u[2]/u[0],p,u[4]/u[0],u[5],b[0],b[1]};
            ++entropyCells_;
            continue;
        }
        if(!(e>floor)) throw std::runtime_error("Mhd: internal energy at or below the floor.");
        const double t=medium_.temperature(e,y,temperature_[q]);
        if(!std::isfinite(t)) throw std::runtime_error("Mhd: no temperature.");
        const auto props=medium_.properties(t,y);
        temperature_[q]=t;sound_[q]=std::sqrt((props.cv+props.r)/props.cv*props.r*t);
        cells_[q]={u[0],u[1]/u[0],u[2]/u[0],u[0]*props.r*t,u[4]/u[0],u[5],b[0],b[1]};
    }
}
// The gas step's reconstruction (core/reconstruction.hpp, the one rule Flow::axialSlopes and Flow::radialProfiles
// call), for the eight variables and the mass fractions: rho and p bounded as positive, the fractions as fractions;
// u_r, u_theta, b_theta and b_r odd in r, the rest even.
void Mhd::reconstruct() {
    const auto& m=mesh_;const bool second=definition_.gas.secondOrder && !firstOrder_;
    using reconstruction::Bound;
    const reconstruction::Field fields[kVars]={{false,Bound::Positive},{false,Bound::Free},{true,Bound::Free},{false,Bound::Positive},
                                              {true,Bound::Free},{true,Bound::Free},{false,Bound::Free},{true,Bound::Free}};
    const reconstruction::Field fraction{false,Bound::Fraction};
    const auto value=[&](std::size_t q,int k){return pack(cells_[q])[k];};
    const auto fractionValue=[&](std::size_t q,int k){return fractions_[q*ns_+static_cast<std::size_t>(k)];};
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const V8 c=pack(cells_[q]);V8 slope{};
        if(second) for(int k=0;k<kVars;++k) {
            // Test only (MHD.md, check D2): central slopes without the limiter at interior columns.
            if(definition_.unlimitedAxialSlopes && i>0 && i<m.nz-1) slope[k]=0.5*(value(m.index(i+1,j),k)-value(m.index(i-1,j),k));
            else slope[k]=reconstruction::axialSlope(m,i,j,k,fields[k],value);
        }
        V8 lo=c,hi=c;
        for(int k=0;k<kVars;++k) { lo[k]+=-1*0.5*slope[k];hi[k]+=1*0.5*slope[k]; }
        axialLow_[q]=unpack(lo);axialHigh_[q]=unpack(hi);
        for(std::size_t k=0;k<ns_;++k) {
            const double yc=fractions_[q*ns_+k];
            const double s=second?reconstruction::axialSlope(m,i,j,static_cast<int>(k),fraction,fractionValue):0.0;
            yAxialLow_[q*ns_+k]=yc+-1*0.5*s;yAxialHigh_[q*ns_+k]=yc+1*0.5*s;
        }
    }
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const auto& cell=m.cells[q];
        V8 lo{},hi{};double pressureSlope=0,pressureCurvature=0;
        for(int k=0;k<kVars;++k) {
            const auto p=reconstruction::radialProfile(m,i,j,k,fields[k],second,value);
            lo[k]=p.low;hi[k]=p.high;
            if(k==3) { pressureSlope=p.slope;pressureCurvature=p.curvature; }
        }
        radialLow_[q]=unpack(lo);radialHigh_[q]=unpack(hi);
        const double c3=value(q,3);
        pressureSource_[q]=second && j==0
            ? c3*cell.radialPressureMeasure+pressureCurvature*(cell.r*cell.volume-cell.radialSecondMoment*cell.radialPressureMeasure)
            : c3*cell.radialPressureMeasure+pressureSlope*(cell.volume-cell.r*cell.radialPressureMeasure);
        for(std::size_t k=0;k<ns_;++k) {
            const auto p=reconstruction::radialProfile(m,i,j,static_cast<int>(k),fraction,second,fractionValue);
            yRadialLow_[q*ns_+k]=p.low;yRadialHigh_[q*ns_+k]=p.high;
        }
    }
}
// J_theta = -div((1/r) grad psi) at the nodes from two linear triangles per cell with a lumped mass, 1/r at the cell
// centre (exact for a uniform field on straight columns), and E_theta = eta_m J_theta (the spike's operator). The
// boundary term is the tangential field: the end cell's (zero gradient) at a transmissive end, zero at an
// unmagnetized inflow; the conducting wall's nodes carry no E (flux frozen).
void Mhd::resistive(const std::vector<double>& ps) {
    const auto& m=mesh_;
    std::fill(nodeK_.begin(),nodeK_.end(),0.0);std::fill(nodeM_.begin(),nodeM_.end(),0.0);
    std::fill(nodeJ_.begin(),nodeJ_.end(),0.0);std::fill(nodeE_.begin(),nodeE_.end(),0.0);
    for(std::size_t q=0;q<cells_.size();++q) etaCell_[q]=resistivityAt(cells_[q],temperature_[q]);
    auto tri=[&](std::array<std::array<int,2>,3> t,double rc) {
        double z[3],r[3],P[3],gz[3],gr[3],Gz=0,Gr=0;std::size_t id[3];
        for(int a=0;a<3;++a) { z[a]=t[a][0]*m.dz;r[a]=nodeRadius(t[a][0],t[a][1]);id[a]=node(t[a][0],t[a][1]);P[a]=ps[id[a]]; }
        const double A2=(z[1]-z[0])*(r[2]-r[0])-(z[2]-z[0])*(r[1]-r[0]),A=0.5*std::abs(A2);
        for(int a=0;a<3;++a) { int b=(a+1)%3,c=(a+2)%3;gz[a]=(r[b]-r[c])/A2;gr[a]=(z[c]-z[b])/A2;Gz+=P[a]*gz[a];Gr+=P[a]*gr[a]; }
        for(int a=0;a<3;++a) { nodeK_[id[a]]+=A/rc*(gz[a]*Gz+gr[a]*Gr);nodeM_[id[a]]+=A/3; }
    };
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const double rc=0.25*(nodeRadius(i,j)+nodeRadius(i+1,j)+nodeRadius(i,j+1)+nodeRadius(i+1,j+1));
        tri({{{i,j},{i+1,j},{i+1,j+1}}},rc);tri({{{i,j},{i+1,j+1},{i,j+1}}},rc);
    }
    auto edge=[&](int i0,int j0,int i1,int j1,double gn) {
        const double len=std::hypot((i1-i0)*m.dz,nodeRadius(i1,j1)-nodeRadius(i0,j0));
        nodeK_[node(i0,j0)]-=0.5*len*gn;nodeK_[node(i1,j1)]-=0.5*len*gn;
    };
    const bool inflow=definition_.inflow.enabled;
    for(int j=0;j<m.nr;++j) {
        edge(0,j,0,j+1,inflow?0:cells_[m.index(0,j)].br);   // n = -z
        edge(m.nz,j,m.nz,j+1,-cells_[m.index(m.nz-1,j)].br);  // n = +z
    }
    for(int i=0;i<m.nz;++i) {
        // The side wall: the wall cell's tangential induced field (only J there is used, for the Joule diagnostic).
        auto ar=m.radialAreaVector(i,m.nr);const double a=std::hypot(ar[0],ar[1]),nz=ar[0]/a,nr=ar[1]/a;
        const auto& w=cells_[m.index(i,m.nr-1)];
        edge(i,m.nr,i+1,m.nr,w.bz*nr-w.br*nz);
    }
    for(int i=0;i<=m.nz;++i) nodeJ_[node(i,m.nr)]=nodeK_[node(i,m.nr)]/nodeM_[node(i,m.nr)];
    for(int i=0;i<=m.nz;++i) for(int j=1;j<m.nr;++j) {
        const auto k=node(i,j);
        nodeJ_[k]=nodeK_[k]/nodeM_[k];
        double e=0,v=0;
        for(int ci:{i-1,i}) for(int cj:{j-1,j}) {
            if(ci<0 || ci>=m.nz || cj<0 || cj>=m.nr) continue;
            const auto q=m.index(ci,cj);e+=etaCell_[q]*m.cells[q].volume;v+=m.cells[q].volume;
        }
        nodeE_[k]=i==0 && definition_.closedUpstream ? 0.0 : e/v*nodeJ_[k];  // the end plate's nodes carry no E
    }
}
Mhd::Rates Mhd::rhs(const std::vector<State>& s,const std::vector<double>& psi,const std::vector<double>& partial,
                    const std::vector<double>& entropy,std::vector<State>& d,std::vector<double>& dpsi,std::vector<double>& dpartial,
                    std::vector<double>& dentropy) {
    const auto& m=mesh_;const auto& df=definition_;
    refresh(s,psi,partial,entropy);
    const bool dual=df.dualEnergy;
    std::vector<double> axialEntropy(dual?axialArea_.size():0),radialEntropy(dual?radialArea_.size():0);
    auto entropyOf=[&](const Cell& c){return c.p/std::pow(c.rho,gamma_);};
    reconstruct();
    const bool resist=df.resistivity!=Resistivity::Ideal,split=df.applied.present();
    if(resist) resistive(psi);
    std::fill(cross_.begin(),cross_.end(),std::array<double,2>{0,0});
    const std::size_t axialCount=axialArea_.size(),radialCount=radialArea_.size();
    std::vector<State> axialFlux(axialCount),radialFlux(radialCount);
    // Species fluxes times the face area, stride ns_ (Flow's axialTransported_ and radialTransported_), and the two
    // sides' face compositions.
    std::vector<double> axialSpecies(axialCount*ns_),radialSpecies(radialCount*ns_),yl(ns_),yr(ns_);
    Rates rt{};
    // One face: the flux of the six cell variables per unit area, the EMF (u x b)_theta, and the cross stress C . n.
    auto face=[&](const Cell& l,const Cell& r,double nz,double nr,double bn1,const std::array<double,2>& b0,bool wall,
                  State& f,double& emf,std::array<double,2>& cn,const Thermal& tl,const Thermal& tr) {
        const double b0n=b0[0]*nz+b0[1]*nr,b0t=-b0[0]*nr+b0[1]*nz;
        const double bn=bn1+b0n;
        auto tangential=[&](const Cell& c){return -c.bz*nr+c.br*nz;};
        const double btl=tangential(l)+b0t,btr=tangential(r)+b0t;
        cn={0,0};
        if(bn==0 && btl==0 && btr==0 && l.bt==0 && r.bt==0) {
            // Zero field: the gas step's own kernel; u_theta rides on the mass flux (upwind), with its kinetic energy.
            const auto g=hllc(Primitive{l.rho,l.uz,l.ur,l.p},tl,Primitive{r.rho,r.uz,r.ur,r.p},tr,nz,nr);
            const double ut=g[0]>=0?l.ut:r.ut;
            f={g[0],g[1],g[2],g[3]+g[0]*(0.5*ut*ut),g[0]*ut,0};
            emf=0;
        } else {
            auto frame=[&](const Cell& c,double bt1) {
                return FaceMhd{c.rho,c.uz*nz+c.ur*nr,-c.uz*nr+c.ur*nz,c.ut,c.p,bt1,c.bt}; };
            bool fallback=false;
            const auto h=hlld(frame(l,btl),tl,frame(r,btr),tr,bn,fallback);
            if(fallback) ++fallbacks_;
            f={h[0],h[1]*nz-h[2]*nr,h[1]*nr+h[2]*nz,h[4],h[3],h[6]};
            emf=h[5];
            if(split) {
                // Tanaka's split: drop T(b0) . n and the cross stress from the momentum flux (the cross stress becomes the
                // body force J1 x b0), and b0 . (induction flux) from the energy flux.
                const double b1t=0.5*(tangential(l)+tangential(r));
                const double b1z=bn1*nz-b1t*nr,b1r=bn1*nr+b1t*nz;
                const double dot=b0[0]*b1z+b0[1]*b1r,b02=sq(b0[0])+sq(b0[1]);
                const std::array<double,2> t0{b0[0]*b0n-0.5*b02*nz,b0[1]*b0n-0.5*b02*nr};
                cn={dot*nz-b0[0]*bn1-b1z*b0n,dot*nr-b0[1]*bn1-b1r*b0n};
                f[1]+=t0[0]-cn[0];f[2]+=t0[1]-cn[1];
                f[3]-=b0t*emf;
            }
        }
        if(wall) { f[0]=0;f[3]=0;f[5]=0; }  // impermeable, perfectly conducting: no mass, no Poynting, no E_t
    };
    // A face side's Thermal at its composition, normalised in place first (Flow::faceThermal).
    auto thermalOf=[&](const Cell& c,std::vector<double>& y) {
        normalise(y.data(),ns_,y.data());
        const double t=c.p/(c.rho*medium_.gasConstant(y.data()));
        const auto props=medium_.properties(t,y.data());
        return Thermal{props.e,std::sqrt((props.cv+props.r)/props.cv*props.r*t),medium_.energyFloor(y.data())};
    };
    // Axial faces.
    for(int i=0;i<=m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto fi=static_cast<std::size_t>(i)*m.nr+j;
        const auto il=m.index(std::max(0,i-1),j),ir=m.index(std::min(m.nz-1,i),j);
        Cell l=axialHigh_[il],r=axialLow_[ir];
        std::copy_n(yAxialHigh_.begin()+static_cast<std::ptrdiff_t>(il*ns_),ns_,yl.begin());
        std::copy_n(yAxialLow_.begin()+static_cast<std::ptrdiff_t>(ir*ns_),ns_,yr.begin());
        const bool plate=i==0 && df.closedUpstream;  // MHD.md section 29: the conducting end plate
        if(i==0) {
            l=r;std::copy(y_.begin(),y_.end(),yl.begin());  // the inlet composition, as Flow's
            if(df.inflow.enabled) { const auto& in=df.inflow;l=Cell{in.rho,in.uz,in.ur,in.p,in.ut,in.bTheta/kRootMu0,0,0}; }
            if(plate) { l.uz=-r.uz;yl=yr; }
        }
        const Thermal tl=thermalOf(l,yl);
        if(i==m.nz) { r=l;yr=yl; }
        const Thermal tr=thermalOf(r,yr);
        const double bn1=2*pi*(psi[node(i,j+1)]-psi[node(i,j)])/axialArea_[fi];
        State f{};double emf=0;std::array<double,2> cn{};
        face(l,r,1,0,bn1,b0Axial_[fi],plate,f,emf,cn,tl,tr);
        {const auto& y=f[0]>=0?yl:yr;const double a=axialArea_[fi];
         for(std::size_t k=0;k<ns_;++k) axialSpecies[fi*ns_+k]=a*f[0]*y[k];
         if(dual) axialEntropy[fi]=a*f[0]*(f[0]>=0?entropyOf(l):entropyOf(r));}
        if(resist && !plate) {
            const double e=0.5*(nodeE_[node(i,j)]+nodeE_[node(i,j+1)]);
            const double br=i==0?(df.inflow.enabled?0:cells_[ir].br):i==m.nz?cells_[il].br:0.5*(l.br+r.br);
            f[3]+=e*(-br);  // E_theta (b_z n_r - b_r n_z), n = +z
        }
        axialFlux[fi]=f;axialEmf_[fi]=emf;
        const double a=axialArea_[fi];
        if(i>0) for(int k=0;k<2;++k) cross_[il][k]-=a*cn[k];
        if(i<m.nz) for(int k=0;k<2;++k) cross_[ir][k]+=a*cn[k];
        if(i==0) { rt.mass+=a*f[0];rt.energy+=a*f[3];rt.inlet+=a*f[0];rt.inletMomentum+=a*f[1]; }
        if(plate) rt.wallCross+=a*cn[0];  // the plate's share of bodyAxial (cell 0 took +a cn), as the side wall's
        if(i==m.nz) { rt.mass-=a*f[0];rt.energy-=a*f[3];rt.outlet+=a*f[0];rt.outletMomentum+=a*f[1]; }
    }
    // Radial faces (j = 0 is the axis, of zero area).
    for(int i=0;i<m.nz;++i) for(int j=1;j<=m.nr;++j) {
        const auto fi=static_cast<std::size_t>(i)*(m.nr+1)+j;
        const auto ar=m.radialAreaVector(i,j);const double a=radialArea_[fi],nz=ar[0]/a,nr=ar[1]/a;
        const auto il=m.index(i,j-1);
        Cell l=radialHigh_[il],r;
        std::copy_n(yRadialHigh_.begin()+static_cast<std::ptrdiff_t>(il*ns_),ns_,yl.begin());
        const bool wall=j==m.nr;
        if(wall) { r=l;const double un=l.uz*nz+l.ur*nr;r.uz-=2*un*nz;r.ur-=2*un*nr;yr=yl; }
        else { r=radialLow_[m.index(i,j)];std::copy_n(yRadialLow_.begin()+static_cast<std::ptrdiff_t>(m.index(i,j)*ns_),ns_,yr.begin()); }
        const Thermal tl=thermalOf(l,yl),tr=thermalOf(r,yr);
        const double bn1=2*pi*(psi[node(i,j)]-psi[node(i+1,j)])/a;
        State f{};double emf=0;std::array<double,2> cn{};
        face(l,r,nz,nr,bn1,b0Radial_[fi],wall,f,emf,cn,tl,tr);
        {const auto& y=f[0]>=0?yl:yr;
         for(std::size_t k=0;k<ns_;++k) radialSpecies[fi*ns_+k]=a*f[0]*y[k];
         if(dual) radialEntropy[fi]=a*f[0]*(f[0]>=0?entropyOf(l):entropyOf(r));}
        if(resist && !wall) {
            const double e=0.5*(nodeE_[node(i,j)]+nodeE_[node(i+1,j)]);
            f[3]+=e*(0.5*(l.bz+r.bz)*nr-0.5*(l.br+r.br)*nz);
        }
        radialFlux[fi]=f;radialEmf_[fi]=emf;
        for(int k=0;k<2;++k) cross_[il][k]-=a*cn[k];
        if(!wall) for(int k=0;k<2;++k) cross_[m.index(i,j)][k]+=a*cn[k];
        if(wall) { rt.wallAxial-=a*f[1];rt.wallCross-=a*cn[0]; }
    }
    // Cells: the faces in the gas step's order, then the hoop sources, then the volume.
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const auto& cell=m.cells[q];
        const auto a0=static_cast<std::size_t>(i)*m.nr+j,a1=a0+m.nr,r0=static_cast<std::size_t>(i)*(m.nr+1)+j,r1=r0+1;
        State u{};
        for(int k=0;k<6;++k) u[k]+=axialArea_[a0]*axialFlux[a0][k];
        for(int k=0;k<6;++k) u[k]-=axialArea_[a1]*axialFlux[a1][k];
        if(j>0) for(int k=0;k<6;++k) u[k]+=radialArea_[r0]*radialFlux[r0][k];
        for(int k=0;k<6;++k) u[k]-=radialArea_[r1]*radialFlux[r1][k];
        const auto& w=cells_[q];const double M=cell.radialPressureMeasure;
        const double b0r=b0Cell_[q][1],brTotal=w.br+b0r;
        // r momentum: the reconstructed pressure's exact integral (the gas step's), then rho u_theta^2 + b1^2/2 - b_theta^2.
        const double hoop=(w.rho*w.ut*w.ut+0.5*(sq(w.bz)+sq(w.br)+sq(w.bt))-w.bt*w.bt)*M;
        u[2]+=pressureSource_[q]+hoop;
        u[4]-=(w.rho*w.ur*w.ut-brTotal*w.bt)*M;
        u[5]+=(w.ur*w.bt-w.ut*brTotal)*M;
        if(split) {
            const double fz=cross_[q][0],fr=cross_[q][1]+(b0Cell_[q][0]*w.bz+b0Cell_[q][1]*w.br)*M;
            u[1]+=fz;u[2]+=fr;rt.bodyAxial+=fz;
        }
        for(double& v:u) v/=cell.volume;
        d[q]=u;
        for(std::size_t k=0;k<ns_;++k) {
            double sk=0;
            sk+=axialSpecies[a0*ns_+k];sk-=axialSpecies[a1*ns_+k];
            if(j>0) sk+=radialSpecies[r0*ns_+k];
            sk-=radialSpecies[r1*ns_+k];
            dpartial[q*ns_+k]=sk/cell.volume;
        }
        if(dual) {
            double se=axialEntropy[a0]-axialEntropy[a1]-radialEntropy[r1];
            if(j>0) se+=radialEntropy[r0];
            dentropy[q]=se/cell.volume;
        }
        if(resist) {
            const double jc=0.25*(nodeJ_[node(i,j)]+nodeJ_[node(i+1,j)]+nodeJ_[node(i,j+1)]+nodeJ_[node(i+1,j+1)]);
            rt.joule+=etaCell_[q]*jc*jc*cell.volume;
            if(dual) dentropy[q]+=(gamma_-1)*etaCell_[q]*jc*jc/std::pow(w.rho,gamma_-1);  // the Joule heat's share
        }
    }
    // Node EMFs: the mean of the adjacent faces' (or, with EmfAverage::Upwind, Gardiner and Stone's E^contact at
    // interior nodes); psi = 0 on the axis; the conducting wall's nodes frozen.
    std::fill(dpsi.begin(),dpsi.end(),0.0);
    const bool upwind=df.emf==EmfAverage::Upwind;
    std::vector<double> cellEmf;
    if(upwind) {
        cellEmf.resize(cells_.size());
        for(std::size_t q=0;q<cells_.size();++q) {
            const auto& w=cells_[q];const auto& b0=b0Cell_[q];
            cellEmf[q]=w.uz*(w.br+b0[1])-w.ur*(w.bz+b0[0]);  // (u x b)_theta at the cell, total field
        }
    }
    auto pick=[](double flux,double first,double second){return flux>0?first:flux<0?second:0.5*(first+second);};
    for(int i=0;i<=m.nz;++i) for(int j=1;j<m.nr;++j) {
        if(i==0 && df.closedUpstream) continue;  // the end plate's nodes: psi1 frozen (MHD.md section 29)
        double e=0;int n=0;
        if(j>0)    { e+=axialEmf_[static_cast<std::size_t>(i)*m.nr+j-1];++n; }
        if(j<m.nr) { e+=axialEmf_[static_cast<std::size_t>(i)*m.nr+j];++n; }
        if(i>0)    { e+=radialEmf_[static_cast<std::size_t>(i-1)*(m.nr+1)+j];++n; }
        if(i<m.nz) { e+=radialEmf_[static_cast<std::size_t>(i)*(m.nr+1)+j];++n; }
        double emf=e/n;
        if(upwind && i>0 && i<m.nz) {
            // Cells A (z-, r-), B (z+, r-), C (z-, r+), D (z+, r+) around the node; the axial faces below (A|B) and
            // above (C|D) it, the radial faces before (A|C) and after (B|D) it.
            const std::size_t A=m.index(i-1,j-1),B=m.index(i,j-1),C=m.index(i-1,j),D=m.index(i,j);
            const std::size_t aLo=static_cast<std::size_t>(i)*m.nr+j-1,aHi=aLo+1;
            const std::size_t rLo=static_cast<std::size_t>(i-1)*(m.nr+1)+j,rHi=static_cast<std::size_t>(i)*(m.nr+1)+j;
            const double Ealo=axialEmf_[aLo],Eahi=axialEmf_[aHi],Erlo=radialEmf_[rLo],Erhi=radialEmf_[rHi];
            // The r-derivatives along the axial faces (upwind by their mass flux), and the z-derivatives along the radial
            // faces, each between a cell centre and the face crossing it, in units of half a cell.
            const double dLo=pick(axialFlux[aLo][0],Erlo-cellEmf[A],Erhi-cellEmf[B]);
            const double dHi=pick(axialFlux[aHi][0],cellEmf[C]-Erlo,cellEmf[D]-Erhi);
            const double eLo=pick(radialFlux[rLo][0],Ealo-cellEmf[A],Eahi-cellEmf[C]);
            const double eHi=pick(radialFlux[rHi][0],cellEmf[B]-Ealo,cellEmf[D]-Eahi);
            emf=0.25*(Ealo+Eahi+Erlo+Erhi)+0.25*(dLo-dHi)+0.25*(eLo-eHi);
        }
        const double r0=nodeRadius(i,j);
        dpsi[node(i,j)]=r0*emf-(resist?r0*nodeE_[node(i,j)]:0.0);
    }
    return rt;
}
double Mhd::stableDt() {
    const auto& m=mesh_;
    refresh(state_,psi_,partial_,entropy_);
    double dt=std::numeric_limits<double>::infinity();
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const auto& w=cells_[q];
        const double b2=sq(w.bz+b0Cell_[q][0])+sq(w.br+b0Cell_[q][1])+sq(w.bt);
        const double a=b2==0?sound_[q]:std::sqrt(sq(sound_[q])+b2/w.rho),volume=m.cells[q].volume;
        double rate=(m.axialArea(i,j)+m.axialArea(i+1,j))*(std::abs(w.uz)+a);
        for(int f:{j,j+1}) {
            auto ar=m.radialAreaVector(i,f);
            rate+=std::abs(w.uz*ar[0]+w.ur*ar[1])+a*std::hypot(ar[0],ar[1]);
        }
        dt=std::min(dt,definition_.gas.cfl*volume/rate);
        const double eta=resistivityAt(w,temperature_[q]);
        if(eta>0) {
            const double dr=0.5*(nodeRadius(i,j+1)-nodeRadius(i,j)+nodeRadius(i+1,j+1)-nodeRadius(i+1,j));
            dt=std::min(dt,0.25/(eta*(1/sq(m.dz)+1/sq(dr))));
        }
    }
    return dt;
}
double Mhd::step(double maxDt) {
    if(!(maxDt>0)) throw std::invalid_argument("Step interval must be positive.");
    double dt=std::min(stableDt(),maxDt);
    const std::size_t n=state_.size(),nodes=psi_.size();
    std::string why;
    for(int attempt=0;attempt<14;++attempt) {
        try {
            const std::size_t np=partial_.size();
            const Rates r1=rhs(state_,psi_,partial_,entropy_,rhs_,psiRhs_,partialRhs_,entropyRhs_);
            for(std::size_t q=0;q<n;++q) for(int k=0;k<6;++k) stage_[q][k]=state_[q][k]+dt*rhs_[q][k];
            for(std::size_t k=0;k<np;++k) partialStage_[k]=partial_[k]+dt*partialRhs_[k];
            for(std::size_t k=0;k<nodes;++k) psiStage_[k]=psi_[k]+dt*psiRhs_[k];
            if(definition_.dualEnergy) for(std::size_t q=0;q<n;++q) entropyStage_[q]=entropy_[q]+dt*entropyRhs_[q];
            if(!admissible(stage_,psiStage_,partialStage_,entropyStage_)) throw std::runtime_error("Mhd: stage not admissible.");
            const Rates r2=rhs(stage_,psiStage_,partialStage_,entropyStage_,rhs_,psiRhs_,partialRhs_,entropyRhs_);
            for(std::size_t q=0;q<n;++q) for(int k=0;k<6;++k) next_[q][k]=0.5*(state_[q][k]+stage_[q][k]+dt*rhs_[q][k]);
            for(std::size_t k=0;k<np;++k) partialNext_[k]=0.5*(partial_[k]+partialStage_[k]+dt*partialRhs_[k]);
            for(std::size_t k=0;k<nodes;++k) psiNext_[k]=0.5*(psi_[k]+psiStage_[k]+dt*psiRhs_[k]);
            if(definition_.dualEnergy) for(std::size_t q=0;q<n;++q) entropyNext_[q]=0.5*(entropy_[q]+entropyStage_[q]+dt*entropyRhs_[q]);
            if(!admissible(next_,psiNext_,partialNext_,entropyNext_)) throw std::runtime_error("Mhd: step not admissible.");
            if(definition_.dualEnergy) synchronise(next_,psiNext_,partialNext_,entropyNext_);
            auto mean=[](double x,double y){return 0.5*(x+y);};
            last_={mean(r1.mass,r2.mass),mean(r1.energy,r2.energy),mean(r1.inlet,r2.inlet),mean(r1.outlet,r2.outlet),
                   mean(r1.inletMomentum,r2.inletMomentum),mean(r1.outletMomentum,r2.outletMomentum),
                   mean(r1.wallAxial,r2.wallAxial),mean(r1.bodyAxial,r2.bodyAxial),mean(r1.joule,r2.joule),
                   mean(r1.wallCross,r2.wallCross)};
            state_.swap(next_);psi_.swap(psiNext_);partial_.swap(partialNext_);entropy_.swap(entropyNext_);time_+=dt;dt_=dt;++steps_;
            massFlux_+=dt*last_.mass;energyFlux_+=dt*last_.energy;joule_+=dt*last_.joule;
            momentumSource_+=dt*(last_.inletMomentum-last_.outletMomentum+last_.wallAxial+last_.bodyAxial);
            momentumGross_+=dt*(std::abs(last_.inletMomentum)+std::abs(last_.outletMomentum)+std::abs(last_.wallAxial)+std::abs(last_.bodyAxial));
            integrated_.inlet+=dt*last_.inlet;integrated_.outlet+=dt*last_.outlet;
            integrated_.inletMomentum+=dt*last_.inletMomentum;integrated_.outletMomentum+=dt*last_.outletMomentum;
            integrated_.wallAxial+=dt*last_.wallAxial;integrated_.bodyAxial+=dt*last_.bodyAxial;
            return dt;
        } catch(const std::runtime_error& x) { why=x.what(); }
        ++rejected_;dt*=0.5;
    }
    throw std::runtime_error("Mhd: could not advance an admissible state after 14 timestep reductions (last: "+why+").");
}
// Dual energy's synchronisation (MHD.md section 20): where E's thermal part is reliable, rho s from it; elsewhere E from
// rho s, the change summed in sync_ (booked in the energy balance).
void Mhd::synchronise(std::vector<State>& s,const std::vector<double>& psi,const std::vector<double>& partial,std::vector<double>& entropy) {
    const auto& m=mesh_;std::vector<double> y(ns_);
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);auto& u=s[q];
        normalise(partial.data()+q*ns_,ns_,y.data());
        const auto b=cellField(psi,i,j);
        const double other=(sq(u[1])+sq(u[2]))/(2*u[0])+sq(u[4])/(2*u[0])+0.5*(sq(b[0])+sq(b[1])+sq(u[5]));
        const double e=(u[3]-other)/u[0],floor=medium_.energyFloor(y.data()),r=medium_.gasConstant(y.data());
        if(u[0]*(e-floor)>definition_.dualThreshold*u[3]) {
            const double t=medium_.temperature(e,y.data(),temperature_[q]);
            entropy[q]=u[0]*r*t/std::pow(u[0],gamma_-1);
        } else {
            const double p=entropy[q]*std::pow(u[0],gamma_-1),t=p/(u[0]*r);
            const double E=u[0]*medium_.internalEnergy(t,y.data())+other;
            sync_+=(E-u[3])*m.cells[q].volume;u[3]=E;
        }
    }
}
void Mhd::advanceTo(double target) {
    if(!std::isfinite(target) || target<time_) throw std::invalid_argument("Invalid target time.");
    while(time_<target) step(target-time_);
}
Mhd::Cell Mhd::cell(std::size_t q) const { return cells_[q]; }
Measurements Mhd::measurements() const {
    const auto& m=mesh_;
    Measurements out{};
    out.time=time_;out.dt=dt_;out.steps=steps_;out.rejectedSteps=rejected_;
    out.inletMassFlow=last_.inlet;out.outletMassFlow=last_.outlet;
    out.inletMomentumFlux=last_.inletMomentum;out.outletMomentumFlux=last_.outletMomentum;
    out.wallAxialForce=last_.wallAxial;out.bodyAxialForce=last_.bodyAxial;
    out.integrals.inletMass=integrated_.inlet;out.integrals.outletMass=integrated_.outlet;
    out.integrals.inletMomentum=integrated_.inletMomentum;out.integrals.outletMomentum=integrated_.outletMomentum;
    out.integrals.wallAxial=integrated_.wallAxial;out.integrals.bodyAxial=integrated_.bodyAxial;
    out.minPressure=std::numeric_limits<double>::infinity();
    double exitArea=0;
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const double v=m.cells[q].volume;
        out.mass+=state_[q][0]*v;out.energy+=state_[q][3]*v;out.axialMomentum+=state_[q][1]*v;
        const double rho=state_[q][0],uz=state_[q][1]/rho,ur=state_[q][2]/rho,p=cells_[q].p;
        out.minPressure=std::min(out.minPressure,p);out.maxPressure=std::max(out.maxPressure,p);
        const double mach=std::hypot(uz,ur)/sound_[q];
        out.maxMach=std::max(out.maxMach,mach);
        if(i==m.nz-1) { const double a=m.axialArea(m.nz,j);exitArea+=a;out.exitMach+=a*mach; }
    }
    out.exitMach/=exitArea;
    out.ambientAxialForce=definition_.gas.backPressure*exitArea;
    if(steps_>0) {
        out.exitPlaneThrust=out.outletMomentumFlux-out.ambientAxialForce;
        out.deviceThrust=out.inletMomentumFlux+out.wallAxialForce+out.bodyAxialForce-out.ambientAxialForce;
    }
    out.momentumBalanceScale=std::max(std::abs(initialMomentum_)+momentumGross_,std::numeric_limits<double>::min());
    out.momentumBalanceError=(out.axialMomentum-initialMomentum_-momentumSource_)/out.momentumBalanceScale;
    out.massBalanceError=(out.mass-initialMass_-massFlux_)/initialMass_;
    out.energyBalanceError=(out.energy-initialEnergy_-energyFlux_-sync_)/initialEnergy_;
    return out;
}
Mhd::Field Mhd::field() const {
    const auto& m=mesh_;
    Field out{};out.minBeta=std::numeric_limits<double>::infinity();out.fallbacks=fallbacks_;out.jouleHeat=joule_;
    out.coilForce=-(last_.bodyAxial-last_.wallCross);
    out.syncEnergy=sync_;out.entropyCells=entropyCells_;
    double bmax=0;
    for(std::size_t q=0;q<cells_.size();++q) {
        const auto& w=cells_[q];const auto& b0=b0Cell_[q];
        bmax=std::max(bmax,std::sqrt(sq(w.bz+b0[0])+sq(w.br+b0[1])+sq(w.bt)));
    }
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const auto& w=cells_[q];const auto& b0=b0Cell_[q];const double v=m.cells[q].volume;
        out.magneticEnergy+=0.5*(sq(w.bz)+sq(w.br)+sq(w.bt))*v;
        out.interactionEnergy+=(b0[0]*w.bz+b0[1]*w.br)*v;
        const double b1=std::sqrt(sq(w.bz)+sq(w.br)+sq(w.bt)),b0m=std::hypot(b0[0],b0[1]);
        const double b2=sq(w.bz+b0[0])+sq(w.br+b0[1])+sq(w.bt);
        out.maxInduced=std::max(out.maxInduced,b1*kRootMu0);out.maxApplied=std::max(out.maxApplied,b0m*kRootMu0);
        out.maxSpeed=std::max(out.maxSpeed,std::sqrt(sq(w.uz)+sq(w.ur)+sq(w.ut)));
        out.maxAlfven=std::max(out.maxAlfven,std::sqrt(b2/w.rho));
        if(b2>0) out.minBeta=std::min(out.minBeta,2*w.p/b2);
        // The CT divergence: the four face fluxes 2 pi (psi_b - psi_a) out of the cell.
        auto P=[&](int ii,int jj){return psi_[node(ii,jj)];};
        const double outflow=2*pi*((P(i+1,j+1)-P(i+1,j))-(P(i,j+1)-P(i,j))+(P(i,j+1)-P(i+1,j+1))-(P(i,j)-P(i+1,j)));
        double area=m.axialArea(i,j)+m.axialArea(i+1,j);
        for(int f:{j,j+1}) { auto ar=m.radialAreaVector(i,f);area+=std::hypot(ar[0],ar[1]); }
        if(bmax>0) out.maxDivergence=std::max(out.maxDivergence,std::abs(outflow)/(bmax*area));
    }
    return out;
}
ledger::Inputs Mhd::ledgerInputs(double storage,int species) const {
    const auto& m=mesh_;
    if(species>=static_cast<int>(ns_)) throw std::invalid_argument("Mhd::ledgerInputs: species index out of range");
    const auto share=[&](std::size_t q){return species>=0 ? fractions_[q*ns_+static_cast<std::size_t>(species)] : 1.0;};
    ledger::Inputs in;
    const double h0=ledger::zeroEnthalpy(medium_,y_.data());  // the inflow's (the definition's composition)
    // Power in: the inflow's total enthalpy flow, with its bound part (MhdDefinition::boundEnthalpy), less its
    // dead-state enthalpy (one working gas; h0 is the medium's h at 0 K, boundEnthalpy above the dead state).
    double inflowEnergy=0;
    const double bound=definition_.boundEnthalpy;
    if(definition_.inflow.enabled) {
        const auto& f=definition_.inflow;
        const double t=f.p/(f.rho*gasR_);
        const double h=medium_.enthalpy(t,y_.data())+0.5*(sq(f.uz)+sq(f.ur)+sq(f.ut))+bound;
        inflowEnergy=last_.inlet*h;
    }
    in.availablePower=inflowEnergy-last_.inlet*h0;
    if(species>=0) in.availablePower*=y_[static_cast<std::size_t>(species)];
    in.wallHeat=0;in.storage=storage;
    const int i=m.nz-1;
    for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const auto& w=cells_[q];const double area=m.axialArea(m.nz,j);
        ledger::Element e;
        e.massFlow=w.rho*w.uz*area;e.axialVelocity=w.uz;e.transverseSpeed=std::hypot(w.ur,w.ut);e.pressureForce=w.p*area;
        if(species>=0) { const double phi=share(q);e.massFlow*=phi;e.pressureForce*=phi; }
        const double* y=fractions_.data()+q*ns_;
        e.thermalEnthalpy=medium_.enthalpy(temperature_[q],y)-ledger::zeroEnthalpy(medium_,y);
        e.boundEnthalpy=bound;
        in.elements.push_back(e);
    }
    return in;
}
std::vector<Mhd::Region> Mhd::applicability(int plumeSpecies,double plumeThreshold) const {
    const auto& m=mesh_;
    if(plumeSpecies>=static_cast<int>(ns_)) throw std::invalid_argument("Mhd::applicability: species index out of range");
    std::vector<Region> regions{{"domain"},{"exit column"}};
    if(plumeSpecies>=0) { regions.push_back({"plume"});regions.push_back({"background"}); }
    std::vector<double> outside(regions.size()),marginal(regions.size());
    for(int i=0;i<m.nz;++i) for(int j=0;j<m.nr;++j) {
        const auto q=m.index(i,j);const auto& w=cells_[q];const auto& b0=b0Cell_[q];
        const double scale=0.5*(m.radius[i]+m.radius[i+1]);
        const double b=std::sqrt(sq(w.bz+b0[0])+sq(w.br+b0[1])+sq(w.bt))*kRootMu0;
        const double speed=std::sqrt(sq(w.uz)+sq(w.ur)+sq(w.ut));
        const double z=definition_.ionCharge,ne=z*w.rho/definition_.ionMass,te=temperature_[q]/11604.518;
        const auto x=mhd::plasmaNumbers(ne,te,b,speed,scale,resistivityAt(w,temperature_[q]),w.p,z,definition_.ionMass);
        const auto v=mhd::verdict(x);
        const double mass=w.rho*m.cells[q].volume;
        auto add=[&](std::size_t k) {
            auto& r=regions[k];
            ++r.cells;r.mass+=mass;
            r.maxKnudsen=std::max(r.maxKnudsen,x.knudsen);r.maxHallParameter=std::max(r.maxHallParameter,x.hallParameter);
            r.maxHallScale=std::max(r.maxHallScale,x.hallScale);
            r.minReynolds=std::min(r.minReynolds,x.magneticReynolds);r.maxReynolds=std::max(r.maxReynolds,x.magneticReynolds);
            r.minBeta=std::min(r.minBeta,x.beta);r.maxBeta=std::max(r.maxBeta,x.beta);
            if(x.coulombFloor) ++r.floorCells;
            if(v==mhd::Verdict::Outside) outside[k]+=mass; else if(v==mhd::Verdict::Marginal) marginal[k]+=mass;
        };
        add(0);
        if(i==m.nz-1) add(1);
        if(plumeSpecies>=0) add(fractions_[q*ns_+static_cast<std::size_t>(plumeSpecies)]>=plumeThreshold ? 2 : 3);
    }
    for(std::size_t k=0;k<regions.size();++k) {
        auto& r=regions[k];
        if(r.mass>0) { r.outsideShare=outside[k]/r.mass;r.marginalShare=marginal[k]/r.mass; }
        r.verdict=r.outsideShare>0.1 ? mhd::Verdict::Outside
                  : (r.outsideShare>0.01 || r.outsideShare+r.marginalShare>0.1) ? mhd::Verdict::Marginal : mhd::Verdict::Inside;
    }
    return regions;
}
std::string Mhd::applicabilityReport(const std::vector<Region>& regions) {
    std::string out="applicability (MHD.md section 23; L the local duct radius, one temperature; outside: Kn_e > 0.3 or d_i/L > 1; "
                    "marginal: Kn_e > 0.03, d_i/L > 0.1, omega_ce tau_e > 1 or lnLambda at its floor; region verdict by mass, 1% and 10%):";
    char line[640];
    for(const auto& r:regions) {
        if(r.cells==0) { std::snprintf(line,sizeof line,"\n  [%s] no cells",r.name.c_str());out+=line;continue; }
        std::snprintf(line,sizeof line,"\n  [%s] %zu cells, %.4e kg; max Kn_e %.3e, max omega_ce tau_e %.3e, max d_i/L %.3e; Rm %.3e to %.3e; "
                      "beta %.3e to %.3e; lnLambda floored in %zu cells; mass outside %.4g%%, marginal %.4g%%: %s",
                      r.name.c_str(),r.cells,r.mass,r.maxKnudsen,r.maxHallParameter,r.maxHallScale,r.minReynolds,r.maxReynolds,
                      r.minBeta,r.maxBeta,r.floorCells,100*r.outsideShare,100*r.marginalShare,mhd::verdictText(r.verdict));
        out+=line;
    }
    return out;
}
} // namespace crucible
