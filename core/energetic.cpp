#include "core/energetic.hpp"
#include "core/flow.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace crucible::energetic {
namespace {
constexpr double kC=kLightSpeed;
double squared(double x,double y,double z) { return x*x+y*y+z*z; }
// (gamma - 1) m c^2 = m u^2 / (gamma + 1), without cancellation at low speed.
double kinetic(const Particle& p) {
    const double u2=squared(p.ux,p.uy,p.uz);
    return p.mass*u2/(std::sqrt(1+u2/(kC*kC))+1);
}
std::uint64_t mix(std::uint64_t z) {
    z=(z^(z>>30))*0xBF58476D1CE4E5B9ull;
    z=(z^(z>>27))*0x94D049BB133111EBull;
    return z^(z>>31);
}
bool isPion(Species s) { return s==Species::PionPlus||s==Species::PionMinus; }
constexpr double kMeVJoule=1.602176634e-13;
constexpr double kElectronMass=9.1093837015e-31;  // kg
// Atoms the stopping model knows: symbol, Z, mean excitation energy per atom [eV] (ANTIMATTER.md, section 8).
struct Atom { const char* symbol; double z, excitation; };
constexpr std::array<Atom,6> kAtoms{{{"Ar",18,188.0},{"He",2,41.8},{"H",1,19.2},{"C",6,78.0},{"N",7,82.0},{"O",8,95.0}}};
// Electrons and sum Z ln(I [J]) per molecule of a species named by its formula (H2O, OH, N2, AR, ...); false if it
// holds an atom the model does not know.
bool electrons(const std::string& name,double& z,double& zLnI) {
    z=zLnI=0;
    std::size_t i=0;
    while(i<name.size()) {
        const Atom* found=nullptr;
        std::size_t width=0;
        for(const Atom& a:kAtoms) {
            const std::size_t n=std::char_traits<char>::length(a.symbol);
            if(i+n>name.size()) continue;
            bool match=true;
            for(std::size_t k=0;k<n;++k)
                match=match&&std::toupper(static_cast<unsigned char>(name[i+k]))==std::toupper(static_cast<unsigned char>(a.symbol[k]));
            // A one-letter symbol must not be the start of a two-letter one written in mixed case (Ar, He).
            if(match&&n==1&&i+1<name.size()&&std::islower(static_cast<unsigned char>(name[i+1]))) match=false;
            if(match&&n>width) { found=&a;width=n; }
        }
        if(!found) return false;
        i+=width;
        double count=0;
        bool digits=false;
        while(i<name.size()&&std::isdigit(static_cast<unsigned char>(name[i]))) { count=10*count+(name[i++]-'0');digits=true; }
        const double atoms=digits?count:1;
        z+=atoms*found->z;
        zLnI+=atoms*found->z*std::log(found->excitation*1.602176634e-19);
    }
    return z>0;
}
} // namespace

double betheStopping(double mass,double charge,double u,double zOverA,double excitation) {
    const double mec2=kElectronMass*kC*kC;
    const double bg2=u*u/(kC*kC),g=std::sqrt(1+bg2),beta2=bg2/(1+bg2);
    const double ratio=kElectronMass/mass;
    const double wMax=2*mec2*bg2/(1+2*g*ratio+ratio*ratio);
    const double zc=charge/kElementaryCharge;
    const double k=0.307075*kMeVJoule*1e-4;  // K = 4 pi N_A r_e^2 m_e c^2 [J m^2/mol]
    const double bracket=0.5*std::log(2*mec2*bg2*wMax/(excitation*excitation))-beta2;
    return k*zc*zc*zOverA*bracket/beta2;
}

double uniform(std::uint64_t& state) {
    state+=0x9E3779B97F4A7C15ull;
    return (static_cast<double>(mix(state)>>11)+0.5)*0x1.0p-53;
}

double Particle::gamma() const { return std::sqrt(1+squared(ux,uy,uz)/(kC*kC)); }
double Particle::r() const { return std::hypot(x,y); }

Particle pion(int sign,double ux,double uy,double uz,double weight) {
    Particle p;
    p.ux=ux;p.uy=uy;p.uz=uz;
    p.mass=kPionMass;
    p.charge=sign>0?kElementaryCharge:-kElementaryCharge;
    p.species=sign>0?Species::PionPlus:Species::PionMinus;
    p.weight=weight;
    p.decayAge=std::numeric_limits<double>::infinity();
    return p;
}

Population::Population(const field::Field& field,Settings settings):field_(field),settings_(settings) {}

Population::Population(const field::Field& field,Settings settings,Flow& medium):field_(field),settings_(settings),medium_(&medium) {
    const auto& species=medium.medium().species();
    speciesCount_=species.size();
    for(const auto& s:species) {
        double z,zLnI;
        const bool known=electrons(s.name,z,zLnI);
        // molarMass in kg/kmol is g/mol: Z / M [mol/g], times 1000 for mol/kg.
        zOverA_.push_back(known?1000*z/s.molarMass:std::numeric_limits<double>::quiet_NaN());
        zLnI_.push_back(known?1000*zLnI/s.molarMass:std::numeric_limits<double>::quiet_NaN());
    }
    amounts_.assign(medium.mesh().cells.size()*(speciesCount_+3),0.0);
}

int Population::locate(double z,double r) const {
    const Mesh& mesh=medium_->mesh();
    if(!(z>=0&&z<mesh.dz*mesh.nz&&r>=0)) return -1;
    const int i=std::min(static_cast<int>(z/mesh.dz),mesh.nz-1);
    const double wall=mesh.wallRadiusAt(i,z);
    if(r>wall) return -1;
    const auto it=std::upper_bound(mesh.fraction.begin(),mesh.fraction.end(),r/wall);
    const int j=std::clamp(static_cast<int>(it-mesh.fraction.begin())-1,0,mesh.nr-1);
    return static_cast<int>(mesh.index(i,j));
}

bool Population::deposit(Particle& p,double dt) {
    const double r=p.r();
    const int cell=locate(p.z,r);
    if(cell<0) return true;
    const Stopping& stopping=settings_.stopping;
    double zOverA=stopping.zOverA,excitation=stopping.excitation;
    if(!(zOverA>0)||!(excitation>0)) {
        const std::vector<double> y=medium_->massFractions(static_cast<std::size_t>(cell));
        double za=0,zl=0;
        for(std::size_t k=0;k<speciesCount_;++k) {
            if(y[k]==0) continue;
            za+=y[k]*zOverA_[k];
            zl+=y[k]*zLnI_[k];
        }
        if(!(za>0)) throw std::runtime_error("Population: the medium's species need a declared Z/A and I for stopping");
        if(!(zOverA>0)) zOverA=za;
        if(!(excitation>0)) excitation=std::exp(zl/za);
    }
    const double rho=medium_->cellPrimitive(static_cast<std::size_t>(cell)).rho;
    const double u2=squared(p.ux,p.uy,p.uz),u=std::sqrt(u2),g=std::sqrt(1+u2/(kC*kC));
    const double k0=p.mass*u2/(g+1);
    bool stop=u/kC<stopping.floorBetaGamma;
    double loss=k0,scale=0;
    if(!stop) {
        // Never a gain: the bracket stays positive above the floor for these atoms (ANTIMATTER.md, section 8).
        loss=std::fmax(0.0,betheStopping(p.mass,p.charge,u,zOverA,excitation)*rho*dt*u/g);
        if(!(loss<k0)) { stop=true;loss=k0; }
        else {
            if(loss>stopping.coarseFraction*k0) ++tally_.coarseLosses;
            // The kinetic energy left, k1 = m c^2 (gamma1 - 1), and |u1| = c sqrt((gamma1 - 1)(gamma1 + 1)).
            const double x=(k0-loss)/(p.mass*kC*kC);
            scale=kC*std::sqrt(x*(x+2))/u;
        }
    }
    const double w=p.weight;
    const double dpx=w*p.mass*p.ux*(1-scale),dpy=w*p.mass*p.uy*(1-scale),dpz=w*p.mass*p.uz*(1-scale);
    double dpr=0,dpt=std::hypot(dpx,dpy);
    if(r>0) { dpr=(dpx*p.x+dpy*p.y)/r;dpt=std::fabs(dpy*p.x-dpx*p.y)/r; }
    double* a=&amounts_[static_cast<std::size_t>(cell)*(speciesCount_+3)];
    a[speciesCount_]+=dpz;
    a[speciesCount_+1]+=dpr;
    a[speciesCount_+2]+=w*loss;
    tally_.depositedEnergy+=w*loss;
    tally_.depositedMomentum+=dpz;
    tally_.droppedSwirl+=dpt;
    if(stop) { tally_.stoppedCount+=w;return false; }
    p.ux*=scale;p.uy*=scale;p.uz*=scale;
    return true;
}

void Population::add(Particle p) {
    p.born=time_;
    p.age=0;
    p.random=mix(settings_.seed*0x9E3779B97F4A7C15ull+(++nextId_));
    p.decayAge=settings_.decay&&isPion(p.species)?-kPionLifetime*std::log(uniform(p.random))
                                                 :std::numeric_limits<double>::infinity();
    const double w=p.weight;
    tally_.bornCount+=w;
    tally_.bornMass+=w*p.mass;
    tally_.bornEnergy+=w*kinetic(p);
    tally_.bornMomentum+=w*p.mass*p.uz;
    tally_.bornScalarMomentum+=w*p.mass*std::sqrt(squared(p.ux,p.uy,p.uz));
    live_.push_back(p);
}

double Population::push(Particle& p,const field::Field& field,double dt) {
    double g=p.gamma();
    p.x+=0.5*dt*p.ux/g;
    p.y+=0.5*dt*p.uy/g;
    p.z+=0.5*dt*p.uz/g;
    const double r=std::hypot(p.x,p.y);
    const field::Vector b=field.at(r,p.z);
    const double bx=r>0?b.r*p.x/r:0,by=r>0?b.r*p.y/r:0,bz=b.z;
    // The relativistic Boris rotation (no electric field): t = (q / m) B dt / (2 gamma), s = 2 t / (1 + t^2).
    const double f=p.charge/p.mass*dt/(2*g);
    const double tx=f*bx,ty=f*by,tz=f*bz;
    const double vx=p.ux+(p.uy*tz-p.uz*ty),vy=p.uy+(p.uz*tx-p.ux*tz),vz=p.uz+(p.ux*ty-p.uy*tx);
    const double s=2/(1+tx*tx+ty*ty+tz*tz);
    const double sx=s*tx,sy=s*ty,sz=s*tz;
    const double uz0=p.uz;
    p.ux+=vy*sz-vz*sy;
    p.uy+=vz*sx-vx*sz;
    p.uz+=vx*sy-vy*sx;
    g=p.gamma();
    p.x+=0.5*dt*p.ux/g;
    p.y+=0.5*dt*p.uy/g;
    p.z+=0.5*dt*p.uz/g;
    return p.uz-uz0;
}

Population::Decay Population::decay(const Particle& pion,double cosTheta,double phi) {
    const double mp=pion.mass,mm=kMuonMass;
    const double pStar=(mp*mp-mm*mm)*kC/(2*mp);          // kg m/s
    const double eMuon=(mp*mp+mm*mm)*kC*kC/(2*mp),eNu=pStar*kC;  // J
    const double sinTheta=std::sqrt(std::fmax(0.0,1-cosTheta*cosTheta));
    const double nx=sinTheta*std::cos(phi),ny=sinTheta*std::sin(phi),nz=cosTheta;
    // Boost by w = u / c = gamma beta: p = p* + w ((p* . w) / (gamma + 1) + E* / c), E = gamma E* + c (p* . w).
    const double wx=pion.ux/kC,wy=pion.uy/kC,wz=pion.uz/kC,g=pion.gamma();
    auto boost=[&](double px,double py,double pz,double e,double out[4]) {
        const double dot=px*wx+py*wy+pz*wz,k=dot/(g+1)+e/kC;
        out[0]=px+k*wx;out[1]=py+k*wy;out[2]=pz+k*wz;out[3]=g*e+kC*dot;
    };
    double muon[4],nu[4];
    boost(pStar*nx,pStar*ny,pStar*nz,eMuon,muon);
    boost(-pStar*nx,-pStar*ny,-pStar*nz,eNu,nu);
    Decay out;
    out.muon=pion;
    out.muon.ux=muon[0]/mm;out.muon.uy=muon[1]/mm;out.muon.uz=muon[2]/mm;
    out.muon.mass=mm;
    out.muon.species=pion.species==Species::PionPlus?Species::MuonPlus:Species::MuonMinus;
    out.muon.age=0;
    out.muon.decayAge=std::numeric_limits<double>::infinity();
    out.muonEnergy=muon[3];
    out.neutrinoEnergy=nu[3];
    out.nx=nu[0];out.ny=nu[1];out.nz=nu[2];
    return out;
}

int Population::crossed(double z0,double r0,double z1,double r1) const {
    const Boundary& b=settings_.boundary;
    int face=-1;
    double first=std::numeric_limits<double>::infinity();
    auto consider=[&](int which,double fraction) { if(fraction<first) { first=fraction;face=which; } };
    if(z1<b.zMin) consider(0,(b.zMin-z0)/(z1-z0));
    if(z1>b.zMax) consider(1,(b.zMax-z0)/(z1-z0));
    if(r1>b.radius) consider(2,r1>r0?(b.radius-r0)/(r1-r0):0);
    return face;
}

void Population::advance(double dt) {
    const Boundary& b=settings_.boundary;
    const bool stopping=medium_&&settings_.stopping.on;
    if(stopping) std::fill(amounts_.begin(),amounts_.end(),0.0);
    std::size_t kept=0;
    for(std::size_t k=0;k<live_.size();++k) {
        Particle p=live_[k];
        const double z0=p.z,r0=p.r();
        const double du=push(p,field_,dt);
        ++tally_.steps;
        tally_.fieldImpulse+=p.weight*p.mass*du;
        const double g=p.gamma();
        p.age+=settings_.dilation?dt/g:dt;
        p.path+=dt*std::sqrt(squared(p.ux,p.uy,p.uz))/g;
        if(stopping&&!deposit(p,dt)) continue;
        const int face=crossed(z0,r0,p.z,p.r());
        if(face>=0) {
            const Boundary::Face kind=face==0?b.back:face==1?b.exit:b.side;
            const double w=p.weight;
            if(kind==Boundary::Face::Open) {
                tally_.escapedCount+=w;
                tally_.escapedMass+=w*p.mass;
                tally_.escapedEnergy+=w*kinetic(p);
                tally_.escapedMomentum+=w*p.mass*p.uz;
                tally_.escapedScalarMomentum+=w*p.mass*std::sqrt(squared(p.ux,p.uy,p.uz));
                escaped_.push_back({p.x,p.y,p.z,p.ux,p.uy,p.uz,p.mass,p.charge,w,time_+dt,p.species,face});
            } else {
                tally_.absorbedCount+=w;
                tally_.absorbedEnergy+=w*kinetic(p);
                tally_.absorbedMomentum+=w*p.mass*p.uz;
            }
            continue;
        }
        if(p.age>=p.decayAge&&isPion(p.species)) {
            const double cosTheta=2*uniform(p.random)-1,phi=2*std::numbers::pi*uniform(p.random);
            const Decay d=decay(p,cosTheta,phi);
            const double w=p.weight;
            tally_.decays+=w;
            tally_.decayReleased+=w*(p.mass-kMuonMass)*kC*kC;
            tally_.radiatedEnergy+=w*d.neutrinoEnergy;
            tally_.radiatedMomentum+=w*d.nz;
            p=d.muon;
        }
        live_[kept++]=p;
    }
    live_.resize(kept);
    time_+=dt;
    if(stopping) medium_->exchange(amounts_);
}

void Population::run(double dt,double maxTime) {
    while(!live_.empty()&&time_<maxTime) advance(dt);
}

double Population::inFlightEnergy() const {
    double sum=0;
    for(const Particle& p:live_) sum+=p.weight*kinetic(p);
    return sum;
}
double Population::inFlightMomentum() const {
    double sum=0;
    for(const Particle& p:live_) sum+=p.weight*p.mass*p.uz;
    return sum;
}
double Population::deviceImpulse() const {
    return tally_.bornMomentum+tally_.fieldImpulse-tally_.absorbedMomentum;
}

ledger::Inputs Population::efflux(double period) const {
    if(!(period>0)) throw std::runtime_error("Population::efflux: the period must be positive");
    ledger::Inputs in;
    in.relativistic=true;
    for(const Escape& e:escaped_) {
        ledger::Element element;
        element.massFlow=e.weight*e.mass/period;
        element.axialVelocity=e.uz;
        element.transverseSpeed=std::hypot(e.ux,e.uy);
        in.elements.push_back(element);
    }
    in.availablePower=(tally_.bornEnergy+tally_.decayReleased)/period;
    in.wallHeat=tally_.absorbedEnergy/period;
    in.storage=(inFlightEnergy()+tally_.depositedEnergy)/period;
    in.radiated=tally_.radiatedEnergy/period;
    in.radiatedMomentum=tally_.radiatedMomentum/period;
    return in;
}
} // namespace crucible::energetic
