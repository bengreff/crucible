// Checks of the MHD step, as pre-registered in docs/evidence/MHD.md, section 5. Run one at a time by name:
// crucible_mhd_tests a0|a|a2|b|b2|c|d|d2|e|f|g|h|i|i2|s (no argument: the quick ones, a0 a f s).
#include "core/flow.hpp"
#include "core/medium.hpp"
#include "core/mhd.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <random>
#include <string>
#include <vector>

// libc++ (the Mac) has no std::cyl_bessel_j; only orders 0 and 1 are used here. Linux is unchanged.
#ifdef _LIBCPP_VERSION
static double besselJ(double order,double x){return order==0.0 ? ::j0(x) : ::j1(x);}
#else
static double besselJ(double order,double x){return std::cyl_bessel_j(order,x);}
#endif

using namespace crucible;

namespace {
int failures=0;
const double kRoot=std::sqrt(mhd::kMu0);  // tesla per b unit
EmfAverage gEmf=EmfAverage::Mean;
bool gDual=false;  // --dual: every check with dual energy on (MHD.md section 20, DE1 and DE2)  // --upwind: every check with the upwinded EMF (MHD.md section 17, K-regression)
void check(bool ok,const char* name,double value,double bar) {
    std::printf("%s %-62s %.3e (bar %.1e)\n",ok?"PASS":"FAIL",name,value,bar);
    std::fflush(stdout);
    if(!ok) ++failures;
}
double sq(double x) { return x*x; }
std::vector<Primitive> uniform(const Mhd& m,Primitive w) { return std::vector<Primitive>(m.mesh().cells.size(),w); }
std::vector<double> zeros(const Mhd& m) { return std::vector<double>(m.mesh().cells.size(),0.0); }
// The linear vacuum field: B_z = B0 - 2 c z, B_r = c r, psi = r^2 (B0 / 2 - c z) (curl-free, divergence-free).
AppliedField linearField(double b0,double c) {
    AppliedField f;
    f.flux=[=](double z,double r){return r*r*(0.5*b0-c*z);};
    f.field=[=](double z,double r){return std::array<double,2>{b0-2*c*z,c*r};};
    return f;
}

// A0: HLLD at zero field against hllc.
void a0() {
    const Medium medium=Medium::perfectGas(Gas{1.4,287.05});
    const double y[1]={1};
    std::mt19937_64 rng(20261129);
    std::uniform_real_distribution<double> unit(0.0,1.0);
    auto state=[&](Primitive& w,Thermal& t) {
        w.rho=0.1+9.9*unit(rng);w.p=0.1+9.9*unit(rng);
        const double temp=w.p/(w.rho*medium.gasConstant(y));const auto pr=medium.properties(temp,y);
        t={pr.e,std::sqrt((pr.cv+pr.r)/pr.cv*pr.r*temp),medium.energyFloor(y)};
        w.uz=(2*unit(rng)-1)*3*t.a;w.ur=(2*unit(rng)-1)*3*t.a;
    };
    double worst=0;long fallbacks=0;
    for(int n=0;n<10000;++n) {
        Primitive l,r;Thermal tl,tr;state(l,tl);state(r,tr);
        const auto g=hllc(l,tl,r,tr,1,0);
        bool fb=false;
        const auto h=hlld(FaceMhd{l.rho,l.uz,l.ur,0,l.p,0,0},tl,FaceMhd{r.rho,r.uz,r.ur,0,r.p,0,0},tr,0,fb);
        if(fb) ++fallbacks;
        const double ra=std::max(l.rho*tl.a,r.rho*tr.a),ra2=std::max(l.rho*sq(tl.a),r.rho*sq(tr.a)),ra3=std::max(l.rho*tl.a*sq(tl.a),r.rho*tr.a*sq(tr.a));
        worst=std::max({worst,std::abs(h[0]-g[0])/ra,std::abs(h[1]-g[1])/ra2,std::abs(h[2]-g[2])/ra2,std::abs(h[4]-g[3])/ra3});
    }
    std::printf("A0: %ld of 10000 HLLD fluxes took the HLL fallback\n",fallbacks);
    check(worst<=1e-12,"A0 HLLD against hllc at zero field, worst component",worst,1e-12);
}

// A: Sod by Flow and by the MHD step with no field.
void a() {
    Definition d;d.nz=100;d.nr=4;d.length=1;d.experiment=Case::ShockTube;
    Flow flow(d);
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=d;Mhd mhd(md);
    std::vector<Primitive> cells(mhd.mesh().cells.size());
    for(int i=0;i<d.nz;++i) for(int j=0;j<d.nr;++j)
        cells[mhd.mesh().index(i,j)]=i<d.nz/2?Primitive{1,0,0,1}:Primitive{0.125,0,0,0.1};
    mhd.setInitialState(cells,zeros(mhd),zeros(mhd),{});
    double worstDt=0;
    for(int n=0;n<200;++n) {
        const double df=flow.step(),dm=mhd.step();
        worstDt=std::max(worstDt,std::abs(dm-df)/df);
    }
    double worst=0;std::size_t identical=0,total=0;
    for(int k=0;k<4;++k) {
        double scale=0;
        for(const auto& u:flow.state()) scale=std::max(scale,std::abs(u[k]));
        for(std::size_t q=0;q<flow.state().size();++q) {
            const double a=flow.state()[q][k],b=mhd.state()[q][k];
            worst=std::max(worst,std::abs(a-b)/scale);
            identical+=a==b;++total;
        }
    }
    std::printf("A: %zu of %zu conserved values bit for bit identical after 200 steps; t = %.9g (Flow) %.9g (Mhd)\n",
                identical,total,flow.time(),mhd.time());
    check(worst<=1e-12,"A zero field: largest relative state difference from Flow",worst,1e-12);
    check(worstDt<=1e-12,"A zero field: largest relative step-size difference",worstDt,1e-12);
}

// A2 (MHD.md section 13): two species against Flow.
void a2() {
    Definition d;d.nz=100;d.nr=4;d.length=1;d.experiment=Case::ShockTube;
    for(double molar:{28.0,4.0}) {
        Species sp{molar==28.0?"heavy":"light",molar,1000,{},{}};sp.low[0]=sp.high[0]=1.4/(1.4-1);d.species.push_back(sp);
    }
    d.composition={1.0,0.0};
    Flow flow(d);
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=d;Mhd mhd(md);
    const std::size_t n=mhd.mesh().cells.size();
    std::vector<Primitive> cells(n);std::vector<double> y(2*n);
    for(int i=0;i<d.nz;++i) for(int j=0;j<d.nr;++j) {
        const auto q=mhd.mesh().index(i,j);const bool left=i<d.nz/2;
        cells[q]=left?Primitive{1,0,0,1}:Primitive{0.125,0,0,0.1};
        y[2*q]=left?1.0:0.0;y[2*q+1]=left?0.0:1.0;
    }
    flow.setInitialState(cells,y);
    mhd.setInitialState(cells,zeros(mhd),zeros(mhd),{},y);
    double worstDt=0;
    for(int k=0;k<200;++k) { const double df=flow.step(),dm=mhd.step();worstDt=std::max(worstDt,std::abs(dm-df)/df); }
    double worst=0;std::size_t identical=0,total=0;
    for(int k=0;k<4;++k) {
        double scale=0;for(const auto& u:flow.state()) scale=std::max(scale,std::abs(u[k]));
        for(std::size_t q=0;q<n;++q) { const double a=flow.state()[q][k],b=mhd.state()[q][k];worst=std::max(worst,std::abs(a-b)/scale);identical+=a==b;++total; }
    }
    for(std::size_t k=0;k<2;++k) {
        double scale=0;for(std::size_t q=0;q<n;++q) scale=std::max(scale,std::abs(flow.partialDensities()[2*q+k]));
        for(std::size_t q=0;q<n;++q) { const double a=flow.partialDensities()[2*q+k],b=mhd.partialDensities()[2*q+k];
            worst=std::max(worst,std::abs(a-b)/scale);identical+=a==b;++total; }
    }
    std::printf("A2: %zu of %zu bulk and partial-density values bit for bit identical after 200 steps\n",identical,total);
    check(worst<=1e-12,"A2 two species: largest relative difference from Flow",worst,1e-12);
    check(worstDt<=1e-12,"A2 two species: largest relative step-size difference",worstDt,1e-12);
}

// F: a static applied field stays static.
void f() {
    Definition d;d.nz=80;d.nr=12;d.experiment=Case::Nozzle;
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=d;md.applied=linearField(1.0,0.5/(2*0.6));
    Mhd m(md);
    m.setInitialState(uniform(m,{1e5/(287.05*300),0,0,1e5}),zeros(m),zeros(m),{});
    for(int n=0;n<1000;++n) m.step();
    m.refreshCells();const auto fl=m.field();
    std::printf("F: t = %.6e s after 1000 steps; v_A max %.6e m/s, |b0| max %.6e T\n",m.time(),fl.maxAlfven,fl.maxApplied);
    check(fl.maxSpeed<=1e-10*fl.maxAlfven,"F static coil field: largest speed over v_A",fl.maxSpeed/fl.maxAlfven,1e-10);
    check(fl.maxInduced<=1e-12*fl.maxApplied,"F static coil field: largest |b1| over largest |b0|",fl.maxInduced/fl.maxApplied,1e-12);
}

// C: div B at round-off over 2,000 steps with a moving field.
void c() {
    Definition d;d.nz=80;d.nr=12;d.experiment=Case::Nozzle;
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=d;Mhd m(md);
    const double rho=1e5/(287.05*300);
    auto induced=[](double z,double r){
        return 0.05*r*r/2+2e-6*r*r/sq(0.01)*std::exp(-(sq(z-0.1)+sq(r-0.008))/sq(0.006));
    };
    m.setInitialState(uniform(m,{rho,100,0,1e5}),zeros(m),zeros(m),induced);
    m.refreshCells();const double first=m.field().maxDivergence;double worst=first;
    for(int n=0;n<2000;++n) { m.step();m.refreshCells();worst=std::max(worst,m.field().maxDivergence); }
    const auto fl=m.field();
    std::printf("C: first state's largest divergence %.3e; t = %.6e s, |b1| max %.4e T, HLL fallbacks %llu\n",first,m.time(),fl.maxInduced,static_cast<unsigned long long>(fl.fallbacks));
    check(worst<=1e-13,"C CT divergence, largest over cells and steps",worst,1e-13);
}

// E: budgets with the Lorentz force and Joule heating booked.
void e() {
    Definition d;d.nz=80;d.nr=12;d.experiment=Case::Nozzle;d.inletRadius=d.throatRadius;d.backPressure=1;
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=d;md.applied=linearField(0.5,0.25/(2*0.6));
    md.resistivity=Resistivity::Constant;md.magneticDiffusivity=1.0;
    const double p=1e5,t=300,rho=p/(287.05*t),a=std::sqrt(1.4*287.05*t);
    md.inflow={true,rho,2*a,0,0,p,0};
    Mhd m(md);
    m.setInitialState(uniform(m,{rho,2*a,0,p}),zeros(m),zeros(m),{});
    for(int n=0;n<500;++n) m.step();
    m.refreshCells();const auto s=m.measurements();const auto fl=m.field();
    std::printf("E: t = %.6e s; inlet %.6e N, wall %.6e N, coil (body) %.6e N, device thrust %.6e N, exit plane %.6e N\n",
                s.time,s.inletMomentumFlux,s.wallAxialForce,s.bodyAxialForce,s.deviceThrust,s.exitPlaneThrust);
    std::printf("E: Joule %.6e J, |b1| max %.4e T, fallbacks %llu, rejected %llu\n",fl.jouleHeat,fl.maxInduced,
                static_cast<unsigned long long>(fl.fallbacks),static_cast<unsigned long long>(s.rejectedSteps));
    check(std::abs(s.massBalanceError)<=1e-12,"E mass balance error",std::abs(s.massBalanceError),1e-12);
    check(std::abs(s.energyBalanceError)<=1e-12,"E energy balance error",std::abs(s.energyBalanceError),1e-12);
    check(std::abs(s.momentumBalanceError)<=1e-12,"E axial momentum balance error",std::abs(s.momentumBalanceError),1e-12);
}

// The slab limit of the duct mesh: a duct of radius 1e6 m, two rows.
Definition slab(int nz,double gamma) {
    // The medium as one constant-cp species (Medium::perfectGas's construction), since Definition's own gas must
    // have gamma below 2 and Brio-Wu's is 2.
    Definition d;d.nz=nz;d.nr=2;d.length=1;d.experiment=Case::ShockTube;d.inletRadius=1e6;
    Species species{"gas",Medium::universalGasConstant/1.0,1000,{},{}};
    species.low[0]=species.high[0]=gamma/(gamma-1);
    d.species={species};d.composition={1.0};
    d.totalTemperature=1;d.cfl=0.4;
    return d;
}
// Brio-Wu at time 0.1; rho, u_z, p, b_theta of row 1 per column.
std::vector<std::array<double,4>> brioWu(int nz,bool judge=true) {
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=slab(nz,2.0);Mhd m(md);
    std::vector<Primitive> cells(m.mesh().cells.size());std::vector<double> bt(cells.size());
    for(int i=0;i<nz;++i) for(int j=0;j<2;++j) {
        const bool left=(i+0.5)/nz<0.5;const auto q=m.mesh().index(i,j);
        cells[q]=left?Primitive{1,0,0,1}:Primitive{0.125,0,0,0.1};bt[q]=(left?1:-1)*kRoot;
    }
    m.setInitialState(cells,zeros(m),bt,[](double,double r){return 0.75*kRoot*r*r/2;});
    m.advanceTo(0.1);m.refreshCells();
    const auto s=m.measurements();const auto fl=m.field();
    std::printf("B nz %d: steps %llu, mass %.2e, energy %.2e, fallbacks %llu\n",nz,static_cast<unsigned long long>(s.steps),
                s.massBalanceError,s.energyBalanceError,static_cast<unsigned long long>(fl.fallbacks));
    if(nz==800 && judge) {
        check(std::abs(s.massBalanceError)<=1e-12,"B mass balance error at nz 800",std::abs(s.massBalanceError),1e-12);
        check(std::abs(s.energyBalanceError)<=1e-12,"B energy balance error at nz 800",std::abs(s.energyBalanceError),1e-12);
    }
    std::vector<std::array<double,4>> out(nz);
    for(int i=0;i<nz;++i) { const auto w=m.cell(m.mesh().index(i,1));out[i]={w.rho,w.uz,w.p,w.bt}; }
    return out;
}
void b() {
    const auto ref=brioWu(3200);
    std::vector<double> errors;
    std::vector<std::array<double,4>> at800;
    for(int nz:{200,400,800}) {
        const auto s=brioWu(nz);const int ratio=3200/nz;double l1=0;
        for(int i=0;i<nz;++i) { double mean=0;for(int k=0;k<ratio;++k) mean+=ref[i*ratio+k][0];mean/=ratio;l1+=std::abs(s[i][0]-mean)/nz; }
        errors.push_back(l1);std::printf("B nz %d: L1 rho %.4e\n",nz,l1);
        if(nz==800) at800=s;
    }
    for(int n=0;n<2;++n) {
        const double order=std::log2(errors[n]/errors[n+1]);
        check(order>=0.6,n==0?"B L1 rho order, 200 to 400":"B L1 rho order, 400 to 800",order,0.6);
    }
    // Diagnostic (not judged): rho near the contact, reference and nz 800.
    for(double z=0.50;z<0.6101;z+=0.01) std::printf("B rho at z %.2f: ref %.5f, nz 800 %.5f\n",z,ref[static_cast<int>(z*3200)][0],at800[static_cast<int>(z*800)][0]);
    for(double z:{0.55,0.30}) {
        const int ic=static_cast<int>(z*800),ir=static_cast<int>(z*3200);
        const char* names[4]={"rho","u_z","p","b_theta"};
        for(int k=0;k<4;++k) {
            const double r=ref[ir][k],c=at800[ic][k];
            // b_theta is in b units, which are Brio-Wu's code units here (B = b sqrt(mu0)).
            const double scale=(k==1 || k==3)&&std::abs(r)<0.1?1.0:std::abs(r);
            const double value=(c-r)/scale;
            char label[96];std::snprintf(label,sizeof label,"B plateau %s at z %.2f (nz 800 against 3200; ref %.5g)",names[k],z,r);
            check(std::abs(value)<=0.01,label,std::abs(value),0.01);
        }
    }
}

// D: the Alfven pulse. Returns b_theta of row 1 and the pulse's centroid at t = 0.4.
struct Pulse { std::vector<double> bt; double centroid0{},centroid{},l1{}; };
Pulse alfven(int nz,bool applied,bool unlimited=false) {
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=slab(nz,5.0/3);md.unlimitedAxialSlopes=unlimited;
    if(applied) { md.applied.flux=[](double,double r){return kRoot*r*r/2;};md.applied.field=[](double,double){return std::array<double,2>{kRoot,0};}; }
    Mhd m(md);
    const double eps=1e-3;
    auto pulse=[&](double z){return eps*std::exp(-sq((z-0.3)/0.05));};
    std::vector<double> bt(m.mesh().cells.size()),ut(bt.size());
    for(int i=0;i<nz;++i) for(int j=0;j<2;++j) { const auto q=m.mesh().index(i,j);const double z=m.mesh().cells[q].z;bt[q]=pulse(z)*kRoot;ut[q]=-pulse(z); }
    std::function<double(double,double)> induced;
    if(!applied) induced=[](double,double r){return kRoot*r*r/2;};
    m.setInitialState(uniform(m,{1,0,0,1}),ut,bt,induced);
    Pulse out;
    auto centroid=[&]{double s=0,w=0;for(int i=0;i<nz;++i){const auto c=m.cell(m.mesh().index(i,1));s+=m.mesh().cells[m.mesh().index(i,1)].z*c.bt;w+=c.bt;}return s/w;};
    // The cell values are refreshed by the first step's stableDt; the initial centroid is taken from the exact pulse.
    double s=0,w=0;for(int i=0;i<nz;++i){const double z=(i+0.5)/nz;s+=z*pulse(z);w+=pulse(z);} out.centroid0=s/w;
    m.advanceTo(0.4);m.refreshCells();
    out.centroid=centroid();
    for(int i=0;i<nz;++i) { const auto c=m.cell(m.mesh().index(i,1));out.bt.push_back(c.bt);
        const double z=(i+0.5)/nz;out.l1+=std::abs(c.bt-pulse(z-0.4))/nz/eps; }
    return out;
}
void dcheck() {
    std::vector<double> errors;Pulse fine;
    for(int nz:{100,200,400}) {
        auto p=alfven(nz,false);errors.push_back(p.l1);
        std::printf("D nz %d: centroid %.6f -> %.6f, L1 %.4e of eps\n",nz,p.centroid0,p.centroid,p.l1);
        if(nz==400) fine=p;
    }
    const double speed=(fine.centroid-fine.centroid0)/0.4;
    check(std::abs(speed-1)<=0.005,"D centroid speed over v_A - 1 at nz 400",std::abs(speed-1),0.005);
    const double order=std::log2(errors[1]/errors[2]);
    check(order>=1.6,"D L1 b_theta order, 200 to 400",order,1.6);
    const auto a=alfven(200,false),b=alfven(200,true);
    double worst=0;for(std::size_t i=0;i<a.bt.size();++i) worst=std::max(worst,std::abs(a.bt[i]-b.bt[i])/1e-3);
    check(worst<=1e-10,"D guide field as b0 against b1, largest b_theta difference / eps",worst,1e-10);
}

// G: resistive decay of the Bessel mode.
struct Decay { double rateError,energy,joule; };
Decay bessel(int nr) {
    Definition d;d.nz=4;d.nr=nr;d.length=0.25;d.inletRadius=1;d.experiment=Case::UniformDuct;
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=d;md.resistivity=Resistivity::Constant;md.magneticDiffusivity=0.01;
    Mhd m(md);
    const double alpha=3.8317059702075125,bb=0.01;
    m.setInitialState(uniform(m,{1e4,0,0,1}),zeros(m),zeros(m),[&](double,double r){return kRoot*bb*r*besselJ(1.0,alpha*r)/alpha;});
    auto norm=[&]{double s=0;for(double x:m.flux()) s+=x*x;return std::sqrt(s);};
    const double n0=norm();m.refreshCells();const double w0=m.field().magneticEnergy;
    const double tEnd=1/(0.01*alpha*alpha);
    m.advanceTo(tEnd);m.refreshCells();
    const double rate=-std::log(norm()/n0)/tEnd,exact=0.01*alpha*alpha;
    const auto s=m.measurements();const auto fl=m.field();
    const double lost=w0-fl.magneticEnergy;
    std::printf("G nr %d: steps %llu, rate %.8e exact %.8e, energy %.2e, Joule %.6e, magnetic loss %.6e\n",nr,
                static_cast<unsigned long long>(s.steps),rate,exact,s.energyBalanceError,fl.jouleHeat,lost);
    return {rate/exact-1,s.energyBalanceError,fl.jouleHeat/lost-1};
}
void g() {
    std::vector<Decay> r;for(int nr:{16,32,64}) r.push_back(bessel(nr));
    for(int n=0;n<2;++n) {
        const double order=std::log2(std::abs(r[n].rateError/r[n+1].rateError));
        check(order>=1.8,n==0?"G decay-rate error order, 16 to 32":"G decay-rate error order, 32 to 64",order,1.8);
    }
    check(std::abs(r[2].rateError)<1e-3,"G decay-rate relative error at nr 64",std::abs(r[2].rateError),1e-3);
    double worst=0;for(const auto& x:r) worst=std::max(worst,std::abs(x.energy));
    check(worst<=1e-12,"G energy balance error, worst of three",worst,1e-12);
    check(std::abs(r[2].joule)<=1e-2,"G Joule integral over magnetic loss - 1 at nr 64",std::abs(r[2].joule),1e-2);
}

// B2 (MHD.md section 9): plateaus found in the reference by the registered flatness rule.
void b2() {
    const auto ref=brioWu(3200,false),c=brioWu(800,false);
    const int n=3200;
    std::array<double,4> range{};
    for(int k=0;k<4;++k) { double lo=1e300,hi=-1e300;for(const auto& v:ref) { lo=std::min(lo,v[k]);hi=std::max(hi,v[k]); } range[k]=hi-lo; }
    auto flat=[&](int i) {
        if(i<=0 || i>=n-1) return true;
        for(int k=0;k<4;++k) if(std::abs(ref[i+1][k]-ref[i][k])>1e-3*range[k] || std::abs(ref[i][k]-ref[i-1][k])>1e-3*range[k]) return false;
        return true;
    };
    std::vector<std::array<int,2>> runs;
    for(int i=0;i<n;) {
        if(!flat(i)) { ++i;continue; }
        int j=i;while(j<n && flat(j)) ++j;
        if(j-i>=64 && i>0 && j<n) runs.push_back({i,j});  // at least 0.02 long, not touching an end
        i=j;
    }
    check(runs.size()>=2,"B2 interior plateaus found in the reference (at least 2)",static_cast<double>(runs.size()),2);
    const char* names[4]={"rho","u_z","p","b_theta"};
    for(const auto& r:runs) {
        const double z0=r[0]/3200.0,z1=r[1]/3200.0,a=z0+0.25*(z1-z0),b=z0+0.75*(z1-z0);
        std::printf("B2 plateau z %.5f to %.5f; judged over %.5f to %.5f\n",z0,z1,a,b);
        for(int k=0;k<4;++k) {
            double sr=0,sc=0;int nr=0,nc=0;
            for(int i=0;i<n;++i) { const double z=(i+0.5)/n;if(z>=a && z<=b) { sr+=ref[i][k];++nr; } }
            for(int i=0;i<800;++i) { const double z=(i+0.5)/800;if(z>=a && z<=b) { sc+=c[i][k];++nc; } }
            if(nr==0 || nc==0) { check(false,"B2 plateau has no cells to judge",0,0);continue; }
            const double mr=sr/nr,mc=sc/nc,scale=(k==1 || k==3)&&std::abs(mr)<0.1?1.0:std::abs(mr);
            char label[96];std::snprintf(label,sizeof label,"B2 %s mean on z %.3f to %.3f (ref %.5g)",names[k],a,b,mr);
            check(std::abs(mc-mr)/scale<=0.01,label,std::abs(mc-mr)/scale,0.01);
        }
    }
}
// D2 (MHD.md section 9): the pulse's L1 order with unlimited axial slopes, and the minmod pair 400 to 800.
void d2() {
    std::vector<double> open,limited;Pulse fine;
    for(int nz:{100,200,400,800}) {
        const auto p=alfven(nz,false,true);open.push_back(p.l1);
        std::printf("D2 unlimited nz %d: centroid %.6f -> %.6f, L1 %.4e of eps\n",nz,p.centroid0,p.centroid,p.l1);
        if(nz==800) fine=p;
    }
    for(int nz:{400,800}) {
        const auto p=alfven(nz,false,false);limited.push_back(p.l1);
        std::printf("D2 minmod nz %d: L1 %.4e of eps\n",nz,p.l1);
    }
    const double o1=std::log2(open[1]/open[2]),o2=std::log2(open[2]/open[3]);
    check(o1>=1.9,"D2(a) unlimited L1 b_theta order, 200 to 400",o1,1.9);
    check(o2>=1.9,"D2(a) unlimited L1 b_theta order, 400 to 800",o2,1.9);
    const double speed=(fine.centroid-fine.centroid0)/0.4;
    check(std::abs(speed-1)<=0.005,"D2(a) unlimited centroid speed over v_A - 1 at nz 800",std::abs(speed-1),0.005);
    const double o3=std::log2(limited[0]/limited[1]);
    check(o3>=1.4 && o3<=1.6,"D2(b) minmod L1 b_theta order, 400 to 800 (in [1.4, 1.6])",o3,1.4);
}

// The full cylinder of radius 1 (MHD.md section 12): ends transmissive, gamma 5/3, gas constant 1.
Definition cylinder(int nz,int nr,double length) {
    Definition d;d.nz=nz;d.nr=nr;d.length=length;d.inletRadius=1;d.experiment=Case::UniformDuct;
    d.gas=Gas{5.0/3,1.0};d.totalTemperature=1;
    return d;
}
// H: the z-pinch equilibrium, b_theta = c r, p = p0 - c^2 r^2, at rest. Returns the largest and the volume-weighted
// RMS speed over c_f, and the mass and energy balance errors.
std::array<double,4> pinch(int nr) {
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=cylinder(4,nr,0.5);Mhd m(md);
    const double c=1,p0=2;
    std::vector<Primitive> cells(m.mesh().cells.size());std::vector<double> bt(cells.size());
    for(std::size_t q=0;q<cells.size();++q) {
        const auto& cell=m.mesh().cells[q];
        cells[q]=Primitive{1,0,0,p0-c*c*cell.radialSecondMoment};bt[q]=c*cell.r*kRoot;
    }
    m.setInitialState(cells,zeros(m),bt,{});
    m.advanceTo(1.0);m.refreshCells();
    double largest=0,sum=0,volume=0;
    for(std::size_t q=0;q<cells.size();++q) {
        const auto w=m.cell(q);const double speed=std::sqrt(sq(w.uz)+sq(w.ur)+sq(w.ut)),v=m.mesh().cells[q].volume;
        largest=std::max(largest,speed);sum+=speed*speed*v;volume+=v;
    }
    const auto s=m.measurements();const double cf=std::sqrt(5.0/3*p0+c*c);
    std::printf("H nr %d: steps %llu, largest speed %.4e, RMS %.4e (over c_f %.4f), mass %.2e, energy %.2e\n",nr,
                static_cast<unsigned long long>(s.steps),largest/cf,std::sqrt(sum/volume)/cf,cf,s.massBalanceError,s.energyBalanceError);
    return {largest/cf,std::sqrt(sum/volume)/cf,s.massBalanceError,s.energyBalanceError};
}
void h() {
    std::vector<std::array<double,4>> r;for(int nr:{16,32,64}) r.push_back(pinch(nr));
    const double largestOrder=std::log2(r[1][0]/r[2][0]),rmsOrder=std::log2(r[1][1]/r[2][1]);
    check(largestOrder>=0.9,"H largest speed order, 32 to 64",largestOrder,0.9);
    check(r[2][0]<1e-2,"H largest speed over c_f at nr 64",r[2][0],1e-2);
    check(rmsOrder>=1.4,"H RMS speed order, 32 to 64",rmsOrder,1.4);
    double worst=0;for(const auto& x:r) worst=std::max({worst,std::abs(x[2]),std::abs(x[3])});
    check(worst<=1e-12,"H mass and energy balance errors, worst",worst,1e-12);
}
// I: Ferraro's isorotation, u_theta = Omega r in the applied linear field. Returns the largest |b_theta| over Omega c R t.
double isorotation(int n) {
    const double b0=1,c=0.25,omega=0.1,p0=1;
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=cylinder(n,n,1.0);md.applied=linearField(b0*kRoot,c*kRoot);Mhd m(md);
    std::vector<Primitive> cells(m.mesh().cells.size());std::vector<double> ut(cells.size());
    for(std::size_t q=0;q<cells.size();++q) {
        const auto& cell=m.mesh().cells[q];
        cells[q]=Primitive{1,0,0,p0+0.5*omega*omega*cell.radialSecondMoment};ut[q]=omega*cell.r;
    }
    m.setInitialState(cells,ut,zeros(m),{});
    m.advanceTo(1.0);m.refreshCells();
    double largest=0;for(std::size_t q=0;q<cells.size();++q) largest=std::max(largest,std::abs(m.cell(q).bt));
    const auto s=m.measurements();
    std::printf("I n %d: steps %llu, largest |b_theta| %.4e (b units), over S %.4e\n",n,static_cast<unsigned long long>(s.steps),largest,largest/(omega*c));
    return largest/(omega*c);
}
void i() {
    std::vector<double> r;for(int n:{16,32,64}) r.push_back(isorotation(n));
    const double order=std::log2(r[1]/r[2]);
    check(r[2]<1e-2,"I largest b_theta over Omega c R t at 64",r[2],1e-2);
    check(order>=1.8,"I largest b_theta order, 32 to 64",order,1.8);
}

// I2 (MHD.md section 16): the rotation in a vacuum field whose lines do not reach the side wall (k R the first zero of
// J1, so the wall is a field line). Returns the largest and the volume-weighted RMS |b_theta| over S.
std::array<double,2> isorotation2(int n) {
    const double b0=1,eps=0.05,k=3.8317059702075125,omega=0.1,p0=1;
    MhdDefinition md;md.emf=gEmf;md.dualEnergy=gDual;md.gas=cylinder(n,n,1.0);
    md.applied.flux=[=](double z,double r){return kRoot*(b0*r*r/2+eps*r*besselJ(1.0,k*r)*std::cosh(k*(z-0.5)));};
    md.applied.field=[=](double z,double r){
        return std::array<double,2>{kRoot*(b0+eps*k*besselJ(0.0,k*r)*std::cosh(k*(z-0.5))),
                                    -kRoot*eps*k*besselJ(1.0,k*r)*std::sinh(k*(z-0.5))};
    };
    Mhd m(md);
    std::vector<Primitive> cells(m.mesh().cells.size());std::vector<double> ut(cells.size());
    for(std::size_t q=0;q<cells.size();++q) {
        const auto& cell=m.mesh().cells[q];
        cells[q]=Primitive{1,0,0,p0+0.5*omega*omega*cell.radialSecondMoment};ut[q]=omega*cell.r;
    }
    m.setInitialState(cells,ut,zeros(m),{});
    m.advanceTo(1.0);m.refreshCells();
    double largest=0,sum=0,volume=0;
    for(std::size_t q=0;q<cells.size();++q) {
        const double b=std::abs(m.cell(q).bt),v=m.mesh().cells[q].volume;
        largest=std::max(largest,b);sum+=b*b*v;volume+=v;
    }
    const double scale=omega*eps*k*0.5818652*std::sinh(k*0.5);
    {   // Where the largest error sits (print only, MHD.md section 27): the axis row, the wall row, the end columns, the rest.
        const auto& mesh=m.mesh();double part[4]={0,0,0,0};int at[2]={0,0};double top=-1;
        for(int i=0;i<mesh.nz;++i) for(int j=0;j<mesh.nr;++j) {
            const double b=std::abs(m.cell(mesh.index(i,j)).bt)/scale;
            const int where=j==0?0:j==mesh.nr-1?1:(i==0 || i==mesh.nz-1)?2:3;
            part[where]=std::max(part[where],b);
            if(b>top) { top=b;at[0]=i;at[1]=j; }
        }
        const auto& c=mesh.cells[mesh.index(at[0],at[1])];
        std::printf("I2 n %d where: largest at column %d of %d, ring %d of %d (z %.4f, r %.4f); largest over S on the axis row %.4e, "
                    "wall row %.4e, end columns %.4e, interior %.4e\n",n,at[0],mesh.nz,at[1],mesh.nr,c.z,c.r,part[0],part[1],part[2],part[3]);
    }
    const auto s=m.measurements();
    std::printf("I2 n %d: steps %llu, largest |b_theta| over S %.4e, RMS over S %.4e (S %.5f), mass %.2e, energy %.2e\n",n,
                static_cast<unsigned long long>(s.steps),largest/scale,std::sqrt(sum/volume)/scale,scale,s.massBalanceError,s.energyBalanceError);
    return {largest/scale,std::sqrt(sum/volume)/scale};
}
void i2() {
    std::vector<std::array<double,2>> r;for(int n:{16,32,64}) r.push_back(isorotation2(n));
    check(r[2][0]<1e-2,"I2 largest b_theta over S at 64",r[2][0],1e-2);
    const double largestOrder=std::log2(r[1][0]/r[2][0]),rmsOrder=std::log2(r[1][1]/r[2][1]);
    check(largestOrder>=0.9,"I2 largest b_theta order, 32 to 64",largestOrder,0.9);
    check(rmsOrder>=1.4,"I2 RMS b_theta order, 32 to 64",rmsOrder,1.4);
}

// K (MHD.md section 17): a flux ring advected by uniform u_z. Returns the L1 error of psi1 over its norm, the induced
// magnetic energy over its initial value, and the largest divergence over the run.
std::array<double,3> fieldLoop(int nr,EmfAverage emf) {
    MhdDefinition md;md.gas=cylinder(2*nr,nr,2.0);md.emf=emf;Mhd m(md);
    const double eps=1e-3;
    auto ring=[&](double z,double r){return eps*r*r*std::exp(-(sq(z-0.5)+sq(r-0.5))/sq(0.1));};
    m.setInitialState(uniform(m,{1,1,0,1}),zeros(m),zeros(m),[&](double z,double r){return kRoot*ring(z,r);});
    m.refreshCells();const double w0=m.field().magneticEnergy;double divergence=m.field().maxDivergence;
    while(m.time()<1.0) { m.step(1.0-m.time());m.refreshCells();divergence=std::max(divergence,m.field().maxDivergence); }
    double error=0,norm=0;
    for(int i=0;i<=m.mesh().nz;++i) for(int j=0;j<=m.mesh().nr;++j) {
        const double z=i*m.mesh().dz,r=m.nodeRadius(i,j),exact=ring(z-1.0,r);
        error+=std::abs(m.flux()[m.node(i,j)]-exact);norm+=std::abs(exact);
    }
    const double w=m.field().magneticEnergy/w0;
    std::printf("K %s nr %d: steps %llu, L1 psi error %.4e, magnetic energy ratio %.6f, largest divergence %.2e\n",
                emf==EmfAverage::Upwind?"upwind":"mean",nr,static_cast<unsigned long long>(m.measurements().steps),error/norm,w,divergence);
    return {error/norm,w,divergence};
}
void k() {
    for(EmfAverage emf:{EmfAverage::Mean,EmfAverage::Upwind}) {
        std::vector<std::array<double,3>> r;for(int nr:{16,32,64}) r.push_back(fieldLoop(nr,emf));
        const double order=std::log2(r[1][0]/r[2][0]);
        double divergence=0;for(const auto& x:r) divergence=std::max(divergence,x[2]);
        if(emf==EmfAverage::Mean) {
            std::printf("K mean (reported, not judged): L1 order 32 to 64 %.3f, energy ratio at 64 %.6f, divergence %.2e\n",order,r[2][1],divergence);
            continue;
        }
        check(order>=1.4,"K upwind L1 psi order, 32 to 64",order,1.4);
        check(std::abs(r[2][1]-1)<=0.05,"K upwind magnetic energy kept at nr 64, |ratio - 1|",std::abs(r[2][1]-1),0.05);
        check(divergence<=1e-13,"K upwind largest divergence",divergence,1e-13);
    }
}

// FD (MHD.md section 19): digests of Flow's explicit gas path, to compare two builds bit for bit. FNV-1a over the bit
// patterns of the conserved state and the partial densities after a fixed number of steps, and the time reached.
std::uint64_t digest(const Flow& f) {
    std::uint64_t h=1469598103934665603ull;
    auto add=[&](double x){ std::uint64_t b;std::memcpy(&b,&x,sizeof b);for(int k=0;k<8;++k) { h^=(b>>(8*k))&0xff;h*=1099511628211ull; } };
    for(const auto& u:f.state()) for(double x:u) add(x);
    for(double x:f.partialDensities()) add(x);
    add(f.time());
    return h;
}
void fd() {
    auto report=[](const char* name,Flow& f,int steps) {
        for(int n=0;n<steps;++n) f.step();
        std::printf("FD %-36s %016llx  t %.17g\n",name,static_cast<unsigned long long>(digest(f)),f.time());
    };
    {Definition d;d.nz=100;d.nr=4;d.length=1;d.experiment=Case::ShockTube;Flow f(d);report("sod 100x4, 200 steps",f,200);}
    {Definition d;d.nz=80;d.nr=12;d.experiment=Case::Nozzle;Flow f(d);report("nozzle 80x12, 300 steps",f,300);}
    {Definition d;d.nz=80;d.nr=12;d.experiment=Case::Nozzle;d.temperatureReconstruction=true;Flow f(d);report("nozzle 80x12 T-reconstruction, 300",f,300);}
    {Definition d;d.nz=80;d.nr=12;d.experiment=Case::Nozzle;d.secondOrder=false;Flow f(d);report("nozzle 80x12 first order, 300",f,300);}
    {Definition d;d.nz=100;d.nr=4;d.length=1;d.experiment=Case::ShockTube;
     for(double molar:{28.0,4.0}) { Species sp{molar==28.0?"heavy":"light",molar,1000,{},{}};sp.low[0]=sp.high[0]=3.5;d.species.push_back(sp); }
     d.composition={1.0,0.0};Flow f(d);
     std::vector<Primitive> cells(f.mesh().cells.size());std::vector<double> y(2*cells.size());
     for(int i=0;i<d.nz;++i) for(int j=0;j<d.nr;++j) { const auto q=f.mesh().index(i,j);const bool left=i<d.nz/2;
         cells[q]=left?Primitive{1,0,0,1}:Primitive{0.125,0,0,0.1};y[2*q]=left?1:0;y[2*q+1]=left?0:1; }
     f.setInitialState(cells,y);report("two-species sod 100x4, 200 steps",f,200);}
}

// DE3 (MHD.md section 20): C's case with the first, stronger loop, dual energy on.
void de3() {
    Definition d;d.nz=80;d.nr=12;d.experiment=Case::Nozzle;
    MhdDefinition md;md.gas=d;md.dualEnergy=true;Mhd m(md);
    const double rho=1e5/(287.05*300);
    auto induced=[](double z,double r){
        return 0.05*r*r/2+2e-4*r*r/sq(0.01)*std::exp(-(sq(z-0.1)+sq(r-0.008))/sq(0.006));
    };
    m.setInitialState(uniform(m,{rho,100,0,1e5}),zeros(m),zeros(m),induced);
    m.refreshCells();double worst=m.field().maxDivergence;std::uint64_t entropyCells=0;int done=0;
    for(int n=0;n<2000;++n) {
        try { m.step(); } catch(const std::exception& x) { std::printf("DE3: stopped at step %d: %s\n",n,x.what());break; }
        m.refreshCells();worst=std::max(worst,m.field().maxDivergence);entropyCells=std::max(entropyCells,m.field().entropyCells);done=n+1;
    }
    const auto s=m.measurements();const auto f=m.field();
    std::printf("DE3: %d steps, t %.4e s; |b1| max %.4e T, min beta %.3e; sync energy %.4e J (of the energy %.4e J); most cells on rho s %llu of %zu; fallbacks %llu, rejected %llu\n",
                done,s.time,f.maxInduced,f.minBeta,f.syncEnergy,s.energy,static_cast<unsigned long long>(entropyCells),m.mesh().cells.size(),
                static_cast<unsigned long long>(f.fallbacks),static_cast<unsigned long long>(s.rejectedSteps));
    check(done==2000,"DE3 the strong loop advances 2,000 steps (steps done)",done,2000);
    check(worst<=1e-13,"DE3 largest divergence",worst,1e-13);
    check(std::abs(s.massBalanceError)<=1e-12,"DE3 mass balance error",std::abs(s.massBalanceError),1e-12);
    check(std::abs(s.momentumBalanceError)<=1e-12,"DE3 axial momentum balance error",std::abs(s.momentumBalanceError),1e-12);
    check(std::abs(s.energyBalanceError)<=1e-12,"DE3 energy balance error, sync booked",std::abs(s.energyBalanceError),1e-12);
}

// S: Spitzer against the Formulary's hand values.
void s() {
    const double hi=spitzerResistivity(1e20,100,1),lo=spitzerResistivity(1e20,1,1);
    std::printf("S: lnL %.4f and %.4f; eta %.5e and %.5e ohm m\n",coulombLogarithm(1e20,100,1),coulombLogarithm(1e20,1,1),hi,lo);
    check(std::abs(hi/1.287e-6-1)<=1e-3,"S Spitzer at 100 eV against 1.287e-6 ohm m",std::abs(hi/1.287e-6-1),1e-3);
    check(std::abs(lo/7.09e-4-1)<=1e-3,"S Spitzer at 1 eV against 7.09e-4 ohm m",std::abs(lo/7.09e-4-1),1e-3);
}
// AP1 to AP3 (MHD.md section 23): the applicability numbers against hand values, from a state, and by region.
double rel(double a,double b) { return std::abs(a/b-1); }
void ap() {
    const double mp=1.67262192e-27;
    {   // AP1
        const auto x=mhd::plasmaNumbers(1e20,2,0.03,3e4,0.02,100,64,1,mp);
        std::printf("AP1 tenuous: lnL %.7f tau_e %.7e lambda_e %.7e Kn %.7e hall %.7f d_i/L %.7f Rm %.7f beta %.7f; %s\n",x.coulombLog,
                    x.collisionTime,x.meanFreePath,x.knudsen,x.hallParameter,x.hallScale,x.magneticReynolds,x.beta,mhd::verdictText(mhd::verdict(x)));
        const double worst=std::max({rel(x.coulombLog,7.921625),rel(x.collisionTime,1.228257e-9),rel(x.meanFreePath,7.278103e-4),
                                     rel(x.knudsen,3.639051e-2),rel(x.hallParameter,6.485196),rel(x.hallScale,1.14),rel(x.magneticReynolds,6),
                                     rel(x.beta,0.1787217)});
        check(worst<=1e-4,"AP1 tenuous state: largest relative difference from hand",worst,1e-4);
        check(mhd::verdict(x)==mhd::Verdict::Outside,"AP1 tenuous state: verdict outside (1 = yes)",mhd::verdict(x)==mhd::Verdict::Outside,1);
        const auto y=mhd::plasmaNumbers(1e24,2,0.03,3e4,0.02,100,6.4e5,1,mp);
        std::printf("AP1 dense: lnL %.7f tau_e %.7e Kn %.7e hall %.7e d_i/L %.7e; %s\n",y.coulombLog,y.collisionTime,y.knudsen,y.hallParameter,
                    y.hallScale,mhd::verdictText(mhd::verdict(y)));
        const double worst2=std::max({rel(y.coulombLog,3.316455),rel(y.collisionTime,2.933792e-13),rel(y.knudsen,8.692172e-6),
                                      rel(y.hallParameter,1.549042e-3),rel(y.hallScale,1.14e-2)});
        check(worst2<=1e-4,"AP1 dense state: largest relative difference from hand",worst2,1e-4);
        check(mhd::verdict(y)==mhd::Verdict::Inside,"AP1 dense state: verdict inside (1 = yes)",mhd::verdict(y)==mhd::Verdict::Inside,1);
    }
    const double T=2*11604.518;
    auto duct=[&](int species) {
        Definition d;d.nz=8;d.nr=4;d.length=0.1;d.inletRadius=0.02;d.experiment=Case::UniformDuct;d.backPressure=1e-3;
        for(int k=0;k<species;++k) {
            Species sp{k==0?"plume":"background",0.504,1000,{},{}};sp.low[0]=sp.high[0]=2.5;d.species.push_back(sp);
        }
        d.composition=species==1?std::vector<double>{1.0}:std::vector<double>{0.0,1.0};
        MhdDefinition md;md.gas=d;md.dualEnergy=gDual;md.resistivity=Resistivity::Constant;md.magneticDiffusivity=100;md.ionMass=mp;
        md.applied.flux=[](double,double r){return 0.03*r*r/2;};
        md.applied.field=[](double,double){return std::array<double,2>{0.03,0.0};};
        return md;
    };
    const double R=Medium::universalGasConstant/0.504;
    {   // AP2
        Mhd m(duct(1));
        const double rho=1e20*mp,p=rho*R*T;
        m.setInitialState(uniform(m,Primitive{rho,3e4,0,p}),zeros(m),zeros(m),{});m.refreshCells();
        const auto regions=m.applicability();
        std::printf("%s\n",Mhd::applicabilityReport(regions).c_str());
        const double beta=2*mhd::kMu0*p/(0.03*0.03);
        double worst=0;bool verdicts=true;
        for(const auto& r:regions) {
            worst=std::max({worst,rel(r.maxKnudsen,3.639051e-2),rel(r.maxHallParameter,6.485196),rel(r.maxHallScale,1.14),
                            rel(r.maxReynolds,6),rel(r.minReynolds,6),rel(r.minBeta,beta),rel(r.maxBeta,beta)});
            verdicts=verdicts && r.verdict==mhd::Verdict::Outside && r.outsideShare==1;
        }
        check(worst<=1e-4,"AP2 uniform state: largest relative difference from hand",worst,1e-4);
        check(verdicts,"AP2 domain and exit column outside, share 1 (1 = yes)",verdicts,1);
    }
    {   // AP3
        Mhd m(duct(2));
        const std::size_t n=m.mesh().cells.size();
        std::vector<Primitive> cells(n);std::vector<double> y(2*n);
        for(int i=0;i<8;++i) for(int j=0;j<4;++j) {
            const auto q=m.mesh().index(i,j);const bool plume=i<4;const double rho=(plume?1e24:1e20)*mp;
            cells[q]=Primitive{rho,3e4,0,rho*R*T};y[2*q]=plume?1.0:0.0;y[2*q+1]=plume?0.0:1.0;
        }
        m.setInitialState(cells,zeros(m),zeros(m),{},y);m.refreshCells();
        const auto regions=m.applicability(0);
        std::printf("%s\n",Mhd::applicabilityReport(regions).c_str());
        const bool ok=regions[0].verdict==mhd::Verdict::Inside && regions[1].verdict==mhd::Verdict::Outside &&
                      regions[2].verdict==mhd::Verdict::Inside && regions[3].verdict==mhd::Verdict::Outside;
        check(ok,"AP3 verdicts: domain in, exit out, plume in, background out (1 = yes)",ok,1);
        const double share=1e-4/(1+1e-4);
        check(rel(regions[0].outsideShare,share)<=1e-6,"AP3 domain's outside mass share against 9.999e-5",rel(regions[0].outsideShare,share),1e-6);
    }
}
} // namespace

int main(int argc,char** argv) {
    std::vector<std::string> run;
    for(int n=1;n<argc;++n) {
        if(std::strcmp(argv[n],"--upwind")==0) gEmf=EmfAverage::Upwind;
        else if(std::strcmp(argv[n],"--dual")==0) gDual=true;
        else run.emplace_back(argv[n]);
    }
    if(run.empty()) run={"a0","a","f","s"};
    for(const auto& name:run) {
        try {
            if(name=="a0") a0(); else if(name=="a") a(); else if(name=="b") b(); else if(name=="c") c();
            else if(name=="d") dcheck(); else if(name=="e") e(); else if(name=="f") f(); else if(name=="g") g();
            else if(name=="s") s(); else if(name=="b2") b2(); else if(name=="d2") d2(); else if(name=="h") h(); else if(name=="i") i(); else if(name=="a2") a2(); else if(name=="i2") i2(); else if(name=="k") k(); else if(name=="fd") fd(); else if(name=="de3") de3(); else if(name=="ap") ap(); else { std::printf("unknown check %s\n",name.c_str());++failures; }
        } catch(const std::exception& x) { std::printf("FAIL %s threw: %s\n",name.c_str(),x.what());++failures; }
    }
    std::printf("%d failed\n",failures);
    return failures?1:0;
}
