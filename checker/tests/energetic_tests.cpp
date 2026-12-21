// Checks C0 to C5 (the applied field, core/coil) and P1 to P7 (the energetic particles, core/energetic), as
// pre-registered in docs/evidence/ANTIMATTER.md, section 4.
#include "core/coil.hpp"
#include "core/energetic.hpp"
#include "core/flow.hpp"
#include "core/ledger.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <random>
#include <vector>

using namespace crucible;

namespace {
int failures=0;
void check(bool ok,const char* name,double value,double bar) {
    std::printf("%s %-62s %.3e (bar %.1e)\n",ok?"PASS":"FAIL",name,value,bar);
    if(!ok) ++failures;
}
void within(const char* name,double value,double lo,double hi) {
    const bool ok=value>=lo&&value<=hi;
    std::printf("%s %-62s %.4f (bar %.2f to %.2f)\n",ok?"PASS":"FAIL",name,value,lo,hi);
    if(!ok) ++failures;
}
constexpr double kPi=std::numbers::pi;

// C0: the elliptic integrals.
void ellipticIntegrals() {
    const field::Elliptic half=field::elliptic(0.5);
    check(std::fabs(half.k-1.8540746773013719)<=1e-14,"C0 K(0.5)",std::fabs(half.k-1.8540746773013719),1e-14);
    check(std::fabs(half.e-1.3506438810476755)<=1e-14,"C0 E(0.5)",std::fabs(half.e-1.3506438810476755),1e-14);
    std::mt19937_64 rng(11);
    std::uniform_real_distribution<double> unit(0.0,1.0);
    double worst=0;
    for(int k=0;k<200;++k) {
        const double m=1e-6+unit(rng)*(1-2e-6);
        const field::Elliptic a=field::elliptic(m,1-m),b=field::elliptic(1-m,m);
        worst=std::max(worst,std::fabs(a.e*b.k+b.e*a.k-a.k*b.k-0.5*kPi));
    }
    check(worst<=1e-13,"C0 Legendre's relation, worst of 200 m",worst,1e-13);
}

// C1: on the axis and next to it; the solenoid as a stack of loops.
double onAxisLoop(double a,double current,double z) { const double s=a*a+z*z;return field::kMu0*current*a*a/(2*s*std::sqrt(s)); }
void axis() {
    const double a=1.5,current=1e6;
    double worstAxis=0,worstNear=0,worstRadial=0;
    for(int k=0;k<=100;++k) {
        const double z=-5*a+0.1*a*k;
        double br,bz;
        field::Coils::loop(a,current,0,z,br,bz,nullptr);
        worstAxis=std::max(worstAxis,std::fabs(bz/onAxisLoop(a,current,z)-1));
        const double r=1e-7*a;
        field::Coils::loop(a,current,r,z,br,bz,nullptr);
        worstNear=std::max(worstNear,std::fabs(bz/onAxisLoop(a,current,z)-1));
        const double s=a*a+z*z;
        const double paraxial=0.75*field::kMu0*current*a*a*r*z/(s*s*std::sqrt(s));
        worstRadial=std::max(worstRadial,std::fabs(br-paraxial)/std::max(std::fabs(paraxial),1e-300));
    }
    check(worstAxis<=1e-14,"C1 loop B_z at r = 0 against the closed form",worstAxis,1e-14);
    check(worstNear<=1e-12,"C1 loop B_z at r = 1e-7 a (elliptic path)",worstNear,1e-12);
    check(worstRadial<=1e-10,"C1 loop B_r at r = 1e-7 a against -(r/2) dB_z/dz",worstRadial,1e-10);
    const double z1=0,z2=2.5*a,ampereTurns=1e6,n=ampereTurns/(z2-z1);
    auto error=[&](int loops) {
        field::Coils coils;
        coils.addSolenoid(a,z1,z2,ampereTurns,loops);
        double worst=0;
        for(int k=0;k<=20;++k) {
            const double z=z1-a+(z2-z1+2*a)*k/20.0;
            const double exact=0.5*field::kMu0*n*((z-z1)/std::sqrt((z-z1)*(z-z1)+a*a)-(z-z2)/std::sqrt((z-z2)*(z-z2)+a*a));
            worst=std::max(worst,std::fabs(coils.at(0,z).z/exact-1));
        }
        return worst;
    };
    const double e100=error(100),e200=error(200),e400=error(400);
    check(e400<=1e-4,"C1 solenoid on the axis, N = 400 loops",e400,1e-4);
    within("C1 solenoid error ratio, N = 100 over 200",e100/e200,3.5,4.5);
}

// The three-loop arrangement of C2, C3 and P4.
field::Coils threeLoops() {
    field::Coils coils;
    coils.addLoop(1.5,0.0,1e6);
    coils.addLoop(1.0,0.8,-4e5);
    coils.addLoop(2.0,-1.0,7e5);
    return coils;
}

// C2 and C3: B = curl A and div B = 0 by fourth-order differences.
void curlAndDivergence() {
    const field::Coils coils=threeLoops();
    const double a=1.5,h=2e-3*a;
    std::mt19937_64 rng(12);
    std::uniform_real_distribution<double> unit(0.0,1.0);
    auto d4=[h](auto f,double x) { return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h); };
    double worstR=0,worstZ=0,worstDiv=0;
    int points=0;
    while(points<1000) {
        const double r=(0.05+unit(rng)*2.95)*a,z=(-3+6*unit(rng))*a;
        bool near=false;
        for(const auto& l:coils.loops()) near|=std::hypot(r-l.radius,z-l.z)<0.25*a;
        if(near) continue;
        ++points;
        const field::Vector b=coils.at(r,z);
        const double mag=std::hypot(b.r,b.z);
        const double dAdz=d4([&](double s) { return coils.potential(r,s); },z);
        const double drAdr=d4([&](double s) { return s*coils.potential(s,z); },r);
        worstR=std::max(worstR,std::fabs(b.r+dAdz)/mag);
        worstZ=std::max(worstZ,std::fabs(b.z-drAdr/r)/mag);
        const double drBr=d4([&](double s) { return s*coils.at(s,z).r; },r);
        const double dBz=d4([&](double s) { return coils.at(r,s).z; },z);
        worstDiv=std::max(worstDiv,std::fabs(drBr/r+dBz)*a/mag);
    }
    check(worstR<=1e-7,"C2 B_r = -dA/dz, worst of 1,000 points, of |B|",worstR,1e-7);
    check(worstZ<=1e-7,"C2 B_z = (1/r) d(r A)/dr, worst of 1,000 points",worstZ,1e-7);
    check(worstDiv<=1e-7,"C3 div B, worst of 1,000 points, of |B| / a",worstDiv,1e-7);
}

// C4: the far field against the dipole.
void farField() {
    const double a=1.5,current=1e6,theta=30*kPi/180,moment=current*kPi*a*a;
    auto error=[&](double distance) {
        const double r=distance*std::sin(theta),z=distance*std::cos(theta);
        double br,bz;
        field::Coils::loop(a,current,r,z,br,bz,nullptr);
        const double scale=field::kMu0*moment/(4*kPi*distance*distance*distance);
        const double dr=scale*3*std::cos(theta)*std::sin(theta),dz=scale*(3*std::cos(theta)*std::cos(theta)-1);
        return std::hypot(br-dr,bz-dz)/std::hypot(dr,dz);
    };
    const double e100=error(100*a),e200=error(200*a);
    check(e100<=1e-3,"C4 dipole limit at R = 100 a, 30 degrees",e100,1e-3);
    within("C4 error ratio, R = 100 a over 200 a",e100/e200,3.5,4.5);
}

// C5: the reaction between two loops.
void reaction() {
    field::Coils first,second;
    first.addLoop(1.5,0.0,1e6);
    second.addLoop(1.0,0.7,-4e5);
    const double onSecond=first.axialForceOnRing(1.0,0.7,-4e5),onFirst=second.axialForceOnRing(1.5,0.0,1e6);
    std::printf("C5 force on loop 2 %.9e N, on loop 1 %.9e N\n",onSecond,onFirst);
    const double error=std::fabs(onSecond+onFirst)/std::fabs(onSecond);
    check(error<=1e-12,"C5 the two loops' forces equal and opposite",error,1e-12);
}

// C6: loops fitted to the beamed-core profile (ANTIMATTER.md, section 9).
void fittedCoils() {
    const double length=3.8,peak=12;
    auto target=[&](double z) { return peak*(1-z/length); };
    double residual=0;
    const field::Coils coils=field::Coils::fitAxial(1.6,-1.2,4.0,48,target,0,length,191,1e-6,&residual);
    double worst=0;
    for(int k=0;k<=340;++k) {
        const double z=0.2+3.4*k/340.0;
        worst=std::max(worst,std::fabs(coils.at(0,z).z-target(z))/peak);
    }
    std::printf("C6 on-axis B_z at z = -0.5, 0, 3.8, 4.5 m: %.4f %.4f %.4f %.4f T\n",coils.at(0,-0.5).z,coils.at(0,0).z,coils.at(0,3.8).z,
                coils.at(0,4.5).z);
    check(worst<=2e-2,"C6 largest on-axis deviation over [0.2, 3.6] m, of 12 T",worst,2e-2);
    check(residual<=1e-8,"C6 the normal equations' residual",residual,1e-8);
}

using energetic::Particle;
using energetic::Population;
constexpr double kC=energetic::kLightSpeed;
const double kBeta=0.81,kGamma=1/std::sqrt(1-kBeta*kBeta),kU=kGamma*kBeta*kC;  // the pions of the brief
double omega(double b,double gamma) { return energetic::kElementaryCharge*b/(gamma*energetic::kPionMass); }

// P1: gyration in a uniform field, the orbit through the axis.
void gyration() {
    const double b=2;
    const field::Uniform uniform(b);
    const double w=omega(b,kGamma),dt=0.01/w;
    const double rg=kGamma*energetic::kPionMass*kBeta*kC/(energetic::kElementaryCharge*b);
    Particle p=energetic::pion(1,kU,0,0);
    const int steps=static_cast<int>(std::lround(10*2*kPi/0.01));
    double worstRadius=0,angle=0.5*kPi,unwrapped=0;
    for(int n=0;n<steps;++n) {
        Population::push(p,uniform,dt);
        const double dx=p.x,dy=p.y+rg;  // the centre is at (0, -r_g) for a positive charge in +z
        worstRadius=std::max(worstRadius,std::fabs(std::hypot(dx,dy)/rg-1));
        const double next=std::atan2(dy,dx);
        double d=next-angle;
        if(d>kPi) d-=2*kPi;
        if(d<-kPi) d+=2*kPi;
        unwrapped+=d;
        angle=next;
    }
    const double perStep=-unwrapped/steps,expected=2*std::atan(0.005);
    const double periodError=(2*kPi*dt/perStep)/(2*kPi/w)-1,predicted=0.01*0.01/12;
    std::printf("P1 r_g %.9e m, %d steps, phase per step %.15e (2 atan(Omega dt / 2) %.15e), period error %.6e\n",rg,steps,
                perStep,expected,periodError);
    check(worstRadius<=1e-10,"P1 every position on the analytic gyro-circle",worstRadius,1e-10);
    check(std::fabs(perStep/expected-1)<=1e-10,"P1 phase per step against 2 atan(Omega dt / 2)",std::fabs(perStep/expected-1),1e-10);
    check(std::fabs(periodError)<=1e-4,"P1 period against 2 pi gamma m / (e B)",std::fabs(periodError),1e-4);
    check(std::fabs(periodError/predicted-1)<=1e-2,"P1 period error against (Omega dt)^2 / 12",std::fabs(periodError/predicted-1),1e-2);
}

// P2: energy over 1e6 steps in a two-loop bottle.
void energy() {
    field::Coils bottle;
    bottle.addLoop(1.5,-1.5,2e7);
    bottle.addLoop(1.5,1.5,2e7);
    const double b0=bottle.at(0.05,0).z,dt=0.05/omega(b0,kGamma);
    const double pitch=85*kPi/180;
    Particle p=energetic::pion(1,0,kU*std::sin(pitch),kU*std::cos(pitch));
    p.x=0.05;
    const double k0=p.gamma()-1;
    double worst=0,zMin=0,zMax=0,rMax=0;
    for(int n=0;n<1000000;++n) {
        Population::push(p,bottle,dt);
        // gamma - 1 = u^2 / (c^2 (gamma + 1)), without cancellation.
        const double u2=p.ux*p.ux+p.uy*p.uy+p.uz*p.uz,k=u2/(kC*kC*(std::sqrt(1+u2/(kC*kC))+1));
        worst=std::max(worst,std::fabs(k/k0-1));
        zMin=std::min(zMin,p.z);zMax=std::max(zMax,p.z);rMax=std::max(rMax,p.r());
    }
    std::printf("P2 B at birth %.4f T, dt %.4e s; over 1e6 steps z in [%.4f, %.4f] m, r up to %.4f m (%s)\n",b0,dt,zMin,zMax,rMax,
                zMax<1.5&&zMin>-1.5?"trapped":"left the bottle");
    check(worst<=1e-10,"P2 largest relative change of gamma - 1 over 1e6 steps",worst,1e-10);
}

// P3: the magnetic moment and the mirror in a slowly converging field.
void mirror() {
    const double b0=10,l=50;
    const field::LinearParaxial converging(-10,40,b0*(1-10/l),b0*(1+40/l),1e3);
    const double dt=0.05/omega(b0,kGamma),pitch=60*kPi/180;
    Particle p=energetic::pion(1,kU*std::sin(pitch),0,kU*std::cos(pitch));
    auto moment=[&](const Particle& q) {
        const field::Vector b=converging.at(q.r(),q.z);
        const double r=q.r(),bx=r>0?b.r*q.x/r:0,by=r>0?b.r*q.y/r:0,mag=std::sqrt(bx*bx+by*by+b.z*b.z);
        const double along=(q.ux*bx+q.uy*by+q.uz*b.z)/mag;
        return (q.ux*q.ux+q.uy*q.uy+q.uz*q.uz-along*along)/mag;
    };
    const double mu0=moment(p),uz0=p.uz;
    double zTop=0,worstMoment=0;
    long n=0;
    while(n<10000000) {
        Population::push(p,converging,dt);
        ++n;
        zTop=std::max(zTop,p.z);
        worstMoment=std::max(worstMoment,std::fabs(moment(p)/mu0-1));
        if(p.z<0&&p.uz<0) break;
    }
    const double zMirror=l*(1/(std::sin(pitch)*std::sin(pitch))-1);
    std::printf("P3 %ld steps; turned at z %.6f m (guiding centre %.6f m); back at z = 0 with u_z / u_z0 %.6f\n",n,zTop,zMirror,p.uz/uz0);
    check(std::fabs(zTop/zMirror-1)<=1e-2,"P3 the turning point against l (1 / sin^2 - 1)",std::fabs(zTop/zMirror-1),1e-2);
    check(worstMoment<=1e-2,"P3 the magnetic moment's largest excursion",worstMoment,1e-2);
    check(std::fabs(p.uz/uz0+1)<=1e-2,"P3 p_z back at z = 0 against minus its start",std::fabs(p.uz/uz0+1),1e-2);
}

// P4: second order in the step.
void convergence() {
    const field::Coils coils=threeLoops();
    Particle start=energetic::pion(1,0.3*kU,0.8*kU,0.52*kU);
    const double norm=std::sqrt(0.3*0.3+0.8*0.8+0.52*0.52);
    start.ux/=norm;start.uy/=norm;start.uz/=norm;
    start.x=0.2;start.z=0.3;
    const double b=std::hypot(coils.at(0.2,0.3).r,coils.at(0.2,0.3).z),w=omega(b,kGamma);
    const double total=20*2*kPi/w;
    auto run=[&](int steps) {
        Particle p=start;
        const double dt=total/steps;
        for(int n=0;n<steps;++n) Population::push(p,coils,dt);
        return p;
    };
    const int base=628;  // Omega dt = 0.2 at birth
    const Particle ref=run(base*64),a=run(base),b2=run(2*base),c4=run(4*base);
    auto error=[&](const Particle& p) { return std::sqrt((p.x-ref.x)*(p.x-ref.x)+(p.y-ref.y)*(p.y-ref.y)+(p.z-ref.z)*(p.z-ref.z)); };
    std::printf("P4 B at birth %.4f T; position errors at Omega dt 0.2, 0.1, 0.05: %.4e %.4e %.4e m\n",b,error(a),error(b2),error(c4));
    within("P4 error ratio, Omega dt 0.2 over 0.1",error(a)/error(b2),3.5,4.5);
    within("P4 error ratio, Omega dt 0.1 over 0.05",error(b2)/error(c4),3.5,4.5);
    // P4b: the same in P2's bottle, where the orbit stays trapped and the field bounded along it.
    field::Coils bottle;
    bottle.addLoop(1.5,-1.5,2e7);
    bottle.addLoop(1.5,1.5,2e7);
    const double pitch=85*kPi/180,bb=bottle.at(0.05,0).z,total2=20*2*kPi/omega(bb,kGamma);
    auto trapped=[&](int steps) {
        Particle p=energetic::pion(1,0,kU*std::sin(pitch),kU*std::cos(pitch));
        p.x=0.05;
        const double dt=total2/steps;
        for(int n=0;n<steps;++n) Population::push(p,bottle,dt);
        return p;
    };
    const Particle ref2=trapped(base*64),a2=trapped(base),b3=trapped(2*base),c5=trapped(4*base);
    auto error2=[&](const Particle& p) { return std::sqrt((p.x-ref2.x)*(p.x-ref2.x)+(p.y-ref2.y)*(p.y-ref2.y)+(p.z-ref2.z)*(p.z-ref2.z)); };
    std::printf("P4b bottle, B at birth %.4f T; position errors at Omega dt 0.2, 0.1, 0.05: %.4e %.4e %.4e m\n",bb,error2(a2),error2(b3),error2(c5));
    within("P4b error ratio, Omega dt 0.2 over 0.1",error2(a2)/error2(b3),3.5,4.5);
    within("P4b error ratio, Omega dt 0.1 over 0.05",error2(b3)/error2(c5),3.5,4.5);
}

// Isotropic directions in antithetic pairs.
void isotropicPairs(Population& population,int count,std::uint64_t seed,double u,double z=0) {
    std::uint64_t state=seed;
    for(int k=0;k<count/2;++k) {
        const double c=2*energetic::uniform(state)-1,phi=2*kPi*energetic::uniform(state),s=std::sqrt(std::fmax(0.0,1-c*c));
        for(int sign:{1,-1}) {
            Particle p=energetic::pion(1,sign*u*s*std::cos(phi),sign*u*s*std::sin(phi),sign*u*c);
            p.z=z;
            population.add(p);
        }
    }
}

// P5: the zero-field source.
void zeroField() {
    const field::Uniform none(0);
    const int count=100000;
    {
        energetic::Settings settings;
        settings.boundary.zMin=-1;settings.boundary.zMax=1;settings.boundary.radius=1;
        Population population(none,settings);
        isotropicPairs(population,count,5,kU);
        population.run(2e-10,1e-6);
        const double net=std::fabs(population.tally().escapedMomentum)/population.tally().escapedScalarMomentum;
        check(net<=1e-14&&population.particles().empty(),"P5a all faces open: net axial momentum, of sum |p|",net,1e-14);
    }
    energetic::Settings settings;
    settings.boundary.zMin=0;settings.boundary.zMax=1;settings.boundary.radius=1;
    settings.boundary.back=energetic::Boundary::Face::Absorbing;
    Population population(none,settings);
    isotropicPairs(population,count,6,kU);
    population.run(2e-10,1e-6);
    const ledger::Ledger l=ledger::evaluate(population.efflux(1.0));
    const double eta=l.momentumFlow/population.tally().bornScalarMomentum,sigma=std::sqrt(1.0/(24*count));
    std::printf("P5b eta_n %.6f (1/4, sigma %.2e): %.2f sigma\n",eta,sigma,(eta-0.25)/sigma);
    check(std::fabs(eta-0.25)<=4*sigma,"P5b back face absorbing: eta_n against 1/4",std::fabs(eta-0.25),4*sigma);
    const double cross=std::fabs(population.deviceImpulse()-l.thrust)/population.tally().bornScalarMomentum;
    check(cross<=1e-12,"P5c device-side thrust against the ledger's F",cross,1e-12);
}

// P6: decay statistics and kinematics.
void decays() {
    const field::Uniform none(0);
    const int count=100000;
    const double gt=kGamma*energetic::kPionLifetime,dt=1e-3*gt;
    for(bool dilation:{true,false}) {
        energetic::Settings settings;
        settings.decay=true;
        settings.dilation=dilation;
        settings.seed=dilation?7:8;
        Population population(none,settings);
        for(int k=0;k<count;++k) population.add(energetic::pion(1,0,0,kU));
        int step=0;
        for(int mark:{500,1000,2000}) {
            while(step<mark) { population.advance(dt);++step; }
            double alive=0;
            for(const Particle& p:population.particles()) alive+=p.species==energetic::Species::PionPlus;
            const double t=mark*dt,expected=std::exp(-t/(dilation?gt:energetic::kPionLifetime));
            const double s=alive/count,sigma=std::sqrt(expected*(1-expected)/count);
            char name[96];
            std::snprintf(name,sizeof name,"P6 survival at %.1f gamma tau, dilation %s (%.5f, expected %.5f)",t/gt,dilation?"on":"off",s,expected);
            check(std::fabs(s-expected)<=4*sigma,name,std::fabs(s-expected),4*sigma);
        }
    }
    std::uint64_t state=9;
    double worstP=0,worstE=0,worstMass=0;
    for(int k=0;k<1000;++k) {
        const double beta=0.99*energetic::uniform(state),g=1/std::sqrt(1-beta*beta),u=g*beta*kC;
        const double c=2*energetic::uniform(state)-1,phi=2*kPi*energetic::uniform(state),s=std::sqrt(1-c*c);
        const Particle pi=energetic::pion(1,u*s*std::cos(phi),u*s*std::sin(phi),u*c);
        const Population::Decay d=Population::decay(pi,2*energetic::uniform(state)-1,2*kPi*energetic::uniform(state));
        const double m=energetic::kPionMass,mm=energetic::kMuonMass;
        const double pStar=(m*m-mm*mm)*kC/(2*m);
        const double dx=m*pi.ux-(mm*d.muon.ux+d.nx),dy=m*pi.uy-(mm*d.muon.uy+d.ny),dz=m*pi.uz-(mm*d.muon.uz+d.nz);
        worstP=std::max(worstP,std::sqrt(dx*dx+dy*dy+dz*dz)/(m*u+pStar));
        const double e=pi.gamma()*m*kC*kC;
        worstE=std::max(worstE,std::fabs(e-d.muonEnergy-d.neutrinoEnergy)/e);
        const double p2=mm*mm*(d.muon.ux*d.muon.ux+d.muon.uy*d.muon.uy+d.muon.uz*d.muon.uz);
        const double invariant=std::sqrt(std::fmax(0.0,d.muonEnergy*d.muonEnergy-p2*kC*kC))/(kC*kC);
        worstMass=std::max(worstMass,std::fabs(invariant/mm-1));
    }
    check(worstP<=1e-12,"P6 decays conserve momentum (worst of 1,000)",worstP,1e-12);
    check(worstE<=1e-12,"P6 decays conserve energy (worst of 1,000)",worstE,1e-12);
    check(worstMass<=1e-12,"P6 the muon's invariant mass (worst of 1,000)",worstMass,1e-12);
}

// P7: the ledger on the escaped population of the idealized nozzle (central case: born at the peak, all faces open).
void ledgerOnEscapes() {
    const double length=3.8,radius=1.5,peak=12;
    const field::LinearParaxial nozzle(0,length,peak,0,radius);
    const double dt=0.05/omega(peak,kGamma);
    for(bool decay:{false,true}) {
        energetic::Settings settings;
        settings.boundary.zMin=0;settings.boundary.zMax=length;settings.boundary.radius=radius;
        settings.decay=decay;
        settings.seed=10;
        Population population(nozzle,settings);
        isotropicPairs(population,10000,decay?12:11,kU);
        population.run(dt,1e-5);
        const energetic::Tally& t=population.tally();
        const ledger::Ledger l=ledger::evaluate(population.efflux(1.0));
        std::printf("P7 decay %s: %zu escapes, %.0f decays, %ld particle steps, %zu left\n%s",decay?"on":"off",
                    population.escaped().size(),t.decays,t.steps,population.particles().size(),ledger::table(l).c_str());
        if(!decay) {
            const double a=std::fabs(l.massFlow/t.escapedMass-1),b=std::fabs(l.momentumFlow-t.escapedMomentum)/t.escapedScalarMomentum;
            const double k=std::fabs(l.kineticPower/t.escapedEnergy-1);
            std::printf("P7a mdot %.3e, M %.3e, kinetic %.3e; born against escaped kinetic energy %.3e\n",a,b,k,
                        std::fabs(t.bornEnergy/t.escapedEnergy-1));
            check(std::max({a,b,k})<=1e-13,"P7a ledger mdot, M and kinetic power against the tallies",std::max({a,b,k}),1e-13);
            check(std::fabs(l.residual)/l.availablePower<=1e-10,"P7b decay off: the residual, of P_av",std::fabs(l.residual)/l.availablePower,1e-10);
            const double cross=std::fabs(population.deviceImpulse()-l.thrust)/t.bornScalarMomentum;
            check(cross<=1e-10,"P7c device-side thrust against the ledger's F",cross,1e-10);
            // P7e: the same sums compensated (Neumaier), by the tally's formula and by the ledger's split formula.
            struct Compensated {
                double sum{},carry{};
                void add(double x) {
                    const double t2=sum+x;
                    carry+=std::fabs(sum)>=std::fabs(x)?(sum-t2)+x:(x-t2)+sum;
                    sum=t2;
                }
                [[nodiscard]] double value() const { return sum+carry; }
            } byTally,byLedger;
            double naive=0;
            for(const auto& e:population.escaped()) {
                const double ut=std::hypot(e.ux,e.uy),u2=e.ux*e.ux+e.uy*e.uy+e.uz*e.uz;
                const double g=std::sqrt(1+u2/(kC*kC)),gz=std::sqrt(1+e.uz*e.uz/(kC*kC));
                const double tallyTerm=e.weight*e.mass*u2/(g+1);
                naive+=tallyTerm;
                byTally.add(tallyTerm);
                const double dm=e.weight*e.mass;
                byLedger.add(dm*e.uz*e.uz/(gz+1)+dm*ut*ut/(g+gz));
            }
            const double agree=std::fabs(byTally.value()/byLedger.value()-1),drift=std::fabs(naive/byTally.value()-1);
            std::printf("P7e naive tally sum %s the tally's own; its distance from the compensated sum %.3e\n",naive==t.escapedEnergy?"equals":"differs from",drift);
            check(agree<=1e-14,"P7e compensated sums by the two formulas agree",agree,1e-14);
            check(drift>=0.5*2.529e-13,"P7e the naive sum's drift is at least half of P7a's 2.5e-13",drift,0.5*2.529e-13);
            // D3: with a Flow attached and stopping off, the same tallies bit for bit.
            Definition definition;
            Flow medium(definition);
            Population attached(nozzle,settings,medium);
            isotropicPairs(attached,10000,11,kU);
            attached.run(dt,1e-5);
            const energetic::Tally& a2=attached.tally();
            const bool same=a2.escapedMomentum==t.escapedMomentum&&a2.escapedEnergy==t.escapedEnergy&&a2.fieldImpulse==t.fieldImpulse
                            &&a2.steps==t.steps&&a2.escapedScalarMomentum==t.escapedScalarMomentum;
            check(same,"D3 a Flow attached, stopping off: the tallies bit for bit",same?0.0:1.0,0);
        } else {
            check(std::fabs(l.residual)/l.availablePower<=1e-10,"P7d decay on: the residual, of P_av",std::fabs(l.residual)/l.availablePower,1e-10);
        }
    }
}

// D1 and D2: deposition into a medium through Flow::exchange.
void deposition() {
    const field::Uniform none(0);
    const double beta=0.5,u=beta/std::sqrt(1-beta*beta)*kC,rho=100;
    const double zOverA=499.19,excitation=85.7*1.602176634e-19;  // air (PDG), declared for the perfect gas
    const double m=energetic::kPionMass,k0=m*u*u/(std::sqrt(1+u*u/(kC*kC))+1);
    const double rate=energetic::betheStopping(m,energetic::kElementaryCharge,u,zOverA,excitation)*rho;  // J/m
    energetic::Settings settings;
    settings.stopping.on=true;
    settings.stopping.zOverA=zOverA;
    settings.stopping.excitation=excitation;
    std::printf("D: pi+ at beta 0.5, kinetic %.4f MeV, Bethe loss %.4f MeV/m at rho 100 kg/m^3\n",k0/1.602176634e-13,rate/1.602176634e-13);
    {
        Definition definition;
        Flow flow(definition);
        flow.setUniform(Primitive{rho,0,0,1e7});
        const double before=flow.measurements().energy;
        Population population(none,settings,flow);
        for(int k=0;k<1000;++k) {
            Particle p=energetic::pion(1,0,0,u,1e11);
            p.z=0.05;
            population.add(p);
        }
        population.run(0.01*k0/(rate*beta*kC),1e-6);
        const Measurements after=flow.measurements();
        const energetic::Tally& t=population.tally();
        std::printf("D1 deposited %.6e J, stopped %.0f, coarse steps %ld\n",t.depositedEnergy,t.stoppedCount,t.coarseLosses);
        const double e1=std::fabs(after.exchangedEnergy/t.depositedEnergy-1),e2=std::fabs(after.exchangedMomentum/t.depositedMomentum-1);
        const double e3=std::fabs((after.energy-before)/t.depositedEnergy-1);
        const double e4=std::fabs(t.bornEnergy-(t.escapedEnergy+t.absorbedEnergy+population.inFlightEnergy()+t.depositedEnergy))/t.bornEnergy;
        check(e1<=1e-12,"D1 the Flow's exchanged energy against the deposited",e1,1e-12);
        check(e2<=1e-12,"D1 the Flow's exchanged axial momentum against the deposited",e2,1e-12);
        check(e3<=1e-12,"D1 the gas's energy rise against the deposited",e3,1e-12);
        check(e4<=1e-12,"D1 the population's energy identity with deposition",e4,1e-12);
    }
    {
        Definition definition;
        Flow flow(definition);
        flow.setUniform(Primitive{rho,0,0,1e7});
        Population population(none,settings,flow);
        Particle p=energetic::pion(1,0,0,u,1);
        p.z=0.05;
        population.add(p);
        const double dt=0.001*k0/(rate*beta*kC);
        double path=0;
        while(!population.particles().empty()&&population.time()<1e-6) {
            const Particle& q=population.particles().front();
            path=q.path+dt*std::sqrt(q.ux*q.ux+q.uy*q.uy+q.uz*q.uz)/q.gamma();
            population.advance(dt);
        }
        // The continuous-slowing-down range from beta gamma 0.577 to 0.1 by Simpson's rule on 2,000 intervals.
        const double lo=0.1,hi=u/kC;
        const int n=2000;
        auto f=[&](double bg) {
            const double g=std::sqrt(1+bg*bg);
            return m*kC*kC*(bg/g)/(energetic::betheStopping(m,energetic::kElementaryCharge,bg*kC,zOverA,excitation)*rho);
        };
        double sum=f(lo)+f(hi);
        for(int k=1;k<n;++k) sum+=(k%2?4:2)*f(lo+(hi-lo)*k/n);
        const double range=sum*(hi-lo)/(3*n);
        std::printf("D2 stopped after %.6f m; CSDA range %.6f m\n",path,range);
        check(std::fabs(path/range-1)<=1e-2,"D2 the path to stopping against the CSDA range",std::fabs(path/range-1),1e-2);
    }
}
} // namespace

int main(int argc,char** argv) {
    const bool fieldOnly=argc>1&&std::strcmp(argv[1],"--field")==0;
    ellipticIntegrals();
    axis();
    curlAndDivergence();
    farField();
    reaction();
    fittedCoils();
    if(!fieldOnly) {
        gyration();
        energy();
        mirror();
        convergence();
        zeroField();
        decays();
        ledgerOnEscapes();
        deposition();
    }
    std::printf("%d failed\n",failures);
    return failures?1:0;
}
