// Checks C0 to C5 (the applied field, core/coil) and P1 to P7 (the energetic particles, core/energetic), as
// pre-registered in docs/evidence/ANTIMATTER.md, section 4.
#include "core/coil.hpp"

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
} // namespace

int main(int argc,char** argv) {
    const bool fieldOnly=argc>1&&std::strcmp(argv[1],"--field")==0;
    ellipticIntegrals();
    axis();
    curlAndDivergence();
    farField();
    reaction();
    (void)fieldOnly;
    std::printf("%d failed\n",failures);
    return failures?1:0;
}
