#include "core/coil.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace crucible::field {
Elliptic elliptic(double m,double oneMinusM) {
    if(!(m>=0)||!(oneMinusM>0)) throw std::runtime_error("elliptic: m must lie in [0, 1)");
    // AGM: a_0 = 1, b_0 = sqrt(1 - m), c_0 = sqrt(m), c_{n+1} = c_n^2 / (4 a_{n+1}) (no cancellation).
    // K = pi / (2 a_inf); K - E = K sum_{n>=0} 2^(n-1) c_n^2; (1 - m/2) K - E = K sum_{n>=1} 2^(n-1) c_n^2.
    double a=1,b=std::sqrt(oneMinusM),c=std::sqrt(m);
    double sumD=0,weight=1;
    for(int n=0;n<60;++n) {
        const double a1=0.5*(a+b);
        const double c1=c*c/(4*a1);
        b=std::sqrt(a*b);
        a=a1;
        c=c1;
        sumD+=weight*c1*c1;
        weight*=2;
        if(c1<=1e-17*a1) break;
    }
    Elliptic out;
    out.k=std::numbers::pi/(2*a);
    out.d=out.k*sumD;
    out.kMinusE=out.k*0.5*m+out.d;
    out.e=out.k-out.kMinusE;
    return out;
}

double Field::axialForceOnRing(double r,double z,double current) const {
    return -2*std::numbers::pi*r*current*at(r,z).r;
}

void Coils::loop(double radius,double current,double r,double z,double& br,double& bz,double* a) {
    const double ra=radius;
    if(r==0) {
        const double s=ra*ra+z*z;
        bz=kMu0*current*ra*ra/(2*s*std::sqrt(s));
        br=0;
        if(a) *a=0;
        return;
    }
    const double s=(ra+r)*(ra+r)+z*z,q=(ra-r)*(ra-r)+z*z;
    if(!(q>0)) throw std::runtime_error("Coils: a field point on a loop's wire");
    const double m=4*ra*r/s,oneM=q/s;
    const Elliptic el=elliptic(m,oneM);
    const double rootS=std::sqrt(s),scale=kMu0*current/(2*std::numbers::pi*rootS);
    // B_z: [K + (a^2 - r^2 - z^2) E / Q] = (K - E) + 2 a (a - r) E / Q.
    bz=scale*(el.kMinusE+2*ra*(ra-r)*el.e/q);
    // B_r: (z / r) [-K + (a^2 + r^2 + z^2) E / Q] = (z / r) [(m / (2 (1 - m))) (K m / 2 - D) - D].
    br=scale*(z/r)*((m/(2*oneM))*(0.5*m*el.k-el.d)-el.d);
    // A_theta = mu0 I sqrt(S) D / (2 pi r).
    if(a) *a=kMu0*current*rootS*el.d/(2*std::numbers::pi*r);
}

void Coils::addSolenoid(double radius,double z1,double z2,double ampereTurns,int loops) {
    if(loops<1) throw std::runtime_error("Coils: a solenoid needs at least one loop");
    const double h=(z2-z1)/loops;
    for(int k=0;k<loops;++k) addLoop(radius,z1+(k+0.5)*h,ampereTurns/loops);
}

Vector Coils::at(double r,double z) const {
    Vector out;
    for(const Loop& l:loops_) {
        double br,bz;
        loop(l.radius,l.current,r,z-l.z,br,bz,nullptr);
        out.r+=br;
        out.z+=bz;
    }
    return out;
}

double Coils::potential(double r,double z) const {
    double sum=0;
    for(const Loop& l:loops_) {
        double br,bz,a;
        loop(l.radius,l.current,r,z-l.z,br,bz,&a);
        sum+=a;
    }
    return sum;
}

Vector LinearParaxial::at(double r,double z) const {
    if(z<z0_||z>z1_||r>radius_) return {};
    const double slope=(b1_-b0_)/(z1_-z0_);
    return {-0.5*r*slope,b0_+slope*(z-z0_)};
}

double LinearParaxial::potential(double r,double z) const {
    if(z<z0_||z>z1_||r>radius_) return 0;
    const double slope=(b1_-b0_)/(z1_-z0_);
    return 0.5*r*(b0_+slope*(z-z0_));
}
} // namespace crucible::field
