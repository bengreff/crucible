#include "core/coil.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <utility>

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

Coils Coils::fitAxial(double radius,double z1,double z2,int count,const std::function<double(double)>& target,double za,
                      double zb,int points,double lambda,double* solverResidual) {
    if(count<2||points<count) throw std::runtime_error("Coils::fitAxial: too few loops or points");
    const std::size_t n=static_cast<std::size_t>(count);
    std::vector<double> position(n);
    for(std::size_t l=0;l<n;++l) position[l]=z1+(z2-z1)*static_cast<double>(l)/(count-1);
    // Normal equations N x = rhs of the on-axis fit, a loop of unit current giving mu0 a^2 / (2 (a^2 + d^2)^(3/2)).
    std::vector<double> normal(n*n,0.0),rhs(n,0.0),row(n);
    for(int k=0;k<points;++k) {
        const double z=za+(zb-za)*k/(points-1),b=target(z);
        for(std::size_t l=0;l<n;++l) {
            const double d=z-position[l],s=radius*radius+d*d;
            row[l]=kMu0*radius*radius/(2*s*std::sqrt(s));
        }
        for(std::size_t i=0;i<n;++i) {
            rhs[i]+=row[i]*b;
            for(std::size_t j=0;j<n;++j) normal[i*n+j]+=row[i]*row[j];
        }
    }
    double largest=0;
    for(std::size_t i=0;i<n;++i) largest=std::fmax(largest,normal[i*n+i]);
    std::vector<double> system=normal;
    for(std::size_t i=0;i<n;++i) system[i*n+i]+=lambda*largest;
    // Cholesky: system = L L^T, then two triangular solves.
    std::vector<double> lower(n*n,0.0);
    for(std::size_t i=0;i<n;++i) {
        for(std::size_t j=0;j<=i;++j) {
            double sum=system[i*n+j];
            for(std::size_t k=0;k<j;++k) sum-=lower[i*n+k]*lower[j*n+k];
            if(i==j) {
                if(!(sum>0)) throw std::runtime_error("Coils::fitAxial: the normal matrix is not positive definite");
                lower[i*n+i]=std::sqrt(sum);
            } else lower[i*n+j]=sum/lower[j*n+j];
        }
    }
    std::vector<double> y(n),x(n);
    for(std::size_t i=0;i<n;++i) {
        double sum=rhs[i];
        for(std::size_t k=0;k<i;++k) sum-=lower[i*n+k]*y[k];
        y[i]=sum/lower[i*n+i];
    }
    for(std::size_t i=n;i-->0;) {
        double sum=y[i];
        for(std::size_t k=i+1;k<n;++k) sum-=lower[k*n+i]*x[k];
        x[i]=sum/lower[i*n+i];
    }
    if(solverResidual) {
        double num=0,den=0;
        for(std::size_t i=0;i<n;++i) {
            double s=-rhs[i];
            for(std::size_t j=0;j<n;++j) s+=system[i*n+j]*x[j];
            num+=s*s;
            den+=rhs[i]*rhs[i];
        }
        *solverResidual=std::sqrt(num/den);
    }
    Coils out;
    for(std::size_t l=0;l<n;++l) out.addLoop(radius,position[l],x[l]);
    return out;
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

Tabulated::Tabulated(std::shared_ptr<const Field> source,double rMax,double z0,double z1,double spacing)
    :source_(std::move(source)),z0_(z0),h_(spacing) {
    if(!source_||!(spacing>0)||!(rMax>0)||!(z1>z0)) throw std::runtime_error("Tabulated: bad grid");
    nr_=static_cast<int>(std::ceil(rMax/spacing))+1;
    nz_=static_cast<int>(std::ceil((z1-z0)/spacing))+1;
    rTop_=(nr_-1)*h_;
    zTop_=z0_+(nz_-1)*h_;
    const std::size_t n=static_cast<std::size_t>(nr_)*static_cast<std::size_t>(nz_);
    br_.resize(n);bz_.resize(n);a_.resize(n);
    for(int i=0;i<nr_;++i) {
        for(int j=0;j<nz_;++j) {
            const double r=i*h_,z=z0_+j*h_;
            const Vector b=source_->at(r,z);
            const std::size_t k=static_cast<std::size_t>(i)*static_cast<std::size_t>(nz_)+static_cast<std::size_t>(j);
            br_[k]=b.r;bz_[k]=b.z;a_[k]=source_->potential(r,z);
        }
    }
}

bool Tabulated::place(double r,double z,int& i,int& j,double& tr,double& tz) const {
    if(!(r>=0)||r>rTop_||!(z>=z0_)||z>zTop_) return false;
    const double fr=r/h_,fz=(z-z0_)/h_;
    i=std::min(static_cast<int>(fr),nr_-2);
    j=std::min(static_cast<int>(fz),nz_-2);
    tr=fr-i;tz=fz-j;
    return true;
}

Vector Tabulated::at(double r,double z) const {
    int i,j;
    double tr,tz;
    if(!place(r,z,i,j,tr,tz)) return source_->at(r,z);
    const std::size_t k=static_cast<std::size_t>(i)*static_cast<std::size_t>(nz_)+static_cast<std::size_t>(j),up=k+static_cast<std::size_t>(nz_);
    auto blend=[&](const std::vector<double>& v) { return (1-tr)*((1-tz)*v[k]+tz*v[k+1])+tr*((1-tz)*v[up]+tz*v[up+1]); };
    return {blend(br_),blend(bz_)};
}

double Tabulated::potential(double r,double z) const {
    int i,j;
    double tr,tz;
    if(!place(r,z,i,j,tr,tz)) return source_->potential(r,z);
    const std::size_t k=static_cast<std::size_t>(i)*static_cast<std::size_t>(nz_)+static_cast<std::size_t>(j),up=k+static_cast<std::size_t>(nz_);
    return (1-tr)*((1-tz)*a_[k]+tz*a_[k+1])+tr*((1-tz)*a_[up]+tz*a_[up+1]);
}
} // namespace crucible::field
