#include "core/medium.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace crucible {
namespace {
// The range in use at t: the lowest below tLow (unless lowest is false), the low below tMid, else the high.
const std::array<double, 7>& range(const Species& s, double t, bool lowest=true) {
    return lowest && t<s.tLow?s.lowest:t<s.tMid?s.low:s.high;
}
double cpOverR(const std::array<double, 7>& a, double t) {
    return a[0]+t*(a[1]+t*(a[2]+t*(a[3]+t*a[4])));
}
// h/R from the coefficients a0, a1/2, a2/3, a3/4, a4/5, a5 (the divisions are done once, in the constructor).
double hOverR(const std::array<double, 6>& b, double t) {
    return t*(b[0]+t*(b[1]+t*(b[2]+t*(b[3]+t*b[4]))))+b[5];
}
std::array<double, 6> enthalpyCoefficients(const std::array<double, 7>& a) {
    return {a[0],a[1]/2,a[2]/3,a[3]/4,a[4]/5,a[5]};
}
// One species' cp/R and h/R, with the constant-cp continuation above tHigh (Species).
double speciesCpR(const Species& s,double t,bool lowest=true) {
    const double c=std::min(t,s.tHigh);
    return cpOverR(range(s,c,lowest),c);
}
// h/R takes the species' divided lowest, low and high coefficients (Medium's lowestEnthalpy_, lowEnthalpy_ and
// highEnthalpy_).
double speciesHR(const Species& s,const std::array<double, 6>& lowestH,const std::array<double, 6>& low,
                 const std::array<double, 6>& high,double t,bool lowest=true) {
    if(!(t>s.tHigh)) return hOverR(lowest && t<s.tLow?lowestH:t<s.tMid?low:high,t);
    const double c=s.tHigh;
    return hOverR(c<s.tMid?low:high,c)+cpOverR(range(s,c),c)*(t-c);
}
}

Medium::Medium(std::vector<Species> species):species_(std::move(species)) {
    if(species_.empty()) throw std::invalid_argument("A medium needs at least one species.");
    for(const auto& s:species_) {
        if(!(s.molarMass>0) || !(s.tMid>0)) throw std::invalid_argument("Species molar mass and mid temperature must be positive.");
        if(!(s.tHigh>s.tMid)) throw std::invalid_argument("Species top temperature must be above its mid temperature.");
        if(!(s.tLow>=0) || (s.tLow>0 && !(s.tLow<s.tMid)))
            throw std::invalid_argument("Species lowest-range top must be zero (none) or below its mid temperature.");
        tLowTop_=std::max(tLowTop_,s.tLow);
        lowestEnthalpy_.push_back(enthalpyCoefficients(s.lowest));
        specificR_.push_back(universalGasConstant/s.molarMass);
        inverseMass_.push_back(1/s.molarMass);
        lowEnthalpy_.push_back(enthalpyCoefficients(s.low));
        highEnthalpy_.push_back(enthalpyCoefficients(s.high));
    }
}
Medium Medium::perfectGas(Gas gas) {
    Species s{"gas",universalGasConstant/gas.specificR,1000,{},{}};
    s.low[0]=s.high[0]=gas.gamma/(gas.gamma-1);
    return Medium({s});
}
Medium::Properties Medium::properties(double t,const double* y) const { return properties(t,y,true); }
Medium::Properties Medium::properties(double t,const double* y,bool lowest) const {
    Properties out;
    for(std::size_t k=0;k<size();++k) {
        const auto& s=species_[k];double w=y[k]*specificR_[k];
        out.r+=w;out.e+=w*(speciesHR(s,lowestEnthalpy_[k],lowEnthalpy_[k],highEnthalpy_[k],t,lowest)-t);
        out.cv+=w*(speciesCpR(s,t,lowest)-1);
    }
    return out;
}
double Medium::gasConstant(const double* y) const {
    double r=0;
    for(std::size_t k=0;k<size();++k) r+=y[k]*specificR_[k];
    return r;
}
double Medium::enthalpy(double t,const double* y) const {
    double h=0;
    for(std::size_t k=0;k<size();++k) h+=y[k]*specificR_[k]*speciesHR(species_[k],lowestEnthalpy_[k],lowEnthalpy_[k],highEnthalpy_[k],t);
    return h;
}
void Medium::speciesEnthalpies(double t,double* h) const {
    for(std::size_t k=0;k<size();++k) h[k]=specificR_[k]*speciesHR(species_[k],lowestEnthalpy_[k],lowEnthalpy_[k],highEnthalpy_[k],t);
}
double Medium::internalEnergy(double t,const double* y) const {
    return enthalpy(t,y)-gasConstant(y)*t;
}
double Medium::cv(double t,const double* y) const {
    double c=0;
    for(std::size_t k=0;k<size();++k) c+=y[k]*specificR_[k]*(speciesCpR(species_[k],t)-1);
    return c;
}
double Medium::soundSpeed(double t,const double* y) const {
    double c=cv(t,y),r=gasConstant(y);
    return std::sqrt((c+r)/c*r*t);
}
double Medium::energyFloor(const double* y) const {
    double e=0;
    for(std::size_t k=0;k<size();++k) e+=y[k]*specificR_[k]*(species_[k].tLow>0?species_[k].lowest[5]:species_[k].low[5]);
    return e;
}
double Medium::energyFloorOfClipped(const double* w) const {
    double e=0;
    for(std::size_t k=0;k<size();++k)
        e+=std::max(w[k],0.0)*specificR_[k]*(species_[k].tLow>0?species_[k].lowest[5]:species_[k].low[5]);
    return e;
}
double Medium::temperature(double e,const double* y,double guess) const {
    if(!(e>energyFloor(y)) || !std::isfinite(e)) return std::numeric_limits<double>::quiet_NaN();
    // e(T) is increasing (cv > 0): keep a bracket [lo, hi] and fall back to bisection when a
    // Newton step leaves it.
    double lo=0,hi=std::numeric_limits<double>::infinity();
    double t=guess>0 && std::isfinite(guess)?guess:300;
    // An iterate below the lowest ranges, on the way to a state at or above them (e >= e(tLowTop_)), is taken on
    // the low ranges continued, so that state takes the iterates it took without the lowest ranges. Which case
    // holds is found once, at the first such iterate.
    int above=-1;
    for(int n=0;n<100;++n) {
        bool lowest=true;
        if(t<tLowTop_) {
            if(above<0) above=e>=internalEnergy(tLowTop_,y);
            lowest=!above;
        }
        auto q=properties(t,y,lowest);
        double f=q.e-e;
        double next=t-f/q.cv;
        if(std::abs(next-t)<=1e-13*t) return next;
        if(f>0) hi=t; else lo=t;
        if(!(next>lo && next<hi)) next=std::isfinite(hi)?0.5*(lo+hi):2*t;
        // No double lies strictly inside the bracket, so bisection returned its end, which t already is: from here
        // every iteration would repeat this one. The residual changes sign within one double of t, and the step
        // test above cannot pass where one ulp of e over cv exceeds 1e-13 t (LOW_T_THERMO.md (f)).
        if(next==t) return t;
        t=next;
    }
    throw std::runtime_error("Temperature iteration did not converge.");
}
void Medium::setTransport(TransportFits fits) {
    const std::size_t n=size();
    if(fits.viscosity.size()!=n || fits.conductivity.size()!=n || fits.diffusion.size()!=n*(n+1)/2)
        throw std::invalid_argument("Transport fits do not match the species.");
    fits_=std::move(fits);
    wilkeMass_.resize(n*n);wilkeInverseRoot_.resize(n*n);
    for(std::size_t k=0;k<n;++k) for(std::size_t j=0;j<n;++j) {
        double wk=species_[k].molarMass,wj=species_[j].molarMass;
        wilkeMass_[k*n+j]=std::sqrt(std::sqrt(wj/wk));
        wilkeInverseRoot_[k*n+j]=1/(std::sqrt(8.0)*std::sqrt(1+wk/wj));
    }
}
Medium::Transport Medium::transport(double t,double p,const double* y,double* diffusion,std::vector<double>& work) const {
    if(!hasTransport()) throw std::logic_error("The medium has no transport data.");
    // The formulas of the header; every division is taken out of the inner loops (reciprocals of the
    // viscosity roots, the Wilke denominators and the binary coefficients, formed once per call).
    const std::size_t n=size();
    work.resize(n*(5+n));
    double *x=work.data(),*mu=x+n,*root=mu+n,*inverseRoot=root+n,*lambda=inverseRoot+n,*inverseBinary=lambda+n;
    // The polynomials are held below the fits' floor (TransportFits::floor); T's explicit powers continue.
    const double logt=std::log(std::max(t,fits_.floor)),sqrtT=std::sqrt(t),t14=std::sqrt(sqrtT),t15=t*sqrtT;
    auto poly=[&](const std::array<double,5>& c){return c[0]+logt*(c[1]+logt*(c[2]+logt*(c[3]+logt*c[4])));};
    double moles=0;
    for(std::size_t k=0;k<n;++k) moles+=y[k]*inverseMass_[k];
    const double meanMass=1/moles;
    for(std::size_t k=0;k<n;++k) {
        x[k]=std::max(1e-20,y[k]*inverseMass_[k]*meanMass);
        root[k]=t14*poly(fits_.viscosity[k]);mu[k]=root[k]*root[k];inverseRoot[k]=1/root[k];
        lambda[k]=sqrtT*poly(fits_.conductivity[k]);
    }
    Transport out;
    double series=0,parallel=0;
    for(std::size_t k=0;k<n;++k) {
        double weight=0;
        const double* m=&wilkeMass_[k*n];const double* c=&wilkeInverseRoot_[k*n];
        for(std::size_t j=0;j<n;++j) {
            double f=1+root[k]*inverseRoot[j]*m[j];
            weight+=f*f*c[j]*x[j];
        }
        out.viscosity+=x[k]*mu[k]/weight;
        series+=x[k]*lambda[k];parallel+=x[k]/lambda[k];
    }
    out.conductivity=0.5*(series+1/parallel);
    for(std::size_t k=0,c=0;k<n;++k) for(std::size_t j=k;j<n;++j,++c)
        inverseBinary[k*n+j]=inverseBinary[j*n+k]=1/(t15*poly(fits_.diffusion[c]));
    if(n==1) { diffusion[0]=1/(inverseBinary[0]*p); return out; }
    // 1 - Y_k is summed from the other species: Cantera's (W - X_k W_k)/W cancels to round-off for
    // a nearly pure species (giving 0 or a negative coefficient); the sum is exact and never negative.
    for(std::size_t k=0;k<n;++k) {
        double sum=0,others=0;
        const double* b=&inverseBinary[k*n];
        for(std::size_t j=0;j<n;++j) if(j!=k) { sum+=x[j]*b[j];others+=std::max(y[j],0.0); }
        diffusion[k]=sum<=0?1/(b[k]*p):others/(p*sum);
    }
    return out;
}
} // namespace crucible
