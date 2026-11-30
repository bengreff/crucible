#include "core/energetic.hpp"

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
} // namespace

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
    std::size_t kept=0;
    for(std::size_t k=0;k<live_.size();++k) {
        Particle p=live_[k];
        const double z0=p.z,r0=p.r();
        const double du=push(p,field_,dt);
        ++tally_.steps;
        tally_.fieldImpulse+=p.weight*p.mass*du;
        const double g=p.gamma();
        p.age+=settings_.dilation?dt/g:dt;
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
    in.storage=inFlightEnergy()/period;
    in.radiated=tally_.radiatedEnergy/period;
    in.radiatedMomentum=tally_.radiatedMomentum/period;
    return in;
}
} // namespace crucible::energetic
