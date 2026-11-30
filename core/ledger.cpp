#include "core/ledger.hpp"
#include "core/flow.hpp"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace crucible::ledger {
namespace {
// The relativistic lines (LEDGER.md, Relativistic elements): kinetic energy per rest mass u^2 / (gamma + 1), each
// line formed without cancellation at low speed, so it becomes the nonrelativistic one as u / c -> 0.
Ledger relativistic(const Inputs& inputs) {
    constexpr double c=299792458.0,c2=c*c;
    Ledger out;
    out.relativistic=true;
    double axialKinetic=0;
    for(const Element& e:inputs.elements) {
        const double uz=e.axialVelocity,ut=e.transverseSpeed,u2=uz*uz+ut*ut;
        const double g=std::sqrt(1+u2/c2),gz=std::sqrt(1+uz*uz/c2);
        out.massFlow+=e.massFlow;
        out.momentumFlow+=e.massFlow*uz;
        out.pressureForce+=e.pressureForce;
        out.unmixed+=e.massFlow*e.unmixedEnthalpy;
        out.bound+=e.massFlow*e.boundEnthalpy;
        out.thermal+=e.massFlow*e.thermalEnthalpy;
        out.transverse+=e.massFlow*ut*ut/(g+gz);
        axialKinetic+=e.massFlow*uz*uz/(gz+1);
        out.scalarMomentumFlow+=e.massFlow*std::sqrt(u2);
    }
    if(!(out.massFlow>0)) throw std::runtime_error("Ledger: the efflux carries no mass");
    out.thrust=out.momentumFlow+out.pressureForce+inputs.radiatedMomentum;
    out.exhaustSpeed=out.thrust/out.massFlow;
    out.specificImpulse=out.exhaustSpeed/kStandardGravity;
    out.availablePower=inputs.availablePower;
    // The ideal collimated beam with the available power: gamma* - 1 = x = P_av / (mdot c^2), u* = c sqrt(x (x + 2)).
    const double x=inputs.availablePower/(out.massFlow*c2);
    out.limitSpeed=inputs.availablePower>0?std::sqrt(inputs.availablePower/out.massFlow*(x+2)):0;
    auto beam=[&](double flow) { const double u=flow/out.massFlow;return out.massFlow*u*u/(std::sqrt(1+u*u/c2)+1); };
    out.jetPower=beam(out.thrust);
    const double momentumPower=beam(out.momentumFlow);
    out.nonUniform=axialKinetic-momentumPower;
    out.kineticPower=axialKinetic+out.transverse;
    out.pressureCredit=out.jetPower-momentumPower;
    out.wallHeat=inputs.wallHeat;
    out.storage=inputs.storage;
    out.radiated=inputs.radiated;
    out.efficiency=inputs.availablePower>0?out.jetPower/inputs.availablePower:0;
    out.thrustRatio=out.limitSpeed>0?out.thrust/(out.massFlow*out.limitSpeed):0;
    out.axialFraction=out.scalarMomentumFlow>0?out.momentumFlow/out.scalarMomentumFlow:0;
    out.residual=inputs.availablePower-out.jetPower
        -(out.unmixed+out.bound+out.thermal+out.transverse+out.nonUniform+out.wallHeat+out.storage+out.radiated)
        +out.pressureCredit;
    return out;
}
} // namespace

Ledger evaluate(const Inputs& inputs) {
    if(inputs.relativistic) return relativistic(inputs);
    if(inputs.radiated!=0||inputs.radiatedMomentum!=0)
        throw std::runtime_error("Ledger: massless products need relativistic elements");
    Ledger out;
    double axialKinetic=0;
    for(const Element& e:inputs.elements) {
        out.scalarMomentumFlow+=e.massFlow*std::hypot(e.axialVelocity,e.transverseSpeed);
        out.massFlow+=e.massFlow;
        out.momentumFlow+=e.massFlow*e.axialVelocity;
        out.pressureForce+=e.pressureForce;
        out.unmixed+=e.massFlow*e.unmixedEnthalpy;
        out.bound+=e.massFlow*e.boundEnthalpy;
        out.thermal+=e.massFlow*e.thermalEnthalpy;
        out.transverse+=0.5*e.massFlow*e.transverseSpeed*e.transverseSpeed;
        axialKinetic+=0.5*e.massFlow*e.axialVelocity*e.axialVelocity;
    }
    if(!(out.massFlow>0)) throw std::runtime_error("Ledger: the efflux carries no mass");
    out.thrust=out.momentumFlow+out.pressureForce;
    out.exhaustSpeed=out.thrust/out.massFlow;
    out.specificImpulse=out.exhaustSpeed/kStandardGravity;
    out.availablePower=inputs.availablePower;
    out.limitSpeed=inputs.availablePower>0?std::sqrt(2*inputs.availablePower/out.massFlow):0;
    out.jetPower=0.5*out.thrust*out.thrust/out.massFlow;
    const double momentumPower=0.5*out.momentumFlow*out.momentumFlow/out.massFlow;
    out.nonUniform=axialKinetic-momentumPower;
    out.kineticPower=axialKinetic+out.transverse;
    out.pressureCredit=out.jetPower-momentumPower;
    out.wallHeat=inputs.wallHeat;
    out.storage=inputs.storage;
    out.efficiency=inputs.availablePower>0?out.jetPower/inputs.availablePower:0;
    out.residual=inputs.availablePower-out.jetPower
        -(out.unmixed+out.bound+out.thermal+out.transverse+out.nonUniform+out.wallHeat+out.storage)+out.pressureCredit;
    out.thrustRatio=out.limitSpeed>0?out.thrust/(out.massFlow*out.limitSpeed):0;
    out.axialFraction=out.scalarMomentumFlow>0?out.momentumFlow/out.scalarMomentumFlow:0;
    return out;
}

std::string table(const Ledger& l) {
    char line[160];
    std::string out;
    const double scale=l.availablePower>0?l.availablePower:1;
    auto row=[&](const char* name,double watts) {
        std::snprintf(line,sizeof line,"  %-16s %14.6e W  %9.5f %%\n",name,watts,100*watts/scale);
        out+=line;
    };
    std::snprintf(line,sizeof line,"ledger: mdot %.6e kg/s  F_vac %.6e N  c %.3f m/s  Isp %.3f s  c_max %.3f m/s\n",
                  l.massFlow,l.thrust,l.exhaustSpeed,l.specificImpulse,l.limitSpeed);
    out+=line;
    row("available",l.availablePower);
    row("jet (eta)",l.jetPower);
    row("unmixed",l.unmixed);
    row("bound",l.bound);
    row("thermal",l.thermal);
    row("transverse",l.transverse);
    row("non-uniform",l.nonUniform);
    row("wall heat",l.wallHeat);
    row("storage",l.storage);
    row("pressure credit",-l.pressureCredit);
    row("residual",l.residual);
    if(l.relativistic) {
        row("radiated",l.radiated);
        std::snprintf(line,sizeof line,"  relativistic: thrust ratio %.6f  axial fraction %.6f  sum dm|u| %.6e N\n",
                      l.thrustRatio,l.axialFraction,l.scalarMomentumFlow);
        out+=line;
    }
    return out;
}

double Contribution::fall() const { return std::fmax(0.0,std::fmax(-first,-second)); }
double Contribution::rise() const { return std::fmax(0.0,std::fmax(first,second)); }
double Band::lower() const { double sum=0;for(const auto& c:contributions) sum+=c.fall();return central-sum; }
double Band::upper() const { double sum=0;for(const auto& c:contributions) sum+=c.rise();return central+sum; }
double Band::quadratureBelow() const { double sum=0;for(const auto& c:contributions) sum+=c.fall()*c.fall();return std::sqrt(sum); }
double Band::quadratureAbove() const { double sum=0;for(const auto& c:contributions) sum+=c.rise()*c.rise();return std::sqrt(sum); }
double Band::below(Source source) const {
    double sum=0;
    for(const auto& c:contributions) if(c.source==source) sum+=c.fall();
    return sum;
}
double Band::above(Source source) const {
    double sum=0;
    for(const auto& c:contributions) if(c.source==source) sum+=c.rise();
    return sum;
}

double zeroEnthalpy(const Medium& medium,const double* y) {
    // e = h - R T, so the two share their limit as T -> 0.
    return medium.energyFloor(y);
}

namespace {
// Atoms of H and of O in a species named as a formula of H and O alone (H2, OH, H2O2, ...); false for any other.
bool atomsHO(const std::string& name,double& h,double& o) {
    h=o=0;
    for(std::size_t i=0;i<name.size();) {
        const char c=name[i++];
        if(c!='H'&&c!='O') return false;
        if(i<name.size()&&std::isalpha(static_cast<unsigned char>(name[i]))&&std::islower(static_cast<unsigned char>(name[i])))
            return false;  // He, Os, ...
        double count=0;
        bool digits=false;
        while(i<name.size()&&std::isdigit(static_cast<unsigned char>(name[i]))) { count=10*count+(name[i++]-'0');digits=true; }
        (c=='H'?h:o)+=digits?count:1;
    }
    return h+o>0;
}
} // namespace

std::vector<double> deadStateHO(const Medium& medium,const double* y) {
    const auto& species=medium.species();
    const std::size_t n=species.size();
    std::vector<double> dead(n,0.0);
    std::size_t h2=n,o2=n,h2o=n;
    double molesH=0,molesO=0;  // kmol of atoms per kg of mixture
    for(std::size_t k=0;k<n;++k) {
        if(species[k].name=="H2") h2=k;
        else if(species[k].name=="O2") o2=k;
        else if(species[k].name=="H2O") h2o=k;
        double h,o;
        if(atomsHO(species[k].name,h,o)) {
            molesH+=y[k]*h/species[k].molarMass;
            molesO+=y[k]*o/species[k].molarMass;
        } else dead[k]=y[k];
    }
    if(molesH==0&&molesO==0) return dead;
    const double water=std::fmin(molesO,0.5*molesH);
    const double hydrogen=0.5*(molesH-2*water),oxygen=0.5*(molesO-water);
    if((water>0&&h2o==n)||(hydrogen>0&&h2==n)||(oxygen>0&&o2==n))
        throw std::runtime_error("Ledger: the H/O dead state needs H2, O2 and H2O in the medium");
    if(water>0) dead[h2o]=water*species[h2o].molarMass;
    if(hydrogen>0) dead[h2]=hydrogen*species[h2].molarMass;
    if(oxygen>0) dead[o2]=oxygen*species[o2].molarMass;
    return dead;
}

Inputs ofChamber(const Flow& flow,const Measurements& mean,double storage,bool atFace) {
    const Definition& definition=flow.definition();
    const Medium& medium=flow.medium();
    const Mesh& mesh=flow.mesh();
    const std::size_t n=medium.size();
    // The supply: its total enthalpy flow and its elements taken together.
    double supplied=0,power=flow.igniterPower();
    std::vector<double> mixed(n,0.0);
    for(const Supply& s:definition.supplies) {
        const double m=s.massFlow*s.opening(flow.time());
        if(!(m>0)) continue;
        supplied+=m;
        power+=m*medium.enthalpy(s.totalTemperature,s.composition.data());
        for(std::size_t k=0;k<n;++k) mixed[k]+=m*s.composition[k];
    }
    if(!(supplied>0)) throw std::runtime_error("Ledger: no supply is open");
    for(double& v:mixed) v/=supplied;
    const std::vector<double> deadIn=deadStateHO(medium,mixed.data());
    const double hDeadIn=zeroEnthalpy(medium,deadIn.data());
    Inputs out;
    out.availablePower=power-supplied*hDeadIn;
    out.wallHeat=-mean.wallHeatFlow;
    out.storage=storage;
    const int i=mesh.nz-1;
    for(int j=0;j<mesh.nr;++j) {
        const std::size_t cell=mesh.index(i,j);
        Primitive w=flow.cellPrimitive(cell);
        std::vector<double> y=flow.massFractions(cell);
        double t=flow.temperature(cell);
        if(atFace&&i>0) {
            const std::size_t inner=mesh.index(i-1,j);
            const Primitive v=flow.cellPrimitive(inner);
            const std::vector<double> yInner=flow.massFractions(inner);
            auto face=[](double last,double before) { return 1.5*last-0.5*before; };
            w.rho=face(w.rho,v.rho);w.uz=face(w.uz,v.uz);w.ur=face(w.ur,v.ur);w.p=face(w.p,v.p);
            t=face(t,flow.temperature(inner));
            double sum=0;
            for(std::size_t k=0;k<n;++k) { y[k]=std::fmax(0.0,face(y[k],yInner[k]));sum+=y[k]; }
            for(double& v2:y) v2/=sum;
        }
        const double area=mesh.axialArea(mesh.nz,j);
        const std::vector<double> dead=deadStateHO(medium,y.data());
        const double h0=zeroEnthalpy(medium,y.data()),hDead=zeroEnthalpy(medium,dead.data());
        Element e;
        e.massFlow=w.rho*w.uz*area;
        e.axialVelocity=w.uz;
        e.transverseSpeed=std::fabs(w.ur);
        e.pressureForce=w.p*area;
        e.unmixedEnthalpy=hDead-hDeadIn;
        e.boundEnthalpy=h0-hDead;
        e.thermalEnthalpy=medium.enthalpy(t,y.data())-h0;
        out.elements.push_back(e);
    }
    return out;
}
} // namespace crucible::ledger
