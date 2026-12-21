#include "core/ledger.hpp"
#include "core/flow.hpp"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace crucible::ledger {
namespace {
constexpr double kLight=299792458.0;
} // namespace

// The element sums (evaluate's loop): each line below is formed from these alone (docs/evidence/PULSE.md, section 1).
Sums sums(const std::vector<Element>& elements,bool relativistic) {
    Sums s;
    if(relativistic) {
        // Kinetic energy per rest mass u^2 / (gamma + 1), formed without cancellation at low speed (LEDGER.md,
        // Relativistic elements).
        constexpr double c2=kLight*kLight;
        for(const Element& e:elements) {
            const double uz=e.axialVelocity,ut=e.transverseSpeed,u2=uz*uz+ut*ut;
            const double g=std::sqrt(1+u2/c2),gz=std::sqrt(1+uz*uz/c2);
            s.mass+=e.massFlow;
            s.momentum+=e.massFlow*uz;
            s.pressure+=e.pressureForce;
            s.unmixed+=e.massFlow*e.unmixedEnthalpy;
            s.bound+=e.massFlow*e.boundEnthalpy;
            s.thermal+=e.massFlow*e.thermalEnthalpy;
            s.transverse+=e.massFlow*ut*ut/(g+gz);
            s.axialKinetic+=e.massFlow*uz*uz/(gz+1);
            s.scalarMomentum+=e.massFlow*std::sqrt(u2);
        }
        return s;
    }
    for(const Element& e:elements) {
        s.scalarMomentum+=e.massFlow*std::hypot(e.axialVelocity,e.transverseSpeed);
        s.mass+=e.massFlow;
        s.momentum+=e.massFlow*e.axialVelocity;
        s.pressure+=e.pressureForce;
        s.unmixed+=e.massFlow*e.unmixedEnthalpy;
        s.bound+=e.massFlow*e.boundEnthalpy;
        s.thermal+=e.massFlow*e.thermalEnthalpy;
        s.turbulent+=e.massFlow*e.turbulentEnthalpy;
        s.liquid+=e.massFlow*e.liquidEnthalpy;
        s.transverse+=0.5*e.massFlow*e.transverseSpeed*e.transverseSpeed;
        s.axialKinetic+=0.5*e.massFlow*e.axialVelocity*e.axialVelocity;
    }
    return s;
}

Ledger fromSums(const Sums& s,const Inputs& inputs) {
    Ledger out;
    out.massFlow=s.mass;
    out.momentumFlow=s.momentum;
    out.pressureForce=s.pressure;
    out.unmixed=s.unmixed;
    out.bound=s.bound;
    out.thermal=s.thermal;
    out.turbulent=s.turbulent;
    out.liquid=s.liquid;
    out.transverse=s.transverse;
    out.scalarMomentumFlow=s.scalarMomentum;
    const double axialKinetic=s.axialKinetic;
    if(!(out.massFlow>0)) throw std::runtime_error("Ledger: the efflux carries no mass");
    if(inputs.relativistic) {
        constexpr double c2=kLight*kLight;
        out.relativistic=true;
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
    if(inputs.radiated!=0||inputs.radiatedMomentum!=0)
        throw std::runtime_error("Ledger: massless products need relativistic elements");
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
    // The turbulent line (check L4c), subtracted apart so that a ledger without it keeps its residual bit for bit.
    if(out.turbulent!=0) out.residual-=out.turbulent;
    // The liquid line (EVALUATION.md), likewise apart.
    if(out.liquid!=0) out.residual-=out.liquid;
    out.thrustRatio=out.limitSpeed>0?out.thrust/(out.massFlow*out.limitSpeed):0;
    out.axialFraction=out.scalarMomentumFlow>0?out.momentumFlow/out.scalarMomentumFlow:0;
    return out;
}

Ledger evaluate(const Inputs& inputs) {
    if(!inputs.relativistic&&(inputs.radiated!=0||inputs.radiatedMomentum!=0))
        throw std::runtime_error("Ledger: massless products need relativistic elements");
    return fromSums(sums(inputs.elements,inputs.relativistic),inputs);
}

void PulseAccumulator::add(const Inputs& rates,double dt,double coilPower) {
    if(steps_>0&&rates.relativistic!=relativistic_) throw std::runtime_error("PulseAccumulator: relativistic and not, mixed");
    relativistic_=rates.relativistic;
    const Sums s=sums(rates.elements,rates.relativistic);
    totals_.mass+=s.mass*dt;
    totals_.momentum+=s.momentum*dt;
    totals_.pressure+=s.pressure*dt;
    totals_.unmixed+=s.unmixed*dt;
    totals_.bound+=s.bound*dt;
    totals_.thermal+=s.thermal*dt;
    totals_.transverse+=s.transverse*dt;
    totals_.axialKinetic+=s.axialKinetic*dt;
    totals_.scalarMomentum+=s.scalarMomentum*dt;
    wallHeat_+=rates.wallHeat*dt;
    radiated_+=rates.radiated*dt;
    radiatedImpulse_+=rates.radiatedMomentum*dt;
    if(coilPower>0) coilIn_+=coilPower*dt;
    else coilOut_-=coilPower*dt;
    duration_+=dt;
    ++steps_;
}

PulseAccumulator::Result PulseAccumulator::result(double pulseEnergy,double storage,double frozenBound,double backgroundGain) const {
    Inputs in;
    in.relativistic=relativistic_;
    in.availablePower=pulseEnergy+coilIn_-coilOut_;
    in.wallHeat=wallHeat_;
    in.storage=storage;
    in.radiated=radiated_;
    in.radiatedMomentum=radiatedImpulse_;
    Sums s=totals_;
    s.bound+=frozenBound;
    Result out;
    out.ledger=fromSums(s,in);
    out.pulseEnergy=pulseEnergy;
    out.coilIn=coilIn_;
    out.coilOut=coilOut_;
    out.duration=duration_;
    out.coupling=pulseEnergy>0?out.ledger.jetPower/pulseEnergy:0;
    // MHD.md section 29: the energy handed to a declared background, its own line, out of the residual.
    if(backgroundGain!=0) { out.backgroundGain=backgroundGain;out.ledger.residual-=backgroundGain; }
    return out;
}

Pulse::State Pulse::initialState(const Mesh& mesh,int subdivisions) const {
    if(!(mass>0)||!(radius>0)||subdivisions<1) throw std::runtime_error("Pulse: mass, radius and subdivisions must be positive");
    if(!(gas.gamma>1)) throw std::runtime_error("Pulse: the calorically perfect gas needs gamma > 1");
    const std::size_t cells=mesh.cells.size();
    const int n=subdivisions;
    // Per cell: the volume inside the sphere, and its integrals of (z - z0) / a, r / a and s^2 / a^2 over that volume.
    std::vector<double> inside(cells,0.0),pz(cells,0.0),pr(cells,0.0);
    for(int i=0;i<mesh.nz;++i) {
        for(int j=0;j<mesh.nr;++j) {
            const std::size_t q=mesh.index(i,j);
            double total=0,in=0,az=0,ar=0;
            for(int a=0;a<n;++a) {
                const double z=(i+(a+0.5)/n)*mesh.dz;
                const double wall=mesh.wallRadiusAt(i,z);
                const double lo=mesh.fraction[j]*wall,hi=mesh.fraction[j+1]*wall;
                for(int b=0;b<n;++b) {
                    const double r=lo+(b+0.5)*(hi-lo)/n,w=r*(hi-lo);  // ring area weight, a common factor dropped
                    total+=w;
                    const double dz=z-centre;
                    if(dz*dz+r*r<=radius*radius) { in+=w;az+=w*dz/radius;ar+=w*r/radius; }
                }
            }
            const double volume=mesh.cells[q].volume;
            if(total>0) { inside[q]=volume*in/total;pz[q]=volume*az/total;pr[q]=volume*ar/total; }
        }
    }
    double pulseVolume=0;
    for(double v:inside) pulseVolume+=v;
    if(!(pulseVolume>0)) throw std::runtime_error("Pulse: the sphere holds no cell centre's sub-cells; refine the mesh or subdivisions");
    const double rhoPulse=mass/pulseVolume;
    State out;
    out.cells.resize(cells);
    out.swirl.assign(cells,0.0);
    out.toroidal.assign(cells,0.0);
    out.massFractions.assign(2*cells,0.0);
    // Directed energy per U^2: sum over cells of (rho_p P)^2 / (2 rho V), the cell taking the mixture's momentum.
    double perU2=0;
    std::vector<double> density(cells);
    for(std::size_t q=0;q<cells;++q) {
        const double volume=mesh.cells[q].volume;
        density[q]=(rhoPulse*inside[q]+backgroundDensity*(volume-inside[q]))/volume;
        const double mz=rhoPulse*pz[q],mr=rhoPulse*pr[q];  // momentum per U [kg]
        perU2+=0.5*(mz*mz+mr*mr)/(density[q]*volume);
        out.pulseMass+=rhoPulse*inside[q];
        out.backgroundMass+=backgroundDensity*(volume-inside[q]);
    }
    const double u=perU2>0?std::sqrt(directed/perU2):0;
    out.expansionSpeed=u;
    const double pulsePressure=backgroundPressure+(gas.gamma-1)*thermal/pulseVolume;
    for(std::size_t q=0;q<cells;++q) {
        const double volume=mesh.cells[q].volume,f=inside[q]/volume;
        Primitive& w=out.cells[q];
        w.rho=density[q];
        w.uz=rhoPulse*pz[q]*u/(density[q]*volume);
        w.ur=rhoPulse*pr[q]*u/(density[q]*volume);
        w.p=f*pulsePressure+(1-f)*backgroundPressure;
        const double pulseShare=rhoPulse*inside[q]/(density[q]*volume);
        out.massFractions[2*q]=pulseShare;
        out.massFractions[2*q+1]=1-pulseShare;
        out.directedEnergy+=0.5*w.rho*volume*(w.uz*w.uz+w.ur*w.ur);
        out.thermalEnergy+=(w.p-backgroundPressure)*volume/(gas.gamma-1);
        out.axialMomentum+=w.rho*volume*w.uz;
        out.backgroundEnergy+=backgroundPressure*volume/(gas.gamma-1);
    }
    return out;
}

double totalEnergyFlow(const Inputs& inputs) {
    if(inputs.relativistic) throw std::runtime_error("Ledger: totalEnergyFlow is not for relativistic elements");
    double sum=0;
    for(const Element& e:inputs.elements)
        sum+=e.massFlow*(inputs.enthalpyZero+e.unmixedEnthalpy+e.boundEnthalpy+e.thermalEnthalpy+e.turbulentEnthalpy
                         +e.liquidEnthalpy+0.5*(e.axialVelocity*e.axialVelocity+e.transverseSpeed*e.transverseSpeed));
    return sum;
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
    if(l.turbulent!=0) row("turbulent",l.turbulent);
    if(l.liquid!=0) row("liquid",l.liquid);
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
    out.enthalpyZero=hDeadIn;
    out.wallHeat=-mean.wallHeatFlow;
    out.storage=storage;
    const int i=mesh.nz-1;
    for(int j=0;j<mesh.nr;++j) {
        const std::size_t cell=mesh.index(i,j);
        Primitive w=flow.cellPrimitive(cell);
        std::vector<double> y=flow.massFractions(cell);
        double t=flow.temperature(cell);
        // rho k (Flow::turbulence holds rho k and rho omega per cell with turbulence on, else nothing).
        const std::vector<double>& turbulence=flow.turbulence();
        const bool turbulent=turbulence.size()==2*mesh.cells.size();
        double rhoK=turbulent?turbulence[2*cell]:0.0;
        if(atFace&&i>0) {
            const std::size_t inner=mesh.index(i-1,j);
            const Primitive v=flow.cellPrimitive(inner);
            const std::vector<double> yInner=flow.massFractions(inner);
            auto face=[](double last,double before) { return 1.5*last-0.5*before; };
            w.rho=face(w.rho,v.rho);w.uz=face(w.uz,v.uz);w.ur=face(w.ur,v.ur);w.p=face(w.p,v.p);
            t=face(t,flow.temperature(inner));
            if(turbulent) rhoK=std::fmax(0.0,face(rhoK,turbulence[2*inner]));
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
        e.turbulentEnthalpy=w.rho>0?5.0/3*rhoK/w.rho:0.0;
        out.elements.push_back(e);
    }
    return out;
}
} // namespace crucible::ledger
