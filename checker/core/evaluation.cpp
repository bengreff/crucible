#include "core/evaluation.hpp"
#include "core/flow.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

// docs/evidence/EVALUATION.md. Written 29 November 2026 on the Mac while backhouse was closed: NOT BUILT, not run.
namespace crucible::evaluation {
namespace {
ledger::Element element(const Ring& g,double hDeadIn,double weight) {
    ledger::Element e;
    e.massFlow=weight*g.massFlow;
    e.axialVelocity=g.axialVelocity;
    e.transverseSpeed=g.transverseSpeed;
    e.pressureForce=weight*g.pressureForce;
    e.unmixedEnthalpy=g.deadEnthalpy-hDeadIn;
    e.boundEnthalpy=g.zeroEnthalpy-g.deadEnthalpy;
    e.thermalEnthalpy=g.enthalpy-g.zeroEnthalpy;
    e.turbulentEnthalpy=g.turbulentEnthalpy;
    return e;
}
// The named empty slots every quantity carries (EVALUATION.md, section 4; the protocol's brackets, section 4).
std::vector<std::pair<ledger::Source,std::string>> emptySlots() {
    using ledger::Source;
    return {{Source::Discretization,"mesh: the finest level halved"},
            {Source::Model,"turbulence"},{Source::Model,"wall functions"},{Source::Model,"chemistry table"},{Source::Model,"spray"},
            {Source::Input,"throat shape"},{Source::Input,"injector face station"},{Source::Input,"exit station"},
            {Source::Input,"hot-gas wall temperature"},{Source::Input,"LOX drop size"},{Source::Input,"injection temperatures"},
            {Source::Input,"supply turbulence"}};
}
} // namespace

const char* sourceName(ledger::Source source) {
    switch(source) {
    case ledger::Source::Discretization: return "discretization";
    case ledger::Source::Settling: return "settling";
    case ledger::Source::Model: return "model";
    case ledger::Source::Input: return "input";
    case ledger::Source::Closure: return "closure";
    }
    return "unknown";
}

std::vector<Ring> exitRings(const Flow& flow,const std::function<bool(std::size_t)>& owned,
                            const std::function<bool(std::size_t)>& inner,bool atFace,int* unextrapolated) {
    const Medium& medium=flow.medium();
    const Mesh& mesh=flow.mesh();
    const std::size_t n=medium.size();
    // rho k and rho omega per cell with turbulence on, else nothing (as ledger::ofChamber).
    const std::vector<double>& turbulence=flow.turbulence();
    const bool turbulent=turbulence.size()==2*mesh.cells.size();
    std::vector<Ring> out;
    const int i=mesh.nz-1;
    for(int j=0;j<mesh.nr;++j) {
        const std::size_t cell=mesh.index(i,j);
        if(!owned(cell)) continue;
        Primitive w=flow.cellPrimitive(cell);
        std::vector<double> y=flow.massFractions(cell);
        double t=flow.temperature(cell);
        double rhoK=turbulent?turbulence[2*cell]:0.0;
        if(atFace&&i>0) {
            const std::size_t before=mesh.index(i-1,j);
            if(inner(before)) {
                const Primitive v=flow.cellPrimitive(before);
                const std::vector<double> yInner=flow.massFractions(before);
                auto face=[](double last,double previous) { return 1.5*last-0.5*previous; };
                w.rho=face(w.rho,v.rho);w.uz=face(w.uz,v.uz);w.ur=face(w.ur,v.ur);w.p=face(w.p,v.p);
                t=face(t,flow.temperature(before));
                if(turbulent) rhoK=std::fmax(0.0,face(rhoK,turbulence[2*before]));
                double sum=0;
                for(std::size_t k=0;k<n;++k) { y[k]=std::fmax(0.0,face(y[k],yInner[k]));sum+=y[k]; }
                for(double& v2:y) v2/=sum;
            } else if(unextrapolated) ++*unextrapolated;
        }
        const double area=mesh.axialArea(mesh.nz,j);
        const std::vector<double> dead=ledger::deadStateHO(medium,y.data());
        Ring r;
        r.massFlow=w.rho*w.uz*area;
        r.axialVelocity=w.uz;
        r.transverseSpeed=std::fabs(w.ur);
        r.pressureForce=w.p*area;
        r.deadEnthalpy=ledger::zeroEnthalpy(medium,dead.data());
        r.zeroEnthalpy=ledger::zeroEnthalpy(medium,y.data());
        r.enthalpy=medium.enthalpy(t,y.data());
        r.turbulentEnthalpy=w.rho>0?5.0/3*rhoK/w.rho:0.0;
        out.push_back(r);
    }
    return out;
}

Totals gasTotals(const Measurements& m) {
    Totals t;
    t.time=m.time;
    t.outletMass=m.integrals.outletMass;
    t.inletEnergy=m.integrals.inletEnergy;
    t.outletEnergy=m.integrals.outletEnergy;
    t.wallHeat=m.integrals.wallHeat;
    t.gasEnergy=m.energy;
    t.igniterEnergy=m.igniterEnergy;
    t.baseIgniterEnergy=m.igniterEnergy;
    t.correctionEnergy=m.correctionEnergy;
    t.clippedTurbulentEnergy=m.clippedTurbulentEnergy;
    t.prescribedTurbulentEnergy=m.prescribedTurbulentEnergy;
    t.exchangedEnergy=m.exchangedEnergy;
    return t;
}

std::vector<GasSupply> gasSupplies(const Flow& flow) {
    std::vector<GasSupply> out;
    for(const Supply& s:flow.definition().supplies) {
        const double m=s.massFlow*s.opening(flow.time());
        if(!(m>0)) continue;
        out.push_back({m,flow.medium().enthalpy(s.totalTemperature,s.composition.data()),s.composition});
    }
    return out;
}

bool settling(const std::vector<double>& series,double central,const Judge& judge,ledger::Contribution& out,Judged* judged) {
    if(!judge||series.size()<2) return false;
    const Judged j=judge(series);
    if(judged) *judged=j;
    if(!std::isfinite(j.se)) return false;
    const double d=j.se*std::fabs(central);
    out=ledger::Contribution{ledger::Source::Settling,"batch means",-d,d};
    return true;
}

Result evaluate(const Totals& start,const std::vector<Record>& window,const Setup& setup) {
    if(window.empty()) throw std::runtime_error("evaluation: the window holds no sample");
    if(!setup.medium) throw std::runtime_error("evaluation: no medium");
    const Medium& medium=*setup.medium;
    const std::size_t n=medium.size();
    const Totals& end=window.back().totals;
    const double span=end.time-start.time;
    if(!(span>0)) throw std::runtime_error("evaluation: the window has no length");
    Result out;
    out.label=setup.label;
    out.judged=setup.judged;
    out.settled=setup.settled;
    out.start=start.time;
    out.end=end.time;
    out.samples=window.size();

    // The power in and the supply's dead state, over the gas supplies and the injected liquid together (ofChamber's
    // arithmetic, in its order, when there is no liquid and no igniter).
    double supplied=0,power=(end.igniterEnergy-start.igniterEnergy)/span;
    std::vector<double> mixed(n,0.0);
    for(const GasSupply& s:setup.supplies) {
        if(!(s.massFlow>0)) continue;
        if(s.composition.size()!=n) throw std::runtime_error("evaluation: a supply's composition is not the medium's");
        supplied+=s.massFlow;
        power+=s.massFlow*s.enthalpy;
        for(std::size_t k=0;k<n;++k) mixed[k]+=s.massFlow*s.composition[k];
    }
    const double liquidIn=(end.injectedMass-start.injectedMass)/span;
    const double liquidInPower=(end.injectedEnergy-start.injectedEnergy)/span;
    const double liquidOut=end.outflowMass-start.outflowMass;
    if((liquidIn>0||liquidOut>0)&&setup.liquidComposition.size()!=n)
        throw std::runtime_error("evaluation: the liquid's composition is not the medium's");
    if(liquidIn>0) {
        supplied+=liquidIn;
        power+=liquidInPower;
        for(std::size_t k=0;k<n;++k) mixed[k]+=liquidIn*setup.liquidComposition[k];
    }
    if(!(supplied>0)) throw std::runtime_error("evaluation: nothing is supplied over the window");
    for(double& v:mixed) v/=supplied;
    const std::vector<double> deadIn=ledger::deadStateHO(medium,mixed.data());
    const double hDeadIn=ledger::zeroEnthalpy(medium,deadIn.data());

    ledger::Inputs& in=out.inputs;
    in.availablePower=power-supplied*hDeadIn;
    in.enthalpyZero=hDeadIn;
    in.wallHeat=-((end.wallHeat-start.wallHeat)/span)+(end.wallLoss-start.wallLoss)/span;
    in.storage=((end.gasEnergy+end.liquidEnergy)-(start.gasEnergy+start.liquidEnergy))/span;

    // The gas: every ring at every sample, weighted by its sample period over the window.
    double before=start.time,bookedThrust=0,meanCstar=0;
    for(const Record& r:window) {
        const double w=(r.totals.time-before)/span;
        before=r.totals.time;
        out.unextrapolated=std::max(out.unextrapolated,r.unextrapolated);
        bookedThrust+=w*r.thrust;
        meanCstar+=w*r.cstar;
        for(const Ring& g:r.rings) {
            in.elements.push_back(element(g,hDeadIn,w));
            out.gasMassFlow+=in.elements.back().massFlow;
        }
    }
    // The liquid leaving the exit: one element (EVALUATION.md, section 2).
    ledger::Element liquid;
    const bool hasLiquid=liquidOut>0;
    if(hasLiquid) {
        liquid.massFlow=liquidOut/span;
        liquid.axialVelocity=(end.outflowMomentum-start.outflowMomentum)/liquidOut;
        liquid.liquidEnthalpy=(end.outflowEnergy-start.outflowEnergy)/liquidOut
                              -0.5*liquid.axialVelocity*liquid.axialVelocity-hDeadIn;
        in.elements.push_back(liquid);
    }
    out.ledger=ledger::evaluate(in);
    if(hasLiquid) {
        const std::vector<double> dead=ledger::deadStateHO(medium,setup.liquidComposition.data());
        out.liquidAsGas=liquid.massFlow*(ledger::zeroEnthalpy(medium,dead.data())-hDeadIn);
        out.liquidRest=out.ledger.liquid-out.liquidAsGas;
    }

    // Beside the ledger, not judged.
    out.liquidMassFlow=hasLiquid?liquid.massFlow:0.0;
    out.bookedOutletMassFlow=(end.outletMass-start.outletMass)/span;
    out.elementThrust=out.ledger.thrust;
    out.bookedThrust=bookedThrust;
    out.efflux=ledger::totalEnergyFlow(in);
    out.bookedEfflux=(end.outletEnergy-start.outletEnergy)/span+(end.outflowEnergy-start.outflowEnergy)/span;
    out.powerIn=power;
    out.bookedPowerIn=(end.inletEnergy-start.inletEnergy)/span+(end.igniterEnergy-start.igniterEnergy)/span+liquidInPower;
    out.correctionPower=(end.correctionEnergy-start.correctionEnergy)/span;
    out.clippedPower=(end.clippedTurbulentEnergy-start.clippedTurbulentEnergy)/span;
    out.prescribedPower=(end.prescribedTurbulentEnergy-start.prescribedTurbulentEnergy)/span;
    out.gasExchangedPower=(end.exchangedEnergy-start.exchangedEnergy)/span;
    out.liquidExchangedPower=(end.liquidExchangedEnergy-start.liquidExchangedEnergy)/span;
    out.igniterPower=(end.igniterEnergy-start.igniterEnergy)/span;
    out.baseIgniterPower=(end.baseIgniterEnergy-start.baseIgniterEnergy)/span;
    // The turbulence correction's energy is a booked source of the gas's budget (check E6), not a supply: in the
    // closure, not in P_av.
    out.bookedClosure=in.availablePower>0
        ?(out.bookedPowerIn+(end.wallHeat-start.wallHeat)/span+out.correctionPower-out.bookedEfflux
          -(end.wallLoss-start.wallLoss)/span-in.storage)/in.availablePower
        :std::nan("");

    // The quantities and their bands (EVALUATION.md, sections 3 and 4).
    std::vector<double> thrust,cstar;
    for(const Record& r:window) thrust.push_back(r.thrust),cstar.push_back(r.cstar);
    auto add=[&](const std::string& name,const std::string& unit,double central,const std::vector<double>& series) {
        Quantity q;
        q.name=name;
        q.unit=unit;
        q.band.central=central;
        q.slots=emptySlots();
        ledger::Contribution c;
        q.settling.se=std::nan("");
        if(settling(series,central,setup.judge,c,&q.settling)) q.band.contributions.push_back(c);
        else q.slots.insert(q.slots.begin(),std::make_pair(ledger::Source::Settling,
                                                           std::string("batch means (not judged: the window is too short for its batches)")));
        out.quantities.push_back(std::move(q));
    };
    const double g0=ledger::kStandardGravity;
    add("F_vac","N",bookedThrust,thrust);
    for(int which=0;which<2;++which) {
        const double flow=which==0?setup.chamberFlow:setup.inletFlow;
        std::vector<double> isp(thrust);
        for(double& v:isp) v/=g0*flow;
        add(which==0?"Isp_vac (chamber flow)":"Isp_vac (engine inlet flow)","s",bookedThrust/(g0*flow),isp);
    }
    add("c*","m/s",meanCstar,cstar);
    // eta's series: each sample's rings with the window's liquid element, power in, wall heat and storage.
    std::vector<double> eta;
    for(const Record& r:window) {
        ledger::Inputs one;
        one.availablePower=in.availablePower;
        one.wallHeat=in.wallHeat;
        one.storage=in.storage;
        one.enthalpyZero=hDeadIn;
        for(const Ring& g:r.rings) one.elements.push_back(element(g,hDeadIn,1.0));
        if(hasLiquid) one.elements.push_back(liquid);
        try {
            eta.push_back(ledger::evaluate(one).efficiency);
        } catch(const std::exception&) {
            eta.push_back(std::nan(""));  // a sample whose efflux carries no mass
        }
    }
    add("eta","1",out.ledger.efficiency,eta);
    // eta's closure: the booked thrust and outflow against the elements'.
    const double outflow=out.bookedOutletMassFlow+out.liquidMassFlow;
    if(outflow>0&&in.availablePower>0) {
        const double booked=0.5*bookedThrust*bookedThrust/outflow/in.availablePower;
        out.quantities.back().band.contributions.push_back(
            ledger::Contribution{ledger::Source::Closure,"booked thrust and outflow",booked-out.ledger.efficiency,0.0});
    }
    return out;
}

ledger::Band protocolBand(const Quantity& quantity,bool settled) {
    ledger::Band b;
    b.central=quantity.band.central;
    for(const ledger::Contribution& c:quantity.band.contributions) {
        const bool kept=c.source==ledger::Source::Discretization||c.source==ledger::Source::Model||c.source==ledger::Source::Input
                        ||(c.source==ledger::Source::Settling&&!settled);
        if(kept) b.contributions.push_back(c);
    }
    return b;
}

std::string report(const Result& r) {
    char line[640];
    std::string out;
    const double scale=r.inputs.availablePower>0?r.inputs.availablePower:1;
    auto rel=[](double a,double b) { return b!=0?a/b-1:std::nan(""); };
    std::snprintf(line,sizeof line,"evaluation over (%.6f, %.6f] ms (%.4f ms), %zu samples, %s, %s [%s]\n",r.start*1e3,r.end*1e3,
                  (r.end-r.start)*1e3,r.samples,r.judged?"the judged window":"NOT the judged window (development)",
                  r.settled?"settled":"NOT settled",r.label.c_str());
    out+=line;
    out+=ledger::table(r.ledger);
    std::snprintf(line,sizeof line,"  eta %.6f (P_jet / P_av, from the elements)\n",r.ledger.efficiency);
    out+=line;
    if(r.liquidMassFlow>0) {
        std::snprintf(line,sizeof line,"  the liquid line's parts: as unmixed gas of its composition %.6e W (%.5f %%), the rest (phase, its "
                      "own heat, its transverse and non-uniform kinetic energy) %.6e W (%.5f %%)\n",
                      r.liquidAsGas,100*r.liquidAsGas/scale,r.liquidRest,100*r.liquidRest/scale);
        out+=line;
    }
    std::snprintf(line,sizeof line,"  beside, not judged: gas mass flow, elements %.9e kg/s against the booked outlet %.9e (%.3e); "
                  "liquid out %.6e kg/s; thrust, elements %.9e N against the booked F_vac %.9e (%.3e)\n",
                  r.gasMassFlow,r.bookedOutletMassFlow,rel(r.gasMassFlow,r.bookedOutletMassFlow),r.liquidMassFlow,r.elementThrust,
                  r.bookedThrust,rel(r.elementThrust,r.bookedThrust));
    out+=line;
    std::snprintf(line,sizeof line,"  beside: total energy flow, elements %.9e W against the booked outlet plus the liquid out %.9e "
                  "(difference over P_av %.3e); power in, the ledger's %.9e W against the booked inlet + igniter + liquid in %.9e "
                  "(%.3e); the booked budget's closure over P_av %.3e; rings at their cell's value, most at one sample %d\n",
                  r.efflux,r.bookedEfflux,(r.efflux-r.bookedEfflux)/scale,r.powerIn,r.bookedPowerIn,(r.powerIn-r.bookedPowerIn)/scale,
                  r.bookedClosure,r.unextrapolated);
    out+=line;
    std::snprintf(line,sizeof line,"  booked sources, mean powers over the window [W]: turbulence correction %.6e (in the closure); clipped rho k "
                  "%.6e, prescribed rho k %.6e (at fixed total energy); exchanged, the gas's %.6e and the liquid's %.6e; igniter, all "
                  "levels %.6e, level 0 %.6e\n",r.correctionPower,r.clippedPower,r.prescribedPower,r.gasExchangedPower,
                  r.liquidExchangedPower,r.igniterPower,r.baseIgniterPower);
    out+=line;
    for(const Quantity& q:r.quantities) {
        const ledger::Band& b=q.band;
        const ledger::Band p=protocolBand(q,r.settled);
        std::snprintf(line,sizeof line,"  %-28s %.7g %s: settling SE %.4f %% (batch %.0f ms%s); ledger band [%.7g, %.7g] (quadrature "
                      "-%.3g +%.3g); protocol band [%.7g, %.7g]; closure -%.3g +%.3g; %zu slots empty\n",
                      q.name.c_str(),b.central,q.unit.c_str(),100*q.settling.se,q.settling.batch*1e3,
                      q.settling.shortBatches?", shorter than 10 tau":"",b.lower(),b.upper(),b.quadratureBelow(),b.quadratureAbove(),
                      p.lower(),p.upper(),b.below(ledger::Source::Closure),b.above(ledger::Source::Closure),q.slots.size());
        out+=line;
    }
    return out;
}

void write(const Result& r,const std::string& path) {
    std::FILE* f=std::fopen(path.c_str(),"w");
    if(!f) throw std::runtime_error("evaluation: cannot write "+path);
    const ledger::Ledger& l=r.ledger;
    const double scale=l.availablePower>0?l.availablePower:1;
    std::fprintf(f,"meta\tformat\tcrucible-evaluation 1\n");
    std::fprintf(f,"meta\tlabel\t%s\n",r.label.c_str());
    std::fprintf(f,"meta\tstart\t%.17g\nmeta\tend\t%.17g\nmeta\tsamples\t%zu\n",r.start,r.end,r.samples);
    std::fprintf(f,"meta\tjudged\t%d\nmeta\tsettled\t%d\n",r.judged?1:0,r.settled?1:0);
    // The lines in the table's order; the pressure credit with the table's sign (it subtracts from the losses).
    const std::pair<const char*,double> lines[]={
        {"available",l.availablePower},{"jet",l.jetPower},{"unmixed",l.unmixed},{"bound",l.bound},{"thermal",l.thermal},
        {"turbulent",l.turbulent},{"liquid",l.liquid},{"transverse",l.transverse},{"non-uniform",l.nonUniform},
        {"wall heat",l.wallHeat},{"storage",l.storage},{"pressure credit",-l.pressureCredit},{"residual",l.residual}};
    for(const auto& [name,watts]:lines) std::fprintf(f,"line\t%s\t%.17g\t%.17g\n",name,watts,watts/scale);
    const std::pair<const char*,double> beside[]={
        {"ledger mass flow",l.massFlow},{"ledger thrust",l.thrust},{"ledger exhaust speed",l.exhaustSpeed},
        {"ledger Isp",l.specificImpulse},{"ledger c_max",l.limitSpeed},{"ledger eta",l.efficiency},
        {"liquid as unmixed gas",r.liquidAsGas},{"liquid rest",r.liquidRest},{"gas mass flow",r.gasMassFlow},
        {"booked outlet mass flow",r.bookedOutletMassFlow},{"liquid mass flow",r.liquidMassFlow},
        {"elements thrust",r.elementThrust},{"booked thrust",r.bookedThrust},{"elements energy flow",r.efflux},
        {"booked energy flow",r.bookedEfflux},{"power in",r.powerIn},{"booked power in",r.bookedPowerIn},
        {"booked closure",r.bookedClosure},{"unextrapolated rings",static_cast<double>(r.unextrapolated)},
        {"correction power",r.correctionPower},{"clipped rho k power",r.clippedPower},{"prescribed rho k power",r.prescribedPower},
        {"gas exchanged power",r.gasExchangedPower},{"liquid exchanged power",r.liquidExchangedPower},
        {"igniter power",r.igniterPower},{"level 0 igniter power",r.baseIgniterPower}};
    for(const auto& [name,value]:beside) std::fprintf(f,"beside\t%s\t%.17g\n",name,value);
    for(const Quantity& q:r.quantities) {
        std::fprintf(f,"quantity\t%s\t%s\t%.17g\n",q.name.c_str(),q.unit.c_str(),q.band.central);
        for(const ledger::Contribution& c:q.band.contributions)
            std::fprintf(f,"contribution\t%s\t%s\t%s\t%.17g\t%.17g\t1\n",q.name.c_str(),sourceName(c.source),c.name.c_str(),c.first,c.second);
        for(const auto& [source,name]:q.slots)
            std::fprintf(f,"contribution\t%s\t%s\t%s\t0\t0\t0\n",q.name.c_str(),sourceName(source),name.c_str());
    }
    if(std::fclose(f)!=0) throw std::runtime_error("evaluation: cannot write "+path);
}
} // namespace crucible::evaluation
