// The first pulsed case (MHD.md section 18): a driver, not a check and not a claim. A declared synthetic pulse
// (ledger::Pulse, PULSE.md: a uniform sphere with thermal, directed and ionization energies, in a declared background)
// expands in a straight duct inside the diverging field of one current loop from core/coil, behind the pulse and
// outside the wall. The MHD step carries the pulse and the background as two species of one gas (a tracer), with a
// constant magnetic diffusivity (a stated scan parameter), a conducting wall and transmissive ends. Every step's exit
// elements and the coil's power go to ledger::PulseAccumulator three times: the mixture, the pulse's share and the
// background's (the plume fraction, MHD.md sections 21 and 22, checks PF1 to PF3). The pulse ledger is formed from the
// pulse's share against the pulse's energy and printed at the end with the applicability report (section 23).
// Usage: crucible_mhd_pulse [steps] [nz] [nr] [background density kg/m^3] [background pressure Pa] [coil centre field T] [dual 0/1, default 1]
#include "core/coil.hpp"
#include "core/ledger.hpp"
#include "core/mhd.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

using namespace crucible;

int main(int argc,char** argv) {
    std::setvbuf(stdout,nullptr,_IONBF,0);
    const int steps=argc>1?std::atoi(argv[1]):4000,nz=argc>2?std::atoi(argv[2]):80,nr=argc>3?std::atoi(argv[3]):20;
    const double rhoBackground=argc>4?std::atof(argv[4]):1e-6,pBackground=argc>5?std::atof(argv[5]):1,coilField=argc>6?std::atof(argv[6]):0.1;
    const bool dual=argc>7?std::atoi(argv[7])!=0:true;  // MHD.md section 24: on by default in this driver
    // MHD.md section 29: the back closed by a declared conducting end plate at z = 0 (default); 0 opens it as before.
    const bool closed=argc>8?std::atoi(argv[8])!=0:true;
    // Inputs (stated, synthetic): one gas of ion-electron pairs of hydrogen, gamma 5/3, R = R_u / 0.504.
    const Gas gas{5.0/3,Medium::universalGasConstant/0.504};
    Definition d;d.nz=nz;d.nr=nr;d.length=0.4;d.inletRadius=0.1;d.experiment=Case::UniformDuct;d.backPressure=1e-3;
    for(const char* name:{"pulse","background"}) {
        Species s{name,0.504,1000,{},{}};s.low[0]=s.high[0]=gas.gamma/(gas.gamma-1);d.species.push_back(s);
    }
    d.composition={0.0,1.0};
    ledger::Pulse pulse;
    pulse.mass=1e-6;pulse.radius=0.02;pulse.centre=0.1;pulse.thermal=10;pulse.directed=30;pulse.ionization=5;pulse.gas=gas;
    pulse.backgroundDensity=rhoBackground;pulse.backgroundPressure=pBackground;
    // One loop of radius 0.15 m at z = 0.05 m (outside the wall, behind the pulse), 0.1 T at its centre.
    field::Coils coil;const double loopRadius=0.15,centre=coilField;
    coil.addLoop(loopRadius,0.05,2*loopRadius*centre/field::kMu0);
    MhdDefinition md;md.gas=d;md.applied=appliedField(coil);
    md.resistivity=Resistivity::Constant;md.magneticDiffusivity=10;md.dualEnergy=dual;md.closedUpstream=closed;
    Mhd m(md);
    const auto state=pulse.initialState(m.mesh());
    m.setInitialState(state.cells,state.swirl,state.toroidal,{},state.massFractions);
    m.refreshCells();
    std::printf("pulse (%s): mass %.4e kg on the mesh, U %.4e m/s, directed %.4e J, thermal %.4e J, axial momentum %.3e N s; "
                "background mass %.4e kg, energy %.4e J; coil %.1f A at z 0.05 m\n",pulse.label.c_str(),state.pulseMass,
                state.expansionSpeed,state.directedEnergy,state.thermalEnergy,state.axialMomentum,state.backgroundMass,
                state.backgroundEnergy,2*loopRadius*centre/field::kMu0);
    const auto& mesh=m.mesh();
    const auto content=[&]{ m.refreshCells();return m.measurements().energy+m.field().interactionEnergy; };
    // The pulse's share of the energy inside (MHD.md section 22): the sum of Y_p E V, a convention in mixed cells.
    const auto pulseContent=[&]{
        double e=0;
        for(std::size_t q=0;q<mesh.cells.size();++q) {
            const double* y=m.partialDensities().data()+2*q;e+=y[0]/(y[0]+y[1])*m.state()[q][3]*mesh.cells[q].volume;
        }
        return e;
    };
    const auto totalContent=[&]{
        double e=0;for(std::size_t q=0;q<mesh.cells.size();++q) e+=m.state()[q][3]*mesh.cells[q].volume;return e;
    };
    const double start=content(),pulseStart=pulseContent(),backgroundStart=totalContent()-pulseStart,w0=m.field().interactionEnergy;
    double w=w0,expelledPulse=0,expelledBackground=0,pf1=0,upstreamPulse=0,upstreamMass=0,upstreamEnergy=0,upstreamPulseEnergy=0,plateFlow=0;
    ledger::PulseAccumulator accumulator,pulseShare,backgroundShare;
    std::printf("background %.3e kg/m^3 at %.3e Pa; coil centre field %.3e T; dual energy %s\n",rhoBackground,pBackground,coilField,dual?"on":"off");
    // PF1: the pulse's and the background's element sums add to the mixture's.
    const auto split=[](const ledger::Sums& a,const ledger::Sums& b,const ledger::Sums& c) {
        double worst=0;
        const auto one=[&](double x,double y,double z){ if(z!=0) worst=std::max(worst,std::abs(x+y-z)/std::abs(z)); };
        one(a.mass,b.mass,c.mass);one(a.momentum,b.momentum,c.momentum);one(a.pressure,b.pressure,c.pressure);
        one(a.bound,b.bound,c.bound);one(a.thermal,b.thermal,c.thermal);one(a.transverse,b.transverse,c.transverse);
        one(a.axialKinetic,b.axialKinetic,c.axialKinetic);
        return worst;
    };
    for(int k=1;k<=steps;++k) {
        double dt=0;
        try { dt=m.step(); }
        catch(const std::exception& x) {
            const auto s=m.measurements();
            std::printf("STOPPED at step %d, t %.4e s: %s (rejected %llu); the pulse ledger below is up to here\n",k,m.time(),x.what(),
                        static_cast<unsigned long long>(s.rejectedSteps));
            break;
        }
        m.refreshCells();
        if(closed) plateFlow=std::max(plateFlow,std::abs(m.measurements().inletMassFlow));
        const double w1=m.field().interactionEnergy;
        const double coilPower=(w1-w)/dt;w=w1;  // MHD.md section 15, item 4: dW/dt, the domain's share
        const auto mixture=m.ledgerInputs(0.0),own=m.ledgerInputs(0.0,0),rest=m.ledgerInputs(0.0,1);
        accumulator.add(mixture,dt,coilPower);pulseShare.add(own,dt,coilPower);backgroundShare.add(rest,dt,0.0);
        pf1=std::max(pf1,split(ledger::sums(own.elements,false),ledger::sums(rest.elements,false),ledger::sums(mixture.elements,false)));
        // The tracer's efflux from the exit column's cells (as the elements are taken).
        for(int j=0;j<mesh.nr;++j) {
            const auto q=mesh.index(mesh.nz-1,j);const auto c=m.cell(q);const double a=mesh.axialArea(mesh.nz,j);
            const double* partial=m.partialDensities().data()+2*q;
            expelledPulse+=partial[0]*c.uz*a*dt;expelledBackground+=partial[1]*c.uz*a*dt;
        }
        // Print only (MHD.md section 26): what crosses the upstream end z = 0, from the first column's cell values (the
        // elements' rule), mass and the gas energy flow (E + p) u_z; positive outward (u_z < 0).
        for(int j=0;j<mesh.nr;++j) {
            const auto q=mesh.index(0,j);const auto c=m.cell(q);const double a=mesh.axialArea(0,j);
            const double* partial=m.partialDensities().data()+2*q;const double yp=partial[0]/(partial[0]+partial[1]);
            const double flow=-(m.state()[q][3]+c.p)*c.uz*a*dt;
            upstreamPulse-=partial[0]*c.uz*a*dt;upstreamMass-=c.rho*c.uz*a*dt;upstreamEnergy+=flow;upstreamPulseEnergy+=yp*flow;
        }
        if(k%(steps/4>0?steps/4:1)==0 || k==steps) {
            const auto s=m.measurements();const auto f=m.field();
            std::printf("t %.4e s, steps %llu, rejected %llu, fallbacks %llu; budgets mass %.2e energy %.2e momentum %.2e; div B %.2e; "
                        "coil (body) %.4e N, coil force %.4e N, W %.4e J; expelled pulse %.4e kg, background %.4e kg; |b1| %.3e T, min beta %.3e\n",
                        s.time,static_cast<unsigned long long>(s.steps),static_cast<unsigned long long>(s.rejectedSteps),
                        static_cast<unsigned long long>(f.fallbacks),s.massBalanceError,s.energyBalanceError,s.momentumBalanceError,
                        f.maxDivergence,s.bodyAxialForce,f.coilForce,f.interactionEnergy,expelledPulse,expelledBackground,f.maxInduced,f.minBeta);
        }
    }
    const double storage=content()-start,w1=m.field().interactionEnergy,pulseStorage=pulseContent()-pulseStart+(w1-w0);
    {const auto s=m.measurements();const auto f=m.field();
     std::printf("end t %.4e s, steps %llu; budgets mass %.2e energy %.2e momentum %.2e; div B %.2e; storage %.4e J; expelled pulse %.4e kg, background %.4e kg; |b1| %.3e T, min beta %.3e\n",
                 s.time,static_cast<unsigned long long>(s.steps),s.massBalanceError,s.energyBalanceError,s.momentumBalanceError,f.maxDivergence,
                 storage,expelledPulse,expelledBackground,f.maxInduced,f.minBeta);
     std::printf("dual energy: sync %.4e J, cells on rho s at the end %llu\n",f.syncEnergy,static_cast<unsigned long long>(f.entropyCells));}
    const std::string applicability=Mhd::applicabilityReport(m.applicability(0));
    if(!(accumulator.totals().mass>0)) { std::printf("pulse ledger: no efflux yet in this window (nothing to form it from)\n%s\n",applicability.c_str());return 0; }
    // PF1 over the window, PF2 the tracer's mass out, PF3 the coil's lines telescope (MHD.md section 22).
    pf1=std::max(pf1,split(pulseShare.totals(),backgroundShare.totals(),accumulator.totals()));
    std::printf("%s PF1 the pulse and background sums add to the mixture's, worst over steps and window: %.3e (bar 1e-12)\n",pf1<=1e-12?"PASS":"FAIL",pf1);
    if(pulseShare.totals().mass>0) {
        const double pf2=std::abs(pulseShare.totals().mass-expelledPulse)/expelledPulse;
        std::printf("%s PF2 the pulse accumulator's mass %.6e kg against the tracer's %.6e kg: %.3e (bar 1e-12)\n",pf2<=1e-12?"PASS":"FAIL",
                    pulseShare.totals().mass,expelledPulse,pf2);
    } else std::printf("PF2 not formed: no pulse mass out yet\n");
    const auto r=accumulator.result(pulse.energy(),storage,pulse.frozenIonization(expelledPulse));
    {const double pf3=std::abs((r.coilIn-r.coilOut)-(w1-w0))/(r.coilIn+r.coilOut+std::abs(w0));
     std::printf("%s PF3 coil in - out %.6e J against W's change %.6e J: %.3e (bar 1e-12)\n",pf3<=1e-12?"PASS":"FAIL",r.coilIn-r.coilOut,w1-w0,pf3);}
    std::printf("mixture ledger over %.4e s (every element's whole mass, background included, against the pulse's energy; for comparison only):\n"
                "  pulse energy %.4e J, coil in %.4e J, out %.4e J, coupling %.4e\n%s\n",
                r.duration,r.pulseEnergy,r.coilIn,r.coilOut,r.coupling,ledger::table(r.ledger).c_str());
    if(pulseShare.totals().mass>0) {
        const auto p=pulseShare.result(pulse.energy(),pulseStorage,pulse.frozenIonization(pulseShare.totals().mass));
        std::printf("pulse ledger (the pulse's share of each element, MHD.md section 22; storage = the pulse's share of E plus W's change, %.4e J; "
                    "a short window, not a result):\n  impulse %.4e N s, expelled pulse mass %.4e kg (%.4g of M), available energy %.4e J "
                    "(pulse %.4e, coil in %.4e, out %.4e), I^2/(2 m E) %.4e, coupling I^2/(2 m E_pulse) %.4e\n%s\n",
                    pulseStorage,p.ledger.thrust,p.ledger.massFlow,p.ledger.massFlow/pulse.mass,p.ledger.availablePower,p.pulseEnergy,p.coilIn,p.coilOut,
                    p.ledger.efficiency,p.coupling,ledger::table(p.ledger).c_str());
    }
    const auto& b=backgroundShare.totals();
    const double backgroundOut=b.thermal+b.bound+b.unmixed+b.axialKinetic+b.transverse;
    std::printf("background's share (beside the pulse's, never added to it): mass %.4e kg, impulse %.4e N s, energy out %.4e J "
                "(thermal %.4e, axial kinetic %.4e, transverse %.4e)\n",b.mass,b.momentum+b.pressure,backgroundOut,b.thermal,b.axialKinetic,b.transverse);
    if(pulseShare.totals().mass>0) {
        // MHD.md section 26: the pulse is supplied at t0, so storage is its energy still inside at t1 (its share of E, the
        // frozen ionization not yet out, W's change); PF4 reports the residual beside the background's energy gain G.
        const double pulseEnd=pulseContent(),backgroundEnd=totalContent()-pulseEnd;
        const double frozenOut=pulse.frozenIonization(pulseShare.totals().mass);
        const double amended=pulseEnd+(pulse.ionization-frozenOut)+(w1-w0);
        const auto p=pulseShare.result(pulse.energy(),amended,frozenOut);
        const double gain=backgroundOut+backgroundEnd-backgroundStart,e=p.ledger.availablePower;
        std::printf("pulse ledger, storage amended (MHD.md section 26): the pulse's share of E at t0 %.4e J (against E_th + E_dir %.4e J), at t1 %.4e J; "
                    "frozen ionization inside %.4e J; storage %.4e J\n%s\n",pulseStart,pulse.thermal+pulse.directed,pulseEnd,pulse.ionization-frozenOut,
                    amended,ledger::table(p.ledger).c_str());
        std::printf("PF4 (reported): residual %.4e J (%.4g of E); the background's energy gain G %.4e J (%.4g of E: out %.4e, its share of E %.4e at t0, %.4e at t1); "
                    "residual less G %.4e J (%.4g of E); the pulse's share at t0 less E_th + E_dir %.4e J\n",p.ledger.residual,p.ledger.residual/e,gain,gain/e,
                    backgroundOut,backgroundStart,backgroundEnd,p.ledger.residual-gain,(p.ledger.residual-gain)/e,pulseStart-(pulse.thermal+pulse.directed));
        std::printf("upstream end z = 0 (print only, cell values, positive outward): mass %.4e kg of which pulse %.4e kg; gas energy (E + p) u_z %.4e J "
                    "of which the pulse's share %.4e J (%.4g of E); residual less G less all the upstream energy (G holds the exit only) %.4e J (%.4g of E)\n",
                    upstreamMass,upstreamPulse,upstreamEnergy,upstreamPulseEnergy,upstreamPulseEnergy/e,p.ledger.residual-gain-upstreamEnergy,
                    (p.ledger.residual-gain-upstreamEnergy)/e);
        if(closed) {
            // MHD.md section 29: the back closed; the background's gain booked as its own line (CE3).
            const auto g=pulseShare.result(pulse.energy(),amended,frozenOut,gain);const auto s=m.measurements();
            std::printf("closed back (a declared conducting plate at z = 0): largest |mass flow| through it over the steps %.3e kg/s; "
                        "its normal stress at the end %.4e N (in the inlet momentum flux line); device thrust at the end %.4e N\n",
                        plateFlow,s.inletMomentumFlux,s.deviceThrust);
            std::printf("pulse ledger, closed back, the background's gain as its own line (MHD.md section 29):\n  impulse %.4e N s, expelled pulse "
                        "mass %.4e kg (%.4g of M), available energy %.4e J (pulse %.4e, coil in %.4e, out %.4e), I^2/(2 m E) %.4e, coupling %.4e\n%s\n"
                        "  background gain    %.6e J  %9.5f %%\n  residual with it   %.6e J  %9.5f %%\n",g.ledger.thrust,g.ledger.massFlow,
                        g.ledger.massFlow/pulse.mass,g.ledger.availablePower,g.pulseEnergy,g.coilIn,g.coilOut,g.ledger.efficiency,g.coupling,
                        ledger::table(g.ledger).c_str(),g.backgroundGain,100*g.backgroundGain/e,g.ledger.residual,100*g.ledger.residual/e);
            const double ce3=std::abs(g.ledger.residual)/e;
            std::printf("%s CE3 |residual| with the background's gain booked, over E: %.3e (bar 5e-2, guessed)\n",ce3<=5e-2?"PASS":"FAIL",ce3);
        }
    }
    std::printf("%s\n",applicability.c_str());
    return 0;
}
