// The first pulsed case (MHD.md section 18): a driver, not a check and not a claim. A declared synthetic pulse
// (ledger::Pulse, PULSE.md: a uniform sphere with thermal, directed and ionization energies, in a declared background)
// expands in a straight duct inside the diverging field of one current loop from core/coil, behind the pulse and
// outside the wall. The MHD step carries the pulse and the background as two species of one gas (a tracer), with a
// constant magnetic diffusivity (a stated scan parameter), a conducting wall and transmissive ends. Every step's exit
// elements and the coil's power go to ledger::PulseAccumulator; the pulse ledger is printed at the end of a short run.
// Usage: crucible_mhd_pulse [steps] [nz] [nr] [background density kg/m^3] [background pressure Pa] [coil centre field T] [dual 0/1]
#include "core/coil.hpp"
#include "core/ledger.hpp"
#include "core/mhd.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>

using namespace crucible;

int main(int argc,char** argv) {
    std::setvbuf(stdout,nullptr,_IONBF,0);
    const int steps=argc>1?std::atoi(argv[1]):4000,nz=argc>2?std::atoi(argv[2]):80,nr=argc>3?std::atoi(argv[3]):20;
    const double rhoBackground=argc>4?std::atof(argv[4]):1e-6,pBackground=argc>5?std::atof(argv[5]):1,coilField=argc>6?std::atof(argv[6]):0.1;
    const bool dual=argc>7 && std::atoi(argv[7])!=0;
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
    md.resistivity=Resistivity::Constant;md.magneticDiffusivity=10;md.dualEnergy=dual;
    Mhd m(md);
    const auto state=pulse.initialState(m.mesh());
    m.setInitialState(state.cells,state.swirl,state.toroidal,{},state.massFractions);
    m.refreshCells();
    std::printf("pulse (%s): mass %.4e kg on the mesh, U %.4e m/s, directed %.4e J, thermal %.4e J, axial momentum %.3e N s; "
                "background mass %.4e kg, energy %.4e J; coil %.1f A at z 0.05 m\n",pulse.label.c_str(),state.pulseMass,
                state.expansionSpeed,state.directedEnergy,state.thermalEnergy,state.axialMomentum,state.backgroundMass,
                state.backgroundEnergy,2*loopRadius*centre/field::kMu0);
    const auto content=[&]{ m.refreshCells();return m.measurements().energy+m.field().interactionEnergy; };
    const double start=content();
    double w=m.field().interactionEnergy,expelledPulse=0,expelledBackground=0;
    ledger::PulseAccumulator accumulator;
    const auto& mesh=m.mesh();
    std::printf("background %.3e kg/m^3 at %.3e Pa; coil centre field %.3e T; dual energy %s\n",rhoBackground,pBackground,coilField,dual?"on":"off");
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
        const double w1=m.field().interactionEnergy;
        const double coilPower=(w1-w)/dt;w=w1;  // MHD.md section 15, item 4: dW/dt, the domain's share
        accumulator.add(m.ledgerInputs(0.0),dt,coilPower);
        // The tracer's efflux from the exit column's cells (as the elements are taken).
        for(int j=0;j<mesh.nr;++j) {
            const auto q=mesh.index(mesh.nz-1,j);const auto c=m.cell(q);const double a=mesh.axialArea(mesh.nz,j);
            const double* partial=m.partialDensities().data()+2*q;
            expelledPulse+=partial[0]*c.uz*a*dt;expelledBackground+=partial[1]*c.uz*a*dt;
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
    const double storage=content()-start;
    {const auto s=m.measurements();const auto f=m.field();
     std::printf("end t %.4e s, steps %llu; budgets mass %.2e energy %.2e momentum %.2e; div B %.2e; storage %.4e J; expelled pulse %.4e kg, background %.4e kg; |b1| %.3e T, min beta %.3e\n",
                 s.time,static_cast<unsigned long long>(s.steps),s.massBalanceError,s.energyBalanceError,s.momentumBalanceError,f.maxDivergence,
                 storage,expelledPulse,expelledBackground,f.maxInduced,f.minBeta);
     std::printf("dual energy: sync %.4e J, cells on rho s at the end %llu\n",f.syncEnergy,static_cast<unsigned long long>(f.entropyCells));}
    if(!(accumulator.totals().mass>0)) { std::printf("pulse ledger: no efflux yet in this window (nothing to form it from)\n");return 0; }
    const auto r=accumulator.result(pulse.energy(),storage,pulse.frozenIonization(expelledPulse));
    std::printf("pulse ledger over %.4e s (a short window: most of the pulse is still inside, so storage dominates; the background's "
                "share of the efflux is printed above; not a result):\n  pulse energy %.4e J, coil in %.4e J, out %.4e J, coupling %.4e\n%s\n",
                r.duration,r.pulseEnergy,r.coilIn,r.coilOut,r.coupling,ledger::table(r.ledger).c_str());
    return 0;
}
