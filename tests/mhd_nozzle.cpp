// The first nozzle-like MHD case (docs/evidence/MHD.md, section 6): a driver, not a check and not a claim. A hydrogen
// plasma (one constant-cp species, gamma 5/3, the molar mass of a proton-electron pair, one temperature) enters a
// straight-then-diverging duct supersonically and expands through the diverging field of one current loop from
// core/coil, outside the wall at the inlet plane. Conducting wall, Spitzer resistivity (a candidate closure). It runs a
// short time and prints the thrust ledger's lines with the coil's, the budgets, div B, the coil's interaction energy
// and the shared ledger's table. The state at the end is a start-up transient, not a settled nozzle.
// Dual energy is on by default (MHD.md section 24); the applicability report (section 23) is printed with the ledger.
// Usage: crucible_mhd_nozzle [steps] [nz] [nr] [dual 0/1, default 1]
#include "core/coil.hpp"
#include "core/ledger.hpp"
#include "core/mhd.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>

using namespace crucible;

int main(int argc,char** argv) {
    const int steps=argc>1?std::atoi(argv[1]):3000,nz=argc>2?std::atoi(argv[2]):60,nr=argc>3?std::atoi(argv[3]):12;
    const bool dual=argc>4?std::atoi(argv[4])!=0:true;
    // Inputs (stated, not measured): n = 1e20 m^-3 protons and electrons at 2 eV, entering at Mach 1.5.
    const double kB=1.380649e-23,eV=11604.518,n=1e20,temperature=2*eV,ionMass=1.67262192e-27;
    const double molar=0.504;  // kg/kmol per particle: (m_p + m_e) / 2
    const double rho=n*ionMass,p=2*n*kB*temperature,gamma=5.0/3;
    const double a=std::sqrt(gamma*p/rho),uz=1.5*a;
    Definition d;d.nz=nz;d.nr=nr;d.experiment=Case::Nozzle;d.length=0.3;d.throatFraction=0.2;
    d.inletRadius=d.throatRadius=0.02;d.exitRadius=0.05;d.backPressure=1e-3;d.totalTemperature=temperature;
    Species species{"H+ e-",molar,1000,{},{}};species.low[0]=species.high[0]=gamma/(gamma-1);
    d.species={species};d.composition={1.0};
    // One loop of radius 5 cm at the inlet plane with 0.03 T at its centre: I = 2 a B / mu0.
    field::Coils coil;const double loopRadius=0.05,centre=0.03;
    coil.addLoop(loopRadius,0.0,2*loopRadius*centre/field::kMu0);
    MhdDefinition md;md.gas=d;md.applied=appliedField(coil);
    md.resistivity=Resistivity::Spitzer;md.ionCharge=1;md.ionMass=ionMass;
    md.inflow={true,rho,uz,0,0,p,0};
    // Ionization plus half the H2 dissociation per atom, 15.837 eV per 1.6735e-27 kg (MHD.md section 11, derived).
    md.boundEnthalpy=15.837*1.602176634e-19/1.6735e-27;
    md.dualEnergy=dual;
    Mhd m(md);
    m.setInitialState(std::vector<Primitive>(m.mesh().cells.size(),Primitive{rho,uz,0,p}),
                      std::vector<double>(m.mesh().cells.size(),0.0),std::vector<double>(m.mesh().cells.size(),0.0),{});
    m.refreshCells();
    const double eta0=m.resistivityAt(m.cell(0),temperature);
    std::printf("inflow: rho %.4e kg/m^3, p %.4e Pa, T %.1f K, u_z %.4e m/s (Mach 1.5); coil current %.1f A; eta_m %.4e m^2/s; Rm = u r_throat / eta_m = %.3g (derived)\n",
                rho,p,temperature,uz,2*loopRadius*centre/field::kMu0,eta0,uz*0.02/eta0);
    auto line=[&](const char* tag) {
        m.refreshCells();
        const auto s=m.measurements();const auto f=m.field();
        std::printf("%s t %.4e s, steps %llu, rejected %llu, HLL fallbacks %llu\n",tag,s.time,
                    static_cast<unsigned long long>(s.steps),static_cast<unsigned long long>(s.rejectedSteps),static_cast<unsigned long long>(f.fallbacks));
        std::printf("  thrust ledger [N]: inlet momentum flux %.6e, wall axial %.6e, coil (body) %.6e, ambient %.6e, device thrust %.6e, exit plane %.6e\n",
                    s.inletMomentumFlux,s.wallAxialForce,s.bodyAxialForce,s.ambientAxialForce,s.deviceThrust,s.exitPlaneThrust);
        std::printf("  coil: force on the coil from the plasma and wall currents %.6e N (minus the open ends' cross stress; the body line less the wall's share)\n",f.coilForce);
        std::printf("  integrals [N s]: inlet %.6e, outlet %.6e, wall %.6e, coil %.6e\n",s.integrals.inletMomentum,s.integrals.outletMomentum,s.integrals.wallAxial,s.integrals.bodyAxial);
        std::printf("  budgets: mass %.2e, energy %.2e, momentum %.2e; mass flow in %.6e out %.6e kg/s\n",s.massBalanceError,s.energyBalanceError,s.momentumBalanceError,s.inletMassFlow,s.outletMassFlow);
        std::printf("  field: |b1| max %.4e T, |b0| max %.4e T, min beta %.3e, div B %.2e, magnetic %.4e J, interaction (coil) %.6e J, Joule %.4e J\n",
                    f.maxInduced,f.maxApplied,f.minBeta,f.maxDivergence,f.magneticEnergy,f.interactionEnergy,f.jouleHeat);
        return f.interactionEnergy;
    };
    double w=line("start"),t=0;
    // Storage for the shared ledger: d/dt of the medium's energy above its dead state, the content E plus the bound
    // enthalpy of its mass, over the last sampling interval (a period mean; the ledger's other inputs are the last step's).
    auto content=[&]{ m.refreshCells();const auto s=m.measurements();return s.energy+md.boundEnthalpy*s.mass; };
    double stored=content(),storage=0;
    const int every=steps/6>0?steps/6:1;
    for(int k=1;k<=steps;++k) {
        m.step();
        if(k%every==0 || k==steps) {
            const double t1=m.time();const double w1=line("at");
            std::printf("  coil interaction energy rate dW/dt over the last interval %.4e W (the coil driver's share; not yet in the shared ledger)\n",(w1-w)/(t1-t));
            const double now=content();storage=(now-stored)/(t1-t);stored=now;
            std::printf("  storage d(E + bound M)/dt over the last interval %.4e W\n",storage);
            w=w1;t=t1;
        }
    }
    m.refreshCells();
    const auto in=m.ledgerInputs(storage);
    const auto l=ledger::evaluate(in);
    std::printf("shared ledger (storage over the last interval; a start-up transient, so the residual also carries the mismatch of a period-mean storage with the last step's rates, the ends' magnetic energy flux, and the exit cells' half-cell offset):\n%s\n",ledger::table(l).c_str());
    const auto f=m.field();
    std::printf("dual energy %s: sync %.4e J, cells on rho s at the end %llu\n",dual?"on":"off",f.syncEnergy,static_cast<unsigned long long>(f.entropyCells));
    std::printf("%s\n",Mhd::applicabilityReport(m.applicability()).c_str());
    return 0;
}
