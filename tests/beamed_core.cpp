// The beamed-core nozzle case (docs/evidence/ANTIMATTER.md, section 5): isotropic charged pions born on the axis
// inside an idealized solenoid field, pushed until they leave the control volume; the nozzle efficiency through the
// shared ledger. Field shape and placement are free inputs. Prints the declared table, the central case's ledger and
// its band by LEDGER.md's rule.
#include "core/coil.hpp"
#include "core/energetic.hpp"
#include "core/ledger.hpp"

#include <cmath>
#include <memory>
#include <cstdio>
#include <numbers>
#include <string>
#include <vector>

using namespace crucible;
using energetic::Particle;
using energetic::Population;

namespace {
struct NozzleCase {
    double length{3.8}, radius{1.5}, peak{12}, exitField{0}, birth{0};  // m, m, T, T, z of the annihilation point
    bool backOpen{true}, sideOpen{true}, decay{true};
    bool fittedCoils{false};  // the field of loops fitted to the profile (ANTIMATTER.md, section 9) in place of the idealized one
    int spectrum{0};    // 0: every pion at beta 0.81 (the brief's mean); 1: synthetic, beta uniform with mean 0.81, sd 0.08
    double omegaDt{0.05};
    int count{40000};
    std::uint64_t seed{20261129};
};
struct Result { double etaN{}, sigma{}, thrustRatio{}, eta{}, axialFraction{}, back{}, exit{}, side{}, absorbed{}; ledger::Ledger l; };

Result run(const NozzleCase& c) {
    std::unique_ptr<field::Field> owned;
    if(c.fittedCoils) {
        auto target=[&](double z) { return c.peak+(c.exitField-c.peak)*z/c.length; };
        owned=std::make_unique<field::Coils>(field::Coils::fitAxial(1.6,-1.2,c.length+0.2,48,target,0,c.length,191,1e-6));
    } else owned=std::make_unique<field::LinearParaxial>(0,c.length,c.peak,c.exitField,c.radius);
    const field::Field& nozzle=*owned;
    energetic::Settings settings;
    settings.boundary.zMin=0;settings.boundary.zMax=c.length;settings.boundary.radius=c.radius;
    settings.boundary.back=c.backOpen?energetic::Boundary::Face::Open:energetic::Boundary::Face::Absorbing;
    settings.boundary.side=c.sideOpen?energetic::Boundary::Face::Open:energetic::Boundary::Face::Absorbing;
    settings.decay=c.decay;
    settings.seed=c.seed;
    Population population(nozzle,settings);
    std::uint64_t state=c.seed;
    const double cl=energetic::kLightSpeed;
    for(int k=0;k<c.count/2;++k) {
        const double ct=2*energetic::uniform(state)-1,phi=2*std::numbers::pi*energetic::uniform(state);
        const double st=std::sqrt(std::fmax(0.0,1-ct*ct));
        const double beta=c.spectrum==0?0.81:0.81+0.08*std::sqrt(3.0)*(2*energetic::uniform(state)-1);
        const double u=beta/std::sqrt(1-beta*beta)*cl;
        for(int sign:{1,-1}) {
            Particle p=energetic::pion(1,sign*u*st*std::cos(phi),sign*u*st*std::sin(phi),sign*u*ct);
            p.z=c.birth;
            population.add(p);
        }
    }
    const double gamma=1/std::sqrt(1-0.81*0.81);
    const double omega=energetic::kElementaryCharge*c.peak/(gamma*energetic::kPionMass);
    population.run(c.omegaDt/omega,1e-4);
    if(!population.particles().empty()) std::printf("warning: %zu particles still in flight at the time limit\n",population.particles().size());
    Result r;
    r.l=ledger::evaluate(population.efflux(1.0));
    const energetic::Tally& t=population.tally();
    r.etaN=r.l.momentumFlow/t.bornScalarMomentum;
    double sum=0,sum2=0;
    for(const auto& e:population.escaped()) {
        const double x=e.weight*e.mass*e.uz;
        sum+=x;sum2+=x*x;
        (e.face==0?r.back:e.face==1?r.exit:r.side)+=e.weight;
    }
    const double n=t.bornCount,mean=sum/n;
    r.sigma=std::sqrt(std::fmax(0.0,sum2/n-mean*mean)/n)/(t.bornScalarMomentum/n);
    r.thrustRatio=r.l.thrustRatio;
    r.eta=r.l.efficiency;
    r.axialFraction=r.l.axialFraction;
    r.back/=n;r.exit/=n;r.side/=n;
    r.absorbed=t.absorbedCount/n;
    return r;
}
void print(const char* label,const Result& r) {
    std::printf("%-34s eta_n %.5f +- %.5f  thrust ratio %.5f  eta %.5f  axial fraction %.5f  left by back %.4f exit %.4f side %.4f, absorbed %.4f\n",
                label,r.etaN,r.sigma,r.thrustRatio,r.eta,r.axialFraction,r.back,r.exit,r.side,r.absorbed);
}
} // namespace

int main() {
    std::printf("Beamed-core case: idealized linear field B0 (1 - z / L) for 0 <= z <= L, r <= R, zero outside; pi+ isotropic at z_a\n");
    const NozzleCase central;
    std::printf("Table (decay on, beta 0.81, Omega dt 0.05 at the peak, %d pions):\n",central.count);
    for(bool backOpen:{true,false}) {
        for(double fraction:{0.0,0.25,0.5,0.75}) {
            NozzleCase c=central;
            c.backOpen=backOpen;
            c.birth=fraction*c.length;
            char label[64];
            std::snprintf(label,sizeof label,"z_a = %.2f L, back %s",fraction,backOpen?"open":"absorbing");
            print(label,run(c));
        }
    }
    const Result mid=run(central);
    std::printf("\nCentral case (z_a = 0, back open, side open, decay on, beta 0.81):\n%s",ledger::table(mid.l).c_str());
    print("central",mid);
    ledger::Band band;
    band.central=mid.etaN;
    auto deviation=[&](NozzleCase c) { return run(c).etaN-mid.etaN; };
    NozzleCase c;
    c=central;c.omegaDt=0.025;const double fine=deviation(c);
    c=central;c.omegaDt=0.1;const double coarse=deviation(c);
    band.contributions.push_back({ledger::Source::Discretization,"step (Omega dt 0.025, 0.1)",fine,coarse});
    band.contributions.push_back({ledger::Source::Discretization,"pion count (2 standard errors)",-2*mid.sigma,2*mid.sigma});
    c=central;c.decay=false;
    band.contributions.push_back({ledger::Source::Model,"decay off",deviation(c),0});
    c=central;c.length=3.7;const double l1=deviation(c);
    c=central;c.length=3.9;const double l2=deviation(c);
    band.contributions.push_back({ledger::Source::Input,"length 3.7, 3.9 m",l1,l2});
    c=central;c.radius=1.4;const double r1=deviation(c);
    c=central;c.radius=1.6;const double r2=deviation(c);
    band.contributions.push_back({ledger::Source::Input,"radius 1.4, 1.6 m",r1,r2});
    c=central;c.peak=11.5;const double b1=deviation(c);
    c=central;c.peak=12.5;const double b2=deviation(c);
    band.contributions.push_back({ledger::Source::Input,"peak field 11.5, 12.5 T",b1,b2});
    c=central;c.spectrum=1;
    band.contributions.push_back({ledger::Source::Input,"synthetic speed spread (sd 0.08)",deviation(c),0});
    std::printf("\nBand of the central eta_n (LEDGER.md section 5):\n");
    for(const auto& k:band.contributions) std::printf("  %-36s %+.5f %+.5f\n",k.name.c_str(),k.first,k.second);
    std::printf("eta_n %.4f, band [%.4f, %.4f] (quadrature %.4f below, %.4f above)\n",band.central,band.lower(),band.upper(),
                band.quadratureBelow(),band.quadratureAbove());
    // B1 (ANTIMATTER.md, section 9): the central entry in the fitted coils' field, after the prediction.
    // The fitted field costs 48 loops per evaluation, so both fields take the same 4,000 draws (paired).
    c=central;c.count=4000;
    const Result idealSmall=run(c);
    c.fittedCoils=true;
    const Result fitted=run(c);
    print("B1 central, idealized field, 4,000",idealSmall);
    print("B1 central, fitted coils, 4,000",fitted);
    std::printf("B1 eta_n, fitted coils minus idealized on the same draws: %+.5f\n",fitted.etaN-idealSmall.etaN);
    return 0;
}
