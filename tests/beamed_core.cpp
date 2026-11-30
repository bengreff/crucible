// The beamed-core nozzle case (docs/evidence/ANTIMATTER.md, section 5): isotropic charged pions born on the axis
// inside an idealized solenoid field, pushed until they leave the control volume; the nozzle efficiency through the
// shared ledger. Field shape and placement are free inputs. Prints the declared table, the central case's ledger and
// its band by LEDGER.md's rule.
#include "core/coil.hpp"
#include "core/energetic.hpp"
#include "core/ledger.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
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
    double loopRadius{1.6}, coilStart{-1.2};  // the fitted loops' radius and the first loop's z (sections 9 and 11)
    bool tabulated{false};    // the fitted field read from a 0.01 m grid (section 11) in place of the direct sum
    double backFace{0};       // z of the control volume's back face (section 11 moves it behind the coils)
    double boost{0};          // the source's centre-of-mass speed along +z, as a fraction of c (ANTIMATTER_COMPARISON.md, not blind)
    int spectrum{0};    // 0: every pion at beta 0.81 (the brief's mean); 1: synthetic, beta uniform with mean 0.81, sd 0.08
    double omegaDt{0.05};
    int count{40000};
    std::uint64_t seed{20261129};
};
struct Result { double etaN{}, sigma{}, thrustRatio{}, eta{}, axialFraction{}, back{}, exit{}, side{}, sideBehind{}, absorbed{}; ledger::Ledger l; };

std::shared_ptr<const field::Coils> fitted(const NozzleCase& c) {
    auto target=[&](double z) { return c.peak+(c.exitField-c.peak)*z/c.length; };
    return std::make_shared<field::Coils>(field::Coils::fitAxial(c.loopRadius,c.coilStart,c.length+0.2,48,target,0,c.length,191,1e-6));
}
// The case's field; tabulated fields are built once per set of field inputs (grid r <= R + 0.05, -8.05 <= z <= L + 0.05).
std::shared_ptr<const field::Field> fieldFor(const NozzleCase& c) {
    if(!c.fittedCoils) return std::make_shared<field::LinearParaxial>(0,c.length,c.peak,c.exitField,c.radius);
    if(!c.tabulated) return fitted(c);
    static std::map<std::array<double,6>,std::shared_ptr<const field::Field>> cache;
    std::shared_ptr<const field::Field>& slot=cache[{c.length,c.radius,c.peak,c.exitField,c.loopRadius,c.coilStart}];
    if(!slot) slot=std::make_shared<field::Tabulated>(fitted(c),c.radius+0.05,-8.05,c.length+0.05,0.01);
    return slot;
}

Result run(const NozzleCase& c) {
    const std::shared_ptr<const field::Field> owned=fieldFor(c);
    const field::Field& nozzle=*owned;
    energetic::Settings settings;
    settings.boundary.zMin=c.backFace;settings.boundary.zMax=c.length;settings.boundary.radius=c.radius;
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
            if(c.boost!=0) {
                // Lorentz boost of the drawn (centre-of-mass) momentum to the lab, the centre of mass moving at boost c along +z.
                const double gb=1/std::sqrt(1-c.boost*c.boost),g=p.gamma();
                p.uz=gb*(p.uz+c.boost*g*cl);
            }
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
        if(e.face==2&&e.z<0) r.sideBehind+=e.weight;
    }
    const double n=t.bornCount,mean=sum/n;
    r.sigma=std::sqrt(std::fmax(0.0,sum2/n-mean*mean)/n)/(t.bornScalarMomentum/n);
    r.thrustRatio=r.l.thrustRatio;
    r.eta=r.l.efficiency;
    r.axialFraction=r.l.axialFraction;
    r.back/=n;r.exit/=n;r.side/=n;r.sideBehind/=n;
    r.absorbed=t.absorbedCount/n;
    return r;
}
void print(const char* label,const Result& r) {
    std::printf("%-34s eta_n %.5f +- %.5f  thrust ratio %.5f  eta %.5f  axial fraction %.5f  left by back %.4f exit %.4f side %.4f, absorbed %.4f\n",
                label,r.etaN,r.sigma,r.thrustRatio,r.eta,r.axialFraction,r.back,r.exit,r.side,r.absorbed);
}

// Section 11: the mirror rows. The fitted coils' field, tabulated, the control volume from z = -5.0 m to L, all open.
NozzleCase mirrorCase(double fraction) {
    NozzleCase c;
    c.fittedCoils=true;c.tabulated=true;c.backFace=-5.0;c.birth=fraction*c.length;
    return c;
}
// The adiabatic loss-cone fraction (1 - sqrt(1 - B(z_a) / B_max)) / 2 on the direct field's axis, B_max over
// [z_min, z_a] every 1 mm.
double lossCone(const NozzleCase& c,double* peak=nullptr) {
    const auto coils=fitted(c);
    double largest=0;
    const int steps=static_cast<int>(std::floor((c.birth-c.backFace)/1e-3));
    for(int k=0;k<=steps;++k) largest=std::fmax(largest,coils->at(0,c.backFace+k*1e-3).z);
    largest=std::fmax(largest,coils->at(0,c.birth).z);
    if(peak) *peak=largest;
    return (1-std::sqrt(1-coils->at(0,c.birth).z/largest))/2;
}
void printMirror(const char* label,const Result& r) {
    std::printf("%-40s eta_n %.5f +- %.5f  thrust ratio %.5f  eta %.5f  axial fraction %.5f  left by back %.4f exit %.4f side %.4f (behind z = 0: %.4f)\n",
                label,r.etaN,r.sigma,r.thrustRatio,r.eta,r.axialFraction,r.back,r.exit,r.side,r.sideBehind);
}
int mirror(const std::vector<double>& fractions,bool checks) {
    std::printf("Section 11, mirror rows: fitted coils (48 loops, R + 0.1 m, from z_c to L + 0.2 m), tabulated at 0.01 m;\n"
                "control volume -5.0 m <= z <= L, r <= R, all faces open; pi+ beta 0.81 isotropic at z_a, decay on\n");
    const NozzleCase c0=mirrorCase(0);
    if(checks) {
        const auto coils=fitted(c0);
        std::printf("On-axis B_z [T]:");
        for(double z:{-8.0,-5.0,-3.0,-1.5,-1.2,-0.5,0.0,0.5*c0.length,c0.length}) std::printf("  z %.2f: %.4f",z,coils->at(0,z).z);
        double best=0,where=0;
        for(int k=0;k<=static_cast<int>((c0.length+8)/1e-3);++k) {
            const double z=-8+k*1e-3,b=coils->at(0,z).z;
            if(b>best) { best=b;where=z; }
        }
        std::printf("\nOn-axis maximum %.4f T at z = %.3f m\n",best,where);
        const auto table=fieldFor(c0);
        std::uint64_t s=11;
        double worst=0;
        for(int k=0;k<2000;++k) {
            const double r=c0.radius*energetic::uniform(s),z=-8+(c0.length+8)*energetic::uniform(s);
            const field::Vector a=table->at(r,z),b=coils->at(r,z);
            worst=std::fmax(worst,std::hypot(a.r-b.r,a.z-b.z));
        }
        std::printf("%s T1 table against the direct sum, worst of 2,000, of B0     %.3e (bar 1.0e-03)\n",worst<=1e-3*c0.peak?"PASS":"FAIL",worst/c0.peak);
        NozzleCase c=mirrorCase(0.5);c.count=4000;
        const Result tab=run(c);
        c.tabulated=false;
        const Result direct=run(c);
        printMirror("T2 z_a = 0.50 L, tabulated, 4,000",tab);
        printMirror("T2 z_a = 0.50 L, direct sum, 4,000",direct);
        const double d=tab.etaN-direct.etaN;
        std::printf("%s T2 eta_n, tabulated minus direct on the same draws             %+.5f (bar 0.003)\n",std::fabs(d)<=0.003?"PASS":"FAIL",d);
    }
    for(double fraction:fractions) {
        const NozzleCase central=mirrorCase(fraction);
        double peak=0;
        const double cone=lossCone(central,&peak);
        char label[80];
        std::snprintf(label,sizeof label,"M z_a = %.2f L",fraction);
        const Result mid=run(central);
        printMirror(label,mid);
        std::printf("  loss-cone fraction %.4f (B(z_a) / B_max over [z_min, z_a], B_max %.4f T)\n",cone,peak);
        ledger::Band band;
        band.central=mid.etaN;
        auto deviation=[&](const char* name,NozzleCase c) {
            const Result r=run(c);
            char line[96];
            std::snprintf(line,sizeof line,"  %s",name);
            printMirror(line,r);
            return r.etaN-mid.etaN;
        };
        NozzleCase c;
        c=central;c.omegaDt=0.025;const double fine=deviation("Omega dt 0.025",c);
        c=central;c.omegaDt=0.1;const double coarse=deviation("Omega dt 0.1",c);
        band.contributions.push_back({ledger::Source::Discretization,"step (Omega dt 0.025, 0.1)",fine,coarse});
        band.contributions.push_back({ledger::Source::Discretization,"pion count (2 standard errors)",-2*mid.sigma,2*mid.sigma});
        c=central;c.decay=false;
        const Result off=run(c);
        printMirror("  decay off",off);
        band.contributions.push_back({ledger::Source::Model,"decay off",off.etaN-mid.etaN,0});
        c=central;c.backFace=-3.0;const double f1=deviation("back face -3.0 m",c);
        c=central;c.backFace=-8.0;const double f2=deviation("back face -8.0 m",c);
        band.contributions.push_back({ledger::Source::Model,"back face -3.0, -8.0 m",f1,f2});
        c=central;c.length=3.7;c.birth=fraction*c.length;const double l1=deviation("length 3.7 m",c);
        c=central;c.length=3.9;c.birth=fraction*c.length;const double l2=deviation("length 3.9 m",c);
        band.contributions.push_back({ledger::Source::Input,"length 3.7, 3.9 m",l1,l2});
        c=central;c.radius=1.4;c.loopRadius=1.5;const double r1=deviation("radius 1.4 m (loops 1.5 m)",c);
        c=central;c.radius=1.6;c.loopRadius=1.7;const double r2=deviation("radius 1.6 m (loops 1.7 m)",c);
        band.contributions.push_back({ledger::Source::Input,"radius 1.4, 1.6 m",r1,r2});
        c=central;c.peak=11.5;const double b1=deviation("peak field 11.5 T",c);
        c=central;c.peak=12.5;const double b2=deviation("peak field 12.5 T",c);
        band.contributions.push_back({ledger::Source::Input,"peak field 11.5, 12.5 T",b1,b2});
        c=central;c.spectrum=1;
        band.contributions.push_back({ledger::Source::Input,"synthetic speed spread (sd 0.08)",deviation("speed spread",c),0});
        c=central;c.coilStart=-0.6;const double s1=deviation("coils from -0.6 m",c);
        c=central;c.coilStart=-1.8;const double s2=deviation("coils from -1.8 m",c);
        band.contributions.push_back({ledger::Source::Input,"coils' start -0.6, -1.8 m",s1,s2});
        std::printf("  Band of eta_n at z_a = %.2f L (LEDGER.md section 5):\n",fraction);
        for(const auto& k:band.contributions) std::printf("    %-36s %+.5f %+.5f\n",k.name.c_str(),k.first,k.second);
        std::printf("  eta_n %.4f, band [%.4f, %.4f] (quadrature %.4f below, %.4f above)\n",band.central,band.lower(),band.upper(),
                    band.quadratureBelow(),band.quadratureAbove());
        // M1 on the decay-off run: the fraction leaving backward against the loss cone.
        const double backward=off.back+off.sideBehind,q=2*backward;
        const double se=std::sqrt(std::fmax(0.0,q*(1-q))/(0.5*central.count))/2;
        std::printf("%s M1 z_a = %.2f L, decay off: left backward %.4f against the loss cone %.4f (%.1f standard errors of %.4f; bar 4)\n",
                    std::fabs(backward-cone)<=4*se?"PASS":"FAIL",fraction,backward,cone,se>0?std::fabs(backward-cone)/se:0.0,se);
        std::printf("\n");
    }
    return 0;
}

// NOT BLIND (ANTIMATTER_COMPARISON.md section 7): run after Keane and Zhang was read. Section 7's idealized field with
// the paper's 12.5 T, the annihilation point at 75% and 77% of the length from the strong end, the back open, and the
// three candidate causes of the miss one at a time and together: the source's centre of mass moving toward the
// exhaust at 0.072807 c (a 10 MeV antiproton on a proton at rest, derived), decay off, the back absorbing (backward
// pions count zero instead of against the thrust). Nothing in the registered rows is changed by it.
int paper() {
    std::printf("NOT BLIND: run after the paper was read. Idealized linear field, R 1.5 m, L 3.8 m, exit field 0, pi+ beta 0.81, 40,000\n");
    const double cm=0.072807;
    NozzleCase registered;registered.birth=0.75*registered.length;
    printMirror("section 7's 3L/4 row again (12 T)",run(registered));
    for(double fraction:{0.75,0.77}) {
        NozzleCase base;base.peak=12.5;base.birth=fraction*base.length;
        char label[96];
        auto show=[&](const char* what,NozzleCase c) {
            std::snprintf(label,sizeof label,"%.2f L, 12.5 T, %s",fraction,what);
            printMirror(label,run(c));
        };
        show("as registered",base);
        NozzleCase c;
        c=base;c.boost=cm;show("source boosted",c);
        c=base;c.decay=false;show("decay off",c);
        c=base;c.backOpen=false;show("back absorbing",c);
        c=base;c.boost=cm;c.decay=false;show("boosted, decay off",c);
        c=base;c.boost=cm;c.backOpen=false;show("boosted, back absorbing",c);
        c=base;c.boost=cm;c.decay=false;c.backOpen=false;show("all three",c);
    }
    return 0;
}
} // namespace

int main(int argc,char** argv) {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    if(argc>1&&std::string(argv[1])=="paper") return paper();
    if(argc>1&&std::string(argv[1])=="mirror") {
        // crucible_beamed_core mirror [checks] [fraction ...]: section 11's checks T1 and T2, then the rows.
        bool checks=false;
        std::vector<double> fractions;
        for(int k=2;k<argc;++k) {
            if(std::string(argv[k])=="checks") checks=true;
            else fractions.push_back(std::stod(argv[k]));
        }
        return mirror(fractions,checks);
    }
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
