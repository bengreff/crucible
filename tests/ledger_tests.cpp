// Checks L1 to L3 of the shared performance ledger, as pre-registered in docs/LEDGER.md, section 6.
#include "core/flow.hpp"
#include "core/ledger.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <random>
#include <vector>

using namespace crucible;

namespace {
int failures=0;
void check(bool ok,const char* name,double value,double bar) {
    std::printf("%s %-58s %.3e (bar %.1e)\n",ok?"PASS":"FAIL",name,value,bar);
    if(!ok) ++failures;
}

// L1: the identities on random element sets.
void identity() {
    std::mt19937_64 rng(20261129);
    std::uniform_real_distribution<double> unit(0.0,1.0);
    double worstKinetic=0,worstJet=0,worstResidual=0,lowestNonUniform=0,lowestTransverse=0;
    for(int set=0;set<1000;++set) {
        ledger::Inputs in;
        const int count=1+static_cast<int>(unit(rng)*40);
        double kinetic=0;
        for(int k=0;k<count;++k) {
            ledger::Element e;
            e.massFlow=1e-3+unit(rng)*10;
            e.axialVelocity=(2*unit(rng)-1)*5000;
            e.transverseSpeed=unit(rng)*2000;
            e.pressureForce=unit(rng)*1e4;
            e.unmixedEnthalpy=unit(rng)*1e6;
            e.boundEnthalpy=unit(rng)*5e6;
            e.thermalEnthalpy=unit(rng)*5e6;
            kinetic+=0.5*e.massFlow*(e.axialVelocity*e.axialVelocity+e.transverseSpeed*e.transverseSpeed);
            in.elements.push_back(e);
        }
        in.availablePower=1e6+unit(rng)*1e9;
        in.wallHeat=(2*unit(rng)-1)*1e7;
        in.storage=(2*unit(rng)-1)*1e7;
        const ledger::Ledger l=ledger::evaluate(in);
        const double momentumPower=0.5*l.momentumFlow*l.momentumFlow/l.massFlow;
        // The scale: the largest power in the set, so a bar relative to it is a round-off bar.
        const double scale=std::max({in.availablePower,kinetic,l.jetPower,l.bound+l.thermal+l.unmixed});
        worstKinetic=std::max(worstKinetic,std::fabs(kinetic-(momentumPower+l.nonUniform+l.transverse))/scale);
        worstJet=std::max(worstJet,std::fabs(l.jetPower-(momentumPower+l.pressureCredit))/scale);
        const double lines=l.unmixed+l.bound+l.thermal+l.transverse+l.nonUniform+l.wallHeat+l.storage;
        worstResidual=std::max(worstResidual,std::fabs(l.residual-(in.availablePower-l.jetPower-lines+l.pressureCredit))/scale);
        lowestNonUniform=std::min(lowestNonUniform,l.nonUniform/kinetic);
        lowestTransverse=std::min(lowestTransverse,l.transverse/kinetic);
    }
    check(worstKinetic<=1e-12,"L1 kinetic = momentum + non-uniform + transverse",worstKinetic,1e-12);
    check(worstJet<=1e-12,"L1 jet = momentum + pressure credit",worstJet,1e-12);
    check(worstResidual<=1e-12,"L1 residual closes the lines",worstResidual,1e-12);
    check(lowestNonUniform>=-1e-12,"L1 non-uniform never negative (lowest, of kinetic)",lowestNonUniform,-1e-12);
    check(lowestTransverse>=-1e-12,"L1 transverse never negative (lowest, of kinetic)",lowestTransverse,-1e-12);
}

// L2: a cold source flow through a spherical cap of half-angle alpha.
struct Cone { double eta,transverse,nonUniform; };
Cone cone(int n,double alpha) {
    const double u=3000;
    ledger::Inputs in;
    double kinetic=0;
    for(int k=0;k<n;++k) {
        const double a=alpha*k/n,b=alpha*(k+1)/n,theta=0.5*(a+b);
        ledger::Element e;
        e.massFlow=std::cos(a)-std::cos(b);  // the cap's ring area, to a common factor
        e.axialVelocity=u*std::cos(theta);
        e.transverseSpeed=u*std::sin(theta);
        kinetic+=0.5*e.massFlow*u*u;
        in.elements.push_back(e);
    }
    in.availablePower=kinetic;
    const ledger::Ledger l=ledger::evaluate(in);
    return {l.efficiency,l.transverse/kinetic,l.nonUniform/kinetic};
}
void coneFlow() {
    const double alpha=15*std::numbers::pi/180,c=std::cos(alpha);
    const double lambda=0.5*(1+c),cos2=(1-c*c*c)/(3*(1-c));
    const double eta=lambda*lambda,transverse=1-cos2,nonUniform=cos2-lambda*lambda;
    const Cone c100=cone(100,alpha),c200=cone(200,alpha),c400=cone(400,alpha);
    std::printf("L2 analytic: lambda %.9f eta %.9f transverse %.9f non-uniform %.9f\n",lambda,eta,transverse,nonUniform);
    check(std::fabs(c400.eta-eta)<=1e-5,"L2 eta at N = 400",std::fabs(c400.eta-eta),1e-5);
    check(std::fabs(c400.transverse-transverse)<=1e-5,"L2 transverse fraction at N = 400",std::fabs(c400.transverse-transverse),1e-5);
    check(std::fabs(c400.nonUniform-nonUniform)<=1e-5,"L2 non-uniform fraction at N = 400",std::fabs(c400.nonUniform-nonUniform),1e-5);
    const double ratioEta=std::fabs(c100.eta-eta)/std::fabs(c200.eta-eta);
    const double ratioTransverse=std::fabs(c100.transverse-transverse)/std::fabs(c200.transverse-transverse);
    const double ratioNonUniform=std::fabs(c100.nonUniform-nonUniform)/std::fabs(c200.nonUniform-nonUniform);
    check(ratioEta>=3.5,"L2 eta error ratio, N = 100 over 200",ratioEta,3.5);
    check(ratioTransverse>=3.5,"L2 transverse error ratio, N = 100 over 200",ratioTransverse,3.5);
    check(ratioNonUniform>=3.5,"L2 non-uniform error ratio, N = 100 over 200",ratioNonUniform,3.5);
}

// L3: one element of a calorically perfect gas expanded isentropically from rest to Mach 3.
void idealNozzle() {
    const Gas gas{1.4,287.05};
    const Medium medium=Medium::perfectGas(gas);
    const double y[1]={1.0};
    const double t0=3000,mach=3,cp=gas.gamma*gas.specificR/(gas.gamma-1);
    const double te=t0/(1+0.5*(gas.gamma-1)*mach*mach);
    const double ue=mach*std::sqrt(gas.gamma*gas.specificR*te);
    const double pe=101325.0,rho=pe/(gas.specificR*te),area=0.01;
    ledger::Inputs in;
    ledger::Element e;
    e.massFlow=rho*ue*area;
    e.axialVelocity=ue;
    e.pressureForce=pe*area;
    e.thermalEnthalpy=medium.enthalpy(te,y)-ledger::zeroEnthalpy(medium,y);
    in.elements.push_back(e);
    in.availablePower=e.massFlow*(medium.enthalpy(t0,y)-ledger::zeroEnthalpy(medium,y));
    const ledger::Ledger l=ledger::evaluate(in);
    const double thermal=te/t0;
    const double eta=(1-thermal)*std::pow(1+1/(gas.gamma*mach*mach),2);
    const double credit=eta-(1-thermal);
    std::printf("L3 analytic: thermal %.12f eta %.12f credit %.12f; cp T0 %.6e against the medium's %.6e J/kg\n",thermal,eta,credit,
                cp*t0,in.availablePower/e.massFlow);
    check(std::fabs(l.thermal/l.availablePower-thermal)<=1e-12,"L3 thermal fraction",std::fabs(l.thermal/l.availablePower-thermal),1e-12);
    check(std::fabs(l.efficiency-eta)<=1e-12,"L3 eta",std::fabs(l.efficiency-eta),1e-12);
    check(std::fabs(l.pressureCredit/l.availablePower-credit)<=1e-12,"L3 pressure credit fraction",
          std::fabs(l.pressureCredit/l.availablePower-credit),1e-12);
    check(std::fabs(l.residual/l.availablePower)<=1e-12,"L3 residual fraction",std::fabs(l.residual/l.availablePower),1e-12);
}

// L5: the band rule on a hand example.
void bandRule() {
    ledger::Band band;
    band.central=100;
    band.contributions={{ledger::Source::Discretization,"mesh",-2,3},{ledger::Source::Model,"a",1,4},
                        {ledger::Source::Model,"b",-5,-1},{ledger::Source::Settling,"scatter",-0.5,0.5}};
    auto near=[](const char* name,double value,double expected) {
        check(std::fabs(value-expected)<=1e-12,name,std::fabs(value-expected),1e-12);
    };
    near("L5 lower edge",band.lower(),92.5);
    near("L5 upper edge",band.upper(),107.5);
    near("L5 quadrature below",band.quadratureBelow(),std::sqrt(4+25+0.25));
    near("L5 quadrature above",band.quadratureAbove(),std::sqrt(9+16+0.25));
    near("L5 model subtotal below",band.below(ledger::Source::Model),5);
    near("L5 model subtotal above",band.above(ledger::Source::Model),4);
}

// L6: the relativistic extension (LEDGER.md, Relativistic elements).
void relativisticExtension() {
    constexpr double c=299792458.0;
    // (a) The low-speed limit on L1's sets (the same seed and draws).
    {
        std::mt19937_64 rng(20261129);
        std::uniform_real_distribution<double> unit(0.0,1.0);
        double worst=0,worstEta=0,fastestJet=0,worstCold=0,worstColdEta=0;
        for(int set=0;set<1000;++set) {
            ledger::Inputs in;
            const int count=1+static_cast<int>(unit(rng)*40);
            double kinetic=0;
            for(int k=0;k<count;++k) {
                ledger::Element e;
                e.massFlow=1e-3+unit(rng)*10;
                e.axialVelocity=(2*unit(rng)-1)*5000;
                e.transverseSpeed=unit(rng)*2000;
                e.pressureForce=unit(rng)*1e4;
                e.unmixedEnthalpy=unit(rng)*1e6;
                e.boundEnthalpy=unit(rng)*5e6;
                e.thermalEnthalpy=unit(rng)*5e6;
                kinetic+=0.5*e.massFlow*(e.axialVelocity*e.axialVelocity+e.transverseSpeed*e.transverseSpeed);
                in.elements.push_back(e);
            }
            in.availablePower=1e6+unit(rng)*1e9;
            in.wallHeat=(2*unit(rng)-1)*1e7;
            in.storage=(2*unit(rng)-1)*1e7;
            const ledger::Ledger a=ledger::evaluate(in);
            in.relativistic=true;
            const ledger::Ledger b=ledger::evaluate(in);
            const double scale=std::max({in.availablePower,kinetic,a.jetPower,a.bound+a.thermal+a.unmixed});
            const double pairs[][2]={{a.momentumFlow,b.momentumFlow},{a.thrust,b.thrust},{a.kineticPower,b.kineticPower},
                                     {a.transverse,b.transverse},{a.nonUniform,b.nonUniform},{a.jetPower,b.jetPower},
                                     {a.pressureCredit,b.pressureCredit},{a.residual,b.residual},{a.unmixed,b.unmixed},
                                     {a.bound,b.bound},{a.thermal,b.thermal},{a.wallHeat,b.wallHeat},{a.storage,b.storage}};
            for(const auto& p:pairs) worst=std::max(worst,std::fabs(p[0]-p[1])/scale);
            worst=std::max(worst,std::fabs(a.massFlow-b.massFlow)/a.massFlow);
            worstEta=std::max(worstEta,std::fabs(a.efficiency-b.efficiency)/std::max(1.0,a.efficiency));
            const double uF=a.thrust/a.massFlow;
            fastestJet=std::max(fastestJet,uF*uF/(c*c));
            // L6e: the same set without its pressure forces, so every speed is at most 5.4 km/s.
            ledger::Inputs cold=in;
            cold.relativistic=false;
            for(auto& e:cold.elements) e.pressureForce=0;
            const ledger::Ledger a0=ledger::evaluate(cold);
            cold.relativistic=true;
            const ledger::Ledger b0=ledger::evaluate(cold);
            const double scale0=std::max({in.availablePower,kinetic,a0.jetPower,a0.bound+a0.thermal+a0.unmixed});
            const double pairs0[][2]={{a0.momentumFlow,b0.momentumFlow},{a0.thrust,b0.thrust},{a0.kineticPower,b0.kineticPower},
                                      {a0.transverse,b0.transverse},{a0.nonUniform,b0.nonUniform},{a0.jetPower,b0.jetPower},
                                      {a0.pressureCredit,b0.pressureCredit},{a0.residual,b0.residual}};
            for(const auto& p:pairs0) worstCold=std::max(worstCold,std::fabs(p[0]-p[1])/scale0);
            worstColdEta=std::max(worstColdEta,std::fabs(a0.efficiency-b0.efficiency)/std::max(1.0,a0.efficiency));
        }
        check(worst<=1e-9,"L6a low-speed limit, every line, of the scale",worst,1e-9);
        check(worstEta<=1e-9,"L6a low-speed limit, eta",worstEta,1e-9);
        std::printf("L6a the fastest jet speed F / mdot in the sets: (u_F / c)^2 = %.3e\n",fastestJet);
        check(worstCold<=1e-9,"L6e low-speed limit without pressure, every line",worstCold,1e-9);
        check(worstColdEta<=1e-9,"L6e low-speed limit without pressure, eta",worstColdEta,1e-9);
    }
    // (b) The identities on relativistic sets.
    {
        std::mt19937_64 rng(20261130);
        std::uniform_real_distribution<double> unit(0.0,1.0);
        double worstKinetic=0,worstJet=0,worstResidual=0,lowestNonUniform=0,lowestTransverse=0;
        for(int set=0;set<1000;++set) {
            ledger::Inputs in;
            in.relativistic=true;
            const int count=1+static_cast<int>(unit(rng)*40);
            for(int k=0;k<count;++k) {
                ledger::Element e;
                e.massFlow=1e-3+unit(rng)*10;
                e.axialVelocity=(2*unit(rng)-1)*10*c;
                e.transverseSpeed=unit(rng)*10*c;
                e.pressureForce=unit(rng)*1e4;
                e.unmixedEnthalpy=unit(rng)*1e6;
                e.boundEnthalpy=unit(rng)*5e6;
                e.thermalEnthalpy=unit(rng)*5e6;
                in.elements.push_back(e);
            }
            double kinetic=0;
            for(const auto& e:in.elements) {
                const double u2=e.axialVelocity*e.axialVelocity+e.transverseSpeed*e.transverseSpeed;
                kinetic+=e.massFlow*u2/(std::sqrt(1+u2/(c*c))+1);
            }
            in.availablePower=unit(rng)*2*kinetic;
            in.wallHeat=(2*unit(rng)-1)*1e-2*kinetic;
            in.storage=(2*unit(rng)-1)*1e-2*kinetic;
            in.radiated=unit(rng)*1e-2*kinetic;
            in.radiatedMomentum=(2*unit(rng)-1)*1e-2*kinetic/c;
            const ledger::Ledger l=ledger::evaluate(in);
            const double u=l.momentumFlow/l.massFlow;
            const double momentumPower=l.massFlow*u*u/(std::sqrt(1+u*u/(c*c))+1);
            const double scale=std::max({in.availablePower,kinetic,l.jetPower});
            worstKinetic=std::max(worstKinetic,std::fabs(kinetic-(momentumPower+l.nonUniform+l.transverse))/scale);
            worstJet=std::max(worstJet,std::fabs(l.jetPower-(momentumPower+l.pressureCredit))/scale);
            const double lines=l.unmixed+l.bound+l.thermal+l.transverse+l.nonUniform+l.wallHeat+l.storage+l.radiated;
            worstResidual=std::max(worstResidual,std::fabs(l.residual-(in.availablePower-l.jetPower-lines+l.pressureCredit))/scale);
            lowestNonUniform=std::min(lowestNonUniform,l.nonUniform/kinetic);
            lowestTransverse=std::min(lowestTransverse,l.transverse/kinetic);
        }
        check(worstKinetic<=1e-12,"L6b kinetic = momentum + non-uniform + transverse",worstKinetic,1e-12);
        check(worstJet<=1e-12,"L6b jet = momentum + pressure credit",worstJet,1e-12);
        check(worstResidual<=1e-12,"L6b residual closes the lines",worstResidual,1e-12);
        check(lowestNonUniform>=-1e-12,"L6b non-uniform never negative (lowest, of kinetic)",lowestNonUniform,-1e-12);
        check(lowestTransverse>=-1e-12,"L6b transverse never negative (lowest, of kinetic)",lowestTransverse,-1e-12);
    }
    // (c) The relativistic cone.
    {
        const double alpha=15*std::numbers::pi/180,beta=0.81,gamma=1/std::sqrt(1-beta*beta),u=gamma*beta*c;
        const double lambda=0.5*(1+std::cos(alpha)),gammaF=std::sqrt(1+(lambda*u/c)*(lambda*u/c));
        const double eta=(gammaF-1)/(gamma-1);
        struct Out { double axial,ratio,eta; };
        auto cone=[&](int n) {
            ledger::Inputs in;
            in.relativistic=true;
            double kinetic=0;
            for(int k=0;k<n;++k) {
                const double a=alpha*k/n,b=alpha*(k+1)/n,theta=0.5*(a+b);
                ledger::Element e;
                e.massFlow=std::cos(a)-std::cos(b);
                e.axialVelocity=u*std::cos(theta);
                e.transverseSpeed=u*std::sin(theta);
                kinetic+=e.massFlow*(gamma-1)*c*c;
                in.elements.push_back(e);
            }
            in.availablePower=kinetic;
            const ledger::Ledger l=ledger::evaluate(in);
            return Out{l.axialFraction,l.thrustRatio,l.efficiency};
        };
        const Out c100=cone(100),c200=cone(200),c400=cone(400);
        std::printf("L6c analytic: lambda %.9f eta %.9f (gamma %.6f, gamma_F %.6f)\n",lambda,eta,gamma,gammaF);
        check(std::fabs(c400.axial-lambda)<=1e-5,"L6c axial fraction at N = 400",std::fabs(c400.axial-lambda),1e-5);
        check(std::fabs(c400.ratio-lambda)<=1e-5,"L6c thrust ratio at N = 400",std::fabs(c400.ratio-lambda),1e-5);
        check(std::fabs(c400.eta-eta)<=1e-5,"L6c eta at N = 400",std::fabs(c400.eta-eta),1e-5);
        const double r1=std::fabs(c100.axial-lambda)/std::fabs(c200.axial-lambda);
        const double r2=std::fabs(c100.ratio-lambda)/std::fabs(c200.ratio-lambda);
        const double r3=std::fabs(c100.eta-eta)/std::fabs(c200.eta-eta);
        check(r1>=3.5,"L6c axial fraction error ratio, N = 100 over 200",r1,3.5);
        check(r2>=3.5,"L6c thrust ratio error ratio, N = 100 over 200",r2,3.5);
        check(r3>=3.5,"L6c eta error ratio, N = 100 over 200",r3,3.5);
    }
}
} // namespace

int main() {
    identity();
    coneFlow();
    idealNozzle();
    bandRule();
    relativisticExtension();
    std::printf("%d failed\n",failures);
    return failures?1:0;
}
