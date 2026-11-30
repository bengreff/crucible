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
} // namespace

int main() {
    identity();
    coneFlow();
    idealNozzle();
    bandRule();
    std::printf("%d failed\n",failures);
    return failures?1:0;
}
