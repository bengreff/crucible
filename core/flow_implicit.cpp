// The implicit prototype (docs/evidence/IMPLICIT_PROTOTYPE.md, its criteria written before this file): BDF2 in
// physical time, solved by dual time with LU-SGS sweeps. Kept apart from flow.cpp, so the explicit march's code
// and arithmetic are not touched.
#include "core/flow.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>

namespace crucible {
namespace {
double sq(double x) { return x*x; }
// The change of the convective flux through the area vector (sz, sr) of a cell at (w, a, E, y) when its conserved
// state changes by du (bulk, then ns partial densities, then nt turbulence variables rho k, rho omega): the Jacobian's
// product at fixed composition, the pressure's change from dp/d(rho e) = gamma - 1 and dp/d(rho) = p / rho - (gamma - 1) e,
// gamma = rho a^2 / p the frozen one, rho e = E - rho |u|^2 / 2 - rho k. The sweeps' approximation only; the residual keeps
// the scheme's flux and the full thermodynamics.
void fluxChange(const Primitive& w, double a, double energy, const double* y, std::size_t ns, const double* turbulence,
                std::size_t nt, const double* du, double sz, double sr, double* out) {
    const double un=w.uz*sz+w.ur*sr, gamma=w.rho*a*a/w.p, kinetic=0.5*(sq(w.uz)+sq(w.ur));
    double e=energy/w.rho-kinetic;
    if(nt) e-=turbulence[0]/w.rho;
    const double dm=du[1]*sz+du[2]*sr, dun=(dm-un*du[0])/w.rho;
    double dp=(gamma-1)*(du[3]-w.uz*du[1]-w.ur*du[2]+kinetic*du[0])+(w.p/w.rho-(gamma-1)*e)*du[0];
    if(nt) dp-=(gamma-1)*du[4+ns];
    out[0]=dm;
    out[1]=du[1]*un+w.rho*w.uz*dun+dp*sz;
    out[2]=du[2]*un+w.rho*w.ur*dun+dp*sr;
    out[3]=(du[3]+dp)*un+(energy+w.p)*dun;
    for(std::size_t k=0;k<ns;++k) out[4+k]=du[4+k]*un+w.rho*y[k]*dun;
    for(std::size_t k=0;k<nt;++k) out[4+ns+k]=du[4+ns+k]*un+turbulence[k]*dun;
}
}

// LU-SGS (Yoon and Jameson) on the Rusanov split: a face's flux changes by (J_S(U_q) + l) dU_q / 2 from its own
// cell q and (J_S(U_p) - l) dU_p / 2 from the other, p, with S its area vector out of q and l its spectral radius
// times its area, the larger of the two cells' |u . S| + a |S|. The own-cell Jacobians are dropped (their sum over
// a cell's faces vanishes but for the axisymmetric pressure term), leaving the scalar diagonal
// V / (a dt) + (1/2 + 1/pseudoCfl) sum(l); the off-diagonal products are evaluated at the iterate's cell states.
// With transport each face also carries the viscous flux's thin-layer estimate l_v (U_q - U_p), l_v = nu |S|^2 / V
// with nu the larger cell's largest diffusivity as Flow::stableDt takes it and V the two cells' mean volume (the
// cell's own at a boundary face): l_v on the diagonal, 2 l_v / pseudoCfl more on it for the pseudo-time step (stableDt's
// diffusive rate), and -l_v dU_p off it.
// On entry implicitDelta_ holds the right-hand side -V d / (a dt); on return the update.
// The other smoothers (IMPLICIT_TIER1.md part 2, check S; not yet built or checked) solve the same block system
// D dU_q + sum_p A_qp dU_p = b_q, A_qp dU_p = (J_S(U_p) dU_p - l dU_p) / 2 - l_v dU_p with S the face's area vector out
// of q, which LU-SGS's two sweeps factor approximately: RedBlack takes `sweeps` passes of a red then a black colour
// ((i + j) even, then odd), each cell from all four neighbours' current increments (a colour's cells depend only on the
// other colour's, so on a device all of a colour at once); Jacobi takes `sweeps` passes, every cell from its neighbours'
// increments of the pass before. Both start from dU = 0.
void Flow::implicitSweeps(double diagonalTime,double pseudoCfl,Smoother smoother,int sweeps) {
    const auto& m=mesh_;const int nz=m.nz,nr=m.nr;const std::size_t nv=4+ns_+nt_;
    const bool viscous=medium_.hasTransport();
    auto rate=[&](std::size_t q,double sz,double sr) {
        const auto& w=primitives_[q];
        return std::abs(w.uz*sz+w.ur*sr)+sound_[q]*std::hypot(sz,sr);
    };
    if(viscous) {
        implicitNu_.resize(m.cells.size());
        for(std::size_t q=0;q<m.cells.size();++q) {
            const double* y=fractions_.data()+q*nw_;const double rho=primitives_[q].rho;
            double nu=std::max(4.0/3*viscosity_[q],conductivity_[q]/medium_.cv(temperature_[q],y))/rho;
            for(std::size_t k=0;k<ns_;++k) nu=std::max(nu,diffusion_[q*ns_+k]);
            if(nt_) {
                const auto& tu=definition_.turbulence;
                nu=std::max({nu,4.0/3*(viscosity_[q]+eddy_[q])/rho,(conductivity_[q]+eddyConductivity_[q])/(medium_.cv(temperature_[q],y)*rho)});
                for(std::size_t k=0;k<ns_;++k) nu=std::max(nu,diffusion_[q*ns_+k]+eddy_[q]/(rho*tu.schmidt));
            }
            implicitNu_[q]=nu;
        }
        implicitAxialViscous_.resize(implicitAxialRate_.size());implicitRadialViscous_.resize(implicitRadialRate_.size());
    }
    auto viscousRate=[&](std::ptrdiff_t p,std::ptrdiff_t q,double area2) {
        double nu=0,volume=0;int n=0;
        for(std::ptrdiff_t c:{p,q}) if(c>=0) { nu=std::max(nu,implicitNu_[static_cast<std::size_t>(c)]);volume+=m.cells[static_cast<std::size_t>(c)].volume;++n; }
        return nu*area2*n/volume;
    };
    for(int i=0;i<=nz;++i) for(int j=0;j<nr;++j) {
        const double area=m.axialArea(i,j);double r=0;
        if(i>0) r=rate(m.index(i-1,j),area,0);
        if(i<nz) r=std::max(r,rate(m.index(i,j),area,0));
        implicitAxialRate_[static_cast<std::size_t>(i)*nr+j]=r;
        if(viscous) implicitAxialViscous_[static_cast<std::size_t>(i)*nr+j]=viscousRate(i>0?static_cast<std::ptrdiff_t>(m.index(i-1,j)):-1,
                                                                                     i<nz?static_cast<std::ptrdiff_t>(m.index(i,j)):-1,sq(area));
    }
    for(int i=0;i<nz;++i) for(int j=0;j<=nr;++j) {
        const auto s=m.radialAreaVector(i,j);double r=0;
        if(j>0) r=rate(m.index(i,j-1),s[0],s[1]);
        if(j<nr) r=std::max(r,rate(m.index(i,j),s[0],s[1]));
        implicitRadialRate_[static_cast<std::size_t>(i)*(nr+1)+j]=r;
        if(viscous) implicitRadialViscous_[static_cast<std::size_t>(i)*(nr+1)+j]=viscousRate(j>0?static_cast<std::ptrdiff_t>(m.index(i,j-1)):-1,
                                                                                         j<nr?static_cast<std::ptrdiff_t>(m.index(i,j)):-1,sq(s[0])+sq(s[1]));
    }
    auto axial=[&](int i,int j) { return implicitAxialRate_[static_cast<std::size_t>(i)*nr+j]; };
    auto radial=[&](int i,int j) { return implicitRadialRate_[static_cast<std::size_t>(i)*(nr+1)+j]; };
    auto axialViscous=[&](int i,int j) { return viscous?implicitAxialViscous_[static_cast<std::size_t>(i)*nr+j]:0.0; };
    auto radialViscous=[&](int i,int j) { return viscous?implicitRadialViscous_[static_cast<std::size_t>(i)*(nr+1)+j]:0.0; };
    for(int i=0;i<nz;++i) for(int j=0;j<nr;++j) {
        const std::size_t q=m.index(i,j);
        implicitDiagonal_[q]=m.cells[q].volume/diagonalTime+(0.5+1/pseudoCfl)*(axial(i,j)+axial(i+1,j)+radial(i,j)+radial(i,j+1));
        if(viscous) implicitDiagonal_[q]+=(1+2/pseudoCfl)*(axialViscous(i,j)+axialViscous(i+1,j)+radialViscous(i,j)+radialViscous(i,j+1));
    }
    std::vector<double> change(nv),upper(nv);
    // acc += sign ((J_S(U_p) du - l du) / 2 - l_v du), du the increment of cell p in `from`.
    auto offDiagonalFrom=[&](const std::vector<double>& from,std::size_t p,double sz,double sr,double l,double lv,double sign,double* acc) {
        const double* du=from.data()+p*nv;
        fluxChange(primitives_[p],sound_[p],stage_[p][3],fractions_.data()+p*nw_,ns_,turbulenceStage_.data()+p*nt_,nt_,du,sz,sr,change.data());
        if(!viscous) { for(std::size_t k=0;k<nv;++k) acc[k]+=sign*0.5*(change[k]-l*du[k]); }
        else for(std::size_t k=0;k<nv;++k) acc[k]+=sign*(0.5*(change[k]-l*du[k])-lv*du[k]);
    };
    auto offDiagonal=[&](std::size_t p,double sz,double sr,double l,double lv,double sign,double* acc) {
        offDiagonalFrom(implicitDelta_,p,sz,sr,l,lv,sign,acc);
    };
    if(smoother!=Smoother::LuSgs) {
        // dU_q = (b_q - sum_p A_qp dU_p) / D_q over the four faces of q, the neighbours' increments read from `from`.
        std::vector<double> sum(nv);
        auto solveCell=[&](int i,int j,const std::vector<double>& from) {
            const std::size_t q=m.index(i,j);
            std::fill(sum.begin(),sum.end(),0.0);
            if(i>0) offDiagonalFrom(from,m.index(i-1,j),-m.axialArea(i,j),0,axial(i,j),axialViscous(i,j),1,sum.data());
            if(i<nz-1) offDiagonalFrom(from,m.index(i+1,j),m.axialArea(i+1,j),0,axial(i+1,j),axialViscous(i+1,j),1,sum.data());
            if(j>0) { const auto s=m.radialAreaVector(i,j);offDiagonalFrom(from,m.index(i,j-1),-s[0],-s[1],radial(i,j),radialViscous(i,j),1,sum.data()); }
            if(j<nr-1) { const auto s=m.radialAreaVector(i,j+1);offDiagonalFrom(from,m.index(i,j+1),s[0],s[1],radial(i,j+1),radialViscous(i,j+1),1,sum.data()); }
            double* d=implicitDelta_.data()+q*nv;const double* b=implicitRhs_.data()+q*nv;
            for(std::size_t k=0;k<nv;++k) d[k]=(b[k]-sum[k])/implicitDiagonal_[q];
        };
        implicitRhs_=implicitDelta_;
        std::fill(implicitDelta_.begin(),implicitDelta_.end(),0.0);
        const int passes=std::max(sweeps,1);
        if(smoother==Smoother::RedBlack) {
            // In place: a colour's cells read only the other colour's increments, so the pass order within it is free.
            for(int s=0;s<passes;++s) for(int colour=0;colour<2;++colour)
                for(int i=0;i<nz;++i) for(int j=(i+colour)%2;j<nr;j+=2) solveCell(i,j,implicitDelta_);
        } else {
            for(int s=0;s<passes;++s) {
                implicitOld_=implicitDelta_;
                for(int i=0;i<nz;++i) for(int j=0;j<nr;++j) solveCell(i,j,implicitOld_);
            }
        }
        return;
    }
    // Forward: (D + L) dU* = b, the lower neighbours (i - 1, j) and (i, j - 1) already swept.
    for(int i=0;i<nz;++i) for(int j=0;j<nr;++j) {
        const std::size_t q=m.index(i,j);double* d=implicitDelta_.data()+q*nv;
        if(i>0) offDiagonal(m.index(i-1,j),-m.axialArea(i,j),0,axial(i,j),axialViscous(i,j),-1,d);
        if(j>0) { const auto s=m.radialAreaVector(i,j);offDiagonal(m.index(i,j-1),-s[0],-s[1],radial(i,j),radialViscous(i,j),-1,d); }
        for(std::size_t k=0;k<nv;++k) d[k]/=implicitDiagonal_[q];
    }
    // Backward: dU = dU* - D^-1 U dU, the upper neighbours (i + 1, j) and (i, j + 1) already final.
    for(int i=nz-1;i>=0;--i) for(int j=nr-1;j>=0;--j) {
        const std::size_t q=m.index(i,j);double* d=implicitDelta_.data()+q*nv;
        std::fill(upper.begin(),upper.end(),0.0);
        if(i<nz-1) offDiagonal(m.index(i+1,j),m.axialArea(i+1,j),0,axial(i+1,j),axialViscous(i+1,j),1,upper.data());
        if(j<nr-1) { const auto s=m.radialAreaVector(i,j+1);offDiagonal(m.index(i,j+1),s[0],s[1],radial(i,j+1),radialViscous(i,j+1),1,upper.data()); }
        for(std::size_t k=0;k<nv;++k) d[k]-=upper[k]/implicitDiagonal_[q];
    }
}

double Flow::implicitStep(double dt,const ImplicitControl& control) {
    if(!(dt>0)) throw std::invalid_argument("Step interval must be positive.");
    if(!active_.empty() || !within_.empty()) throw std::runtime_error("The implicit step runs one level without regions.");
    const auto& m=mesh_;const std::size_t n=state_.size(),nv=4+ns_+nt_;
    const bool viscous=medium_.hasTransport(),walls=nt_ && definition_.turbulence.wallFunctions;
    const bool history=implicitPreviousDt_>0 && implicitEndTime_==time_ && implicitEndSteps_==steps_;
    // The explicit step's stable interval, for the record, and with turbulence the source coefficients at the start,
    // which its refresh computes, as the explicit step takes them. Without transport or turbulence nothing is
    // refreshed, as before.
    implicitStats_.lastExplicitDt=(nt_ || viscous)?stableDt():0.0;
    beginStep();
    const std::vector<Conserved> start=state_;
    const std::vector<double> startSpecies=species_;
    implicitKnown_.resize(n*nv);implicitDelta_.resize(n*nv);implicitDiagonal_.resize(n);
    implicitAxialRate_.resize(static_cast<std::size_t>(m.nz+1)*m.nr);
    implicitRadialRate_.resize(static_cast<std::size_t>(m.nz)*(m.nr+1));
    double total=0;
    for(const auto& c:m.cells) total+=c.volume;
    std::vector<double> trial(ns_),trialTurbulence(nt_);
    const auto increment=[&](std::size_t q,std::size_t k) { return implicitPreviousIncrement_[q*nv+k]; };
    const auto prescribed=[&](std::size_t q) { return walls && prescribedCell_[q]; };
    // A closure's projection with the state (bulk, species, turbulence) swapped in.
    const auto project=[&](std::vector<Conserved>& u,std::vector<double>& y,std::vector<double>& t) {
        state_.swap(u);species_.swap(y);turbulence_.swap(t);
        try { control.project(); } catch(...) { state_.swap(u);species_.swap(y);turbulence_.swap(t);throw; }
        state_.swap(u);species_.swap(y);turbulence_.swap(t);
    };
    // Why each attempt failed, for the error: the stage and the first cell it failed at.
    std::string firstWhy,lastWhy;
    for(int attempt=0;attempt<14;++attempt) {
        double retry=0.5*dt;  // the next attempt's step: half, or the time error's choice
        // BDF2 on the steps h_(n-1), h = dt, w = h / h_(n-1): U - U^n - c (increment) = a h R(U), a = (1 + w) / (1 + 2 w),
        // c = w^2 / (1 + 2 w) (a = 2/3, c = 1/3 at w = 1); backward Euler (a = 1, c = 0) without a history.
        double a=1,c=0;
        if(history) { const double w=dt/implicitPreviousDt_;a=(1+w)/(1+2*w);c=w*w/(1+2*w); }
        Attempt booked{};
        BoundaryRates rates;
        bool failed=false;
        std::string why;
        const auto fail=[&](const char* stage,std::size_t q) { why=std::string(stage)+(q<n?" at cell "+std::to_string(q):""); };
        // A cell's density, thermal energy over the floor, rho k and rho omega, for the error.
        const auto show=[&](const char* label,const Conserved& u,const double* y,const double* t) {
            double sum=0;
            for(std::size_t k=0;k<ns_;++k) sum+=std::max(y[k],0.0);
            const double floor=sum>0?medium_.energyFloorOfClipped(y)/sum:0.0;
            char text[256];
            std::snprintf(text,sizeof text," %s: rho %.6e, e - floor - k %.6e, rho k %.6e, rho omega %.6e;",label,u[0],
                          (u[3]-(sq(u[1])+sq(u[2]))/(2*u[0]))/u[0]-floor-(nt_?t[0]/u[0]:0.0),nt_?t[0]:0.0,nt_?t[1]:0.0);
            why+=text;
        };
        int it=0;
        double defect=0,first=0,turbulenceDefect=0,firstTurbulence=0;
        // The first half source, from the start's rho k and rho omega with the start's coefficients.
        if(nt_) {
            turbulence_=turbulenceStart_;
            turbulenceSource(state_,turbulence_,sourcesStart_,0.5*dt,ghostWidth()-1);
            for(std::size_t q=0;q<n && !failed;++q)
                if((failed=!admissible(state_[q],species_.data()+q*ns_,turbulence_.data()+q*nt_))) {
                    fail("the first half source",q);
                    show("after",state_[q],species_.data()+q*ns_,turbulence_.data()+q*nt_);
                    show("start",state_[q],species_.data()+q*ns_,turbulenceStart_.data()+q*nt_);
                    char text[64];
                    std::snprintf(text,sizeof text," T %.6g K, dt %.6e s",temperature_[q],dt);
                    why+=text;
                }
        }
        if(!failed) for(std::size_t q=0;q<n;++q) {
            double* known=implicitKnown_.data()+q*nv;
            // As U^n + c increment: (1 + c) U^n - c U^(n-1) rounds with a bias (about -6e-17 of U at c = 1/3) that does
            // not vanish when U^n = U^(n-1), and the budgets drift by it every step.
            for(int k=0;k<4;++k) known[k]=start[q][k]+(history?c*increment(q,k):0.0);
            for(std::size_t k=0;k<ns_;++k) known[4+k]=startSpecies[q*ns_+k]+(history?c*increment(q,4+k):0.0);
            for(std::size_t k=0;k<nt_;++k) known[4+ns_+k]=turbulence_[q*nt_+k]+(history?c*increment(q,4+ns_+k):0.0);
            // Where rho omega fell more than (1 + c) / c times over the last step, the history alone asks for rho omega
            // <= 0, the damping then halves it every iteration, and the cross-diffusion's destruction (|CD| / omega,
            // singular at omega = 0) takes the rest: 5.4 to 1.7e-118 in one step, then a NaN in the next first half
            // source at every step size (the run i20u at 8.975 ms, SPEED_PLAN.md 7.4). Half the step shrinks c at least
            // twofold.
            if(nt_ && !failed && !prescribed(q) && !(known[4+ns_+1]>0)) {
                failed=true;fail("the history's rho omega at or below 0",q);
                char text[96];
                std::snprintf(text,sizeof text," (%.6e from %.6e, c %.4g)",known[4+ns_+1],turbulence_[q*nt_+1],c);
                why+=text;
            }
        }
        // The igniter's mean power over [t, t + h], as the explicit step's.
        const auto& ig=definition_.igniter;
        igniterPower_=0;
        if(ig.energy>0) {
            const double overlap=std::min(time_+dt,ig.start+ig.duration)-std::max(time_,ig.start);
            if(overlap>0) igniterPower_=ig.energy/ig.duration*overlap/dt;
        }
        stage_=start;speciesStage_=startSpecies;
        if(nt_) turbulenceStage_=turbulence_;
        if(!failed && history && control.extrapolate) {
            const double w=dt/implicitPreviousDt_;
            // predictorOrder 2 (IMPLICIT_TIER1.md part 2, I2): the quadratic through the last two increments, D_n (the last)
            // and D_(n-1) (in implicitDelta_ since the last step's swap, intact until this attempt's first defect), in
            // Newton's form U^n + w D_n + g (D_n / h_n - D_(n-1) / h_(n-1)), g = h (h + h_n) / (h_n + h_(n-1)). On a retry
            // implicitDelta_ is the failed attempt's, so the linear predictor.
            const bool quadratic=control.predictorOrder==2 && attempt==0 && implicitHistoryDepth_>=2 && implicitPreviousDt2_>0 &&
                                 implicitDelta_.size()==n*nv;
            const double g=quadratic?dt*(dt+implicitPreviousDt_)/(implicitPreviousDt_+implicitPreviousDt2_):0.0;
            const auto older=[&](std::size_t q,std::size_t k) { return implicitDelta_[q*nv+k]; };
            const auto curve=[&](std::size_t q,std::size_t k) {
                return quadratic?g*(increment(q,k)/implicitPreviousDt_-older(q,k)/implicitPreviousDt2_):0.0;
            };
            for(std::size_t q=0;q<n;++q) {
                Conserved u{};
                for(int pass=0;pass<(quadratic?2:1);++pass) {
                    // The quadratic first; where it is not admissible, the linear predictor; neither: U^n.
                    // The linear predictor's arithmetic exactly as before when the quadratic is not taken.
                    const bool second=quadratic && pass==0;
                    for(int k=0;k<4;++k) { u[k]=start[q][k]+w*increment(q,k);if(second) u[k]+=curve(q,k); }
                    for(std::size_t k=0;k<ns_;++k) { trial[k]=startSpecies[q*ns_+k]+w*increment(q,4+k);if(second) trial[k]+=curve(q,4+k); }
                    for(std::size_t k=0;k<nt_;++k) {
                        trialTurbulence[k]=turbulence_[q*nt_+k]+w*increment(q,4+ns_+k);
                        if(second) trialTurbulence[k]+=curve(q,4+ns_+k);
                    }
                    if(admissible(u,trial.data(),nt_?trialTurbulence.data():nullptr)) {
                        stage_[q]=u;std::copy(trial.begin(),trial.end(),speciesStage_.begin()+static_cast<std::ptrdiff_t>(q*ns_));
                        std::copy(trialTurbulence.begin(),trialTurbulence.end(),turbulenceStage_.begin()+static_cast<std::ptrdiff_t>(q*nt_));
                        break;
                    }
                }
            }
        }
        std::array<double,4> scale{};
        std::array<double,2> turbulenceScale{};
        // I3 (IMPLICIT_TIER1.md part 2): the last depth + 1 iterates before (andersonX_) and after (andersonG_) each damped
        // update, packed per cell as the sweeps' unknowns, oldest first; restarted with each attempt.
        const std::size_t depth=control.andersonDepth>0?static_cast<std::size_t>(control.andersonDepth):0,cells=n*nv;
        std::size_t stored=0;bool weighted=false;
        if(depth) { andersonX_.assign((depth+1)*cells,0.0);andersonG_.assign((depth+1)*cells,0.0);andersonWeight_.assign(cells,0.0); }
        const auto pack=[&](double* out) {
            for(std::size_t q=0;q<n;++q) {
                double* o=out+q*nv;
                for(int k=0;k<4;++k) o[k]=stage_[q][k];
                for(std::size_t k=0;k<ns_;++k) o[4+k]=speciesStage_[q*ns_+k];
                for(std::size_t k=0;k<nt_;++k) o[4+ns_+k]=turbulenceStage_[q*nt_+k];
            }
        };
        if(!failed) try {
            for(;;++it) {
                if(control.project) project(stage_,speciesStage_,turbulenceStage_);
                if(walls) { Attempt scratch;if(!prescribe(stage_,speciesStage_,turbulenceStage_,scratch)) { failed=true;fail("the wall functions on an iterate",n);break; } }
                rates=rhs(stage_,speciesStage_,turbulenceStage_,rhs_,speciesRhs_,turbulenceRhs_,time_+dt);
                if(it==0) {
                    double r2=0,ra2=0,e2=0;std::array<double,2> t2{};
                    for(std::size_t q=0;q<n;++q) {
                        const double v=m.cells[q].volume;
                        r2+=v*sq(stage_[q][0]);ra2+=v*sq(stage_[q][0]*sound_[q]);e2+=v*sq(stage_[q][3]);
                        // Over the cells the transport sets: a wall cell's rho omega, the wall functions', is orders above.
                        if(!prescribed(q)) for(std::size_t k=0;k<nt_;++k) t2[k]+=v*sq(turbulence_[q*nt_+k]);
                    }
                    scale={std::sqrt(r2/total),std::sqrt(ra2/total),std::sqrt(ra2/total),std::sqrt(e2/total)};
                    for(std::size_t k=0;k<nt_;++k) turbulenceScale[k]=std::sqrt(t2[k]/total);
                }
                std::array<double,4> d2{};std::array<double,2> dt2{};
                for(std::size_t q=0;q<n;++q) {
                    const double* known=implicitKnown_.data()+q*nv;double* b=implicitDelta_.data()+q*nv;
                    const double v=m.cells[q].volume;
                    for(int k=0;k<4;++k) {
                        const double d=stage_[q][k]-known[k]-a*dt*rhs_[q][k];
                        d2[k]+=v*d*d;b[k]=-v/(a*dt)*d;
                    }
                    for(std::size_t k=0;k<ns_;++k)
                        b[4+k]=-v/(a*dt)*(speciesStage_[q*ns_+k]-known[4+k]-a*dt*speciesRhs_[q*ns_+k]);
                    // A prescribed cell's rho k and rho omega are the wall functions', not the transport's.
                    for(std::size_t k=0;k<nt_;++k) {
                        if(prescribed(q)) { b[4+ns_+k]=0;continue; }
                        const double d=turbulenceStage_[q*nt_+k]-known[4+ns_+k]-a*dt*turbulenceRhs_[q*nt_+k];
                        dt2[k]+=v*d*d;b[4+ns_+k]=-v/(a*dt)*d;
                    }
                }
                defect=0;
                for(int k=0;k<4;++k) defect=std::max(defect,std::sqrt(d2[k]/total)/scale[k]);
                turbulenceDefect=0;
                for(std::size_t k=0;k<nt_;++k) {
                    const double d=std::sqrt(dt2[k]/total);
                    turbulenceDefect=std::max(turbulenceDefect,turbulenceScale[k]>0?d/turbulenceScale[k]:d);
                }
                if(it==0) { first=defect;firstTurbulence=turbulenceDefect; }
                if(control.trace) {
                    if(nt_) std::printf("  implicit t %.6e attempt %d iteration %d defect %.4e turbulence %.4e\n",time_+dt,attempt,it,defect,turbulenceDefect);
                    else std::printf("  implicit t %.6e attempt %d iteration %d defect %.4e\n",time_+dt,attempt,it,defect);
                }
                if(!std::isfinite(defect) || !std::isfinite(turbulenceDefect)) { failed=true;fail("a non-finite defect",n);break; }
                if(std::max(defect,turbulenceDefect)<=control.tolerance || it==control.maxIterations) break;
                // pseudoCflMax (IMPLICIT_TIER1.md part 2, I1): the pseudo CFL grows as the defect falls (switched evolution
                // relaxation); off, the run's pseudo CFL as before.
                double pseudo=control.pseudoCfl;
                if(control.pseudoCflMax>0) {
                    const double d0=std::max(first,firstTurbulence),dm=std::max(defect,turbulenceDefect);
                    if(dm>0 && d0>dm) pseudo=std::min(control.pseudoCflMax,control.pseudoCfl*d0/dm);
                }
                implicitSweeps(a*dt,pseudo,control.smoother,control.smootherSweeps);
                // I3: the iterate before the update, in the history's newest slot (the oldest dropped when full).
                std::size_t slot=0;
                if(depth) {
                    if(stored==depth+1) {
                        std::copy(andersonX_.begin()+static_cast<std::ptrdiff_t>(cells),andersonX_.end(),andersonX_.begin());
                        std::copy(andersonG_.begin()+static_cast<std::ptrdiff_t>(cells),andersonG_.end(),andersonG_.begin());
                        --stored;
                    }
                    slot=stored++;
                    pack(andersonX_.data()+slot*cells);
                }
                // Each cell's update, damped until the cell is admissible (density and rho omega at most halved, rho k
                // floored at 0 in the iterate; the final state's clip is booked).
                for(std::size_t q=0;q<n;++q) {
                    const double* du=implicitDelta_.data()+q*nv;
                    const bool held=prescribed(q);
                    if(nt_ && control.turbulenceRelaxation>0) {
                        // I4 (IMPLICIT_TIER1.md part 2): the bulk and species damped alone with the turbulence as it was,
                        // then rho k and rho omega, scaled by the relaxation, damped alone with the new bulk.
                        double thetaB=1;
                        if(du[0]<-0.5*stage_[q][0]) thetaB=0.5*stage_[q][0]/(-du[0]);
                        Conserved u{};
                        const double* t0=turbulenceStage_.data()+q*nt_;
                        for(int halve=0;;++halve) {
                            for(int k=0;k<4;++k) u[k]=stage_[q][k]+thetaB*du[k];
                            for(std::size_t k=0;k<ns_;++k) trial[k]=speciesStage_[q*ns_+k]+thetaB*du[4+k];
                            if(admissible(u,trial.data(),t0)) break;
                            if(halve==20) { thetaB=0;break; }
                            thetaB*=0.5;
                        }
                        if(thetaB>0) { stage_[q]=u;std::copy(trial.begin(),trial.end(),speciesStage_.begin()+static_cast<std::ptrdiff_t>(q*ns_)); }
                        if(held) continue;
                        const double r=control.turbulenceRelaxation,dw=du[4+ns_+1],omega=t0[1];
                        double thetaT=r;
                        if(thetaT*dw<-0.5*omega) thetaT=0.5*omega/(-dw);
                        for(int halve=0;;++halve) {
                            for(std::size_t k=0;k<nt_;++k) trialTurbulence[k]=t0[k]+thetaT*du[4+ns_+k];
                            trialTurbulence[0]=std::max(trialTurbulence[0],0.0);
                            if(admissible(stage_[q],speciesStage_.data()+q*ns_,trialTurbulence.data())) break;
                            if(halve==20) { thetaT=0;break; }
                            thetaT*=0.5;
                        }
                        if(thetaT>0) std::copy(trialTurbulence.begin(),trialTurbulence.end(),turbulenceStage_.begin()+static_cast<std::ptrdiff_t>(q*nt_));
                        continue;
                    }
                    double theta=1;
                    if(du[0]<-0.5*stage_[q][0]) theta=0.5*stage_[q][0]/(-du[0]);
                    if(nt_ && !held) {
                        const double omega=turbulenceStage_[q*nt_+1],dw=du[4+ns_+1];
                        if(dw<-0.5*omega) theta=std::min(theta,0.5*omega/(-dw));
                    }
                    Conserved u{};
                    for(int halve=0;;++halve) {
                        for(int k=0;k<4;++k) u[k]=stage_[q][k]+theta*du[k];
                        for(std::size_t k=0;k<ns_;++k) trial[k]=speciesStage_[q*ns_+k]+theta*du[4+k];
                        for(std::size_t k=0;k<nt_;++k) trialTurbulence[k]=turbulenceStage_[q*nt_+k]+(held?0.0:theta*du[4+ns_+k]);
                        if(nt_) trialTurbulence[0]=std::max(trialTurbulence[0],0.0);
                        if(admissible(u,trial.data(),nt_?trialTurbulence.data():nullptr)) break;
                        if(halve==20) { theta=0;break; }
                        theta*=0.5;
                    }
                    if(theta>0) {
                        stage_[q]=u;std::copy(trial.begin(),trial.end(),speciesStage_.begin()+static_cast<std::ptrdiff_t>(q*ns_));
                        std::copy(trialTurbulence.begin(),trialTurbulence.end(),turbulenceStage_.begin()+static_cast<std::ptrdiff_t>(q*nt_));
                    }
                }
                // I3: the iterate after the update in the same slot; with two or more stored, the type-II Anderson mix
                // g_m - sum_i gamma_i (g_(i+1) - g_i), gamma the weighted least-squares fit of f_m = g_m - x_m by the
                // differences f_(i+1) - f_i (normal equations, a ridge of 1e-12 of their trace).
                if(depth) {
                    pack(andersonG_.data()+slot*cells);
                    if(stored>=2) {
                        if(!weighted) for(std::size_t q=0;q<n;++q) {
                            const double v=m.cells[q].volume;double* w=andersonWeight_.data()+q*nv;
                            for(std::size_t k=0;k<4;++k) w[k]=scale[k]>0?v/sq(scale[k]):0.0;
                            for(std::size_t k=0;k<ns_;++k) w[4+k]=scale[0]>0?v/sq(scale[0]):0.0;
                            for(std::size_t k=0;k<nt_;++k) w[4+ns_+k]=!prescribed(q) && turbulenceScale[k]>0?v/sq(turbulenceScale[k]):0.0;
                        }
                        weighted=true;
                        const std::size_t p=stored-1;
                        const double* X=andersonX_.data();const double* G=andersonG_.data();
                        // f_j at component c: G[j cells + c] - X[j cells + c]; column i: f_(i+1) - f_i.
                        const auto f=[&](std::size_t j,std::size_t c) { return G[j*cells+c]-X[j*cells+c]; };
                        std::vector<double> A(p*p,0.0),b(p,0.0),gamma(p,0.0);
                        for(std::size_t c=0;c<cells;++c) {
                            const double w=andersonWeight_[c];
                            if(w==0) continue;
                            const double last=f(p,c);
                            for(std::size_t i=0;i<p;++i) {
                                const double di=f(i+1,c)-f(i,c);
                                b[i]+=w*di*last;
                                for(std::size_t j=0;j<=i;++j) A[i*p+j]+=w*di*(f(j+1,c)-f(j,c));
                            }
                        }
                        double trace=0;
                        for(std::size_t i=0;i<p;++i) { for(std::size_t j=0;j<i;++j) A[j*p+i]=A[i*p+j];trace+=A[i*p+i]; }
                        for(std::size_t i=0;i<p;++i) A[i*p+i]+=1e-12*trace;
                        // Gaussian elimination with partial pivoting; a zero or non-finite pivot skips the mix.
                        bool solved=trace>0 && std::isfinite(trace);
                        for(std::size_t col=0;col<p && solved;++col) {
                            std::size_t pivot=col;
                            for(std::size_t r=col+1;r<p;++r) if(std::abs(A[r*p+col])>std::abs(A[pivot*p+col])) pivot=r;
                            if(!(std::abs(A[pivot*p+col])>0) || !std::isfinite(A[pivot*p+col])) { solved=false;break; }
                            if(pivot!=col) { for(std::size_t j=0;j<p;++j) std::swap(A[col*p+j],A[pivot*p+j]);std::swap(b[col],b[pivot]); }
                            for(std::size_t r=col+1;r<p;++r) {
                                const double factor=A[r*p+col]/A[col*p+col];
                                for(std::size_t j=col;j<p;++j) A[r*p+j]-=factor*A[col*p+j];
                                b[r]-=factor*b[col];
                            }
                        }
                        if(solved) for(std::size_t i=p;i-->0;) {
                            double s=b[i];
                            for(std::size_t j=i+1;j<p;++j) s-=A[i*p+j]*gamma[j];
                            gamma[i]=s/A[i*p+i];
                            if(!std::isfinite(gamma[i])) solved=false;
                        }
                        // Each cell takes the mix where it is admissible (rho k floored at 0, a wall-function cell's
                        // turbulence the update's), else keeps the update.
                        if(solved) for(std::size_t q=0;q<n;++q) {
                            const bool held=prescribed(q);
                            const auto mixed=[&](std::size_t c) {
                                double x=G[p*cells+c];
                                for(std::size_t i=0;i<p;++i) x-=gamma[i]*(G[(i+1)*cells+c]-G[i*cells+c]);
                                return x;
                            };
                            Conserved u{};
                            for(int k=0;k<4;++k) u[static_cast<std::size_t>(k)]=mixed(q*nv+static_cast<std::size_t>(k));
                            for(std::size_t k=0;k<ns_;++k) trial[k]=mixed(q*nv+4+k);
                            for(std::size_t k=0;k<nt_;++k) trialTurbulence[k]=held?turbulenceStage_[q*nt_+k]:mixed(q*nv+4+ns_+k);
                            if(nt_) trialTurbulence[0]=std::max(trialTurbulence[0],0.0);
                            if(!admissible(u,trial.data(),nt_?trialTurbulence.data():nullptr)) continue;
                            stage_[q]=u;std::copy(trial.begin(),trial.end(),speciesStage_.begin()+static_cast<std::ptrdiff_t>(q*ns_));
                            std::copy(trialTurbulence.begin(),trialTurbulence.end(),turbulenceStage_.begin()+static_cast<std::ptrdiff_t>(q*nt_));
                        }
                    }
                }
            }
        } catch(const std::runtime_error& e) { failed=true;why=std::string("iteration ")+std::to_string(it)+": "+e.what(); }
        // With the time error on, a step the inner iterations leave over their tolerance is redone at half: the time
        // error does not see rho k or rho omega. One accepted at 400 iterations took a thin nozzle cell's rho k from
        // 5.6 to 0.11 and its rho omega from 31 to 650, where the explicit run holds 5.5 and 29, and omega's collapse
        // followed 9 steps later (the run i20u at 8.89 ms, SPEED_PLAN.md 7.4).
        if(!failed && control.timeTolerance>0 && std::max(defect,turbulenceDefect)>control.tolerance) {
            failed=true;++implicitStats_.unconverged;
            char text[128];
            std::snprintf(text,sizeof text,"no convergence in %d iterations (defect %.3e, turbulence %.3e)",it,defect,turbulenceDefect);
            why=text;
        }
        if(!failed) {
            // The step from the last iterate's residual: U^(n+1) = U_known + a h R(U^(m)), and the increment U^(n+1) - U^n,
            // kept as the next step's history, before anything split after it: rho k and rho omega before the clip, the
            // bulk and species after the projection inside (part of the step's equations; it keeps rho, E and the
            // elements, so it moves the composition only along the equilibrium manifold).
            bool ok=true;
            for(std::size_t q=0;q<n;++q) {
                const double* known=implicitKnown_.data()+q*nv;double* step=implicitDelta_.data()+q*nv;
                for(int k=0;k<4;++k) next_[q][k]=known[k]+a*dt*rhs_[q][k];
                for(std::size_t k=0;k<ns_;++k) speciesNext_[q*ns_+k]=known[4+k]+a*dt*speciesRhs_[q*ns_+k];
                // rho k and rho omega are the last iterate's, admissible by its damping: they carry no budget, and the
                // update form's one further Jacobi step can take rho omega below 0 where the iterate is near tolerance
                // (the agreement run i5, SPEED_PLAN.md 7.3).
                for(std::size_t k=0;k<nt_;++k) {
                    turbulenceNext_[q*nt_+k]=turbulenceStage_[q*nt_+k];
                    step[4+ns_+k]=turbulenceNext_[q*nt_+k]-turbulence_[q*nt_+k];
                }
                clipTurbulence(turbulenceNext_,q);
            }
            sumClipped(booked);
            // With the projection inside, the final update's transported composition (unreacted over the step) is
            // projected before it is judged, as the iterates were: at the reacted gas's energy it can fall below the floor.
            try {
                if(control.project) project(next_,speciesNext_,turbulenceNext_);
                for(std::size_t q=0;q<n;++q) {
                    double* step=implicitDelta_.data()+q*nv;
                    for(int k=0;k<4;++k) step[k]=next_[q][k]-start[q][k];
                    for(std::size_t k=0;k<ns_;++k) step[4+k]=speciesNext_[q*ns_+k]-startSpecies[q*ns_+k];
                }
                for(std::size_t q=0;q<n && ok;++q)
                    if(!admissible(next_[q],speciesNext_.data()+q*ns_,nt_?turbulenceNext_.data()+q*nt_:nullptr)) {
                        ok=false;fail("the final update",q);
                        // What failed, with the start's and the last iterate's alongside.
                        show("final",next_[q],speciesNext_.data()+q*ns_,turbulenceNext_.data()+q*nt_);
                        show("iterate",stage_[q],speciesStage_.data()+q*ns_,turbulenceStage_.data()+q*nt_);
                        show("start",start[q],startSpecies.data()+q*ns_,turbulence_.data()+q*nt_);
                        why+=" dt "+std::to_string(dt)+", iterations "+std::to_string(it)+", defect "+std::to_string(defect);
                    }
                if(ok && walls && !(ok=prescribe(next_,speciesNext_,turbulenceNext_,booked))) fail("the wall functions on the final state",n);
                // The second half source, with the coefficients at the new state (the explicit second stage's).
                if(ok && nt_) {
                    refresh(next_,speciesNext_,turbulenceNext_,2);
                    transportProperties(2);transportGradients(1);eddyViscosity(true,1);
                    turbulenceSource(next_,turbulenceNext_,sources_,0.5*dt,1);
                    for(std::size_t q=0;q<n && ok;++q)
                        if(!(ok=admissible(next_[q],speciesNext_.data()+q*ns_,turbulenceNext_.data()+q*nt_))) fail("the second half source",q);
                }
            } catch(const std::runtime_error& e) { ok=false;why=std::string("the final state: ")+e.what(); }
            // The time error: the step's own increment against the predictor U^n + w (the last increment), per cell
            // over the start's own scales (rho; |m| with rho times the thermal energy; the internal energy above the
            // floor, k in it), as an RMS over the cells, each cell alike (a front in the thin nozzle gas counts as much
            // as the chamber). The predictor's error is O(h^2), so the next step is h (tolerance / error)^(1/2) times
            // 0.9, within [0.2, 2] h, and a step over the tolerance is redone at that.
            // With turbulence (IMPLICIT_TIER1.md, item 2), rho k and rho omega too: per cell the wall functions do not
            // prescribe, the increment less the predictor's over rho k + mu omega and over rho omega (mu the molecular
            // viscosity at the new state, as the second half source's refresh left it), as an RMS over those cells; the
            // error is the larger of the two RMS, so the bulk's is the same number as before and the step never longer.
            // Mode Rms (F2, IMPLICIT_TIER1.md part 2, not yet checked) takes the turbulence's part in the stopping rule's
            // norm instead: the volume-weighted RMS over the transported cells of the increment less the predictor, over
            // turbulenceScale (the RMS of rho k and of rho omega there), the larger of the two. The per-cell norm's terms
            // are summed in either mode for the probe (the cell with the largest share).
            double timeError=0,suggested=dt,bulkError=0,turbulenceError=0;
            ImplicitProbe probe;
            probe.firstTurbulenceDefect=firstTurbulence;
            if(ok && control.timeTolerance>0 && history) {
                const double w=dt/implicitPreviousDt_;
                const bool turbulent=nt_ && control.turbulenceTimeError!=TurbulenceTimeError::Off;
                double sum=0,turbulenceSum=0,largest=-1;
                std::array<double,2> rms2{};
                std::size_t transported=0;
                for(std::size_t q=0;q<n;++q) {
                    const Conserved& u0=start[q];
                    const double* step=implicitDelta_.data()+q*nv;
                    double partial=0;
                    for(std::size_t k=0;k<ns_;++k) partial+=std::max(startSpecies[q*ns_+k],0.0);
                    const double floor=partial>0?medium_.energyFloorOfClipped(startSpecies.data()+q*ns_)/partial:0.0;
                    const auto thermal=[&](const Conserved& u) { return u[3]-(sq(u[1])+sq(u[2]))/(2*u[0])-u[0]*floor; };
                    Conserved p{},e{};
                    for(int k=0;k<4;++k) { p[k]=u0[k]+w*increment(q,k);e[k]=u0[k]+step[k]; }
                    const double t0=thermal(u0);
                    const double er=(e[0]-p[0])/u0[0];
                    const double em2=(sq(e[1]-p[1])+sq(e[2]-p[2]))/(sq(u0[1])+sq(u0[2])+u0[0]*t0);
                    const double et=(p[0]>0?thermal(e)-thermal(p):std::numeric_limits<double>::infinity())/t0;
                    sum+=er*er+em2+et*et;
                    if(turbulent && !prescribed(q)) {
                        const double* tu=turbulence_.data()+q*nt_;
                        const double dk=step[4+ns_]-w*increment(q,4+ns_),dw=step[4+ns_+1]-w*increment(q,4+ns_+1);
                        const double ek=dk/(tu[0]+viscosity_[q]*tu[1]/u0[0]);
                        const double ew=dw/tu[1];
                        const double term=ek*ek+ew*ew;
                        turbulenceSum+=term;++transported;
                        const double v=m.cells[q].volume;
                        rms2[0]+=v*dk*dk;rms2[1]+=v*dw*dw;
                        if(term>largest) { largest=term;probe.cell=q; }
                    }
                }
                timeError=std::sqrt(sum/(3.0*static_cast<double>(n)));
                if(!std::isfinite(timeError)) timeError=std::numeric_limits<double>::infinity();
                bulkError=timeError;
                if(transported) {
                    if(control.turbulenceTimeError==TurbulenceTimeError::Cell)
                        turbulenceError=std::sqrt(turbulenceSum/(2.0*static_cast<double>(transported)));
                    else for(std::size_t k=0;k<2;++k) {
                        const double d=std::sqrt(rms2[k]/total);
                        turbulenceError=std::max(turbulenceError,turbulenceScale[k]>0?d/turbulenceScale[k]:d);
                    }
                    if(!std::isfinite(turbulenceError)) turbulenceError=std::numeric_limits<double>::infinity();
                    timeError=std::max(timeError,turbulenceError);
                    // The probe: the cell norm's largest term, its share of the sum, and the cell's place.
                    const std::size_t q=probe.cell;
                    probe.share=turbulenceSum>0?largest/turbulenceSum:0.0;
                    probe.volumeRatio=m.cells[q].volume/(total/static_cast<double>(n));
                    probe.omegaRatio=turbulenceScale[1]>0?turbulence_[q*nt_+1]/turbulenceScale[1]:0.0;
                    const int i=static_cast<int>(q/static_cast<std::size_t>(m.nr)),j=static_cast<int>(q%static_cast<std::size_t>(m.nr));
                    probe.besidePrescribed=(i>0 && prescribed(m.index(i-1,j))) || (i<m.nz-1 && prescribed(m.index(i+1,j))) ||
                                           (j>0 && prescribed(m.index(i,j-1))) || (j<m.nr-1 && prescribed(m.index(i,j+1)));
                }
                suggested=dt*std::clamp(0.9*std::sqrt(control.timeTolerance/std::max(timeError,1e-300)),0.2,2.0);
                if(timeError>control.timeTolerance) {
                    ok=false;retry=suggested;++implicitStats_.timeRejected;
                    why="the time error "+std::to_string(timeError)+" over "+std::to_string(control.timeTolerance);
                }
            }
            if(ok) {
                // The history: the increment before the last moves to implicitDelta_ (predictorOrder 2 reads it), valid
                // when this step had a history itself.
                implicitHistoryDepth_=history?2:1;implicitPreviousDt2_=history?implicitPreviousDt_:0.0;
                implicitPreviousIncrement_.swap(implicitDelta_);implicitPreviousDt_=dt;
                implicitProbe_=probe;
                state_.swap(next_);species_.swap(speciesNext_);
                if(nt_) turbulence_.swap(turbulenceNext_);
                time_+=dt;dt_=dt;++steps_;
                lastRates_=rates;
                integratedRates_.accumulate(rates,dt);
                if(nt_) { clippedTurbulentEnergy_+=booked.clipped;prescribedTurbulentEnergy_+=booked.prescribed; }
                // The budgets follow the state's recurrence: I(n+1) - I(n) = c (the last increment) + a h rate, so
                // mass - I stays where it was (the projection after the step keeps rho, E and the elements).
                const std::array<double,6> r={rates.heat,rates.mass,rates.energy,rates.correction,rates.netMomentum(),rates.grossMomentum()};
                for(std::size_t k=0;k<6;++k) implicitIncrement_[k]=(history?c*implicitIncrement_[k]:0.0)+a*dt*r[k];
                auto add=[](double& plain,double& compensation,double term) {
                    const double sum=plain+term;
                    compensation+=std::abs(plain)>=std::abs(term)?(plain-sum)+term:(term-sum)+plain;
                    plain=sum;
                };
                add(integratedHeat_,heatCompensation_,implicitIncrement_[0]);
                add(integratedMassFlux_,massCompensation_,implicitIncrement_[1]);
                add(integratedEnergyFlux_,energyCompensation_,implicitIncrement_[2]);
                add(integratedCorrection_,correctionCompensation_,implicitIncrement_[3]);
                add(integratedMomentumSource_,momentumCompensation_,implicitIncrement_[4]);
                integratedMomentumGross_+=implicitIncrement_[5];
                implicitEndTime_=time_;implicitEndSteps_=steps_;
                auto& s=implicitStats_;
                ++s.steps;s.iterations+=static_cast<std::uint64_t>(it);s.lastIterations=it;s.mostIterations=std::max(s.mostIterations,it);
                s.lastDefect=defect;s.lastFirstDefect=first;s.lastTurbulenceDefect=turbulenceDefect;s.lastTimeError=timeError;
                s.lastBulkTimeError=bulkError;s.lastTurbulenceTimeError=turbulenceError;
                if(turbulenceError>bulkError) ++s.turbulenceLimited;
                implicitSuggestedDt_=control.timeTolerance>0 && history?suggested:0.0;
                if(std::max(defect,turbulenceDefect)>control.tolerance) ++s.unconverged;
                return dt;
            }
        }
        ++rejectedSteps_;++implicitStats_.rejected;implicitStats_.rejectedIterations+=static_cast<std::uint64_t>(it);
        if(control.trace) std::printf("  implicit t %.6e attempt %d failed: %s\n",time_+dt,attempt,why.c_str());
        if(attempt==0) firstWhy=why;
        lastWhy=why;
        dt=retry;
    }
    throw std::runtime_error("Could not advance an admissible gas state after 14 implicit step reductions (the first: "+firstWhy+
                             "; the last: "+lastWhy+").");
}
}
