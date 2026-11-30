#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include "core/flow.hpp"

// The gas step's limited piecewise-linear reconstruction, one rule for every regime (docs/evidence/MHD.md, section 10,
// step 1): Flow's axial slopes and radial profiles written once over any cell variable, so the gas step and the MHD
// step call the same code. The arithmetic is Flow::axialSlopes' and Flow::radialProfiles' as they were, term for term.
namespace crucible::reconstruction {
inline double minmod(double a,double b) { return a*b<=0 ? 0 : std::copysign(std::min(std::abs(a),std::abs(b)),a); }
// How a variable's face values are bounded, by the gas step's rules:
//   Free: no bound (velocities, field components).
//   Positive (rho, p, or T under temperature reconstruction): the end columns' one-sided axial slope within [-c, c],
//     the wall row's one-sided radial slope within +-0.5 c / reach; the axis row's r^2 curvature unbounded.
//   Fraction (mass fractions, specific k and omega): as Positive, and the axis row's curvature bounded so the profile
//     stays within half the cell value at its reach.
enum class Bound { Free, Positive, Fraction };
// odd: the variable is odd in r (u_r, u_theta, b_r, b_theta): on the axis row it is s r with s limited against the
// slope to the next centroid. Otherwise even: on the axis row it is linear in r^2 about the cell's <r^2>.
struct Field { bool odd{false}; Bound bound{Bound::Free}; };

// The axial slope of variable k in cell (i, j), value(q, k) giving the cell values: minmod(c - l, r - c) inside; at the
// end columns the limited one-sided slope sign minmod(c - n1, n1 - n2) (second order for smooth data, toward zero across
// a jump), bounded per the field.
template<class Value>
double axialSlope(const Mesh& m,int i,int j,int k,const Field& f,const Value& value) {
    const std::size_t q=m.index(i,j);const double c=value(q,k);
    if(i==0 || i==m.nz-1) {
        const double sign=i==0?-1:1;
        const std::size_t n1=m.index(i==0?1:m.nz-2,j),n2=m.index(i==0?2:m.nz-3,j);
        const double slope=sign*minmod(c-value(n1,k),value(n1,k)-value(n2,k));
        return f.bound==Bound::Free?slope:std::clamp(slope,-c,c);
    }
    return minmod(c-value(m.index(i-1,j),k),value(m.index(i+1,j),k)-c);
}

// The radial profile of variable k in cell (i, j): its values at the cell's low and high radial faces, and the slope
// (rows above the axis, and odd variables on the axis row) or the r^2 curvature (even variables on the axis row) it
// used, for the pressure measure's integral. Slopes are taken in physical r between centroids and evaluated at each
// face's reference radius, because r-weighted cell averages sit at the volume centroid.
struct Profile { double low{}, high{}, slope{}, curvature{}; };
template<class Value>
Profile radialProfile(const Mesh& m,int i,int j,int k,const Field& f,bool secondOrder,const Value& value) {
    const std::size_t q=m.index(i,j);const auto& cell=m.cells[q];const double c=value(q,k);
    const double low=m.radialFaceRadius(i,j)-cell.r,high=m.radialFaceRadius(i,j+1)-cell.r;
    auto at=[&](int b){return value(m.index(i,b),k);};
    auto centroidSlope=[&](int a,int b){return (at(b)-at(a))/(m.cells[m.index(i,b)].r-m.cells[m.index(i,a)].r);};
    Profile p{c,c,0,0};
    if(secondOrder && j==0) {
        if(f.odd) {
            if(m.nr>=2) p.slope=minmod(c/cell.r,centroidSlope(0,1));
            p.high=c+p.slope*high;
        } else {
            const double face=m.radialFaceSecondMoment(i,1)-cell.radialSecondMoment;
            if(m.nr>=3) {
                auto moment=[&](int b){return m.cells[m.index(i,b)].radialSecondMoment;};
                p.curvature=minmod((at(1)-c)/(moment(1)-moment(0)),(at(2)-at(1))/(moment(2)-moment(1)));
                if(f.bound==Bound::Fraction) {
                    const double reach=std::max(face,cell.radialSecondMoment);
                    p.curvature=std::clamp(p.curvature,-0.5*c/reach,0.5*c/reach);
                }
            }
            p.high=c+p.curvature*face;
        }
        return p;
    }
    if(secondOrder && j<m.nr-1) p.slope=minmod(centroidSlope(j-1,j),centroidSlope(j,j+1));
    if(secondOrder && j==m.nr-1 && m.nr>=3) {
        p.slope=minmod(centroidSlope(j-1,j),centroidSlope(j-2,j-1));
        if(f.bound!=Bound::Free) {
            const double reach=std::max(-low,high);
            p.slope=std::clamp(p.slope,-0.5*c/reach,0.5*c/reach);
        }
    }
    p.low=c+p.slope*low;p.high=c+p.slope*high;
    return p;
}
} // namespace crucible::reconstruction
