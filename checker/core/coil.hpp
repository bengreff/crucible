#pragma once
#include <functional>
#include <memory>
#include <vector>

// Applied magnetic fields in (r, z), axisymmetric, with no azimuthal component (docs/evidence/ANTIMATTER.md,
// section 2). Regime-neutral: a field is a field, read by the energetic particles and by the magnetic nozzle.
// These are prescribed fields: nothing here responds to the medium or the particles (no induction, no backreaction).
namespace crucible::field {
inline constexpr double kMu0=1.25663706212e-6;  // N/A^2, CODATA 2018

// The complete elliptic integrals of the first and second kind, K(m) and E(m), m = k^2 in [0, 1), by the
// arithmetic-geometric mean, with two combinations formed without cancellation: kMinusE = K - E and
// d = (1 - m/2) K - E. oneMinusM is 1 - m, passed when the caller holds it more exactly than 1 - m.
struct Elliptic { double k{}, e{}, kMinusE{}, d{}; };
Elliptic elliptic(double m,double oneMinusM);
inline Elliptic elliptic(double m) { return elliptic(m,1-m); }

// B_r and B_z [T].
struct Vector { double r{}, z{}; };

class Field {
public:
    virtual ~Field()=default;
    [[nodiscard]] virtual Vector at(double r,double z) const=0;
    // The azimuthal vector potential A_theta [T m]; r A_theta is the flux function (constant on a field line).
    [[nodiscard]] virtual double potential(double r,double z) const=0;
    // The axial force [N] the field puts on a coaxial current ring of current I [A] (positive along the
    // azimuth) at (r, z): -2 pi r I B_r. The ring's own field does the opposite to the field's sources (the coils).
    [[nodiscard]] double axialForceOnRing(double r,double z,double current) const;
};

// A uniform axial field (tests); zero gives no field at all.
class Uniform final : public Field {
public:
    explicit Uniform(double bz):bz_(bz) {}
    [[nodiscard]] Vector at(double,double) const override { return {0,bz_}; }
    [[nodiscard]] double potential(double r,double) const override { return 0.5*bz_*r; }
private:
    double bz_;
};

// Coaxial circular current loops: the exact field of each, summed.
class Coils final : public Field {
public:
    struct Loop { double radius{}, z{}, current{}; };
    void addLoop(double radius,double z,double current) { loops_.push_back({radius,z,current}); }
    // A finite solenoid of radius `radius` from z1 to z2 carrying ampereTurns in all, as `loops` loops at
    // the midpoints of equal slices, each with ampereTurns / loops.
    void addSolenoid(double radius,double z1,double z2,double ampereTurns,int loops);
    [[nodiscard]] Vector at(double r,double z) const override;
    [[nodiscard]] double potential(double r,double z) const override;
    [[nodiscard]] const std::vector<Loop>& loops() const { return loops_; }
    // Loops whose on-axis field approaches a target profile b(z): `count` loops of `radius` at equal spacing from z1
    // to z2, their currents by least squares on `points` axis points from za to zb, with a Tikhonov weight of
    // `lambda` times the normal matrix's largest diagonal (ANTIMATTER.md, section 9). solverResidual, if given,
    // receives |N x - rhs| / |rhs| of the normal equations.
    static Coils fitAxial(double radius,double z1,double z2,int count,const std::function<double(double)>& target,double za,
                          double zb,int points,double lambda,double* solverResidual=nullptr);
    // One loop's field and potential at (r, z) with z measured from the loop's plane.
    static void loop(double radius,double current,double r,double z,double& br,double& bz,double* a);
private:
    std::vector<Loop> loops_;
};

// The idealized nozzle field of a declared axial profile: b(z) linear from b0 at z0 to b1 at z1, B_z = b(z),
// B_r = -(r/2) b'(z), for z0 <= z <= z1 and r <= radius, and zero outside (no fringe field). Inside, an exact
// vacuum field (curl and divergence zero); the cut at the boundary is the declared idealization.
class LinearParaxial final : public Field {
public:
    LinearParaxial(double z0,double z1,double b0,double b1,double radius):z0_(z0),z1_(z1),b0_(b0),b1_(b1),radius_(radius) {}
    [[nodiscard]] Vector at(double r,double z) const override;
    [[nodiscard]] double potential(double r,double z) const override;
private:
    double z0_,z1_,b0_,b1_,radius_;
};

// A field sampled on a uniform (r, z) grid and read by bilinear interpolation (ANTIMATTER.md, section 11), for a
// source that is slow to evaluate (fitted coils: 48 loops per point). Nodes at r_i = i h (i = 0 .. nr - 1) and
// z_j = z0 + j h; the grid covers at least r in [0, rMax] and z in [z0, z1]. Outside it the source is read directly.
// Bilinear interpolation is exact for B_r's leading term (linear in r).
class Tabulated final : public Field {
public:
    Tabulated(std::shared_ptr<const Field> source,double rMax,double z0,double z1,double spacing);
    [[nodiscard]] Vector at(double r,double z) const override;
    [[nodiscard]] double potential(double r,double z) const override;
    [[nodiscard]] const Field& source() const { return *source_; }
private:
    std::shared_ptr<const Field> source_;
    double z0_{}, h_{}, rTop_{}, zTop_{};
    int nr_{}, nz_{};
    std::vector<double> br_, bz_, a_;  // node values at index i nz + j
    // The cell (i, j) and the weights (tr, tz) of (r, z); false outside the grid.
    bool place(double r,double z,int& i,int& j,double& tr,double& tz) const;
};
} // namespace crucible::field
