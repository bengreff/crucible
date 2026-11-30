#pragma once
#include <array>
#include <cstddef>
#include <vector>

#include "core/manifold_table.hpp"
#include "core/medium.hpp"

namespace crucible {

// Table B's runtime for a table built with the specific entropy (candidate 3): the cell placed on the 16
// corners' blended curve by its own moles per kilogram, and its reaction advanced along that curve
// (docs/evidence/TABLE_B.md, "The cell placed by its moles per kilogram" and "The runtime's step on the placed
// point"). No Cantera here: the species' element fractions come from the caller. A cell the table does not
// handle returns its cause, and the caller integrates it directly (CVODES), so the table's fallback is exact.
class ManifoldRuntime {
 public:
  // The element mass fractions of one medium species (kg of H, O and N per kg of the species).
  struct Elements { double h{}, o{}, n{}; };

  // Why a cell is not on the table (Table: it is). The placement's causes, then the step's.
  enum class Cause : int {
    Table,
    NoHydrogenOrOxygen,
    OutsideAxes,
    Argon,             // AR above 1e-12 (the table's nodes carry none)
    CornerRefused,     // a corner the builder did not store
    CornerFlagged,     // a corner flagged outside the thermo range, or degenerate (f_H 0 or 1)
    NoFallInN,
    FrozenReach,       // N between the two branches' ends: a frozen corner's gap
    BelowNCp,          // N below the blended complete-combustion N
    OffCurveAboveSEq,  // w < 1 and s* above the blended s_eq
    OffCurveBelowStart,
    DYAboveMax,        // the placed point's max |dY| above 0.01
    Induction,         // on the lower branch below phi_N 0.3: its induction part, where a mixed cell's own
                       // intermediates set the rate and the curve does not carry them
    FrozenCorner,      // a corner of nonzero weight whose placed branch is frozen
    NoRate,            // a corner of nonzero span whose lambda at the cell's u is not positive and finite
    Count
  };
  static const char* causeName(Cause c);

  struct Placement {
    Cause cause{Cause::Table};
    int branch{-1};       // 0 lower, 1 upper
    double phi{}, w{}, tau{}, u{}, dY{};
    int iterations{};     // Illinois iterations for tau_N
    int substeps{};       // the step's sub-steps (advance only)
    // FrozenCorner: the heaviest frozen corner of nonzero weight on the placed branch, its weight and node.
    double frozenW{};
    std::size_t frozenNode{};
  };

  // Per-thread scratch.
  struct Work {
    std::vector<double> yc, yb, yr, products;
  };

  // medium: the flow's species in order; elements: one per medium species. Every species must be one of the
  // table's reacting species, N2, or AR.
  ManifoldRuntime(const ManifoldTable& table, const Medium& medium, std::vector<Elements> elements);

  [[nodiscard]] Work work() const;

  // Places a cell (its internal energy e [J/kg], rho, T and every medium species' Y) on the blended curve.
  Placement place(double e, double rho, double t, const double* y, Work& work) const;
  // Places it and, if it is on the table, advances its reaction over dt at fixed e and rho: y returns the new
  // composition (the reacting species from the blend at the new u; N2 and AR unchanged). y is untouched
  // otherwise.
  Placement advance(double e, double rho, double t, double* y, double dt, Work& work) const;

  // The blended curve's reacting-species Y at u on a branch (0 lower, 1 upper), at the cell's corners; false if the
  // cell has no usable corners. For checks.
  bool curve(double e, double rho, const double* y, int branch, double u, double* out, Work& work) const;

  // The mixture's specific entropy [J/(kg K)] on the medium's NASA-7 data at reference pressure pRef, with
  // the constant-cp continuation above each species' tHigh: s = sum_k Y_k/W_k (R s°_k - R ln(X_k p / p°)).
  static double entropy(const Medium& medium, double t, double rho, const double* y, double pRef);

  // The cell's Table B coordinates: f_H, Z_N and eta (against its own complete-combustion products at 200 K
  // and 6000 K). f_H is NaN with no H or O.
  struct Coordinates { double fH{}, zN{}, eta{}; };
  Coordinates coordinates(double e, const double* y, Work& work) const;

  [[nodiscard]] const ManifoldTable& table() const { return table_; }

 private:
  const ManifoldTable& table_;
  const Medium& medium_;
  std::vector<Elements> elements_;
  std::vector<std::size_t> reacting_;  // medium index of each table reacting species
  std::vector<double> reactingMass_;   // their molar masses
  std::size_t n2_, ar_, h2o_, h2_, o2_;
  double hInWater_{};
  std::vector<double> pointN_;         // N of every stored point's reacting species
  std::vector<double> baseU_[2];       // each branch's base u, decreasing from 1 to 0
};

// Route P (docs/evidence/TABLE_ALL.md, "Route P"): a cell whose species are a molecule X2, its atom X and inert
// species, where the only chemistry is 2X + M_r <=> X2 + M_r. With x = [X] and A = 2[X2] + [X] (conserved),
// dx/dt = -2 G (x^2 - [X2] / K_c), G = sum_r k_r(T) M_r; over a sub-step with G, K_c and T frozen this is a Riccati
// equation solved exactly, and each sub-step is a predictor (at its start) and a corrector (at the predicted
// midpoint), T from the fixed internal energy after each. No Cantera here: the caller passes the mechanism's rates;
// K_c comes from the medium's NASA-7 data and the reference pressure.
class PairRuntime {
 public:
  struct Reaction {
    double a{}, b{}, ea{};           // the recombination's k = a T^b exp(-ea / (R T)), SI with kmol; ea [J/kmol]
    bool unit{};                     // M_r = 1
    std::vector<double> efficiency;  // M_r = sum_k efficiency_k [k], per medium species
  };
  PairRuntime(const Medium& medium, std::size_t molecule, std::size_t atom, std::vector<Reaction> reactions,
              double referencePressure);
  // The temperatures the route takes: at least 200 K and the two species' tLow, at most their tHigh.
  [[nodiscard]] double lowTemperature() const { return tLo_; }
  [[nodiscard]] double highTemperature() const { return tHi_; }
  [[nodiscard]] std::size_t molecule() const { return m_; }
  [[nodiscard]] std::size_t atom() const { return a_; }
  // ln K_c [m^3/kmol] of 2X <=> X2 at T.
  [[nodiscard]] double lnKc(double t) const;
  // For checks: d[X]/dt [kmol/(m^3 s)] at the state, and the atom's equilibrium mass fraction at fixed T and rho.
  [[nodiscard]] double atomRate(double rho, double t, const double* y) const;
  [[nodiscard]] double atomEquilibrium(double rho, double t, const double* y) const;
  struct Result {
    bool ok{};       // false: the sub-step cap, the temperature range or the domain was left; y is untouched
    bool outside{};  // false because of the domain: T moved by more than kDomainDeltaT
    long substeps{};
    double t{};      // the end temperature
  };
  static constexpr long kSubstepCap = 100000;
  // Route P's domain (TABLE_ALL.md, "Route P's domain"): a result is kept only if T moved by at most this [K].
  static constexpr double kDomainDeltaT = 1e-3;
  static constexpr double kSubstepT = 2e-5;  // a sub-step's largest T change, relative (the default)
  void setSubstepLimit(double relativeT) { substepT_ = relativeT; }  // for checks
  // Advances the cell over dt at fixed internal energy e [J/kg] and density: t is its temperature, y every medium
  // species' Y (only X2 and X change).
  Result advance(double e, double rho, double t, double* y, double dt) const;

 private:
  const Medium& medium_;
  std::size_t m_, a_;
  std::vector<Reaction> reactions_;
  double pRef_, tLo_, tHi_;
  double substepT_ = kSubstepT;
};

}  // namespace crucible
