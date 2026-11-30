#include "adapters/chem_integrator.hpp"

#include <exception>
#include <stdexcept>
#include <vector>

#include "adapters/reaction.hpp"

namespace crucible::thermo {

namespace {

// ReactionSource as a rodas3 system at fixed density. Cantera's errors are failed evaluations (a rejection or refusal).
struct SourceSystem {
  ReactionSource& source;
  double rho;
  bool rates(const double* z, double* f) {
    try {
      source.rates(rho, z, f);
      return true;
    } catch (const std::exception&) {
      return false;
    }
  }
  bool jacobian(const double* z, double* jac, double* f) {
    try {
      source.jacobian(rho, z, jac, f);
      return true;
    } catch (const std::exception&) {
      return false;
    }
  }
  bool energy(const double* z, double& u, double& cv) {
    try {
      u = source.internalEnergy(z[0], rho, z + 1);
      cv = source.cv(z[0], rho, z + 1);
      return true;
    } catch (const std::exception&) {
      return false;
    }
  }
};

}  // namespace

StiffIntegrator::StiffIntegrator(ReactionSource& source, double rtol, double atol)
    : source_(&source), n_(source.nSpecies() + 1) {
  if (n_ > rodas3::kMaxN) throw std::invalid_argument("StiffIntegrator: more species than rodas3::kMaxN holds.");
  if (source.nElements() > rodas3::kMaxElements) throw std::invalid_argument("StiffIntegrator: too many elements.");
  control_.rtol = rtol;
  control_.atol = atol;
  // B's columns: the element mass fractions of each pure species.
  const std::size_t ns = source.nSpecies(), ne = source.nElements();
  elements_.ne = ne;
  elements_.ns = ns;
  std::vector<double> unit(ns, 0.0);
  for (std::size_t k = 0; k < ns; ++k) {
    unit.assign(ns, 0.0);
    unit[k] = 1;
    const auto column = source.elementMassFractions(unit.data());
    for (std::size_t m = 0; m < ne; ++m) elements_.b[m * ns + k] = column[m];
  }
  if (!rodas3::prepareElements(elements_)) throw std::runtime_error("StiffIntegrator: the element matrix is singular.");
}

rodas3::Result StiffIntegrator::advance(double rho, double* z, double dt) {
  SourceSystem system{*source_, rho};
  return rodas3::integrate(system, n_, z, dt, control_, elements_, work_);
}

}  // namespace crucible::thermo
