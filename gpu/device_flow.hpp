#pragma once
// A crucible::Flow's mesh, medium, definition and state as the device step's plain Setup
// (docs/evidence/GPU_PORT.md). Nothing in core/ is changed: everything is read through Flow's public interface,
// and Medium's derived constants (R / W, the divided enthalpy coefficients) are recomputed here with the
// constructor's arithmetic, so they are the same bit for bit.
#include <string>
#include <vector>

#include "core/flow.hpp"
#include "core/equilibrium_table.hpp"
#include "gpu/device_solver.hpp"

namespace crucible::gpu {
// Why the device step cannot run this definition (empty: it can).
std::string unsupported(const Definition& definition);
// The setup from a flow's current state; temperature holds the per-cell guesses of the energy inversion
// (Flow keeps its own private; pass those the flow was given, e.g. p / (rho R) of setInitialState's primitives).
Setup setupFrom(const Flow& flow, const std::vector<double>& temperature);
// Table A as plain arrays (the flow's species must be the table's, as ReactingFlow::useEquilibriumTable checks).
TableData tableFrom(const EquilibriumTable& table, const Flow& flow);
// Flow::measurements() of the device's state: `like` is the Flow the device was set up from (its definition, mesh and
// medium); the state, the temperature guesses and the budgets are the device's.
Measurements measurementsOf(const Flow& like, const Solver& device);
// The device's cell primitives and mass fractions (cell-major), as Flow::cellPrimitive and Flow::massFractions give them.
void primitivesOf(const Flow& like, const Solver& device, std::vector<Primitive>& cells, std::vector<double>& fractions);
}  // namespace crucible::gpu
