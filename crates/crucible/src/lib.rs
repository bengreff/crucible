//! CRUCIBLE: one basis for comparing rocket engines of very different kinds.
//! SI units throughout. Energies are absolute (they include heats of formation at 298.15 K, NASA's convention).
pub mod assess;
pub mod away;
pub mod beam;
pub mod boundary;
pub mod case;
pub mod coils;
pub mod compare;
pub mod contour;
pub mod coolant;
pub mod cooling;
pub mod design;
pub mod engine;
pub mod equilibrium;
pub mod flow;
pub mod gas;
pub mod injector;
pub mod kinetics;
pub mod ledger;
pub mod magnetic;
pub mod mesh;
pub mod particles;
pub mod plan;
pub mod plasma;
pub mod region;
pub mod rocket1d;
pub mod runs;
pub mod search;
pub mod spec;
pub mod spike;
pub mod table;
pub mod thermo;
pub mod transport;

/// Universal gas constant [J/(mol K)].
pub const RU: f64 = 8.314_462_618;
/// Standard gravity, used only to turn exhaust speed into specific impulse [m/s^2].
pub const G0: f64 = 9.806_65;
