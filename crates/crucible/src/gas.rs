//! Hot-gas engines, chemical and nuclear thermal, as a family of `case.rs`: what can be varied, assumed and doubted in them.
use crate::{boundary::{calming, Options}, case::*, cooling::Cooling, engine::{run, Dead, Engine, Outcome, Settings, CLOSED_WAKE}, equilibrium::Mixture, input, ledger::{Element, Ledger, Loss}, mesh::Side, rocket1d, spec::*, table::Isentrope, thermo::{library, plain_name, T_FLOOR}, G0};
use std::f64::consts::PI;

pub fn example() -> Spec { serde_json::from_str(include_str!("../../../engines/hydrogen-oxygen.json")).expect("the example engine is in order") }

/// A new exit area. A drawn wall is stretched so that its dots keep their place between throat and exit.
fn expansion(s: &mut Spec, v: f64) {
    if let NozzleSpec::Drawn { radii, .. } = &mut s.shape.nozzle { for q in radii { *q = 1. + (*q - 1.) * (v.sqrt() - 1.) / (s.shape.expansion.sqrt() - 1.); } }
    s.shape.expansion = v;
}
/// The dots of a drawn wall.
fn dot(s: &Spec, k: usize) -> Option<f64> { match &s.shape.nozzle { NozzleSpec::Drawn { radii, .. } => Some(radii[k]), _ => None } }
fn set_dot(s: &mut Spec, k: usize, v: f64) { if let NozzleSpec::Drawn { radii, .. } = &mut s.shape.nozzle { radii[k] = v } }
pub const INPUTS: &[Input] = &[
    input!(Gas, "mixture_ratio", "Mixture ratio", "", (0.05, 100.), (0.7, 1.4), |s: &Spec| match s.feed { Feed::Burned { mixture_ratio, .. } => Some(mixture_ratio), _ => None }, |s: &mut Spec, v| if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = v }),
    input!(Gas, "temperature_k", "Gas temperature", "K", (100., HOTTEST), (0.8, 1.2), |s: &Spec| match s.feed { Feed::Heated { temperature_k, .. } => Some(temperature_k), _ => None }, |s: &mut Spec, v| if let Feed::Heated { temperature_k, .. } = &mut s.feed { *temperature_k = v }),
    input!(Gas, "pressure_mpa", "Chamber pressure", "MPa", (0.01, 50.), (0.5, 2.), |s: &Spec| Some(s.pressure_mpa), |s: &mut Spec, v| s.pressure_mpa = v),
    input!(Gas, "expansion", "Expansion ratio", "", (1.2, 2000.), (0.5, 2.), |s: &Spec| Some(s.shape.expansion), expansion),
    input!(Gas, "nozzle_length", "Nozzle length", "share of a 15 degree cone", (0.4, 1.5), (0.75, 1.25), |s: &Spec| match &s.shape.nozzle { NozzleSpec::RaoBell { length } | NozzleSpec::Bell { length, .. } | NozzleSpec::Drawn { length, .. } => Some(*length), _ => None }, |s: &mut Spec, v| if let NozzleSpec::RaoBell { length } | NozzleSpec::Bell { length, .. } | NozzleSpec::Drawn { length, .. } = &mut s.shape.nozzle { *length = v }),
    input!(Gas, "bell_start", "Bell angle after the throat", "degrees", (5., 60.), (0.8, 1.2), |s: &Spec| match &s.shape.nozzle { NozzleSpec::Bell { start_deg, .. } | NozzleSpec::Drawn { start_deg, .. } => Some(*start_deg), _ => None }, |s: &mut Spec, v| if let NozzleSpec::Bell { start_deg, .. } | NozzleSpec::Drawn { start_deg, .. } = &mut s.shape.nozzle { *start_deg = v }),
    input!(Gas, "bell_end", "Bell angle at the exit", "degrees", (0., 30.), (0.5, 1.5), |s: &Spec| match &s.shape.nozzle { NozzleSpec::Bell { end_deg, .. } => Some(*end_deg), _ => None }, |s: &mut Spec, v| if let NozzleSpec::Bell { end_deg, .. } = &mut s.shape.nozzle { *end_deg = v }),
    input!(Gas, "nozzle_half_angle", "Cone half angle", "degrees", (4., 45.), (0.75, 1.25), |s: &Spec| match &s.shape.nozzle { NozzleSpec::Cone { half_deg } => Some(*half_deg), _ => None }, |s: &mut Spec, v| if let NozzleSpec::Cone { half_deg } = &mut s.shape.nozzle { *half_deg = v }),
    input!(Gas, "wall_20", "Wall radius 20% of the way out", "throat radii", (0.97, 45.), (0.9, 1.1), |s: &Spec| dot(s, 0), |s: &mut Spec, v| set_dot(s, 0, v)),
    input!(Gas, "wall_40", "Wall radius 40% of the way out", "throat radii", (0.97, 45.), (0.9, 1.1), |s: &Spec| dot(s, 1), |s: &mut Spec, v| set_dot(s, 1, v)),
    input!(Gas, "wall_60", "Wall radius 60% of the way out", "throat radii", (0.97, 45.), (0.9, 1.1), |s: &Spec| dot(s, 2), |s: &mut Spec, v| set_dot(s, 2, v)),
    input!(Gas, "wall_80", "Wall radius 80% of the way out", "throat radii", (0.97, 45.), (0.9, 1.1), |s: &Spec| dot(s, 3), |s: &mut Spec, v| set_dot(s, 3, v)),
    input!(Gas, "spike_length", "Spike length kept", "share of the full spike", (0.05, 1.), (0.5, 2.), |s: &Spec| match &s.shape.nozzle { NozzleSpec::Spike { length, .. } => Some(*length), _ => None }, |s: &mut Spec, v| if let NozzleSpec::Spike { length, .. } = &mut s.shape.nozzle { *length = v }),
    input!(Gas, "spike_tilt", "Tilt of the throat", "degrees", (0., 90.), (0.5, 2.), |s: &Spec| match &s.shape.nozzle { NozzleSpec::Spike { tilt_deg, .. } => *tilt_deg, _ => None }, |s: &mut Spec, v| if let NozzleSpec::Spike { tilt_deg, .. } = &mut s.shape.nozzle { *tilt_deg = Some(v) }),
    input!(Gas, "throat_radius_mm", "Throat radius", "mm", (0.3, 2000.), (0.5, 2.), |s: &Spec| Some(s.shape.throat_radius_mm), |s: &mut Spec, v| s.shape.throat_radius_mm = v),
    input!(Gas, "contraction", "Contraction ratio", "", (1.3, 50.), (0.5, 2.), |s: &Spec| Some(s.shape.contraction), |s: &mut Spec, v| s.shape.contraction = v),
    input!(Gas, "chamber_length", "Straight chamber length", "throat radii", (0., 100.), (0.5, 2.), |s: &Spec| Some(s.shape.cylinder), |s: &mut Spec, v| s.shape.cylinder = v),
    input!(Gas, "wall_k", "Wall temperature", "K", (20., 3500.), (0.5, 1.5), |s: &Spec| s.wall.cooling.is_none().then_some(s.wall.temperature_k), |s: &mut Spec, v| s.wall.temperature_k = v),
    input!(Gas, "elements", "Injector elements", "", (1., 5000.), (0.5, 2.), |s: &Spec| s.injector.as_ref()?.elements.map(|n| n as f64), |s: &mut Spec, v| if let Some(i) = &mut s.injector { i.elements = Some(v.round().max(1.) as usize) }),
    input!(Gas, "drop_oxidizer", "Injector drop, oxidizer", "share of pressure", (0.01, 2.), (0.5, 2.), |s: &Spec| Some(s.injector.as_ref()?.drop_oxidizer), |s: &mut Spec, v| if let Some(i) = &mut s.injector { i.drop_oxidizer = v }),
    input!(Gas, "drop_fuel", "Injector drop, fuel", "share of pressure", (0.01, 2.), (0.5, 2.), |s: &Spec| Some(s.injector.as_ref()?.drop_fuel), |s: &mut Spec, v| if let Some(i) = &mut s.injector { i.drop_fuel = v }),
];
/// Above this a gas gives a few percent of its energy to ionization, which this gas model leaves out (Saha's equation for hydrogen at 1 MPa:
/// 0.3% of the enthalpy at 8,000 K, 2% at 10,000 K; more at lower pressure).
pub const HOTTEST: f64 = 8000.;

const fn c(key: &'static str, name: &'static str, meaning: &'static str) -> Choice { Choice { key, name, meaning } }
fn always(_: &Case) -> bool { true }
fn returns(c: &Cooling) -> bool {
    use Cooling::*;
    match c { Regenerative(r) => r.flow_kg_s.is_none(), Regions(v) => v.iter().any(|r| returns(&r.cooling)), _ => false }
}
pub const ITEMS: &[Item] = &[
    Item { key: "flow", name: "Flow", textbook: 1, matters: always, choices: &[c("two_dimensional", "two-dimensional", "The flow is solved over the nozzle's real shape"), c("one_dimensional", "one-dimensional", "The gas fills every cross-section evenly and leaves straight back, as NASA CEA assumes")] },
    Item { key: "layer", name: "Wall layer", textbook: 2, matters: always, choices: &[c("turbulent", "turbulent", "Friction and heat at the wall, with a turbulent layer"), c("laminar", "laminar", "Friction and heat at the wall, with a smooth layer: right only for very small or low-pressure engines"), c("none", "none", "The gas slides along the wall without friction or heat loss")] },
    Item { key: "wall", name: "Wall", textbook: 1, matters: always, choices: &[c("as_designed", "cooled, as designed", "The wall temperature and cooling given for the engine"), c("insulated", "insulated", "No heat enters the wall; friction stays")] },
    Item { key: "heat", name: "Heat into the wall", textbook: 1, matters: |c| c.gas().is_some_and(|s| match &s.wall.cooling { Some(c) => returns(c), None => s.wall.regenerative && matches!(s.feed, Feed::Burned { .. }) }), choices: &[c("as_designed", "returned, as designed", "The coolant carries the heat back into the chamber where the engine is built that way"), c("lost", "lost", "The wall is as hot as designed, but the heat never comes back")] },
    Item { key: "chemistry", name: "Chemistry", textbook: 1, matters: always, choices: &[c("finite_rate", "finite rates", "Molecules recombine as fast as measured rates allow"), c("equilibrium", "equilibrium", "Molecules recombine instantly all the way out"), c("frozen", "frozen", "No recombination from the throat on. The picture still shows the recombining flow")] },
    Item { key: "burning", name: "Burning", textbook: 1, matters: |c| c.gas().is_some_and(|s| matches!(s.feed, Feed::Burned { .. })), choices: &[c("modeled", "as the injector burns", "Computed from the injector, or the average of measured injectors of its class"), c("complete", "complete", "Every drop mixes and burns")] },
];

/// Everything that would make the solver fail or answer nonsense, caught before it starts.
pub fn check(s: &Spec) -> Result<(), String> {
    let case = Case::Gas(s.clone());
    for i in case.inputs() {
        let v = i.get(&case).unwrap();
        if !(v >= i.limits.0 && v <= i.limits.1) {
            if i.key == "temperature_k" && v > HOTTEST { return Err(format!("a gas at {v:.0} K is partly plasma, which the gas model leaves out; it covers up to {HOTTEST:.0} K")) }
            return Err(format!("{} is {}, but must be between {} and {} {}", i.name.to_lowercase(), plain(v), plain(i.limits.0), plain(i.limits.1), i.unit).trim_end().to_string())
        }
    }
    let lib = library();
    let known = |n: &str| lib.reactants.iter().chain(&lib.gas).any(|x| x.name == n);
    let unknown = |n: &str| -> String {
        let bare = |x: &str| x.trim_end_matches("(L)").to_ascii_lowercase();
        let meant = match bare(n).as_str() { "lox" | "oxygen" => "O2(L)", "lh2" | "hydrogen" => "H2(L)", "methane" | "lch4" | "lng" => "CH4(L)", "kerosene" | "rp1" => "RP-1", "ammonia" => "NH3(L)", "mmh" => "CH6N2(L)", "nto" => "N2O4(L)", "ethanol" | "alcohol" => "C2H5OH(L)", "hydrazine" => "N2H4(L)", "peroxide" => "H2O2(L)", "udmh" => "C2H8N2(L),UDMH", "propane" => "C3H8(L)", "methanol" => "CH3OH(L)", "ethane" => "C2H6(L)", "ethylene" => "C2H4(L)", "propylene" => "C3H6(L),propyle", "nitromethane" => "CH3NO2(L)", "nitric acid" => "HNO3(L)", "aniline" => "C6H5NH2(L)", "nitrous" | "nitrous oxide" => "N2O", x => lib.reactants.iter().chain(&lib.gas).find(|r| bare(&r.name) == x || plain_name(&r.name).to_ascii_lowercase().trim_start_matches("liquid ") == x).map_or("", |r| r.name.as_str()) };
        format!("no propellant called \"{n}\"{}. Known: {}", if meant.is_empty() { String::new() } else { format!("; did you mean \"{meant}\" ({})?", plain_name(meant)) }, lib.reactants.iter().map(|r| r.name.as_str()).collect::<Vec<_>>().join(", "))
    };
    match &s.feed {
        Feed::Burned { oxidizer, fuel, .. } => {
            if fuel.is_empty() { return Err("no fuel is given".into()) }
            for n in std::iter::once(oxidizer).chain(fuel.keys()) { if !known(n) { return Err(unknown(n)) } }
            if fuel.values().any(|y| !(*y >= 0. && y.is_finite())) || fuel.values().sum::<f64>() <= 0. { return Err("the fuels' shares must be positive".into()) }
        }
        Feed::Heated { gas, .. } => if !lib.gas.iter().any(|x| x.name == *gas) { return Err(format!("no gas called \"{gas}\" to heat. Known: {}", lib.gas.iter().map(|r| r.name.as_str()).collect::<Vec<_>>().join(", "))) },
    }
    if let Some(b) = &s.burning { if !(b[1] > 0. && b[1] <= b[0] && b[0] <= b[2] && b[2] <= 1.05) { return Err("the measured burning must be given as central, low and high shares of ideal, such as [0.97, 0.95, 0.99]".into()) } }
    match &s.shape.nozzle {
        NozzleSpec::Drawn { radii, .. } => { let e = s.shape.expansion.sqrt(); if radii.iter().any(|r| !(*r > 0.9 && *r < 3. * e)) { return Err("the drawn wall leaves the engine: its radii are in throat radii, from about 1 at the throat to the exit's".into()) } }
        NozzleSpec::Points { wall, error } => {
            if let Some(f) = crate::contour::fault(wall) { return Err(f) }
            if !(*error >= 0. && *error < 0.2) { return Err("the measuring error of the wall is given in throat radii, from 0 to 0.2".into()) }
        }
        NozzleSpec::Spike { .. } if matches!(&s.wall.cooling, Some(c) if !matches!(c, Cooling::Fixed { .. })) => return Err("cooling channels are not worked out for a spike yet: leave out \"cooling\" and give its walls a temperature".into()),
        _ => {}
    }
    if let NozzleSpec::Bell { start_deg, end_deg, length } = &s.shape.nozzle {
        // A bell only ever flattens, so the straight line to its exit must climb less steeply than its start and more steeply than its end.
        let wide = s.shape.expansion.sqrt() - 1.;
        let line = (wide / (length * (wide / 15f64.to_radians().tan() + 0.2))).atan().to_degrees();
        if !(*start_deg > line && line > *end_deg) { return Err(format!("no bell can leave the throat at {} degrees and end at {}: at this length the straight line to its exit climbs at {line:.1}, which must lie between them", plain(*start_deg), plain(*end_deg))) }
    }
    let k = &s.shape;
    if !(k.converge_deg >= 5. && k.converge_deg <= 80.) { return Err("the converging part's angle must be between 5 and 80 degrees".into()) }
    if !(k.upstream_radius > 0. && k.downstream_radius >= 0. && k.upstream_radius < 20. && k.downstream_radius < 20.) { return Err("the throat's radii of curvature are given in throat radii, usually 1.5 before it and 0.382 after it".into()) }
    if !matches!(s.shape.nozzle, NozzleSpec::Spike { .. }) { if let Some(f) = s.chamber().contour().fault(1e-3 * s.shape.throat_radius_mm) { return Err(f) } }
    Ok(())
}

/// How far this program missed in its aerospike tests, as shares: at sea level thrust came out 3.3% high over 46 hot firings of a linear one
/// (docs/validation/plug_hot) and within 1.3% over 37 cold points; in thin air only cold tests exist.
const PLUG_RANGE: [(&str, [f64; 2]); 5] = [("isp_vac", [-0.015, 0.015]), ("isp_sea_level", [-0.045, 0.01]), ("thrust_vac", [-0.015, 0.015]), ("thrust_sea_level", [-0.045, 0.01]), ("efficiency", [-0.03, 0.03])];

/// Engines whose burning is unknown for the same reason share this name.
fn burning_class(s: &Spec) -> String {
    if let Some(b) = &s.burning { return format!("burning given as {b:?} for {}", s.name) }
    if let Some(i) = &s.injector { return format!("the computed {:?} injector", i.element) }
    let Feed::Burned { oxidizer, fuel, .. } = &s.feed else { return String::new() };
    let is = |a: &str, b: &str| a.trim_end_matches("(L)") == b;
    if fuel.keys().all(|k| is(k, "H2")) { "the average of measured hydrogen injectors".into() } else if is(oxidizer, "O2") { "the average of measured hydrocarbon injectors".into() } else { "the average of measured storable-propellant injectors".into() }
}

pub fn causes(s: &Spec, a: &Assumptions) -> Vec<Cause> {
    let same = |why: &str| Some(Shared { key: "one model".into(), why: why.into() });
    let model = |key: &str, name: &str, ends: Vec<End>, optional: bool, shared: Option<Shared>| Cause { key: key.into(), name: name.into(), class: "model", ends, optional, shared };
    let mut v = vec![];
    if matches!(s.feed, Feed::Burned { .. }) && !a.is("burning", "complete") {
        let b = s.burning_range();
        let class = burning_class(s);
        v.push(model("burning", "mixing and burning", vec![End::Model("burning", b[1]), End::Model("burning", b[2])], false, Some(Shared { why: format!("both lean on {class}"), key: class })));
    }
    let turbulent = !a.is("layer", "laminar") && !a.is("layer", "none");
    if turbulent { v.push(model("friction", "friction and heat at the wall", vec![End::Model("eddy", 0.8), End::Model("eddy", 1.2)], false, same("both use the same model of the wall layer"))); }
    if !matches!(s.shape.nozzle, NozzleSpec::Spike { .. }) && !a.is("layer", "none") && !a.is("flow", "one_dimensional") { v.push(Cause { class: "grid", ..model("two_sums", "two ways of adding up the thrust", vec![End::Model("by_exit", 1.)], false, None) }); }
    if !a.is("chemistry", "equilibrium") && !a.is("chemistry", "frozen") { v.push(model("rates", "chemical reaction rates", vec![End::Model("rates", 1. / 3.), End::Model("rates", 3.)], false, same("both use the same measured rates"))); }
    if let NozzleSpec::Spike { length, .. } = &s.shape.nozzle {
        if *length < 1. { v.push(model("wake", "pressure behind the cut-off spike", vec![End::Model("wake", CLOSED_WAKE[1]), End::Model("wake", CLOSED_WAKE[2])], false, same("both use the same measured average"))); }
        v.push(model("plug_miss", "what aerospike tests missed", vec![End::Model("plug_miss", 0.), End::Model("plug_miss", 1.)], false, None));
    }
    // How much the throat's acceleration calms the wall layer. Fed with gas: not at all, or as if it were 1.5 times stronger. Burning a
    // spray, or on a spike: as much as in a bell fed with gas. And fully laminar for engines whose layer is thin enough for that.
    if turbulent { v.push(model("calmed", "how calm the wall layer is", if s.engine().calms() { vec![End::Model("calmed", 0.), End::Model("calmed", 1.5), End::Model("laminar", 1.)] } else { vec![End::Model("calmed", 1.), End::Model("laminar", 1.)] }, true, same("both use the same model of the wall layer"))); }
    v
}
pub fn applies(a: &Answer, model: &str) -> bool { model != "laminar" || a.gas().is_some_and(|o| doubtful_layer(o).is_some()) }
/// Burning and the aerospike tests' misses follow from the central answer without another solve.
pub fn derived(model: &str) -> bool { matches!(model, "burning" | "plug_miss" | "by_exit") }
pub fn quick(a: &Answer, model: &str, value: f64) -> Option<Numbers> {
    match model {
        "burning" => Some(numbers(a.gas()?, value)),
        "by_exit" => { let k = 1. + a.gas()?.two_sums; let mut n = a.numbers.clone(); for (q, p) in [("isp_vac", 1), ("thrust_vac", 1), ("efficiency", 2)] { if let Some(x) = n.get_mut(q) { *x *= f64::powi(k, p) } } Some(n) }
        "plug_miss" => { let mut n = a.numbers.clone(); for (k, r) in PLUG_RANGE { if let Some(x) = n.get_mut(k) { *x *= 1. + r[value as usize]; } } Some(n) }
        _ => None,
    }
}

/// The engine's numbers for a share `burn` of the ideal combustion performance.
pub fn numbers(o: &Outcome, burn: f64) -> Numbers {
    // Incomplete burning lowers the exhaust speed at a given thrust, so more propellant is needed for the same chamber pressure.
    let mdot = o.mdot / burn;
    let eta = o.ledger.eta() * burn * burn;
    let mut n: Numbers = [("isp_vac", o.thrust_vac / mdot / G0), ("thrust_vac", o.thrust_vac), ("mdot", mdot), ("cstar", o.cstar * burn), ("efficiency", eta), ("energy_per_kg", o.ledger.available / o.mdot), ("power", o.ledger.available / burn), ("ideal_isp", o.ideal_isp), ("chamber_k", o.chamber.t), ("wall_heat", o.heat), ("peak_heat_flux", o.peak_heat())].map(|(k, v)| (k.to_string(), v)).into();
    if !separated(o) { n.insert("isp_sea_level".into(), o.thrust_at(101_325.) / mdot / G0); n.insert("thrust_sea_level".into(), o.thrust_at(101_325.)); }
    n
}
/// The ledger with the injector's loss booked on its own line.
pub fn ledger(o: &Outcome, burn: f64) -> Ledger {
    let mut l = o.ledger;
    l.book(o.thrust_vac, o.mdot / burn, Loss::Unmixed);
    l
}

pub fn solve(spec: &Spec, a: &Assumptions, s: &Solve) -> Answer {
    let mut set = Settings { nr: s.nr, parallel: s.parallel, stop: s.stop, outside: s.outside, ..Default::default() };
    if let Some(k) = s.constant("eddy") { set.layer = Options { eddy_scale: k, ..Default::default() } }
    if let Some(k) = s.constant("calmed") { set.layer = Options { calming: calming(k), calm: Some(true), ..Default::default() } }
    if s.constant("laminar").is_some() { set.layer = Options { turbulent: false, ..Default::default() } }
    if let Some(k) = s.constant("rates") { set.rate_scale = k }
    if let Some(k) = s.constant("wake") { set.wake = k }
    let o = outcome(spec, a, &set);
    let burn = if a.is("burning", "complete") { 1. } else { spec.burning_range()[0] };
    answer(spec, a, o, burn)
}
fn answer(spec: &Spec, a: &Assumptions, o: Outcome, burn: f64) -> Answer {
    let mut notes = notes(spec, &o);
    if a.is("layer", "laminar") || a.is("layer", "none") { notes.retain(|n| !n.text.contains("computed as fully turbulent")); }
    let mut validity = vec![];
    if let Some(l) = thinnest(&o) { validity.push(Validity { name: "Wall layer: Reynolds over Mach number".into(), value: l, from: 300., to: f64::MAX, meaning: "Above about 300 the layer along the wall is surely turbulent, as the friction model assumes".into() }); }
    validity.push(Validity { name: "Coldest gas (K)".into(), value: coldest(&o), from: T_FLOOR, to: f64::MAX, meaning: "The gas data begin at 200 K; below that the heat capacity is held".into() });
    validity.push(Validity { name: "Hottest gas (K)".into(), value: o.chamber.t, from: 0., to: 5000., meaning: "Above 5,000 K some of the gas is ionized, which is left out".into() });
    // Two sums of the thrust, from the walls and from the exit, agree within 0.2% on every engine tried so far, area ratio 1025 included. They
    // part when the wall layer grows too thick or its wall bends too sharply for a thin-layer model, and the thrust can then come out far too high.
    let refused = (o.two_sums.abs() > 0.005).then(|| format!("the layer along this wall is too thick, or the wall bends too sharply, for the model: two ways of adding up the thrust differ by {:.1}%", 100. * o.two_sums.abs()));
    Answer { refused, numbers: numbers(&o, burn), ledger: ledger(&o, burn), converged: o.converged && o.isp_vac.is_finite(), steps: o.steps, seconds: o.seconds, profile: profile(spec, &o), curves: curves(&o), validity, notes, detail: Detail::Gas(Box::new(o)) }
}
/// Along the wall, injector to exit. Area ratios of the metal wall, not of the flow inside its boundary layer: that is what tests and
/// drawings give. For a plug nozzle: the spike's own cross-section over the throat's.
fn profile(spec: &Spec, o: &Outcome) -> Vec<Station> {
    if o.feels_air() { let l = &o.lines[0]; return l.at.iter().zip(&l.p).zip(&l.layer).map(|((x, p), l)| Station { z: x[0], area_ratio: PI * x[1] * x[1] / o.throat_area, pressure: *p, heat_flux: l.q }).collect() }
    let contour = spec.chamber().contour();
    let rt = contour.throat().1;
    o.wall_p.iter().zip(&o.layer).map(|(w, l)| Station { z: w.0, area_ratio: (contour.radius(w.0) / rt).powi(2), pressure: w.1, heat_flux: l.q }).collect()
}
fn curves(o: &Outcome) -> Vec<Curve> {
    let z: Vec<f64> = o.wall_p.iter().map(|w| w.0).collect();
    let of = |key, name, unit, x: Vec<f64>, y: Vec<f64>| Curve { key, name, unit, along: "distance from the throat (m)", x, y, mark: Some((0., "throat")) };
    let mut v = vec![of("pressure", "Pressure along the wall", "Pa", z.clone(), o.wall_p.iter().map(|w| w.1).collect())];
    if !o.layer.is_empty() { v.push(of("heat_flux", "Heat flux along the wall", "W/m2", z, o.layer.iter().map(|l| l.q).collect())); }
    if let Some(w) = &o.walls { v.push(of("wall_k", "Wall temperature, gas side", "K", w.sites.iter().map(|s| s.z).collect(), w.sites.iter().map(|s| s.t_peak).collect())); }
    v
}
pub fn view(o: &Outcome, ambient: f64) -> View {
    let f = o.picture(ambient);
    let of = |key, name, unit, log, g: &dyn Fn(&[f64; 6]) -> f64| Layer { key, name, unit, log, values: f.cells.iter().map(g).collect() };
    View {
        nz: f.nz, nr: f.nr, nodes: f.nodes.clone(), solid: f.solid.clone(),
        layers: vec![of("temperature", "Temperature", "K", false, &|c| c[4]), of("mach", "Mach number", "", false, &|c| c[5]), of("pressure", "Pressure", "Pa", true, &|c| c[3]), of("speed", "Speed", "m/s", false, &|c| c[1].hypot(c[2])), of("density", "Density", "kg/m3", true, &|c| c[0])],
        velocity: f.cells.iter().map(|c| [c[1], c[2]]).collect(), lines: vec![], coils: vec![],
    }
}

/// The engine under these assumptions, before burning is counted.
pub fn outcome(spec: &Spec, a: &Assumptions, s: &Settings) -> Outcome {
    let mut e = spec.engine();
    let mut s = *s;
    s.kinetics &= !a.is("chemistry", "equilibrium") && !a.is("chemistry", "frozen");
    if a.is("layer", "laminar") { s.layer.turbulent = false }
    if a.is("layer", "none") { s.friction = false }
    if a.is("wall", "insulated") { (e.wall_t, e.regenerative, e.cooling) = (vec![], false, None); }
    let lost = a.is("heat", "lost");
    let o = if lost && e.cooling.is_some() && s.friction {
        // The wall as hot as its cooling makes it, but with the heat gone: held at those temperatures.
        let o = run(&e, &s);
        match &o.walls { Some(w) => { (e.wall_t, e.regenerative, e.cooling) = (w.sites.iter().map(|q| (q.z, q.t_hot)).collect(), false, None); Outcome { walls: o.walls.clone(), ..run(&e, &s) } } None => o }
    } else {
        if lost { e.regenerative = false; }
        run(&e, &s)
    };
    let frozen = a.is("chemistry", "frozen");
    if a.is("flow", "one_dimensional") { return one_dimensional(&e, &s, o, frozen) }
    if !frozen { return o }
    // The share of the exhaust speed left when nothing recombines past the throat, from the exact one-dimensional pair at this area ratio.
    let gas = Mixture::new(&e.supply);
    let of = |frozen| rocket1d::ideal(&gas, e.p0, e.supply.h0, e.contour.expansion(), frozen).isp_vac;
    let k = of(true) / of(false);
    let mut o = o;
    o.ledger.book(o.thrust_vac * k, o.mdot, Loss::Bound);
    Outcome { thrust_vac: o.thrust_vac * k, isp_vac: o.isp_vac * k, kinetic_factor: k, ..o }
}

/// The same engine with its flow taken as one-dimensional. The expansion is exact; friction, heat and reaction losses keep the share they
/// have in the two-dimensional flow, because they need a wall pressure to act on.
fn one_dimensional(e: &Engine, s: &Settings, o: Outcome, frozen: bool) -> Outcome {
    let gas = Mixture::new(&e.supply);
    let (rt, eps) = (e.contour.throat().1, e.contour.expansion());
    let at = PI * rt * rt;
    let one = rocket1d::ideal(&gas, e.p0, e.supply.h0, eps, frozen);
    let shifting = if frozen { rocket1d::ideal(&gas, e.p0, e.supply.h0, eps, false) } else { one.clone() };
    // What the wall does to the flow and the exhaust speed, from the two-dimensional pair with and without it.
    let (flow, speed) = if s.friction {
        let bare = run(e, &Settings { friction: false, kinetics: false, ..*s });
        (o.mdot / bare.mdot, o.isp_vac / o.kinetic_factor / bare.isp_vac)
    } else { (1., 1.) };
    let clean = e.p0 * at / one.cstar;
    let mdot = clean * flow;
    let chemistry = if frozen { one.isp_vac / shifting.isp_vac } else { o.kinetic_factor };
    let isp = shifting.isp_vac * speed;
    let dead = Dead::of(&gas, &one.chamber).h;
    let x = &shifting.exit;
    let bound = crate::engine::h_zero(&gas, &x.n) - dead;
    let mut ledger = Ledger::new(&[Element { dm: clean, uz: shifting.u_exit, ut: 0., force: x.p * at * eps, bound, thermal: x.h - dead - bound, unmixed: 0. }], clean * (e.supply.h0 - dead));
    if s.friction {
        ledger.book(isp * G0 * mdot, mdot, Loss::Friction);
        ledger.through_walls(o.ledger.lost[Loss::WallHeat] * mdot / o.mdot);
        ledger.recirculated = o.ledger.recirculated * mdot / o.mdot;
    }
    if chemistry != 1. { ledger.book(isp * chemistry * G0 * mdot, mdot, Loss::Bound); }
    let thrust = isp * chemistry * G0 * mdot;

    // The picture: every plane even from the axis to the wall.
    let isen = Isentrope::build(&gas, &one.chamber, 1e-3);
    let after = if frozen { gas.freeze(&one.throat) } else { gas };
    let mut field = o.field.clone();
    let mut wall_p = o.wall_p.clone();
    // Shapes that are not one wall around an axis keep the two-dimensional picture.
    let plain = field.rw.len() == field.nz + 1 && field.z.len() == field.nz + 1;
    for i in 0..if plain { field.nz } else { 0 } {
        let r = 0.5 * (field.rw[i] + field.rw[i + 1]);
        let z = 0.5 * (field.z[i] + field.z[i + 1]);
        let wide = (r / rt).powi(2).max(1.0002);
        let c = if z < 0. {
            let p = isen.p_at_area(wide, false);
            let (rho, u, t, a) = isen.at(p);
            [rho, u, 0., p, t, u / a]
        } else {
            let q = rocket1d::expand(&after, &one.chamber, &one.throat, wide);
            let u = (2. * (one.chamber.h - q.h)).max(0.).sqrt();
            [q.rho, u, 0., q.p, q.t, u / q.a]
        };
        for j in 0..field.nr { field.cells[i * field.nr + j] = c; }
        if let Some(w) = wall_p.get_mut(i) { w.1 = c[3]; }
    }
    Outcome { thrust_vac: thrust, mdot, isp_vac: thrust / mdot / G0, cstar: e.p0 * at / mdot, ledger, ideal_isp: shifting.isp_vac, inviscid_isp: shifting.isp_vac, kinetic_factor: chemistry, field, wall_p, ..o }
}

/// Whether sea-level air would push the flow off the wall: exit wall pressure below 0.35 of ambient. The J-2 (321 s computed, 200 s published)
/// showed that a simple cut-off rule does not predict such nozzles.
/// A plug nozzle's flow is solved with the air around it, and has no such wall.
pub fn separated(o: &Outcome) -> bool {
    !o.feels_air() && o.wall_p.last().is_some_and(|p| p.1 < 0.35 * 101_325.)
}
fn coldest(o: &Outcome) -> f64 { o.field.cells.iter().map(|c| c[4]).fold(f64::MAX, f64::min) }
/// Momentum Reynolds number over edge Mach number where the supersonic wall layer is thinnest for its speed.
fn thinnest(o: &Outcome) -> Option<f64> {
    let least = if o.feels_air() {
        o.lines.iter().flat_map(|l| l.layer.iter().zip(o.mach_along(l.side)).filter(|q| q.1 >= 1.).map(|(l, m)| l.re_theta / m)).fold(f64::MAX, f64::min)
    } else {
        o.layer.iter().zip(o.mach_along(Side::Shell)).enumerate().filter(|(i, _)| o.field.z[*i] >= 0.).map(|(_, (l, m))| l.re_theta / m.max(1.)).fold(f64::MAX, f64::min)
    };
    (least < f64::MAX).then_some(least)
}
/// The same, if it is thin enough that the layer may be laminar there: below about 300 for layers at supersonic speed (a common engineering
/// criterion for transition, good to perhaps a factor of two). The friction model takes every layer as turbulent. The hydrogen engines at area
/// ratio 1025 fell between the two (docs/validation/hydrogen_gas and hydrogen_lox).
pub fn doubtful_layer(o: &Outcome) -> Option<f64> { thinnest(o).filter(|l| *l < 300.) }

/// Where the reduced models stop being trustworthy.
fn notes(spec: &Spec, o: &Outcome) -> Vec<Note> {
    let mut w = vec![];
    let mut say = |n: Note| w.push(n);
    if separated(o) {
        say(Note::aside("At sea level the flow would separate from the wall inside this nozzle, which the steady solver does not cover, so it gives no sea-level numbers. The resolved flow in the window can work it out."));
    }
    let main = if o.feels_air() { Side::Body } else { Side::Shell };
    let throat = if o.feels_air() { o.mach_along(main).position(|m| m >= 1.).unwrap_or(0) } else { (0..o.field.nz).min_by(|a, b| o.field.rw[*a].total_cmp(&o.field.rw[*b])).unwrap_or(0) };
    if o.feels_air() {
        say(Note::untested(format!("In tests aerospike thrust came out 3% high on a large hot-firing one (46 firings) and within 1.3% on cold air. Far below the design pressure ratio it ran 6 to 7% high, with pressure waves on the spike that were too strong; the jet's edge is taken as clean, without mixing into the air, which is one likely reason. The band covers the average miss, not the largest.{}", if o.base.is_some() { " The pressure behind the cut-off spike is the average of 13 measured ones." } else { "" })));
    }
    let left = o.layer.get(throat).map_or(100., |l| 100. * l.survives);
    let calms = spec.engine().calms();
    if let Some(x) = doubtful_layer(o) {
        let how = if calms { format!("with the {left:.0}% of their turbulence that acceleration through the throat leaves, by a rule whose data stop at larger engines") } else { "as fully turbulent".into() };
        say(Note::untested(format!("The wall layer is so thin for its speed that it may be laminar in places (Reynolds over Mach number {x:.0}, below 300). Friction and wall heat are computed {how}, and may be well too high; the band reaches to the laminar answer.")));
    } else if left < 95. {
        say(Note::untested(if calms {
            format!("Acceleration through the throat calms the wall layer here: {left:.0}% of its turbulence is left at the throat, by a rule measured on heated air in cooled nozzles. On a gas-fed hydrogen engine it gave the wall heat within 3% at 2.4 MPa and 46% too high at 6.9 MPa. The band reaches from no calming to calming 1.5 times as strong.")
        } else {
            format!("In a bell fed with gas, a throat this small or at this pressure would calm the wall layer and leave {left:.0}% of its turbulence. The one chamber measured with a liquid spray stayed fully turbulent, and no aerospike was measured, so this one is computed as turbulent; the band reaches to the calmed answer.")
        }));
    }
    // A turbulent layer lets go when the wall pressure climbs by more than about 1 + M/2 (Zukoski's correlation, recalled, not checked).
    let (mut low, mut mach) = (f64::MAX, 0.);
    // Around a spike's point the flow closes on itself and the pressure rises, as it should.
    let widest = o.lines.iter().flat_map(|l| &l.at).map(|q| q[1]).fold(0., f64::max);
    let ends = if o.feels_air() { o.lines[0].at.iter().skip(throat).position(|q| q[1] < 0.1 * widest).map_or(usize::MAX, |k| k + throat) } else { usize::MAX };
    for (i, m) in o.mach_along(main).enumerate().take(o.wall_p.len().min(ends)).skip(throat) {
        let p = o.wall_p[i].1;
        if p < low {
            (low, mach) = (p, m);
        } else if p > low * (1. + 0.5 * mach) {
            say(Note::wrong(format!("The wall pressure climbs {:.1} times behind a bump in the nozzle: the flow would probably leave the wall there, and the real loss would be larger.", p / low)));
            break;
        }
    }
    if let Some(x) = &o.wall_trouble { say(Note::wrong(format!("The cooling could not be worked out ({x}); the typed wall temperature was used."))); }
    if let Some(x) = &o.walls { for x in &x.warnings { say(Note::untested(x.clone())); } }
    if let Some(x) = spec.wall.cooling.as_ref().and_then(untested) { say(Note::untested(format!("Not yet tested against engines: {x}. The cooling model has been checked only for hydrogen in channels, at 3 to 8 MPa."))); }
    if let (Feed::Burned { oxidizer, fuel, .. }, None, None) = (&spec.feed, &spec.burning, &spec.injector) {
        if oxidizer == "O2" { say(Note::untested("No measured injectors stand behind gaseous oxygen here: the burning efficiency is borrowed from engines with liquid oxygen.")); }
        if fuel.keys().any(|f| f.starts_with("NH3")) { say(Note::untested("No measured injectors stand behind ammonia here: the burning efficiency is borrowed from other fuels.")); }
    }
    if let Some(b) = spec.burn() {
        // Against 96 firings: 2.6 points RMS where 90% or more burned, 8 to 12 below that.
        if b.efficiency[0] < 0.9 { say(Note::wrong(format!("The injector is computed to burn only {:.0}% of ideal. Below 90% the model has been wrong by 8 to 12 points in tests, so take this as a rough guess.", 100. * b.efficiency[0]))); }
        for x in b.notes { say(Note::untested(x)); }
    }
    let cold = coldest(o);
    if cold < T_FLOOR {
        let water = Mixture::new(&spec.supply()).species.iter().any(|s| s.name == "H2O");
        say(Note::aside(format!("The exhaust cools to {cold:.0} K, below the 200 K where the gas data end{}.", if water { ", and water would start to freeze out. Both are left out here" } else { "; its heat capacity is held constant from there" })));
    }
    if o.chamber.t > 5000. { say(Note::untested("Above 5,000 K some of the gas is ionized, and this gas model leaves that out.")); }
    if spec.pressure_mpa > 30. { say(Note::untested("Above 30 MPa the gas is no longer close to ideal, and the model assumes it is.")); }
    w
}

/// What in this cooling has never been compared with a measured engine.
fn untested(c: &Cooling) -> Option<String> {
    match c {
        Cooling::Fixed { .. } => None,
        Cooling::Regenerative(r) => (!r.coolant.starts_with("H2(") && r.coolant != "H2").then(|| format!("cooling with {}", r.coolant)),
        Cooling::Film(_) => Some("a cooling film".into()),
        Cooling::Radiative { .. } => Some("a wall cooled by its own glow".into()),
        Cooling::Ablative { .. } => Some("an ablative wall".into()),
        Cooling::Regions(v) => v.iter().find_map(|r| untested(&r.cooling)),
    }
}
