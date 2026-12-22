//! From a specification to a result someone may rely on: central values, a named band, and what the models do not cover.
use crate::{assume::{self, Assumptions, Burning}, boundary::Options, cooling::Cooling, engine::*, thermo::T_FLOOR, ledger::*, plan::Plan, mesh::Side, spec::{Feed, NozzleSpec, Spec}, G0};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, hash::{DefaultHasher, Hash, Hasher}, path::{Path, PathBuf}};

pub const QUANTITIES: [(&str, &str); 7] = [("isp_vac", "s"), ("isp_sea_level", "s"), ("thrust_vac", "N"), ("thrust_sea_level", "N"), ("mdot", "kg/s"), ("cstar", "m/s"), ("efficiency", "")];

/// One place along the wall: distance from the throat [m], area of the metal wall over throat area, wall pressure [Pa], heat flux [W/m^2].
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct Station { pub z: f64, pub area_ratio: f64, pub pressure: f64, pub heat_flux: f64 }

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Assessment {
    pub version: String,
    pub cells_across: usize,
    /// How the compute was spent.
    pub plan: Plan,
    pub seconds: f64,
    pub spec: Spec,
    #[serde(default, skip_serializing_if = "Assumptions::is_best")]
    pub assume: Assumptions,
    pub bands: BTreeMap<String, Band>,
    /// The runs behind the bands, so that two engines can be compared cause by cause.
    #[serde(default)]
    pub moves: Vec<Move>,
    pub ledger: Ledger,
    pub ideal_isp: f64,
    pub chamber_temperature: f64,
    pub wall_heat_w: f64,
    pub peak_heat_flux: f64,
    /// Along the wall, injector to exit.
    #[serde(default)]
    pub profile: Vec<Station>,
    /// Everything the reader must know before using the numbers.
    pub warnings: Vec<String>,
}

/// One cause of uncertainty and how far it moved each of `QUANTITIES`, run by run and with sign.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Move { pub name: String, pub class: String, pub runs: Vec<[f64; 7]> }
/// Someone looking over a solve's shoulder: a way to stop it, and to hear what share of its work each finished piece was.
#[derive(Clone, Copy, Default)]
pub struct Watch<'a> { pub stop: Option<&'static std::sync::atomic::AtomicBool>, pub tell: Option<&'a (dyn Fn(f64) + Sync)> }

/// How far this program missed in its aerospike tests, as shares of each of `QUANTITIES`: at sea level thrust came out 3.3% high over 46 hot
/// firings of a linear one (docs/validation/plug_hot) and within 1.3% over 37 cold points; in thin air only cold tests exist.
const PLUG_RANGE: [[f64; 2]; 7] = [[-0.015, 0.015], [-0.045, 0.01], [-0.015, 0.015], [-0.045, 0.01], [0., 0.], [0., 0.], [-0.03, 0.03]];
pub const PLUG_MISS: &str = "what aerospike tests missed";

/// The quantities of `QUANTITIES`, in that order, for a share `burn` of the ideal combustion performance.
pub fn numbers(o: &Outcome, burn: f64) -> [f64; 7] {
    // Incomplete burning lowers the exhaust speed at a given thrust, so more propellant is needed for the same chamber pressure.
    let mdot = o.mdot / burn;
    [o.thrust_vac / mdot / G0, o.thrust_at(101_325.) / mdot / G0, o.thrust_vac, o.thrust_at(101_325.), mdot, o.cstar * burn, o.ledger.eta() * burn * burn]
}

/// The ledger with the injector's loss booked on its own line.
pub fn ledger(o: &Outcome, burn: f64) -> Ledger {
    let mut l = o.ledger;
    l.book(o.thrust_vac, o.mdot / burn, |l| &mut l.unmixed);
    l
}
impl Assessment {
    /// Write the whole run, inputs included, to `folder`; the same inputs always give the same file name.
    pub fn save(&self, folder: &Path) -> std::io::Result<PathBuf> {
        let mut h = DefaultHasher::new();
        (serde_json::to_string(&self.spec)?, self.cells_across, &self.version).hash(&mut h);
        if !self.assume.is_best() { self.assume.hash(&mut h); }
        let safe: String = self.spec.name.chars().map(|c| if c.is_ascii_alphanumeric() { c.to_ascii_lowercase() } else { '-' }).collect();
        std::fs::create_dir_all(folder)?;
        let file = folder.join(format!("{safe}-{:08x}.json", h.finish() as u32));
        std::fs::write(&file, serde_json::to_string_pretty(self)? + "\n")?;
        Ok(file)
    }
}

/// `assess_with` at one resolution throughout, on every core.
pub fn assess(spec: &Spec, nr: usize) -> Result<(Assessment, Outcome), String> {
    assess_with(spec, &Plan { nr, band_nr: nr, cores: rayon::current_num_threads(), seconds: 0. })
}

/// Solve the engine at two grids and at both ends of every model and input range, as `plan` says.
/// The central outcome comes back too, for drawing.
pub fn assess_with(spec: &Spec, plan: &Plan) -> Result<(Assessment, Outcome), String> { assess_until(spec, plan, None) }
/// The same, given up as soon as `stop` is set.
pub fn assess_until(spec: &Spec, plan: &Plan, stop: Option<&'static std::sync::atomic::AtomicBool>) -> Result<(Assessment, Outcome), String> {
    assess_as(spec, &Assumptions::default(), plan, Watch { stop, tell: None })
}
/// The same under chosen assumptions, on `plan.cores` processor cores.
pub fn assess_as(spec: &Spec, assume: &Assumptions, plan: &Plan, watch: Watch) -> Result<(Assessment, Outcome), String> {
    let pool = rayon::ThreadPoolBuilder::new().num_threads(plan.cores.max(1)).build().map_err(|e| e.to_string())?;
    pool.install(|| assess_here(spec, assume, plan, watch))
}
/// The same on whatever cores the caller already runs on.
pub fn assess_here(spec: &Spec, assume: &Assumptions, plan: &Plan, watch: Watch) -> Result<(Assessment, Outcome), String> {
    let stop = watch.stop;
    let clock = std::time::Instant::now();
    let (nr, m) = (plan.nr, plan.band_nr);
    let set = Settings { nr, stop, ..Default::default() };
    let small = Settings { nr: m, ..set };
    let e = spec;
    let burn = assume.burning_range(spec);
    let mut names = vec![];
    // The central answer, its coarser twin, then the error runs with a center of their own.
    let mut jobs = vec![(e.clone(), set), (e.clone(), Settings { nr: nr / 2, ..set })];
    // Burning of each run: an injector answers to pressure and mixture too.
    let mut burned: Vec<(usize, f64)> = vec![];
    let own = m > 0 && m != nr;
    if own { jobs.push((e.clone(), small)); }
    let first = jobs.len();
    if m > 0 {
        if assume.has_turbulence() {
            names.push(("friction and heat at the wall".to_string(), "model"));
            for k in [0.8, 1.2] { jobs.push((e.clone(), Settings { layer: Options { eddy_scale: k, ..Default::default() }, ..small })); }
        }
        if assume.has_rates() {
            names.push(("chemical reaction rates".to_string(), "model"));
            for k in [1. / 3., 3.] { jobs.push((e.clone(), Settings { rate_scale: k, ..small })); }
        }
        if let NozzleSpec::Spike { length, .. } = spec.shape.nozzle {
            if length < 1. {
                names.push(("pressure behind the cut-off spike".to_string(), "model"));
                for wake in [CLOSED_WAKE[1], CLOSED_WAKE[2]] { jobs.push((e.clone(), Settings { wake, ..small })); }
            }
        }
        for (k, d) in &spec.uncertain {
            names.push((k.replace('_', " "), "input"));
            for by in [-d, *d] {
                let s = spec.shifted(k, by)?;
                if spec.injector.is_some() { burned.push((jobs.len(), assume.burning_range(&s)[0])); }
                jobs.push((s, small));
            }
        }
    }
    // How far the answer moves if the wall layer does not stay turbulent: calmed by the throat as published limits say (at the end
    // of their range that calms most), and fully laminar for engines whose layer is thin enough for that.
    let calm = (m > 0 && assume.has_turbulence()).then(|| {
        for layer in [Options { calmed: Some(1. / 1.5), ..Default::default() }, Options { turbulent: false, ..Default::default() }] { jobs.push((e.clone(), Settings { layer, ..small })); }
        jobs.len() - 2
    });
    let laminar = calm.map(|k| k + 1);
    let all: f64 = jobs.iter().map(|j| crate::plan::work(j.1.nr)).sum();
    let outs: Vec<Outcome> = jobs.par_iter().with_max_len(1).map(|(e, s)| {
        let o = std::panic::catch_unwind(|| assume::solve(e, assume, s)).map_err(|_| "outside what the gas model covers".to_string());
        if let Some(tell) = watch.tell { tell(crate::plan::work(s.nr) / all); }
        o
    }).collect::<Result<_, _>>().map_err(|e: String| if stop.is_some_and(|x| x.load(std::sync::atomic::Ordering::Relaxed)) { "stopped".into() } else { e })?;
    if stop.is_some_and(|x| x.load(std::sync::atomic::Ordering::Relaxed)) { return Err("stopped".into()) }
    if let Some((k, o)) = outs.iter().enumerate().find(|(k, o)| Some(*k) != laminar && (!o.converged || !o.isp_vac.is_finite())) {
        return Err(format!("the flow did not settle for this shape (run {} of {}, {} steps, Isp {:.1} s)", k + 1, outs.len(), o.steps, o.isp_vac));
    }
    let n: Vec<[f64; 7]> = outs.iter().enumerate().map(|(k, o)| numbers(o, burned.iter().find(|b| b.0 == k).map_or(burn[0], |b| b.1))).collect();
    let base = if own { n[2] } else { n[0] };
    let skip = outs.iter().any(separated);
    let laminar = laminar.filter(|k| doubtful_layer(&outs[0]).is_some() && outs[*k].converged && outs[*k].isp_vac.is_finite());
    let plug = outs[0].feels_air();
    let missed = |k: usize| -> [f64; 7] { std::array::from_fn(|q| PLUG_RANGE[q][k] * n[0][q]) };
    let bands = QUANTITIES.iter().enumerate().filter(|(_, q)| !(skip && q.0.ends_with("sea_level"))).map(|(q, (name, _))| {
        // The error shrinks in proportion to the cell size, so half the last change is a fair range about the extrapolated value.
        let step = n[0][q] - n[1][q];
        let mut b = Band { central: n[0][q] + step, sources: vec![Source { name: "grid".into(), class: "grid".into(), low_end: -0.5 * step.abs(), high_end: 0.5 * step.abs() }] };
        let mix: Vec<f64> = burn[1..].iter().map(|k| numbers(&outs[0], *k)[q] - n[0][q]).collect();
        if assume.burning == Burning::Modeled { b.sources.push(Source { name: "mixing and burning".into(), class: "model".into(), low_end: mix[0], high_end: mix[1] }); }
        for (k, (name, class)) in names.iter().enumerate() {
            b.sources.push(Source { name: name.clone(), class: (*class).into(), low_end: n[first + 2 * k][q] - base[q], high_end: n[first + 1 + 2 * k][q] - base[q] });
        }
        if let Some(c) = calm {
            let d: Vec<f64> = [Some(c), laminar].into_iter().flatten().map(|k| n[k][q] - base[q]).collect();
            let (low_end, high_end) = (d.iter().copied().fold(0., f64::min), d.iter().copied().fold(0., f64::max));
            // Large throats keep all their turbulence: both runs are then the same and there is nothing to say.
            if low_end < high_end { b.sources.push(Source { name: "wall layer calmed or laminar".into(), class: "model".into(), low_end, high_end }) }
        }
        if plug { b.sources.push(Source { name: PLUG_MISS.into(), class: "model".into(), low_end: missed(0)[q], high_end: missed(1)[q] }); }
        (name.to_string(), b)
    }).collect();
    // The same runs once more, signed and unsorted, for comparing engines.
    let less = |a: &[f64; 7], b: &[f64; 7]| -> [f64; 7] { std::array::from_fn(|q| a[q] - b[q]) };
    let half = less(&n[0], &n[1]).map(|v| 0.5 * v);
    let mut moves = vec![Move { name: "grid".into(), class: "grid".into(), runs: vec![half.map(|v| -v), half] }];
    if assume.burning == Burning::Modeled { moves.push(Move { name: "mixing and burning".into(), class: "model".into(), runs: burn[1..].iter().map(|k| less(&numbers(&outs[0], *k), &n[0])).collect() }); }
    for (k, (name, class)) in names.iter().enumerate() { moves.push(Move { name: name.clone(), class: (*class).into(), runs: vec![less(&n[first + 2 * k], &base), less(&n[first + 1 + 2 * k], &base)] }); }
    if plug { moves.push(Move { name: PLUG_MISS.into(), class: "model".into(), runs: vec![missed(0), missed(1)] }); }
    if let Some(c) = calm { moves.push(Move { name: "wall layer calmed or laminar".into(), class: "model".into(), runs: vec![less(&n[c], &base), laminar.map_or([0.; 7], |k| less(&n[k], &base))] }); }
    let o = outs.into_iter().next().unwrap();
    let mut said = warnings(spec, &o);
    if !assume.has_turbulence() { said.retain(|w| !w.contains("computed as fully turbulent")); }
    if !assume.is_best() { said.insert(0, format!("This run is simplified on purpose ({}). It shows what those assumptions do, not what the engine would do.", assume.simplified().join("; "))); }
    let contour = spec.chamber().contour();
    let a = Assessment {
        version: format!("crucible {} {}", env!("CARGO_PKG_VERSION"), option_env!("CRUCIBLE_BUILD").unwrap_or("(local build)")), cells_across: nr, plan: *plan, seconds: clock.elapsed().as_secs_f64(), spec: spec.clone(), assume: *assume, bands, moves, ledger: ledger(&o, burn[0]), ideal_isp: o.ideal_isp, chamber_temperature: o.chamber.t,
        wall_heat_w: o.heat, peak_heat_flux: o.peak_heat(), warnings: said,
        // Area ratios of the metal wall, not of the flow inside its boundary layer: that is what tests and drawings give.
        // For a plug nozzle: the spike's own cross-section over the throat's.
        profile: if o.feels_air() { let l = &o.lines[0]; l.at.iter().zip(&l.p).zip(&l.layer).map(|((x, p), l)| Station { z: x[0], area_ratio: std::f64::consts::PI * x[1] * x[1] / o.throat_area, pressure: *p, heat_flux: l.q }).collect() } else { let rt = contour.throat().1; o.wall_p.iter().zip(&o.layer).map(|(w, l)| Station { z: w.0, area_ratio: (contour.radius(w.0) / rt).powi(2), pressure: w.1, heat_flux: l.q }).collect() },
    };
    Ok((a, o))
}

/// Whether sea-level air would push the flow off the wall: exit wall pressure below 0.35 of ambient. A blind test on the J-2
/// (321 s predicted, 200 s published) showed that a simple cut-off rule does not predict such nozzles.
/// A plug nozzle's flow is solved with the air around it, and has no such wall.
pub fn separated(o: &Outcome) -> bool {
    !o.feels_air() && o.wall_p.last().is_some_and(|p| p.1 < 0.35 * 101_325.)
}

/// Where the wall layer is thinnest for its speed, if it is thin enough that it may be laminar there: momentum Reynolds number over
/// edge Mach number, below about 300 for layers at supersonic speed (a common engineering criterion for transition, good to perhaps
/// a factor of two). The friction model takes every layer as turbulent. Case 1 and 2 of docs/validation/hotfire fell between the two.
pub fn doubtful_layer(o: &Outcome) -> Option<f64> {
    let least = if o.feels_air() {
        o.lines.iter().flat_map(|l| l.layer.iter().zip(o.mach_along(l.side)).filter(|q| q.1 >= 1.).map(|(l, m)| l.re_theta / m)).fold(f64::MAX, f64::min)
    } else {
        o.layer.iter().zip(o.mach_along(Side::Shell)).enumerate().filter(|(i, _)| o.field.z[*i] >= 0.).map(|(_, (l, m))| l.re_theta / m.max(1.)).fold(f64::MAX, f64::min)
    };
    (least < 300.).then_some(least)
}

/// Where the reduced models stop being trustworthy.
pub fn warnings(spec: &Spec, o: &Outcome) -> Vec<String> {
    let mut w = vec![];
    let mut say = |s: String| w.push(s);
    if separated(o) {
        say("At sea level the flow would separate from the wall inside this nozzle, which the steady solver does not cover, so it gives no sea-level numbers. The resolved flow in the window can work it out.".into());
    }
    let main = if o.feels_air() { Side::Body } else { Side::Shell };
    let throat = if o.feels_air() { o.mach_along(main).position(|m| m >= 1.).unwrap_or(0) } else { (0..o.field.nz).min_by(|a, b| o.field.rw[*a].total_cmp(&o.field.rw[*b])).unwrap_or(0) };
    if o.feels_air() {
        say(format!("In blind tests aerospike thrust came out 3% high on a large hot-firing one (46 firings) and within 1.3% on cold air. Far below the design pressure ratio it ran 6 to 7% high, with pressure waves on the spike that were too strong; the jet's edge is taken as clean, without mixing into the air, which is one likely reason. The band covers the average miss, not the largest.{}", if o.base.is_some() { " The pressure behind the cut-off spike is the average of 13 measured ones." } else { "" }));
    }
    if let Some(x) = doubtful_layer(o) {
        say(format!("The wall layer is so thin for its speed that it may be laminar in places (Reynolds over Mach number {x:.0}, below 300). Friction and wall heat are computed as fully turbulent and may be well too high; the band reaches to the laminar answer."));
    } else if let Some(l) = o.layer.get(throat).filter(|l| l.survives < 0.95) {
        say(format!("This throat is so small, or its pressure so low, that acceleration may calm the wall layer: published limits, which are rough, leave {:.0}% of its turbulence. Friction and wall heat are computed as fully turbulent; the band reaches to the calmed answer.", 100. * l.survives));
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
            say(format!("The wall pressure climbs {:.1} times behind a bump in the nozzle: the flow would probably leave the wall there, and the real loss would be larger.", p / low));
            break;
        }
    }
    if let Some(x) = &o.wall_trouble { say(format!("The cooling could not be worked out ({x}); the typed wall temperature was used.")); }
    if let Some(x) = &o.walls { for x in &x.warnings { say(x.clone()); } }
    if let Some(x) = spec.wall.cooling.as_ref().and_then(untested) { say(format!("Not yet tested against engines: {x}. The cooling model has been checked only for hydrogen in channels, at 3 to 8 MPa.")); }
    if let (Feed::Burned { oxidizer, .. }, None, None) = (&spec.feed, &spec.burning, &spec.injector) {
        if oxidizer == "O2" { say("No measured injectors stand behind gaseous oxygen here: the burning efficiency is borrowed from engines with liquid oxygen.".into()); }
    }
    if let Some(b) = spec.burn() {
        // Against 96 firings: 2.6 points RMS where 90% or more burned, 8 to 12 below that.
        if b.efficiency[0] < 0.9 { say(format!("The injector is computed to burn only {:.0}% of ideal. Below 90% the model has been wrong by 8 to 12 points in tests, so take this as a rough guess.", 100. * b.efficiency[0])); }
        for x in b.notes { say(x); }
    }
    let coldest = o.field.cells.iter().map(|c| c[4]).fold(f64::MAX, f64::min);
    if coldest < T_FLOOR { say(format!("The exhaust cools to {coldest:.0} K, below the 200 K where the gas data end, and water would start to freeze out. Both are left out here.")); }
    if o.chamber.t > 5000. {
        say("Above 5,000 K ionization matters, and this gas model has none.".into());
    }
    if spec.pressure_mpa > 30. {
        say("Above 30 MPa the gas is no longer close to ideal, and the model assumes it is.".into());
    }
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
