//! Aerospikes: two cold-flow experiments and Rocketdyne's hot-firing linear test beds.
use crate::{csv, each, num, Ask, Case, Point};
use crucible::{contour::*, engine::*, equilibrium::Mixture, mesh::Side, region::*, spec, spike::Fan, table::Isentrope, thermo::*, G0};
use std::f64::consts::PI;

const IN: f64 = 0.0254;
const ATM: f64 = 101_325.;
const PSI: f64 = 6894.757;

pub fn cases() -> Vec<Case> {
    vec![
        Case { folder: "plug_hot", title: "Hot-firing linear aerospike", source: "Rocketdyne R-9049 (1974): two test beds with liquid oxygen and hydrogen at sea level, 46 firings, 230 to 920 kN.", learned: &[("sea-level", "the width of the band, not the central value"), ("engine", "the width of the band, not the central value")], solve: hot },
        Case { folder: "plug", title: "Aerospikes in cold flow", source: "NASA TN D-4462 (1968), cold air at pressure ratios 20 to 880; NTRS 19690012101 (1969), decomposed peroxide at 2 to 4; NTRS 19730003555 (1972), base pressure of 11 small cut plugs.", learned: &[("base pressure, high", "yes: 2 of the 13 plugs that set the rule"), ("base pressure, small", "yes: 11 of the 13 plugs that set the rule"), ("thrust, high", "through the base pressure, for the cut plugs")], solve: |a| { let mut v = high(a); v.extend(cut(a)); v.extend(low(a)); v } },
    ]
}
/// Numbers from two grids: the first two (thrusts and the like) extrapolated as the program does it, local ones as they are on the finer.
fn twice(name: String, ask: &Ask, e: &Engine, set: Settings, what: impl Fn(&Outcome) -> Vec<f64> + Sync) -> Option<Vec<f64>> {
    let one = |nr| { let o = std::panic::catch_unwind(|| run(e, &Settings { nr, ..set })).ok()?; o.converged.then(|| what(&o)) };
    let (a, b) = rayon::join(|| one(ask.nr), || one(ask.nr / 2));
    let (Some(a), Some(b)) = (a, b) else { crate::unsolved(name); return None };
    Some(a.iter().zip(&b).enumerate().map(|(k, (a, b))| if k < 2 { 2. * a - b } else { *a }).collect())
}
fn gas(parts: &[(&str, f64)], t: f64) -> Supply {
    let mut s = supply(&parts.iter().map(|(n, y)| Stream { name: (*n).into(), mass_fraction: *y, extra_enthalpy: 0. }).collect::<Vec<_>>());
    s.h0 = parts.iter().map(|(n, y)| y * gas_enthalpy(n, t)).sum();
    s
}
fn air(t: f64) -> Supply { let o = 0.21 * 31.999 / (0.21 * 31.999 + 0.79 * 28.013); gas(&[("O2", o), ("N2", 1. - o)], t) }
/// An uncooled, insulated plug nozzle from its two walls.
fn engine(supply: Supply, p0: f64, inner: &[[f64; 2]], outer: &[[f64; 2]]) -> Engine {
    let (i, o, t, beyond) = duct(inner, outer);
    let gap = ((o[t][0] - i[t][0]).powi(2) + (o[t][1] - i[t][1]).powi(2)).sqrt();
    let throat = PI * gap * (o[t][1] + i[t][1]);
    let lip = o.last().unwrap()[1];
    let c = Chamber { rt: (throat / PI).sqrt(), contraction: 3., expansion: (PI * lip * lip / throat).max(1.05), cylinder: 1., converge_deg: 30., r_corner: 1., r_up: 1.5, r_down: 0.4, nozzle: Nozzle::Cone { half_deg: 15. } };
    let mut e = Engine::chamber(supply, p0, &c, None, false);
    e.plug = Some(Plug::Walls { inner: i, outer: o, throat: t, beyond });
    e
}
fn set(pa: f64) -> Settings { Settings { kinetics: false, outside: [pa, 0., 0., 0.], ..Default::default() } }

/// Thrust of the same flow expanded perfectly to the outside pressure, a constant ratio of specific heats, as both reports define it.
fn ideal(mdot: f64, r: f64, g: f64, t: f64, npr: f64) -> f64 { mdot * (2. * r * g / (g - 1.) * t * (1. - npr.powf(-(g - 1.) / g))).sqrt() }

/// NASA Lewis, 1968: an isentropic plug with internal expansion to area ratio 6.3, whole and cut short, dried air at 6.9 MPa.
fn high(ask: &Ask) -> Vec<Point> {
    let wall = csv("plug/geometry_caseB.csv");
    let curve = |name: &str| -> Vec<[f64; 2]> { wall.iter().filter(|r| r["surface"] == name).map(|r| [num(r, "x_from_lip_m"), num(r, "r_m")]).collect() };
    let (plug, outer) = (curve("plug_full"), rounded(&curve("shroud_inner"), 0.05));
    let crest = |r: f64, cut: f64| -> Vec<[f64; 2]> {
        let mut v = rounded(&plug[..4], r);
        v.extend(plug[4..].iter());
        let k = v.partition_point(|q| q[0] < cut);
        if k < v.len() { let (a, b) = (v[k - 1], v[k]); let f = (cut - a[0]) / (b[0] - a[0]); v.truncate(k); v.push([cut, a[1] + f * (b[1] - a[1])]) }
        v
    };
    // The plug's crest is a corner in the table: rounded until the throat gives the stated internal area ratio of 6.3.
    let lip = PI * (outer.last().unwrap()[1].powi(2) - (2.829 * IN).powi(2));
    let area = |r: f64| { let (i, o, t, _) = duct(&crest(r, 1.), &outer); PI * ((o[t][0] - i[t][0]).powi(2) + (o[t][1] - i[t][1]).powi(2)).sqrt() * (o[t][1] + i[t][1]) };
    let (mut lo, mut hi) = (0.0005, 0.02);
    for _ in 0..12 { let m = 0.5 * (lo + hi); if lip / area(m) > 6.3 { lo = m } else { hi = m } }
    let p0 = 6.895e6;
    let cut = |plug: &str| match plug { "full" => 1., "21%" => 2.824 * IN, "10%" => 1.307 * IN, _ => 0. };
    // Thrust and base pressure at one pressure ratio, and what the ends of the base pressure's range do to them.
    let at = |plug: &str, npr: f64| -> Option<([f64; 2], Option<[f64; 4]>)> {
        let (e, pa) = (engine(air(290.), p0, &crest(lo, cut(plug)), &outer), p0 / npr);
        let v = twice(format!("{plug} plug at {npr}"), ask, &e, set(pa), |o| {
            let b = o.air[0].2;
            let base = |scale: f64| b.map_or((0., 0.), |b| { let p = (b.closed / CLOSED_WAKE[0] * scale).max(OPEN_WAKE * pa); (p / pa, (p - b.pressure) * b.area) });
            let f = |scale: f64| (o.outside[1].1 + base(scale).1) / ideal(o.mdot, 287.05, 1.4, 290., npr);
            let c = f(CLOSED_WAKE[0]);
            vec![c, base(CLOSED_WAKE[0]).0, c - f(CLOSED_WAKE[1]), f(CLOSED_WAKE[2]) - c, base(CLOSED_WAKE[1]).0, base(CLOSED_WAKE[2]).0]
        })?;
        Some(([v[0], v[1]], (cut(plug) < 1.).then_some([v[2], v[3], v[4], v[5]])))
    };
    // Below 40 the jet collapses onto the full plug and there is no steady answer; the program says so and gives none.
    let thrust: Vec<_> = csv("plug/case_b_thrust.csv").into_iter().filter(|r| num(r, "pressure_ratio") > 40.).collect();
    let mut v = each(&thrust, |r| {
        let (plug, npr) = (r["plug"].as_str(), num(r, "pressure_ratio"));
        at(plug, npr).map(|(x, ends)| {
            let p = Point::new("thrust, high pressure ratio, cold air", format!("{plug} plug at {npr}"), "", num(r, "thrust_over_ideal"), x[0]);
            // The program's own band on aerospikes: what its tests missed, from docs/validation/plug_hot.
            let e = ends.map_or([0., 0.], |e| [e[0].max(0.), e[1].max(0.)]);
            p.within(x[0] * 0.985 - e[0], x[0] * 1.015 + e[1])
        }).into_iter().collect()
    });
    v.extend(each(&csv("plug/case_b_base.csv"), |r| {
        let (plug, npr) = (r["plug"].as_str(), num(r, "pressure_ratio"));
        at(plug, npr).map(|(x, ends)| { let e = ends.unwrap(); Point::new("base pressure, high pressure ratio, cold air", format!("{plug} plug at {npr}"), "", num(r, "base_over_ambient"), x[1]).within(e[2], e[3]) }).into_iter().collect()
    }));
    v
}
/// Mueller and others, Notre Dame, 1972: cold air, 10 degree plugs cut short inside a straight shroud, thin air outside.
fn cut(ask: &Ask) -> Vec<Point> {
    each(&csv("plug/calibration.csv"), |r| {
        let v = |k: &str| num(r, k) * IN;
        let (l, rb, rs, ls) = (v("L_from_throat_in"), v("base_radius_in"), v("shroud_radius_in"), v("shroud_length_in"));
        let crest = rb + l * 10f64.to_radians().tan();
        // The converging part is not given: a smooth hump ahead of the throat.
        let hump = 0.35 * IN;
        let mut inner: Vec<[f64; 2]> = (0..60).map(|k| { let x = 1. - k as f64 / 60.; [-ls - hump * x, crest - 0.45 * hump * x * x] }).collect();
        inner.extend([[-ls, crest], [-ls + l, rb]]);
        let outer: Vec<[f64; 2]> = (0..=60).map(|k| [-ls - hump + (ls + hump) * k as f64 / 60., rs]).collect();
        let o = run(&engine(air(294.), 1e6, &inner, &outer), &Settings { nr: ask.nr, ..set(0.) });
        if !o.converged { crate::unsolved(format!("{} plug, {} in long", r["nozzle"], r["L_from_throat_in"])); return vec![] }
        let end = o.field.cells[(o.field.nz - 1) * o.field.nr][3] / 1e6;
        vec![Point::new("base pressure, small cut plugs", format!("{} plug, {} in long", r["nozzle"], r["L_from_throat_in"]), "", num(r, "pb_over_p01_closed_wake"), CLOSED_WAKE[0] * end).within(CLOSED_WAKE[1] * end, CLOSED_WAKE[2] * end)]
    })
}
/// NASA Langley, 1969: a 15 degree plug at rest, fed with decomposed hydrogen peroxide, far below its design pressure ratio.
fn low(ask: &Ask) -> Vec<Point> {
    let wall = csv("plug/geometry_caseA.csv");
    let gas = gas(&[("H2O", 0.1 + 0.9 * 18.015 / 34.015), ("O2", 0.9 * 15.9995 / 34.015)], 1013.);
    let outer = rounded(&[[-0.077, 0.0686], [-0.0274, 0.0686], [0., 0.06475]], 0.03);
    let (taps, thrust, base) = (csv("plug/case_a_wall.csv"), csv("plug/case_a_thrust.csv"), csv("plug/case_a_base.csv"));
    let mut runs: Vec<(String, String)> = taps.iter().chain(&thrust).map(|r| (r["plug"].clone(), format!("{:.2}", num(r, "pressure_ratio")))).collect();
    runs.sort();
    runs.dedup();
    // The lowest pressure ratios hardly leave the throat choked.
    runs.retain(|r| r.1.parse::<f64>().unwrap() > 1.88);
    each(&runs, |(plug, npr)| {
        let npr: f64 = npr.parse().unwrap();
        let mut inner: Vec<[f64; 2]> = wall.iter().filter(|r| r["surface"] == format!("plug_{plug}")).map(|r| [num(r, "x_from_lip_m"), num(r, "r_m")]).collect();
        while inner.len() > 2 && inner[inner.len() - 1][0] <= inner[inner.len() - 2][0] { inner.pop(); }
        let e = engine(gas.clone(), npr * ATM, &rounded(&inner, 0.01), &outer);
        let here = |r: &&std::collections::BTreeMap<String, String>| r["plug"] == *plug && (num(r, "pressure_ratio") - npr).abs() < 0.006;
        let mine: Vec<_> = taps.iter().filter(here).collect();
        let xs: Vec<f64> = mine.iter().map(|r| num(r, "x_over_l")).collect();
        let Some(v) = twice(format!("{plug} at {npr}"), ask, &e, set(ATM), |o| {
            let (_, walls, b) = &o.air[0];
            let w = walls.iter().find(|w| w.side == Side::Body).unwrap();
            let p: Vec<(f64, f64)> = w.at.iter().zip(&w.p).map(|(a, p)| (a[0], p / (npr * ATM))).collect();
            [o.outside[1].1 / (ATM * 182.41e-4), b.map_or(f64::NAN, |b| b.pressure / ATM - 1.)].into_iter().chain(xs.iter().map(|x| crate::lerp(&p, x * 0.1951))).collect()
        }) else { return vec![] };
        let at = format!("{plug} at {npr}");
        let mut out: Vec<Point> = thrust.iter().filter(here).map(|r| Point::new("thrust, low pressure ratio", at.as_str(), "", num(r, "coefficient"), v[0])).collect();
        for (r, p) in mine.iter().zip(&v[2..]) { let x = num(r, "x_over_l"); out.push(Point::new(if x <= 0.401 { "wall pressure over chamber's, first 40% of the plug" } else { "wall pressure over chamber's, rest of the plug" }, format!("{at}, x/l {x}"), "points", num(r, "p_over_pt"), *p)) }
        if plug == "8-F-30" { for r in base.iter().filter(|r| (num(r, "pressure_ratio") - npr).abs() < 0.006) { out.push(Point::new("base pressure above outside, low pressure ratio", at.as_str(), "points", num(r, "excess_over_ambient"), v[1])) } }
        out
    })
}

/// Smooth curve through the traced ramp: least squares in `K` powers of the square root of the distance.
fn ramp<const K: usize>(points: &[(f64, f64)], x0: f64, x1: f64) -> impl Fn(f64) -> f64 + use<K> {
    let t = move |x: f64| ((x - x0) / (x1 - x0)).max(0.).sqrt();
    let mut m = vec![vec![0f64; K + 1]; K];
    for (x, y) in points { let v: [f64; K] = std::array::from_fn(|k| t(*x).powi(k as i32)); for i in 0..K { for j in 0..K { m[i][j] += v[i] * v[j] } m[i][K] += v[i] * y } }
    for i in 0..K { let p = (i..K).max_by(|a, b| m[*a][i].abs().total_cmp(&m[*b][i].abs())).unwrap(); m.swap(i, p); let d = m[i][i]; for c in i..=K { m[i][c] /= d } let r = m[i].clone(); for (j, q) in m.iter_mut().enumerate() { if j != i { let f = q[i]; for c in i..=K { q[c] -= f * r[c] } } } }
    let c: [f64; K] = std::array::from_fn(|k| m[k][K]);
    move |x| (0..K).map(|k| c[k] * t(x).powi(k as i32)).sum()
}

/// Rocketdyne's test beds: a row of rectangular nozzles firing along a curved ramp on either side, seen as a ring so wide that it is flat.
fn hot(ask: &Ask) -> Vec<Point> {
    /// Radius of that ring [m].
    const FAR: f64 = 1000.;
    let burn = spec::GAS_LIQUID;
    let trace: Vec<(f64, f64)> = csv("plug_hot/contour_ltb.csv").iter().map(|r| (num(r, "x_m"), num(r, "y_m"))).collect();
    let propellants = |of: f64| { let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. }; supply(&[s("O2(L)", of / (1. + of)), s("H2(L)", 1. / (1. + of))]) };
    // Tilt from the design: overall area ratio 112.94, segment 3.88, at the design pressure and mixture ratio.
    let design = { let s = propellants(5.85); let g = Mixture::new(&s); let ch = g.chamber(1224. * PSI, s.h0); Fan::new(&Isentrope::build(&g, &ch, 1e-5)) };
    let tilt = design.angle_for(112.94) - design.angle_for(3.88);
    // The ramp's walls were hinged in the other firings, at a place the report does not give.
    let firings: Vec<_> = csv("plug_hot/firings.csv").into_iter().filter(|r| r["nozzle_hinge_deg"] == "0").collect();
    let ramp_taps = csv("plug_hot/ramp_pressure.csv");
    let mut v = each(&firings, |c| {
        let (bed, pc, npr, of) = (c["test_bed"].as_str(), num(c, "Pc_injector_psia") * PSI, num(c, "Pc_over_Pa"), num(c, "thrust_chamber_MR"));
        // Turbine flow over chamber flow: printed for bed 1; for bed 2 from the two mixture ratios, with bed 1's mean turbine mixture 0.86.
        let gg = Some(num(c, "gg_flow_over_tc_flow")).filter(|x| x.is_finite()).unwrap_or_else(|| { let (e, f) = (num(c, "engine_MR"), 0.86 / 1.86); (of / (1. + of) - e / (1. + of)) / (e * (1. - f) - f) });
        let pa = pc / npr;
        let (throat, row) = if bed == "TB1" { (111.38 * IN * IN, 120. * IN) } else { (54.84 * IN * IN, 60. * IN) };
        let gap = throat / (2. * row);
        let s = propellants(of);
        let g = { let m = Mixture::new(&s).chamber(pc, s.h0); m.rho * m.a * m.a / m.p };
        // Momentum loss from the injector to the end of burning at contraction ratio 3.25.
        let m2 = { let (mut lo, mut hi) = (0.01, 1.); for _ in 0..60 { let m: f64 = 0.5 * (lo + hi); if (2. / (g + 1.) * (1. + (g - 1.) / 2. * m * m)).powf((g + 1.) / (2. * (g - 1.))) / m > 3.25 { lo = m } else { hi = m } } lo * lo };
        let p0 = pc * (1. + (g - 1.) / 2. * m2).powf(g / (g - 1.)) / (1. + g * m2);
        // The segment in its own frame: along the flow, and half the opening.
        let exit = 3.88 * if bed == "TB1" { 102.6 / 111.38 } else { 51.3 / 54.84 } * gap;
        let long = 2.55 * IN;
        let (h0, h1) = (0.5 * gap, 0.5 * exit);
        let (s0, s1) = (24f64.to_radians().tan(), 6f64.to_radians().tan());
        let cross = (h1 - h0 - s1 * long) / (s0 - s1);
        assert!(cross > 0. && cross < long, "no smooth bell: {cross} of {long}");
        let bell = |x: f64| { let (mut lo, mut hi) = (0., 1.); for _ in 0..50 { let t: f64 = 0.5 * (lo + hi); if 2. * t * (1. - t) * cross + t * t * long < x { lo = t } else { hi = t } } let t = lo; (1. - t).powi(2) * h0 + 2. * t * (1. - t) * (h0 + s0 * cross) + t * t * h1 };
        let half = |x: f64| if x < 0. { let r = 1.5 * gap; let bend = r * 6f64.to_radians().sin(); let y = if x > -bend { r - (r * r - x * x).sqrt() } else { r * (1. - 6f64.to_radians().cos()) + (-x - bend) * 6f64.to_radians().tan() }; (h0 + y).min(3.25 * h0) } else {
            // A small arc into the bell, so that the throat has no corner.
            let r = 0.4 * gap; let end = r * 24f64.to_radians().sin(); let lift = r * (1. - 24f64.to_radians().cos()) - end * s0; let b = bell(x); if x < end { h0 + r - (r * r - x * x).sqrt() } else { (b + lift * (1. - (x - end) / (long - end))).max(h0 + r * (1. - 24f64.to_radians().cos())) } };
        // The cowl's lip is at x = 0. The ramp's first point is one opening away from it, square to the segment.
        let across = [tilt.sin(), tilt.cos()];
        let start_x = -exit * across[0];
        let (from, to) = (start_x - 0.002, 100. * 0.456 * IN);
        let curve = ramp::<5>(&trace, from, to);
        let lip = [0., curve(start_x) + exit * across[1]];
        let center = |x: f64| { let d = long - x; [lip[0] - 0.5 * exit * across[0] - d * tilt.cos(), lip[1] - 0.5 * exit * across[1] + d * tilt.sin()] };
        let back = 5. * IN;
        let n = 1500;
        let xs: Vec<f64> = (0..=n).map(|k| -back + (back + long) * k as f64 / n as f64).collect();
        let wall = |sign: f64| -> Vec<[f64; 2]> { xs.iter().map(|x| { let (c, h) = (center(*x), half(*x)); [c[0] + sign * h * across[0], FAR + c[1] + sign * h * across[1]] }).collect() };
        let (inner, outer) = (wall(-1.), wall(1.));
        let t = (0..=n).min_by(|a, b| half(xs[*a]).total_cmp(&half(xs[*b]))).unwrap();
        let end_x = 100. * 0.456 * IN;
        let beyond: Vec<[f64; 2]> = std::iter::once(*inner.last().unwrap()).chain((1..=800).map(|k| { let x = start_x + (end_x - start_x) * k as f64 / 800.; [x, FAR + curve(x)] })).collect();
        let area = 2. * PI * FAR * gap;
        let chamber = Chamber { rt: (area / PI).sqrt(), contraction: 3.25, expansion: 112.94, cylinder: 1., converge_deg: 30., r_corner: 1., r_up: 1.5, r_down: 0.4, nozzle: Nozzle::Cone { half_deg: 15. } };
        let mut e = Engine::chamber(s, p0, &chamber, Some(800.), true);
        e.plug = Some(Plug::Walls { inner, outer: outer.clone(), throat: t, beyond });
        let id = c["case"].as_str();
        // The three firings whose ramp pressures are plotted, by chamber pressure.
        let taps: Vec<(f64, f64)> = [("A-21", 653.), ("A-20", 880.), ("A-30", 1220.)].iter().filter(|t| t.0 == id).flat_map(|t| ramp_taps.iter().filter(|r| num(r, "chamber_psia") == t.1).map(|r| (num(r, "x_over_gap"), num(r, "p_psia") / t.1)).collect::<Vec<_>>()).collect();
        let Some(r) = twice(id.to_string(), ask, &e, Settings { tolerance: 3e-4, outside: [pa, 0., 0., 0.], ..Default::default() }, |o| {
            let (_, walls, base) = &o.air[0];
            let base = base.unwrap();
            // Take the ring's own end faces out again, and put the real half-height back in.
            let (lip_r, base_r) = (outer.last().unwrap()[1], FAR + curve(end_x));
            let gas = (o.outside[1].1 + pa * PI * lip_r * lip_r) / o.kinetic_factor - base.pressure * PI * base_r * base_r;
            let (width, flow) = (2. * row, o.mdot / (2. * PI * FAR));
            let thrust = width * (gas / (2. * PI * FAR) * o.kinetic_factor + base.pressure * curve(end_x) - pa * lip[1]);
            let spike = walls.iter().find(|w| w.side == Side::Body).unwrap();
            let p: Vec<(f64, f64)> = spike.at.iter().zip(&spike.p).map(|(a, p)| (a[0], p / pc)).collect();
            [thrust, thrust / (width * flow * (1. + gg)) / G0].into_iter().chain(taps.iter().map(|t| crate::lerp(&p, t.0 * 0.456 * IN))).collect()
        }) else { return vec![] };
        // The program's band for aerospikes at sea level, around burning's own.
        let band = |x: f64| [x * burn[1] * 0.955, x * burn[2] * 1.01];
        let at = format!("{id}, pressure ratio {npr}");
        let mut v = vec![Point::new("sea-level thrust", at.as_str(), "lbf", num(c, "thrust_lbf"), r[0] / 4.448222).within(r[0] / 4.448222 * 0.955, r[0] / 4.448222 * 1.01)];
        if num(c, "engine_isp_s").is_finite() { let b = band(r[1]); v.push(Point::new(if npr < 56. { "engine Isp, pressure ratio below 56" } else { "engine Isp, pressure ratio above 56" }, at.as_str(), "s", num(c, "engine_isp_s"), r[1] * burn[0]).within(b[0], b[1])) }
        for (t, p) in taps.iter().zip(&r[2..]) { v.push(Point::new("ramp pressure over chamber's", format!("{id}, tap at {} gaps", t.0), "", t.1, *p)) }
        v
    });
    v.extend(csv("plug_hot/base_pressure.csv").iter().map(|r| Point::new("base pressure", format!("{} at {}", r["bed"], r["pressure_ratio"]), "", num(r, "base_over_chamber"), OPEN_WAKE / num(r, "pressure_ratio"))));
    v
}
