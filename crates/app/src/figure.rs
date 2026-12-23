//! Figures: one description of a chart or picture, drawn in the window and written to files alike.
//! A builder gets the room it has and gives back marks in points; `paint` puts them on the screen, `export` writes SVG, PDF and PNG.
use crate::view::{self, Frame};
use bevy_egui::egui::{self, Align2, Color32, FontId, Pos2, Rect, Stroke};
use crate::case::plain;
use crucible::case::PathKind;
use std::sync::Arc;

/// What a mark is for; the screen and the paper each have their own color for it.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Hue { Grid, Axis, Text, Quiet, First, Second, Good, Loss, Warn, Metal, Pick, Rgb([u8; 3]) }
impl Hue {
    /// On paper: the Okabe-Ito colors, which color-blind readers can tell apart.
    pub fn rgb(self, paper: bool) -> [u8; 3] {
        match (self, paper) {
            (Hue::Rgb(c), _) => c,
            (Hue::Grid, true) => [222; 3], (Hue::Grid, false) => [52; 3],
            (Hue::Axis, true) => [70; 3], (Hue::Axis, false) => [90; 3],
            (Hue::Text, true) => [20; 3], (Hue::Text, false) => [200; 3],
            (Hue::Quiet, true) => [105; 3], (Hue::Quiet, false) => [165; 3],
            (Hue::First, true) => [213, 94, 0], (Hue::First, false) => [245, 170, 80],
            (Hue::Second, true) => [0, 114, 178], (Hue::Second, false) => [110, 150, 210],
            (Hue::Good, true) => [0, 158, 115], (Hue::Good, false) => [110, 190, 140],
            (Hue::Loss, true) => [213, 94, 0], (Hue::Loss, false) => [220, 130, 90],
            (Hue::Warn, true) => [170, 110, 0], (Hue::Warn, false) => [240, 200, 110],
            (Hue::Metal, true) => [120, 124, 132], (Hue::Metal, false) => [92, 97, 110],
            (Hue::Pick, true) => [0; 3], (Hue::Pick, false) => [255; 3],
        }
    }
    pub fn screen(self) -> Color32 { let c = self.rgb(false); Color32::from_rgb(c[0], c[1], c[2]) }
}
pub type At = [f32; 2];
/// A picture made of points: red, green, blue, opacity.
#[derive(Debug)]
pub struct Raster { pub w: usize, pub h: usize, pub rgba: Vec<u8> }
impl Raster {
    /// Without the empty ground around what it shows, but for a narrow edge.
    pub fn trimmed(self) -> Self {
        let at = |x: usize, y: usize| &self.rgba[4 * (y * self.w + x)..4 * (y * self.w + x) + 4];
        let ground = at(0, 0).to_vec();
        let (mut x0, mut x1, mut y0, mut y1) = (self.w, 0, self.h, 0);
        for y in 0..self.h { for x in 0..self.w { if at(x, y) != ground { (x0, x1, y0, y1) = (x0.min(x), x1.max(x), y0.min(y), y1.max(y)); } } }
        if x1 <= x0 || y1 <= y0 { return self }
        let edge = self.w / 60;
        let (x0, x1, y0, y1) = (x0.saturating_sub(edge), (x1 + edge).min(self.w - 1), y0.saturating_sub(edge), (y1 + edge).min(self.h - 1));
        let rgba = (y0..=y1).flat_map(|y| self.rgba[4 * (y * self.w + x0)..4 * (y * self.w + x1 + 1)].iter().copied()).collect();
        Raster { w: x1 + 1 - x0, h: y1 + 1 - y0, rgba }
    }
}
/// `h` and `v` of a text: which part of it sits at `at`: -1 left or top, 0 middle, 1 right or bottom.
#[derive(Clone, Debug)]
pub enum Mark {
    Line { at: Vec<At>, w: f32, hue: Hue, dash: bool, fade: f32 },
    /// Between a lower and an upper line over the same places.
    Band { low: Vec<At>, high: Vec<At>, hue: Hue, fade: f32 },
    Shape { at: Vec<At>, hue: Hue },
    Box { min: At, max: At, hue: Hue },
    Dot { at: At, r: f32, hue: Hue },
    Ring { at: At, r: f32, w: f32, hue: Hue },
    Text { at: At, size: f32, hue: Hue, text: String, h: i8, v: i8, up: bool },
    /// A color scale, from the bottom or the left end.
    Ramp { min: At, max: At, colors: Vec<[u8; 3]>, up: bool },
    Picture { min: At, max: At, pic: Arc<Raster> },
}
#[derive(Clone, Debug, Default)]
pub struct Figure { pub w: f32, pub h: f32, pub marks: Vec<Mark> }
/// The room a figure has, in points, and the size of its writing.
#[derive(Clone, Copy, Debug)]
pub struct Space { pub w: f32, pub h: f32, pub font: f32 }
impl Space {
    pub fn screen(size: egui::Vec2) -> Self { Self { w: size.x, h: size.y, font: 13. } }
    pub fn u(&self) -> f32 { self.font / 13. }
}
/// Rough width of a text in Helvetica or the window's font.
pub fn width(t: &str, size: f32) -> f32 { t.chars().map(|c| match c { 'i' | 'l' | '.' | ',' | ' ' | 'j' | 't' | 'f' | '\'' | '(' | ')' | '-' => 0.32, 'm' | 'w' | 'M' | 'W' | '%' => 0.86, c if c.is_uppercase() => 0.68, _ => 0.54 }).sum::<f32>() * size }
/// A text cut to a width, with dots to show it.
pub fn cut(t: &str, size: f32, room: f32) -> String {
    if width(t, size) <= room { return t.into() }
    let mut s: String = t.into();
    while !s.is_empty() && width(&s, size) + 0.9 * size > room { s.pop(); }
    s.trim_end().to_string() + "..."
}

impl Figure {
    pub fn new(s: &Space) -> Self { Self { w: s.w, h: s.h, marks: vec![] } }
    pub fn line(&mut self, at: Vec<At>, w: f32, hue: Hue) { self.marks.push(Mark::Line { at, w, hue, dash: false, fade: 1. }); }
    pub fn text(&mut self, at: At, size: f32, hue: Hue, h: i8, v: i8, text: impl Into<String>) { self.marks.push(Mark::Text { at, size, hue, text: text.into(), h, v, up: false }); }
    pub fn rect(&mut self, min: At, max: At, hue: Hue) { self.marks.push(Mark::Box { min, max, hue }); }
    /// Draw it in the window with its corner at `o`.
    pub fn paint(&self, p: &egui::Painter, o: Pos2) {
        let at = |q: &At| egui::pos2(o.x + q[0], o.y + q[1]);
        for m in &self.marks {
            match m {
                Mark::Line { at: l, w, hue, dash, fade } => {
                    let (v, s): (Vec<Pos2>, _) = (l.iter().map(at).collect(), Stroke::new(*w, hue.screen().gamma_multiply(*fade)));
                    if *dash { p.extend(egui::Shape::dashed_line(&v, s, 5., 4.)); } else { p.add(egui::Shape::line(v, s)); }
                }
                Mark::Band { low, high, hue, fade } => for k in 1..low.len() { p.add(egui::Shape::convex_polygon(vec![at(&low[k - 1]), at(&low[k]), at(&high[k]), at(&high[k - 1])], hue.screen().gamma_multiply(*fade), Stroke::NONE)); },
                Mark::Shape { at: l, hue } => { p.add(egui::Shape::convex_polygon(l.iter().map(at).collect(), hue.screen(), Stroke::NONE)); }
                Mark::Box { min, max, hue } => { p.rect_filled(Rect::from_two_pos(at(min), at(max)), 0., hue.screen()); }
                Mark::Dot { at: q, r, hue } => { p.circle_filled(at(q), *r, hue.screen()); }
                Mark::Ring { at: q, r, w, hue } => { p.circle_stroke(at(q), *r, Stroke::new(*w, hue.screen())); }
                Mark::Text { at: q, size, hue, text, h, v, up } => {
                    if *up { let g = p.layout_no_wrap(text.clone(), FontId::proportional(*size), hue.screen()); let (c, s) = (at(q), g.size()); p.add(egui::epaint::TextShape::new(egui::pos2(c.x - 0.5 * s.y, c.y + 0.5 * s.x), g, hue.screen()).with_angle(-std::f32::consts::FRAC_PI_2)); }
                    else { p.text(at(q), Align2([align(*h), align(*v)]), text, FontId::proportional(*size), hue.screen()); }
                }
                Mark::Ramp { min, max, colors, up } => {
                    let (r, n) = (Rect::from_two_pos(at(min), at(max)), colors.len() as f32);
                    for (k, c) in colors.iter().enumerate() {
                        let (a, b) = (k as f32 / n, (k + 1) as f32 / n);
                        let q = if *up { Rect::from_min_max(egui::pos2(r.left(), r.bottom() - b * r.height()), egui::pos2(r.right(), r.bottom() - a * r.height() + 0.5)) } else { Rect::from_min_max(egui::pos2(r.left() + a * r.width(), r.top()), egui::pos2(r.left() + b * r.width() + 0.5, r.bottom())) };
                        p.rect_filled(q, 0., Color32::from_rgb(c[0], c[1], c[2]));
                    }
                }
                // The window shows the flow itself, not a picture of it.
                Mark::Picture { .. } => {}
            }
        }
    }
}
fn align(k: i8) -> egui::Align { match k { -1 => egui::Align::Min, 0 => egui::Align::Center, _ => egui::Align::Max } }

/// A number beside an axis whose largest is `most`: all of one kind, thousands apart.
pub fn tick(v: f64, most: f64) -> String { if v.abs() >= 1e4 && most < 1e10 { crate::case::grouped(v) } else { plain(v) } }
/// Round steps for an axis.
pub fn ticks(lo: f64, hi: f64, about: f64) -> Vec<f64> {
    let raw = (hi - lo).max(1e-30) / about.max(1.);
    let p = 10f64.powf(raw.log10().floor());
    let step = [1., 2., 2.5, 5., 10.].iter().map(|m| m * p).find(|s| *s >= raw).unwrap_or(10. * p);
    let first = (lo / step - 1e-9).ceil() as i64;
    (0..40).map(|k| (first + k) as f64 * step).take_while(|v| *v <= hi + 1e-9 * step).map(|v| if v.abs() < 1e-9 * step { 0. } else { v }).collect()
}
/// A plotting area with its axes drawn, and the way from values to places.
#[derive(Clone, Copy, Debug)]
pub struct Plane { pub min: At, pub max: At, pub x: (f64, f64), pub y: (f64, f64) }
impl Plane {
    fn new(f: &mut Figure, s: &Space, x: (f64, f64), y: (f64, f64), names: (&str, &str), right: f32, head: f32) -> Self { Self::with(f, s, x, y, names, right, head, false) }
    /// The same with powers of ten along x, whose ends are given as powers.
    pub fn log(f: &mut Figure, s: &Space, x: (f64, f64), y: (f64, f64), names: (&str, &str), head: f32) -> Self { Self::with(f, s, x, y, names, 1.5 * s.font, head, true) }
    #[allow(clippy::too_many_arguments)]
    fn with(f: &mut Figure, s: &Space, x: (f64, f64), y: (f64, f64), names: (&str, &str), right: f32, head: f32, log: bool) -> Self {
        let (u, g) = (s.u(), s.font);
        let ys = ticks(y.0, y.1, ((s.h - 70. * u) / (42. * u)) as f64);
        let left = ys.iter().map(|v| width(&tick(*v, y.1), g)).fold(2. * g, f32::max) + 9. * u + 1.5 * g;
        // A window too small to draw in must not turn the axes over.
        let (l, t) = (left.min(0.5 * s.w), (head + 7. * u).min(0.5 * s.h));
        let q = Plane { min: [l, t], max: [(s.w - right.max(12. * u)).max(l + 1.), (s.h - 2.9 * g).max(t + 1.)], x, y };
        let room = ((q.max[0] - q.min[0]) / (66. * u)) as f64;
        if log && x.1 - x.0 >= 2. {
            for v in ticks(x.0, x.1, room.min(x.1 - x.0)).into_iter().filter(|v| (v - v.round()).abs() < 1e-6) {
                let a = q.at(v, y.0)[0];
                f.line(vec![[a, q.min[1]], [a, q.max[1]]], 0.8 * u, Hue::Grid);
                f.text([a + 0.3 * g, q.max[1] + 5. * u], g, Hue::Text, 1, -1, "10");
                f.text([a + 0.35 * g, q.max[1] + 2. * u], 0.75 * g, Hue::Text, -1, -1, format!("{v:.0}"));
            }
        } else if log {
            // Less than two powers of ten: round values, wherever they fall.
            let (lo, hi) = (10f64.powf(x.0), 10f64.powf(x.1));
            for v in ticks(lo, hi, room.min(8.)).into_iter().filter(|v| *v > 0.) { let a = q.at(v.log10(), y.0)[0]; f.line(vec![[a, q.min[1]], [a, q.max[1]]], 0.8 * u, Hue::Grid); f.text([a, q.max[1] + 4. * u], g, Hue::Text, 0, -1, tick(v, hi)); }
        } else { for v in ticks(x.0, x.1, room) { let a = q.at(v, y.0)[0]; f.line(vec![[a, q.min[1]], [a, q.max[1]]], 0.8 * u, Hue::Grid); f.text([a, q.max[1] + 4. * u], g, Hue::Text, 0, -1, tick(v, x.1)); } }
        for v in ys { let a = q.at(x.0, v)[1]; f.line(vec![[q.min[0], a], [q.max[0], a]], 0.8 * u, Hue::Grid); f.text([q.min[0] - 5. * u, a], g, Hue::Text, 1, 0, tick(v, y.1)); }
        f.line(vec![[q.min[0], q.min[1]], [q.min[0], q.max[1]], [q.max[0], q.max[1]]], u, Hue::Axis);
        f.text([0.5 * (q.min[0] + q.max[0]), s.h - 1.5 * u], g, Hue::Text, 0, 1, names.0);
        f.marks.push(Mark::Text { at: [0.75 * g, 0.5 * (q.min[1] + q.max[1])], size: g, hue: Hue::Text, text: names.1.into(), h: 0, v: 0, up: true });
        q
    }
    pub fn at(&self, x: f64, y: f64) -> At { [self.min[0] + (self.max[0] - self.min[0]) * ((x - self.x.0) / (self.x.1 - self.x.0)) as f32, self.max[1] - (self.max[1] - self.min[1]) * ((y - self.y.0) / (self.y.1 - self.y.0)) as f32] }
}

/// One curve: its points as (x, [value, low, high]).
#[derive(Clone, Debug)]
pub struct Curve { pub name: String, pub hue: Hue, pub band: bool, pub dots: bool, pub at: Vec<(f64, [f64; 3])> }
#[derive(Clone, Debug, Default)]
pub struct Lines {
    pub x: String, pub y: String, pub curves: Vec<Curve>,
    /// Upright lines with a name.
    pub places: Vec<(f64, String)>,
    /// The best point, if one stands out, and what to say about it.
    pub best: Option<(Option<(f64, f64)>, String)>,
    /// Places along x where there is no answer, so that a gap is never mistaken for a smooth stretch.
    pub gaps: Vec<f64>,
    pub picked: Option<(f64, f64)>,
    pub from_zero: bool,
    /// Room along x even where no point lies yet.
    pub span: Option<(f64, f64)>,
}
pub fn lines(s: &Space, c: &Lines) -> (Figure, Plane) {
    let mut f = Figure::new(s);
    let u = s.u();
    let all = || c.curves.iter().flat_map(|q| &q.at);
    let (x0, x1) = all().map(|p| p.0).chain(c.gaps.iter().copied()).chain(c.span.into_iter().flat_map(|s| [s.0.min(s.1), s.0.max(s.1)])).fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v), b.max(v)));
    let (mut y0, mut y1) = all().flat_map(|p| p.1).filter(|v| v.is_finite()).fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v), b.max(v)));
    let room = (0.08 * (y1 - y0)).max(1e-3 * y1.abs()).max(1e-9);
    (y0, y1) = if c.from_zero { (y0.min(0.), y1 + room) } else { (y0 - room, y1 + room) };
    let named = c.curves.len() > 1;
    let head = if c.best.is_some() || named { 1.5 * s.font } else { 0. };
    let p = Plane::new(&mut f, s, (x0, x1.max(x0 + 1e-9)), (y0, y1), (&c.x, &c.y), 0., head);
    for (x, n) in &c.places { let a = p.at(*x, y0)[0]; f.marks.push(Mark::Line { at: vec![[a, p.min[1]], [a, p.max[1]]], w: u, hue: Hue::Axis, dash: true, fade: 1. }); f.text([a + 3. * u, p.min[1] + 2. * u], 0.9 * s.font, Hue::Quiet, -1, -1, n); }
    for q in c.curves.iter().rev() {
        if q.band { f.marks.push(Mark::Band { low: q.at.iter().map(|v| p.at(v.0, v.1[1])).collect(), high: q.at.iter().map(|v| p.at(v.0, v.1[2])).collect(), hue: q.hue, fade: 0.2 }); }
        let step = (q.at.len() / 800).max(1);
        f.line(q.at.iter().step_by(step).map(|v| p.at(v.0, v.1[0])).collect(), 1.7 * u, q.hue);
        if q.dots { for v in &q.at { f.marks.push(Mark::Dot { at: p.at(v.0, v.1[0]), r: 2.6 * u, hue: q.hue }); } }
    }
    for g in &c.gaps { let [a, b] = p.at(*g, y0); for d in [4., -4.] { f.line(vec![[a - 4. * u, b - (9. + d) * u], [a + 4. * u, b - (9. - d) * u]], 1.8 * u, Hue::Warn); } }
    if named { let mut a = p.min[0]; for q in &c.curves { f.line(vec![[a, 0.8 * s.font], [a + 14. * u, 0.8 * s.font]], 2. * u, q.hue); f.text([a + 18. * u, 0.8 * s.font], s.font, Hue::Text, -1, 0, &q.name); a += 18. * u + width(&q.name, s.font) + 22. * u; } }
    if let Some((at, t)) = &c.best {
        if let Some((x, y)) = at { f.marks.push(Mark::Ring { at: p.at(*x, *y), r: 5.5 * u, w: 1.4 * u, hue: Hue::Good }); }
        if !named { f.text([p.max[0], u], s.font, if at.is_some() { Hue::Good } else { Hue::Quiet }, 1, -1, cut(t, s.font, p.max[0] - p.min[0])); }
    }
    if let Some((x, y)) = c.picked { f.marks.push(Mark::Ring { at: p.at(x, y), r: 8. * u, w: 1.8 * u, hue: Hue::Pick }); }
    (f, p)
}

pub const FLAT: &str = "flat: no best value";
/// A map of a quantity over two inputs: tiles, lines of equal value and a color scale. Values by (index along x, index along y).
#[derive(Clone, Debug, Default)]
pub struct Tiles { pub x: String, pub y: String, pub name: String, pub unit: String, pub nx: Vec<f64>, pub ny: Vec<f64>, pub at: Vec<((usize, usize), f64)>, pub picked: Option<(usize, usize)>, /** Values closer than this cannot be told apart. */ pub close: f64 }
fn tint(x: f64) -> [u8; 3] { view::color(x as f32).map(|v| (v * 255.) as u8) }
pub fn map(s: &Space, c: &Tiles) -> (Figure, Plane) {
    let mut f = Figure::new(s);
    let (u, g) = (s.u(), s.font);
    let (lo, hi) = c.at.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v.1), b.max(v.1)));
    // Each point owns a tile; the axes reach half a step beyond the outer points.
    let half = |v: &[f64]| 0.5 * (v[v.len() - 1] - v[0]).abs().max(1e-9) / (v.len().max(2) - 1) as f64;
    let (hx, hy) = (half(&c.nx), half(&c.ny));
    let side = |v: &[f64], h: f64| { let (a, b) = (v[0], v[v.len() - 1]); (a.min(b) - h, a.max(b) + h) };
    let levels = ticks(lo, hi, 7.);
    let right = levels.iter().map(|l| width(&tick(*l, hi), g)).fold(0., f32::max) + 34. * u;
    let p = Plane::new(&mut f, s, side(&c.nx, hx), side(&c.ny, hy), (&c.x, &c.y), right, 1.5 * g);
    let hue = |q: f64| tint(0.08 + 0.9 * (q - lo) / (hi - lo).max(1e-12));
    let mut value = std::collections::HashMap::new();
    for ((i, j), q) in &c.at { value.insert((*i, *j), *q); let (a, b) = (p.at(c.nx[*i] - hx, c.ny[*j] + hy), p.at(c.nx[*i] + hx, c.ny[*j] - hy)); f.rect([a[0] - 0.2, a[1] - 0.2], [b[0] + 0.2, b[1] + 0.2], Hue::Rgb(hue(*q))); }
    // Lines of equal value, by marching over the squares between neighboring points; dark on bright tiles, bright on dark ones.
    for a in 0..c.nx.len() - 1 { for b in 0..c.ny.len() - 1 {
        let k = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(q, r)| value.get(&(a + q, b + r)).map(|z| (p.at(c.nx[a + q], c.ny[b + r]), *z)));
        let [Some(c0), Some(c1), Some(c2), Some(c3)] = k else { continue };
        for l in &levels {
            let cuts: Vec<At> = [(c0, c1), (c1, c2), (c2, c3), (c3, c0)].iter().filter(|(p, q)| (p.1 < *l) != (q.1 < *l)).map(|(p, q)| { let t = ((l - p.1) / (q.1 - p.1)) as f32; [p.0[0] + t * (q.0[0] - p.0[0]), p.0[1] + t * (q.0[1] - p.0[1])] }).collect();
            for w in cuts.chunks_exact(2) { f.marks.push(Mark::Line { at: w.to_vec(), w: 1.1 * u, hue: Hue::Rgb(if *l > 0.5 * (lo + hi) { [0; 3] } else { [255; 3] }), dash: false, fade: 0.55 }); }
        }
    } }
    let ties = c.at.iter().filter(|v| hi - v.1 <= c.close).count();
    if ties == c.at.len() { f.text([p.max[0], u], g, Hue::Quiet, 1, -1, FLAT); } else if let Some((k, v)) = c.at.iter().max_by(|a, b| a.1.total_cmp(&b.1)) {
        let q = p.at(c.nx[k.0], c.ny[k.1]);
        f.marks.push(Mark::Ring { at: q, r: 6.5 * u, w: 3.4 * u, hue: Hue::Rgb([20; 3]) });
        f.marks.push(Mark::Ring { at: q, r: 6.5 * u, w: 1.8 * u, hue: Hue::Rgb([110, 220, 150]) });
        f.text([p.max[0], u], g, Hue::Good, 1, -1, format!("highest {} {} at {}, {}{}", crate::case::four(*v), c.unit, plain(c.nx[k.0]), plain(c.ny[k.1]), match ties { 1 => String::new(), 2 => "; 1 other point is too close to call".into(), n => format!("; {} others are too close to call", n - 1) }));
    }
    if let Some((i, j)) = c.picked { let (a, b) = (p.at(c.nx[i] - hx, c.ny[j] + hy), p.at(c.nx[i] + hx, c.ny[j] - hy)); f.line(vec![a, [b[0], a[1]], b, [a[0], b[1]], a], 2. * u, Hue::Rgb([255; 3])); }
    let (a, b) = ([p.max[0] + 12. * u, p.min[1]], [p.max[0] + 25. * u, p.max[1]]);
    f.marks.push(Mark::Ramp { min: a, max: b, colors: (0..64).map(|k| hue(lo + (hi - lo) * (k as f64 + 0.5) / 64.)).collect(), up: true });
    for l in &levels { f.text([b[0] + 4. * u, b[1] - (b[1] - a[1]) * ((l - lo) / (hi - lo).max(1e-12)) as f32], g, Hue::Text, -1, 0, tick(*l, hi)); }
    f.text([p.min[0], u], g, Hue::Text, -1, -1, if c.unit.is_empty() { c.name.clone() } else { format!("{} ({})", c.name, c.unit) });
    (f, p)
}

/// One bar: its name, where it starts and ends, and its numbers in words.
#[derive(Clone, Debug)]
pub struct Bar { pub name: String, pub from: f64, pub to: f64, pub hue: Hue, pub text: String }
/// Height a chart of so many bars needs.
pub fn bars_high(font: f32, n: usize) -> f32 { n as f32 * 1.75 * font + 0.3 * font }
/// Bars from a common zero, or for `stairs` each hanging where the last one ended.
pub fn bars(s: &Space, rows: &[Bar], stairs: bool) -> Figure {
    let (g, u) = (s.font, s.u());
    let step = 1.75 * g;
    let mut f = Figure { w: s.w, h: bars_high(g, rows.len()), marks: vec![] };
    if rows.is_empty() { return f }
    let (mut lo, hi) = rows.iter().fold(if stairs { (f64::MAX, f64::MIN) } else { (0f64, 1e-9f64) }, |(a, b), r| (a.min(r.from).min(r.to), b.max(r.from).max(r.to)));
    // A staircase starts well above zero: its first bar is cut short to leave the steps room.
    if stairs { lo = rows.iter().skip(1).flat_map(|r| [r.from, r.to]).fold(rows[0].to, f64::min); lo -= 0.12 * (hi - lo).max(1e-6); }
    let names = rows.iter().map(|r| width(&r.name, g)).fold(0., f32::max).min(0.62 * s.w) + 0.8 * g;
    let tail = rows.iter().map(|r| width(&r.text, g)).fold(0., f32::max) + 0.8 * g;
    let (a, b) = (names, (s.w - tail).max(names + 20.));
    let x = |v: f64| a + (b - a) * ((v.max(lo) - lo) / (hi - lo).max(1e-30)) as f32;
    for (k, r) in rows.iter().enumerate() {
        let (top, mid) = (0.15 * g + k as f32 * step, 0.15 * g + (k as f32 + 0.5) * step);
        f.text([0., mid], g, if r.text.is_empty() { Hue::Quiet } else { Hue::Text }, -1, 0, cut(&r.name, g, names - 0.6 * g));
        if !stairs { f.line(vec![[x(0.), top], [x(0.), top + step]], 0.8 * u, Hue::Axis); }
        let (p, q) = (x(r.from.min(r.to)), x(r.from.max(r.to)));
        // A bar of nothing is a heading.
        if r.text.is_empty() { continue }
        f.rect([p, top + 0.3 * g], [q.max(p + 1.5 * u), top + step - 0.3 * g], r.hue);
        if stairs && k + 1 < rows.len() { f.line(vec![[x(r.to), mid], [x(r.to), mid + step]], 0.8 * u, Hue::Axis); }
        f.text([b + 0.8 * g, mid], g, Hue::Text, -1, 0, &r.text);
    }
    f
}

/// Several figures under each other, each with its heading.
pub fn stack(s: &Space, parts: Vec<(String, Figure)>) -> Figure {
    let mut f = Figure { w: s.w, h: 0., marks: vec![] };
    for (name, p) in parts {
        if f.h > 0. { f.h += 0.9 * s.font; }
        if !name.is_empty() { let y = f.h; f.text([0., y], 1.08 * s.font, Hue::Text, -1, -1, name); f.h += 1.7 * s.font; }
        let y = f.h;
        let down = |q: &mut At| q[1] += y;
        for mut m in p.marks {
            match &mut m {
                Mark::Line { at, .. } | Mark::Shape { at, .. } => at.iter_mut().for_each(down),
                Mark::Band { low, high, .. } => low.iter_mut().chain(high).for_each(down),
                Mark::Box { min, max, .. } | Mark::Ramp { min, max, .. } | Mark::Picture { min, max, .. } => { down(min); down(max) }
                Mark::Dot { at, .. } | Mark::Ring { at, .. } | Mark::Text { at, .. } => down(at),
            }
            f.marks.push(m);
        }
        f.h += p.h;
    }
    f
}

/// The color scale of what is shown: its ends as drawn, its marks, and its name. None for the picture of shocks.
fn scale(f: &Frame, key: &str) -> Option<(f32, f32, Vec<(f64, String)>, String)> {
    let l = f.layer(key)?;
    let (lo, hi) = f.range(key);
    let marks = ticks(lo as f64, hi as f64, 6.).into_iter().map(|v| (v, if l.log { plain(10f64.powf(v)) } else { plain(v) })).collect();
    Some((lo, hi, marks, l.title()))
}
/// The flow inside, flat, with axes in millimeters and its color scale. `seen`: the part on show (z from, z to, r from, r to) in meters;
/// `dots`: picture points per point of the page.
pub fn flow(s: &Space, f: &Frame, key: &str, seen: Option<[f64; 4]>, dots: f32) -> Figure {
    let n = &f.net;
    let t = view::thickness(n);
    let (a, b) = n.ends();
    let [z0, z1, r0, r1] = seen.unwrap_or([a - 1.6 * t, b + 0.8 * t, -n.top() - 1.8 * t, n.top() + 1.8 * t]);
    let (g, u) = (s.font, s.u());
    let bar = scale(f, key);
    let right = bar.as_ref().map_or(0., |b| 27. * u + b.2.iter().map(|m| width(&m.1, g)).fold(0., f32::max) + 1.9 * g);
    // Engines of some meters are drawn in meters.
    let (big, names) = if z1 - z0 > 3. { (1., ("Distance along the axis (m)".to_string(), "Distance from the axis (m)")) } else { (1e3, (format!("Distance {} (mm)", if n.solid[1].is_empty() || !n.solid[1].contains(&true) { "along the axis" } else { "from the throat" }), "Distance from the axis (mm)")) };
    let names = (names.0.as_str(), names.1);
    let (x, y) = ((z0 * big, z1 * big), (r0 * big, r1 * big));
    // Equal scales both ways. The room for the numbers beside the axis depends on the height, so the height is found in two steps.
    let mut high = 0.5 * s.w;
    let (mut out, mut p);
    let mut turn = 0;
    loop {
        let room = Space { h: high, ..*s };
        out = Figure::new(&room);
        p = Plane::new(&mut out, &room, x, y, names, right, 0.);
        let want = high - (p.max[1] - p.min[1]) + (p.max[0] - p.min[0]) * ((r1 - r0) / (z1 - z0)) as f32;
        turn += 1;
        if (want - high).abs() < 0.3 || turn > 5 { break }
        high = want;
    }
    let at = |q: [f64; 2]| p.at(q[0] * big, q[1] * big);
    let (w, h) = (((p.max[0] - p.min[0]) * dots).round().max(2.) as usize, ((p.max[1] - p.min[1]) * dots).round().max(2.) as usize);
    out.marks.push(Mark::Picture { min: p.min, max: p.max, pic: Arc::new(view::raster(f, key, [z0, z1, r0, r1], w, h)) });
    // Field lines and tracks of particles, broken where they leave the picture.
    for l in f.lines.iter() { for side in [1., -1.] {
        let mut run: Vec<At> = vec![];
        for q in l.at.iter().map(|q| [q[0], q[1] * side]).chain([[f64::NAN; 2]]) {
            if q[0] >= z0 && q[0] <= z1 && q[1] >= r0 && q[1] <= r1 { run.push(at(q)); } else { if run.len() > 1 { let (w, hue) = view::ink(l.kind); out.marks.push(Mark::Line { at: std::mem::take(&mut run), w: w * u, hue, dash: l.kind == PathKind::Edge, fade: 0.8 }); } run.clear(); }
        }
    } }
    for c in &n.coils { for side in [1., -1.] {
        let v = [[-1., -1.], [1., -1.], [1., 1.], [-1., 1.]].map(|e| [c[0] + 0.5 * e[0] * c[2], side * (c[1] + 0.5 * e[1] * c[3])]).to_vec();
        let v: Vec<At> = clip(v, [z0, z1, r0, r1]).into_iter().map(at).collect();
        if v.len() > 2 { out.marks.push(Mark::Shape { at: v, hue: Hue::Rgb(view::COPPER) }); }
    } }
    for side in [1., -1.] { for v in view::metal(n) {
        let v: Vec<At> = clip(v.iter().map(|q| [q[0], q[1] * side]).collect(), [z0, z1, r0, r1]).into_iter().map(at).collect();
        if v.len() > 2 { out.marks.push(Mark::Shape { at: v, hue: Hue::Metal }); }
    } }
    if let Some((lo, hi, marks, name)) = bar {
        let (a, b) = ([p.max[0] + 10. * u, p.min[1]], [p.max[0] + 21. * u, p.max[1]]);
        out.marks.push(Mark::Ramp { min: a, max: b, colors: (0..64).map(|k| tint((k as f64 + 0.5) / 64.)).collect(), up: true });
        for (v, t) in &marks { let y = b[1] - (b[1] - a[1]) * ((v - lo as f64) / (hi - lo).max(1e-12) as f64) as f32; out.line(vec![[b[0], y], [b[0] + 3. * u, y]], 0.8 * u, Hue::Axis); out.text([b[0] + 5. * u, y], g, Hue::Text, -1, 0, t); }
        out.marks.push(Mark::Text { at: [s.w - 0.75 * g, 0.5 * (a[1] + b[1])], size: g, hue: Hue::Text, text: name, h: 0, v: 0, up: true });
    }
    out
}
/// The picture of the cut-open engine as the window drew it, with its color scale.
pub fn slice(s: &Space, pic: Arc<Raster>, f: &Frame, key: &str) -> Figure {
    let (g, u) = (s.font, s.u());
    let h = s.w * pic.h as f32 / pic.w as f32;
    let bar = scale(f, key);
    let mut out = Figure { w: s.w, h: h + if bar.is_some() { 4.4 * g } else { 0. }, marks: vec![Mark::Picture { min: [0., 0.], max: [s.w, h], pic }] };
    if let Some((lo, hi, marks, name)) = bar {
        let (a, b, y) = (0.2 * s.w, 0.8 * s.w, h + 1.9 * g);
        out.marks.push(Mark::Ramp { min: [a, y], max: [b, y + 0.75 * g], colors: (0..64).map(|k| tint((k as f64 + 0.5) / 64.)).collect(), up: false });
        out.text([0.5 * s.w, y - 3. * u], g, Hue::Text, 0, 1, name);
        for (v, t) in &marks { let x = a + (b - a) * ((v - lo as f64) / (hi - lo).max(1e-12) as f64) as f32; out.line(vec![[x, y + 0.75 * g], [x, y + 0.75 * g + 3. * u]], 0.8 * u, Hue::Axis); out.text([x, y + 0.75 * g + 4. * u], g, Hue::Text, 0, -1, t); }
    }
    out
}
/// A polygon cut to a window, side by side (Sutherland and Hodgman).
fn clip(mut v: Vec<[f64; 2]>, [z0, z1, r0, r1]: [f64; 4]) -> Vec<[f64; 2]> {
    for (k, lim, sign) in [(0, z0, 1.), (0, z1, -1.), (1, r0, 1.), (1, r1, -1.)] {
        let inside = |q: &[f64; 2]| sign * (q[k] - lim) >= 0.;
        let mut out = vec![];
        for i in 0..v.len() {
            let (a, b) = (v[i], v[(i + 1) % v.len()]);
            if inside(&a) { out.push(a); }
            if inside(&a) != inside(&b) { let t = (lim - a[k]) / (b[k] - a[k]); out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]); }
        }
        v = out;
    }
    v
}
