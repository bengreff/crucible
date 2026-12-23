//! Figures as files: SVG and PDF with real text and lines, PNG for everything else. Each carries the engine and the settings behind it,
//! so that a figure dropped on the window brings its engine back.
use crate::figure::{width, Figure, Hue, Mark, Raster, Space};
use base64::{engine::general_purpose::STANDARD as B64, Engine as _};
use serde::{Deserialize, Serialize};
use std::{collections::HashMap, fmt::Write, path::Path, sync::{Arc, OnceLock}};
use usvg::fontdb;

#[derive(Clone, Copy, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub enum Kind { Pdf, Svg, Png }
impl Kind {
    pub const ALL: [Kind; 3] = [Kind::Pdf, Kind::Svg, Kind::Png];
    pub fn ending(self) -> &'static str { match self { Kind::Pdf => "pdf", Kind::Svg => "svg", Kind::Png => "png" } }
}
/// How a figure is put on paper.
#[derive(Clone, Copy, PartialEq, Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct Paper { pub kind: Kind, /** Width [mm] and size of the writing [points]. */ pub mm: f32, pub font: f32, pub dark: bool, /** Print the engine and the settings under the figure. */ pub caption: bool }
impl Default for Paper { fn default() -> Self { Self { kind: Kind::Pdf, mm: 160., font: 9., dark: false, caption: false } } }
impl Paper {
    /// Room for a figure whose height is this share of its width.
    pub fn space(&self, high: f32) -> Space { let w = self.mm * 72. / 25.4; Space { w, h: w * high, font: self.font } }
    /// Picture points per point of the page: 450 to the inch.
    pub fn dots(&self) -> f32 { 450. / 72. }
}
/// What a figure is of: the run's name, everything behind it in words, the version, and the engine itself.
#[derive(Clone, Debug, Default)]
pub struct Tag { pub name: String, pub settings: String, pub version: String, pub engine: String }
const MARK: &str = "crucible-engine:";
impl Tag {
    fn sealed(&self) -> String { if self.engine.is_empty() { return String::new() } format!("{MARK}{};", B64.encode(&self.engine)) }
    fn words(&self) -> String { format!("{}. Made with {} on {}.", self.settings.trim_end_matches('.'), self.version, today()) }
}
pub fn version() -> String { format!("crucible {} ({})", env!("CARGO_PKG_VERSION"), env!("CRUCIBLE_COMMIT")) }
fn today() -> String { std::process::Command::new("date").arg("+%Y-%m-%d").output().map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string()).unwrap_or_default() }
/// The engine a figure's file carries, whichever of the three kinds it is.
pub fn engine_in(file: &[u8]) -> Option<String> {
    let at = file.windows(MARK.len()).position(|w| w == MARK.as_bytes())? + MARK.len();
    // A PDF may break a long text over lines with a backslash.
    let code: Vec<u8> = file[at..].iter().copied().take_while(|c| *c != b';').filter(|c| c.is_ascii_alphanumeric() || b"+/=".contains(c)).collect();
    String::from_utf8(B64.decode(code).ok()?).ok()
}

/// Write a figure to a file of the kind its name ends in.
pub fn write(file: &Path, f: &Figure, p: &Paper, tag: &Tag) -> Result<(), String> {
    let kind = Kind::ALL.into_iter().find(|k| file.extension().is_some_and(|e| e.eq_ignore_ascii_case(k.ending()))).ok_or("a figure's name must end in .pdf, .svg or .png")?;
    std::fs::write(file, bytes(kind, f, p, tag)?).map_err(|e| format!("{} could not be written: {e}", file.display()))
}
pub fn bytes(kind: Kind, f: &Figure, p: &Paper, tag: &Tag) -> Result<Vec<u8>, String> {
    let text = svg(f, p, tag);
    if kind == Kind::Svg { return Ok(text.into_bytes()) }
    let tree = usvg::Tree::from_str(&text, &usvg::Options { fontdb: fonts(), ..Default::default() }).map_err(|e| e.to_string())?;
    let size = tree.size();
    match kind {
        Kind::Pdf => pdf(&tree, size.width() * 0.75, size.height() * 0.75, tag),
        _ => {
            let k = p.dots() * 0.75;
            let mut map = resvg::tiny_skia::Pixmap::new((size.width() * k).round() as u32, (size.height() * k).round() as u32).ok_or("the figure is too large")?;
            resvg::render(&tree, resvg::tiny_skia::Transform::from_scale(k, k), &mut map.as_mut());
            let rgba = Raster { w: map.width() as usize, h: map.height() as usize, rgba: map.pixels().iter().flat_map(|q| { let c = q.demultiply(); [c.red(), c.green(), c.blue(), c.alpha()] }).collect() };
            png(&rgba, Some((p.dots() * 72., tag)))
        }
    }
}
fn fonts() -> Arc<fontdb::Database> {
    static DB: OnceLock<Arc<fontdb::Database>> = OnceLock::new();
    DB.get_or_init(|| { let mut d = fontdb::Database::new(); d.load_system_fonts(); d.set_sans_serif_family("Helvetica"); Arc::new(d) }).clone()
}
fn png(r: &Raster, more: Option<(f32, &Tag)>) -> Result<Vec<u8>, String> {
    let mut out = vec![];
    let mut e = png::Encoder::new(&mut out, r.w as u32, r.h as u32);
    e.set_color(png::ColorType::Rgba);
    e.set_depth(png::BitDepth::Eight);
    if let Some((dpi, tag)) = more {
        let m = (dpi / 0.0254).round() as u32;
        e.set_pixel_dims(Some(png::PixelDimensions { xppu: m, yppu: m, unit: png::Unit::Meter }));
        for (k, v) in [("Title", tag.name.clone()), ("Description", tag.words()), ("Software", tag.version.clone()), ("Source", tag.sealed())] { e.add_itxt_chunk(k.into(), v).map_err(|e| e.to_string())?; }
    }
    let mut w = e.write_header().map_err(|e| e.to_string())?;
    w.write_image_data(&r.rgba).map_err(|e| e.to_string())?;
    w.finish().map_err(|e| e.to_string())?;
    Ok(out)
}
fn pdf(tree: &usvg::Tree, w: f32, h: f32, tag: &Tag) -> Result<Vec<u8>, String> {
    use pdf_writer::{Content, Finish, Name, Pdf, Rect, Ref, TextStr};
    let (chunk, svg) = svg2pdf::to_chunk(tree, svg2pdf::ConversionOptions::default()).map_err(|e| e.to_string())?;
    let mut next = Ref::new(1);
    let [catalog, pages, page, content, info] = std::array::from_fn(|_| next.bump());
    let mut map = HashMap::new();
    let chunk = chunk.renumber(|old| *map.entry(old).or_insert_with(|| next.bump()));
    let mut out = Pdf::new();
    out.catalog(catalog).pages(pages);
    out.pages(pages).kids([page]).count(1);
    let mut one = out.page(page);
    one.media_box(Rect::new(0., 0., w, h)).parent(pages).contents(content);
    one.resources().x_objects().pair(Name(b"F"), map[&svg]);
    one.finish();
    let mut c = Content::new();
    c.transform([w, 0., 0., h, 0., 0.]).x_object(Name(b"F"));
    out.stream(content, &c.finish());
    out.document_info(info).title(TextStr(&tag.name)).subject(TextStr(&tag.words())).keywords(TextStr(&tag.sealed())).creator(TextStr(&tag.version));
    out.extend(&chunk);
    Ok(out.finish())
}

fn safe(t: &str) -> String { t.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;") }
fn wrap(t: &str, size: f32, room: f32) -> Vec<String> {
    let mut out = vec![String::new()];
    for w in t.split_whitespace() {
        let l = out.last_mut().unwrap();
        if !l.is_empty() && width(l, size) + width(w, size) + 0.4 * size > room { out.push(w.into()); } else { if !l.is_empty() { l.push(' '); } l.push_str(w); }
    }
    out
}
pub fn svg(f: &Figure, p: &Paper, tag: &Tag) -> String {
    let ink = |h: Hue| { let c = h.rgb(!p.dark); format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2]) };
    let pad = 4.;
    let small = 0.85 * p.font;
    let under = if p.caption { wrap(&format!("{}. {}", tag.name, tag.words()), small, f.w) } else { vec![] };
    let (w, h) = (f.w + 2. * pad, f.h + 2. * pad + if under.is_empty() { 0. } else { 0.6 * p.font + 1.3 * small * under.len() as f32 });
    let mut o = String::new();
    let _ = write!(o, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w:.2}pt\" height=\"{h:.2}pt\" viewBox=\"0 0 {w:.2} {h:.2}\">\n<title>{}</title>\n<desc>{}</desc>\n<metadata>{}</metadata>\n<rect width=\"{w:.2}\" height=\"{h:.2}\" fill=\"{}\"/>\n<g transform=\"translate({pad} {pad})\" font-family=\"Helvetica, Arial, sans-serif\">\n", safe(&tag.name), safe(&tag.words()), tag.sealed(), if p.dark { "#181818" } else { "#ffffff" });
    let path = |v: &[[f32; 2]]| v.iter().map(|q| format!("{:.2},{:.2}", q[0], q[1])).collect::<Vec<_>>().join(" ");
    let word = |o: &mut String, at: [f32; 2], size: f32, hue: Hue, h: i8, v: i8, up: bool, t: &str| {
        // Helvetica's capitals are 0.72 of its size high.
        let down = match v { -1 => 0.76, 0 => 0.34, _ => -0.06 } * size;
        let place = if up { format!("transform=\"translate({:.2} {:.2}) rotate(-90)\"", at[0] + down, at[1]) } else { format!("x=\"{:.2}\" y=\"{:.2}\"", at[0], at[1] + down) };
        let _ = writeln!(o, "<text {place} font-size=\"{size:.2}\" fill=\"{}\" text-anchor=\"{}\">{}</text>", ink(hue), ["start", "middle", "end"][(h + 1) as usize], safe(t));
    };
    let mut ramps = 0;
    for m in &f.marks {
        let _ = match m {
            Mark::Line { at, w, hue, dash, fade } => writeln!(o, "<polyline points=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{w:.2}\" stroke-linejoin=\"round\"{}{}/>", path(at), ink(*hue), if *dash { " stroke-dasharray=\"3 2.4\"" } else { "" }, if *fade < 1. { format!(" stroke-opacity=\"{fade}\"") } else { String::new() }),
            Mark::Band { low, high, hue, fade } => writeln!(o, "<polygon points=\"{} {}\" fill=\"{}\" fill-opacity=\"{fade}\"/>", path(low), path(&high.iter().rev().copied().collect::<Vec<_>>()), ink(*hue)),
            Mark::Shape { at, hue } => writeln!(o, "<polygon points=\"{}\" fill=\"{}\"/>", path(at), ink(*hue)),
            Mark::Box { min, max, hue } => writeln!(o, "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{}\"/>", min[0], min[1], max[0] - min[0], max[1] - min[1], ink(*hue)),
            Mark::Dot { at, r, hue } => writeln!(o, "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"{r:.2}\" fill=\"{}\"/>", at[0], at[1], ink(*hue)),
            Mark::Ring { at, r, w, hue } => writeln!(o, "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"{r:.2}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{w:.2}\"/>", at[0], at[1], ink(*hue)),
            Mark::Text { at, size, hue, text, h, v, up } => { word(&mut o, *at, *size, *hue, *h, *v, *up, text); Ok(()) }
            Mark::Ramp { min, max, colors, up } => {
                ramps += 1;
                let n = (colors.len() - 1) as f32;
                let stops: String = colors.iter().enumerate().map(|(k, c)| format!("<stop offset=\"{:.4}\" stop-color=\"#{:02x}{:02x}{:02x}\"/>", k as f32 / n, c[0], c[1], c[2])).collect();
                writeln!(o, "<linearGradient id=\"ramp{ramps}\" {}>{stops}</linearGradient><rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"url(#ramp{ramps})\"/>", if *up { "x1=\"0\" y1=\"1\" x2=\"0\" y2=\"0\"" } else { "x1=\"0\" y1=\"0\" x2=\"1\" y2=\"0\"" }, min[0], min[1], max[0] - min[0], max[1] - min[1])
            }
            Mark::Picture { min, max, pic } => writeln!(o, "<image x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" preserveAspectRatio=\"none\" href=\"data:image/png;base64,{}\"/>", min[0], min[1], max[0] - min[0], max[1] - min[1], B64.encode(png(pic, None).unwrap_or_default())),
        };
    }
    for (k, t) in under.iter().enumerate() { word(&mut o, [0., f.h + 0.6 * p.font + 1.3 * small * k as f32], small, Hue::Quiet, -1, -1, false, t); }
    o += "</g>\n</svg>\n";
    o
}

/// A figure ready to be written, and the name to suggest for its file.
pub struct Job { pub name: String, pub figure: Figure, pub paper: Paper, pub tag: Tag }
impl Job {
    pub fn write(&self, f: &Path) -> Result<(), String> { let f = if f.extension().is_some_and(|e| Kind::ALL.iter().any(|k| e.eq_ignore_ascii_case(k.ending()))) { f.to_path_buf() } else { f.with_extension(self.paper.kind.ending()) }; write(&f, &self.figure, &self.paper, &self.tag) }
}
