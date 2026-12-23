//! For someone who has never seen the program: a finished example to look at, others to start from, and one page on how to read them.
use crate::{bar::Do, lab::*, panels::{capital, DIM}};
use bevy_egui::egui::{self, RichText};
use crucible::{assess::Assessment, case::{Case, Family}, ledger::Stage};

/// Engines to start from.
pub const EXAMPLES: [(&str, &str); 5] = [
    ("Hydrogen and oxygen upper stage", include_str!("../../../engines/hydrogen-oxygen.json")), ("Aerospike", include_str!("../../../engines/aerospike.json")), ("Nuclear thermal rocket", include_str!("../../../engines/nuclear-thermal.json")),
    ("Magnetic nozzle", include_str!("../../../engines/magnetic-nozzle.json")), ("Antimatter, beamed core", include_str!("../../../engines/beamed-core.json")),
];
/// What a first start shows: the gas family's example with its band, worked out beforehand (`crucible new gas`, then `crucible run`), so that
/// there is something finished to look at while the program works it out again.
pub fn first() -> Assessment { serde_json::from_str(include_str!("../first.json")).expect("the first example is in order") }

pub fn examples(ui: &mut egui::Ui, lab: &mut Lab) {
    for (name, text) in EXAMPLES { if ui.button(name).clicked() { match Case::read(text) { Ok(c) => lab.put_on(c, Default::default()), Err(e) => lab.complain(e) } ui.close(); } }
}
/// A strip over the picture on the first start, until it is closed.
pub fn welcome(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.add_space(4.);
    ui.label("This is a finished example. Change anything on the left, and the picture and the numbers on the right follow.");
    ui.horizontal(|ui| {
        if ui.button("What the numbers mean").clicked() { lab.guide = true; }
        ui.menu_button("Other examples", |ui| examples(ui, lab));
        if ui.button("Open a file...").clicked() { crate::bar::act(lab, Do::Open); }
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| if ui.button("Close").on_hover_text("All of this stays under File and Help").clicked() { lab.welcome = false; });
    });
    ui.add_space(4.);
}

fn stage(s: Stage) -> &'static str {
    match s {
        Stage::Release => "Energy is set free: by burning, in a reactor, or as matter and antimatter annihilate. Lost here: fuel that does not mix or burn, and particles that fly off without pushing anything.",
        Stage::Convert => "It goes into the exhaust: hot gas, plasma or fast particles. Lost here: what stays locked in broken molecules and ions or in the mass of fast particles, and what goes into the walls.",
        Stage::Expand => "A wall or a magnetic field turns it into straight motion. Lost here: heat still in the exhaust, sideways motion, uneven speed, and friction.",
        Stage::Detach => "The exhaust leaves for good. A gas simply leaves the nozzle. A plasma has to let go of the magnetic field, and what it does not let go of pulls back.",
    }
}
/// How to read what the window shows, on one page.
pub fn page(ctx: &egui::Context, lab: &mut Lab) {
    let mut open = lab.guide;
    let room = ctx.viewport_rect();
    let high = (room.height() - 130.).min(760.);
    egui::Window::new("What the numbers mean").open(&mut open).collapsible(false).resizable(false).default_pos([0.5 * (room.width() - 650.), 45.]).show(ctx, |ui| egui::ScrollArea::vertical().max_height(high).min_scrolled_height(high).show(ui, |ui| {
        ui.set_width(620.);
        ui.spacing_mut().item_spacing.y = 5.;
        let head = |ui: &mut egui::Ui, t: &str| { ui.add_space(6.); ui.label(RichText::new(t).size(16.).strong()); };
        head(ui, "The numbers");
        ui.label("Specific impulse is the main one. It is the number of seconds for which an engine can push as hard as its propellant weighs on the ground, before that propellant is used up. More seconds means less propellant for the same push. In air the engine pushes less, because the air pushes back on its exit.");
        ui.label("Efficiency is the share of the energy set free that ends up in the jet as straight, even motion.");
        ui.label("After every change a quick look comes first, on a coarse grid. When you stop for a moment, a finer answer with its band takes its place. Point at the name of a number to read what it is.");
        head(ui, "The band");
        ui.label("The smaller pair of numbers beside a result is its error band. The program solves the engine again and again, each time with one uncertain thing moved to an end of its range: how well the propellants mix, the friction, the chemistry, the grid, and every input you gave a range with the ± button. The band is all of those shifts added up, as if everything went wrong at once.");
        ui.label("It is not a chance of so many percent, and it knows nothing of causes that nobody put in.");
        ui.label("Two engines can be compared better than either is known, because what is uncertain in both mostly cancels. Pin one, change it, and read the difference. \"Too close to call\" means that the difference could go either way.");
        head(ui, "How far to trust them");
        for f in Family::ALL { let l = f.level(); ui.label(RichText::new(f.name()).strong()); ui.label(format!("{}. {}.", capital(l.name()), l.meaning())); }
        ui.label("Notes come in three kinds. Problems: a number is wrong or missing. Outside what was tested: the answer may be right, but nobody has checked it there. Good to know: everything else.");
        head(ui, "Where the energy goes");
        ui.label("Every engine is counted in the same four stages, so that very different ones can be set side by side. Each stage passes on a share of what it is given, and the four shares multiplied together give the efficiency.");
        for s in Stage::ALL { ui.horizontal_top(|ui| { ui.add_sized([70., 18.], egui::Label::new(RichText::new(s.name()).strong()).halign(egui::Align::Min)); ui.vertical(|ui| ui.label(stage(s))); }); }
        ui.label("The bars are shares of all the energy set free. The pressure left at the exit still pushes a little; it is counted as a credit, which is why one bar points the other way.");
        head(ui, "The picture");
        ui.label("The steady flow appears at once. For engines with a wall and burned or heated gas, the graphics chip then works out a finer picture, which also shows shocks and flow that tears off the wall. The line at the bottom says which of the two you see. Point into the picture to read a value.");
        ui.add_space(6.);
        ui.colored_label(DIM, "This page is always under Help. The keys are there too.");
    }));
    lab.guide = open;
}
