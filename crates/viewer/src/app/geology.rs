//! The Geology tab: what the plates are doing, deep time, and the tools that
//! let the player push them around.

use super::*;

use dirtbox_geology::{Event, EventKind};
use dirtbox_sim::WorldState;

/// Speeds offered for plates, as multiples of the geologic clock.
const FASTEST_PLATES: f64 = 10_000.0;
/// Events listed.
const EVENTS_SHOWN: usize = 12;

/// Settings of the deep-time controls and tools.
pub(super) struct GeologyControls {
    jump: f64,
    /// Compass bearing for nudges and splits, degrees.
    bearing: f64,
    /// How long nudges, splits and hotspots last, Myr.
    lasting: f64,
    hotspot: f64,
    /// Lava of a flood basalt, millions of km³.
    lava: f64,
    /// Magma of a supervolcano, km³.
    magma: f64,
    show_quakes: bool,
}

impl Default for GeologyControls {
    fn default() -> Self {
        Self {
            jump: 20.0,
            bearing: 90.0,
            lasting: 20.0,
            hotspot: 1.0,
            lava: 2.0,
            magma: 3_000.0,
            show_quakes: false,
        }
    }
}

/// Something the player asked for that needs the whole app.
enum Ask {
    Jump(f64),
    Show(CellId),
}

impl DirtboxApp {
    pub(super) fn geology_tab(&mut self, ui: &mut egui::Ui) {
        let mut ask = None;
        let Some(l) = &mut self.loaded else {
            ui.label("No world yet.");
            return;
        };
        if l.world.state().geology.is_none() {
            ui.label("This world's landscape came from random noise, and nothing under it moves.");
            ui.add_space(4.0);
            if ui
                .button("Start plate tectonics")
                .on_hover_text("Cuts the crust into plates and lets them move from now on.")
                .clicked()
            {
                l.world.start_geology();
                l.colours_dirty = true;
            }
            return;
        }

        plates_now(ui, l.world.state());
        ui.add_space(8.0);

        section(ui, "Deep time");
        let g = &mut self.geology;
        ui.add(
            egui::Slider::new(&mut g.jump, 1.0..=500.0)
                .logarithmic(true)
                .text("jump")
                .suffix(" Myr"),
        );
        if ui
            .button(format!("Jump ahead {:.0} million years", g.jump))
            .on_hover_text(
                "Moves plates, raises and wears down mountains, and lets the climate settle again. \
                 Living things stay as they are.",
            )
            .clicked()
        {
            ask = Some(Ask::Jump(g.jump));
        }
        let mut speed = l.world.state().tectonic_speed();
        if ui
            .add(
                egui::Slider::new(&mut speed, 1.0..=FASTEST_PLATES)
                    .logarithmic(true)
                    .text("plate speed")
                    .suffix("×"),
            )
            .on_hover_text(
                "Lets plates move faster than the rest of the geologic clock, so you can watch them \
                 drift. Life and the air keep their own pace.",
            )
            .changed()
        {
            l.world.set_tectonic_speed(speed);
        }
        let state = l.world.state();
        let myr_per_year = state.time_model().geologic_acceleration * speed / 1e6;
        note(
            ui,
            format!(
                "Plates move {} per planet year.",
                if myr_per_year >= 1.0 {
                    format!("{myr_per_year:.0} million years")
                } else {
                    format!("{} years", overlay::group((myr_per_year * 1e6) as f32))
                }
            ),
        );
        let params = &mut l.world.state_mut().climate.params;
        ui.checkbox(&mut params.carbon_cycle, "Carbon–silicate cycle")
            .on_hover_text(
                "Volcanoes add CO₂; rain and warmth weather fresh rock and remove it. Over geological \
                 time this acts as a thermostat. Off by default because it changes the atmosphere you set.",
            );
        ui.add_space(8.0);

        section(ui, "Inner heat");
        inner_heat(ui, l, &mut self.error);
        ui.add_space(8.0);

        section(ui, "Tools");
        match self.selected {
            Some(cell) => tools(ui, l, g, cell, &mut self.notice),
            None => note(
                ui,
                "Click a cell on the globe to choose where the tools act.".into(),
            ),
        }
        ui.add_space(8.0);

        section(ui, "What happened");
        ui.checkbox(&mut g.show_quakes, "Show earthquakes");
        let geology = l.world.state().geology.as_ref().unwrap();
        let mut any = false;
        for e in geology
            .events
            .iter()
            .rev()
            .filter(|e| g.show_quakes || e.kind != EventKind::Earthquake)
            .take(EVENTS_SHOWN)
        {
            any = true;
            if event_line(ui, e, geology.time) {
                ask = Some(Ask::Show(e.cell));
            }
        }
        if !any {
            note(ui, "Nothing yet. Plates take their time.".into());
        }

        match ask {
            Some(Ask::Jump(myr)) if self.pending.is_none() => {
                let world = self.loaded.take().expect("checked above").world;
                self.fast_forward = None;
                self.pending = Some(PendingWorld::jump(world, myr, ui.ctx().clone()));
            }
            Some(Ask::Show(cell)) => {
                self.selected = Some(cell);
                if let Some(l) = &self.loaded {
                    let p = l.world.state().grid.position(cell);
                    self.camera
                        .look_at(p.longitude() as f32, p.latitude() as f32);
                }
            }
            _ => {}
        }
    }
}

fn plates_now(ui: &mut egui::Ui, state: &WorldState) {
    let g = state.geology.as_ref().unwrap();
    let s = &g.stats;
    section(ui, "Plates now");
    ui.label(if s.mean_speed > 1e-3 {
        "Plates move, sink and form anew."
    } else {
        "Stagnant lid: the crust is one still shell, or nearly so."
    });
    egui::Grid::new("plates")
        .num_columns(2)
        .spacing([12.0, 2.0])
        .show(ui, |ui| {
            row(ui, "Geologic time", format!("{:.1} Myr", g.time));
            row(ui, "Plates", s.plates.to_string());
            row(
                ui,
                "Mean speed",
                format!("{:.1} cm a year", s.mean_speed * 100.0),
            );
            row(
                ui,
                "New ocean floor",
                format!("{:.1} km² a year", s.spreading / 1e6),
            );
            row(
                ui,
                "Mean age of ocean floor",
                format!("{:.0} Myr", s.ocean_age),
            );
            row(
                ui,
                "Continental crust",
                format!("{:.0}% of surface", s.continental_area * 100.0),
            );
            row(
                ui,
                "Highest, deepest",
                format!(
                    "{} m, {} m",
                    overlay::group(s.highest as f32),
                    overlay::group(s.lowest as f32)
                ),
            );
            row(ui, "Volcanic CO₂", format!("{:.2}× Earth's", s.activity));
            let uptake = state
                .climate
                .weathering(&state.grid, &state.terrain, state.planet());
            row(ui, "CO₂ taken up by rock", format!("{uptake:.2}× Earth's"));
            row(
                ui,
                "Mantle",
                format!("{:.0} °C", g.mantle.temperature - 273.15),
            );
            row(
                ui,
                "Heat from inside",
                format!("{:.0} mW/m²", g.mantle.heat_flow * 1e3),
            );
        });
}

/// Mantle vigour, radioactivity and age: what drives it all.
fn inner_heat(ui: &mut egui::Ui, l: &mut Loaded, error: &mut Option<String>) {
    let mut planet = l.world.state().planet().clone();
    let i = &mut planet.interior;
    let mut changed = ui
        .add(
            egui::Slider::new(&mut i.vigour, 0.1..=10.0)
                .logarithmic(true)
                .text("mantle vigour")
                .suffix("×"),
        )
        .on_hover_text(
            "How easily the mantle flows. Faster flow means faster plates and more volcanoes.",
        )
        .changed();
    for (value, range, text, suffix, help) in [
        (
            &mut i.radiogenic,
            0.0..=5.0,
            "radioactivity",
            "×",
            "Uranium, thorium and potassium in the rock, relative to Earth.",
        ),
        (
            &mut i.age,
            0.1..=12.0,
            "age",
            " Gyr",
            "Older planets have lost more of the heat they were born with.",
        ),
    ] {
        changed |= ui
            .add(egui::Slider::new(value, range).text(text).suffix(suffix))
            .on_hover_text(help)
            .changed();
    }
    let mut fixed = i.activity_override.is_some();
    if ui
        .checkbox(&mut fixed, "Set volcanic gas by hand")
        .on_hover_text("Otherwise it follows from ridges, arcs and hotspots.")
        .changed()
    {
        i.activity_override = fixed.then_some(1.0);
        changed = true;
    }
    if let Some(a) = &mut i.activity_override {
        changed |= ui
            .add(
                egui::Slider::new(a, 0.0..=5.0)
                    .text("volcanic gas")
                    .suffix("×"),
            )
            .changed();
    }
    if changed && let Err(e) = l.world.set_planet(planet) {
        *error = Some(e);
    }
}

fn tools(
    ui: &mut egui::Ui,
    l: &mut Loaded,
    g: &mut GeologyControls,
    cell: CellId,
    notice: &mut Option<(String, Instant)>,
) {
    note(
        ui,
        format!(
            "Acting at {}.",
            lat_lon(l.world.state().grid.position(cell))
        ),
    );
    ui.add(
        egui::Slider::new(&mut g.bearing, 0.0..=360.0)
            .text("direction")
            .suffix("°")
            .step_by(5.0),
    )
    .on_hover_text("0° is north, 90° east.");
    ui.add(
        egui::Slider::new(&mut g.lasting, 1.0..=200.0)
            .logarithmic(true)
            .text("lasting")
            .suffix(" Myr"),
    );
    let bearing = g.bearing.to_radians();
    let mut said = None;
    ui.horizontal_wrapped(|ui| {
        if ui
            .button("Nudge plate")
            .on_hover_text("Pulls this plate in that direction, as a strong slab would.")
            .clicked()
        {
            l.world.nudge_plate(cell, bearing, g.lasting);
            said = Some("The plate feels a new pull.".to_string());
        }
        if ui
            .button("Split plate")
            .on_hover_text("Tears this plate along that direction and pulls the halves apart.")
            .clicked()
        {
            said = Some(if l.world.split_plate(cell, bearing, g.lasting) {
                "The plate tore in two.".to_string()
            } else {
                "It won't split here: one piece would be too small.".to_string()
            });
        }
    });
    ui.add_space(4.0);
    ui.add(
        egui::Slider::new(&mut g.hotspot, 0.2..=10.0)
            .logarithmic(true)
            .text("hotspot strength")
            .suffix("×"),
    );
    if ui
        .button("Place hotspot")
        .on_hover_text(
            "A plume of hot rock under this spot. It stays put while plates drift over it, leaving a \
             chain of islands.",
        )
        .clicked()
    {
        l.world.add_hotspot(cell, g.hotspot, g.lasting);
        said = Some("A plume rises from the deep mantle.".to_string());
    }
    ui.add_space(4.0);
    ui.add(
        egui::Slider::new(&mut g.lava, 0.1..=20.0)
            .logarithmic(true)
            .text("lava")
            .suffix(" million km³"),
    );
    if ui
        .button("Flood basalt")
        .on_hover_text("Lava pours out over about a million years, as in the Siberian Traps.")
        .clicked()
    {
        l.world.flood_basalt(cell, g.lava * 1e6);
        said = Some("Lava floods the land.".to_string());
    }
    ui.add_space(4.0);
    ui.add(
        egui::Slider::new(&mut g.magma, 100.0..=50_000.0)
            .logarithmic(true)
            .text("magma")
            .suffix(" km³"),
    );
    if ui
        .button("Supervolcano")
        .on_hover_text("Erupts at once. Its CO₂ goes straight into the air.")
        .clicked()
    {
        l.world.supervolcano(cell, g.magma);
        said = Some("A supervolcano erupts.".to_string());
    }
    if let Some(text) = said {
        *notice = Some((text, Instant::now()));
        l.positions_dirty = true;
        l.colours_dirty = true;
    }
}

/// One line of the log. Returns whether the player wants to see the place.
fn event_line(ui: &mut egui::Ui, e: &Event, now: f64) -> bool {
    let ago = (now - e.time).max(0.0);
    let when = if ago < 0.1 {
        "now".to_string()
    } else {
        format!("{ago:.1} Myr ago")
    };
    ui.add(
        egui::Label::new(RichText::new(format!("{when}: {}", e.describe())).small())
            .wrap()
            .sense(Sense::click()),
    )
    .on_hover_text("Click to see where.")
    .clicked()
}

/// Lines about the crust for the cell inspector.
pub(super) fn crust_rows(ui: &mut egui::Ui, state: &WorldState, cell: CellId) {
    let Some(g) = &state.geology else { return };
    let Some(p) = g.parcel_at(cell) else { return };
    let i = cell as usize;
    let plate = &g.plates[p.plate as usize];
    row(
        ui,
        "Plate",
        format!(
            "#{}, {:.1} cm a year",
            plate.id,
            g.speed_at(p.plate as usize, state.grid.position(cell)) * 100.0
        ),
    );
    let edge = g.map.boundary[i];
    if edge != dirtbox_geology::Boundary::None {
        row(ui, "Plate edge", edge.label().to_string());
    }
    row(
        ui,
        "Crust",
        format!(
            "{} km, {}",
            overlay::significant((p.column.thickness() / 1e3) as f32),
            if p.column.is_continental() {
                "continental"
            } else {
                "oceanic"
            }
        ),
    );
    row(
        ui,
        "Surface rock",
        overlay::ROCKS[overlay::surface_rock(&p.column)]
            .0
            .to_string(),
    );
    if !p.column.is_continental() {
        row(
            ui,
            "Formed",
            format!("{:.0} Myr ago", g.age_at(cell).max(0.0)),
        );
    }
    if g.map.volcanism[i] * 1e6 > 1.0 {
        row(
            ui,
            "Volcanoes add",
            format!(
                "{} m/Myr",
                overlay::significant((g.map.volcanism[i] * 1e6) as f32)
            ),
        );
    }
}

/// Arrows for where the plates are going, sized so that 8 cm a year is a
/// full arrow.
pub(super) fn plate_velocity(state: &WorldState, cell: CellId) -> Vec3 {
    match &state.geology {
        Some(g) if g.map.plate[cell as usize] != dirtbox_geology::NONE => {
            g.velocity_at(
                g.map.plate[cell as usize] as usize,
                state.grid.position(cell),
            ) * (1.0 / 0.08)
        }
        _ => Vec3::ZERO,
    }
}

fn note(ui: &mut egui::Ui, text: String) {
    ui.label(RichText::new(text).weak().small());
}
