//! Live editor for the planetary system: star, orbit, rotation, body and
//! atmosphere. Every change applies to the running world immediately.

use eframe::egui::{self, RichText};

use dirtbox_core::consts::{EARTH_GRAVITY, SOLAR_LUMINOSITY};
use dirtbox_planet::moons::LUNA_DISTANCE;
use dirtbox_planet::stars::{ANOXYGENIC_RED_LIMIT_NM, OXYGENIC_RED_LIMIT_NM};
use dirtbox_planet::{Arrangement, Companion, Moon, PlanetParams, Star};

/// Star types offered as one-click starting points: (label, mass M☉, activity).
const STAR_TYPES: [(&str, f64, f64); 5] = [
    ("M", 0.3, 0.6),
    ("K", 0.7, 0.3),
    ("G", 1.0, 0.1),
    ("F", 1.3, 0.08),
    ("A", 2.0, 0.05),
];

/// One star's controls. Returns true if anything changed.
fn star_controls(ui: &mut egui::Ui, star: &mut Star) -> bool {
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.label(RichText::new("type").weak());
        for (label, mass, activity) in STAR_TYPES {
            let current = star.spectral_class().to_string() == label;
            if ui
                .selectable_label(current, label)
                .on_hover_text(match label {
                    "M" => "Red dwarf: small, dim, long-lived and often flaring.",
                    "K" => "Orange dwarf: a little smaller and cooler than the Sun.",
                    "G" => "Yellow dwarf, like the Sun.",
                    "F" => "Yellow-white: hotter and brighter, with harsher ultraviolet.",
                    _ => "White: hot, bright, blue-tinted and short-lived.",
                })
                .clicked()
            {
                star.mass = mass;
                star.activity = activity;
                changed = true;
            }
        }
    });
    changed |= ui
        .add(slider(&mut star.mass, 0.08..=3.0, "mass", " M☉").logarithmic(true))
        .on_hover_text("Bigger stars are hotter, brighter and bluer.")
        .changed();
    changed |= ui
        .add(slider(&mut star.luminosity_factor, 0.5..=1.5, "brightness", "×"))
        .on_hover_text("Multiplies the star's normal brightness: dim it for an ice age, brighten it for a heat wave.")
        .changed();
    changed |= ui
        .add(slider(&mut star.activity, 0.0..=1.0, "flares", ""))
        .on_hover_text("Magnetic activity: flares and a hot chromosphere add ultraviolet. The Sun is ~0.1; young red dwarfs flare far more.")
        .changed();
    ui.horizontal(|ui| {
        let [r, g, b] = star.colour();
        let (swatch, _) = ui.allocate_exact_size(egui::vec2(12.0, 12.0), egui::Sense::hover());
        let srgb = |c: f64| (c.clamp(0.0, 1.0).powf(1.0 / 2.2) * 255.0) as u8;
        ui.painter().circle_filled(
            swatch.center(),
            6.0,
            egui::Color32::from_rgb(srgb(r), srgb(g), srgb(b)),
        );
        note(
            ui,
            format!(
                "{}-type · {:.0} K · {:.3} L☉ · {:.2} R☉",
                star.spectral_class(),
                star.temperature(),
                star.luminosity() / SOLAR_LUMINOSITY,
                star.radius() / dirtbox_planet::params::SOLAR_RADIUS
            ),
        );
    });
    changed
}

/// Draws the editor. Returns true if any parameter changed.
pub fn planet_editor(ui: &mut egui::Ui, p: &mut PlanetParams, earth_flux: f64) -> bool {
    let mut changed = false;

    heading(ui, "Star");
    changed |= star_controls(ui, &mut p.star);

    heading(ui, "Second star");
    let mut has_companion = p.companion.is_some();
    if ui
        .checkbox(&mut has_companion, "Add a second star")
        .on_hover_text("A close partner the planet circles along with its star, or a distant companion that brightens the sky.")
        .changed()
    {
        p.companion = has_companion.then(|| Companion {
            star: Star {
                mass: 0.6,
                ..Star::sun()
            },
            arrangement: Arrangement::Distant,
            separation: 30.0,
            eccentricity: 0.3,
            phase: 0.0,
        });
        changed = true;
    }
    if let Some(c) = &mut p.companion {
        ui.horizontal(|ui| {
            let before = c.arrangement;
            ui.radio_value(&mut c.arrangement, Arrangement::Close, "close pair")
                .on_hover_text("The two stars circle each other in days or weeks; the planet circles both.");
            ui.radio_value(&mut c.arrangement, Arrangement::Distant, "distant companion")
                .on_hover_text("The planet circles its own star; the companion is far out, on an orbit of decades or more.");
            if c.arrangement != before {
                c.separation = if c.arrangement == Arrangement::Close { 0.08 } else { 30.0 };
                changed = true;
            }
        });
        changed |= star_controls(ui, &mut c.star);
        let range = if c.arrangement == Arrangement::Close {
            0.01..=1.0
        } else {
            3.0..=1000.0
        };
        changed |= ui
            .add(slider(&mut c.separation, range, "apart", " AU").logarithmic(true))
            .on_hover_text("Average distance between the two stars.")
            .changed();
        changed |= ui
            .add(slider(&mut c.eccentricity, 0.0..=0.85, "eccentricity", ""))
            .on_hover_text("How elliptical the stars' orbit about each other is.")
            .changed();
        let period = c.period(&p.star) / 86_400.0;
        let limit = c.stability_limit(&p.star);
        note(
            ui,
            match c.arrangement {
                Arrangement::Close => format!(
                    "They circle each other every {} · stable planets orbit beyond {limit:.2} AU",
                    if period < 365.0 {
                        format!("{period:.1} days")
                    } else {
                        format!("{:.1} years", period / 365.25)
                    }
                ),
                Arrangement::Distant => format!(
                    "They circle each other every {:.0} years · stable planets orbit within {limit:.2} AU",
                    period / 365.25
                ),
            },
        );
    }
    // What the planet's life will make of the light.
    let spectrum = p.spectrum(0.0);
    note(
        ui,
        format!(
            "Light for Earth-like plants: {:.0}% of the total · best leaf pigment ≈ {:.0} nm (Earth's: 550) · infrared-using bacteria could use {:.0}% · harsh UV {:.1}× Earth's",
            spectrum.usable(550.0, OXYGENIC_RED_LIMIT_NM) * 100.0,
            spectrum.best_pigment(OXYGENIC_RED_LIMIT_NM),
            spectrum.usable(
                spectrum.best_pigment(ANOXYGENIC_RED_LIMIT_NM),
                ANOXYGENIC_RED_LIMIT_NM
            ) * 100.0,
            spectrum.uv_relative
        ),
    );

    heading(ui, "Orbit");
    changed |= ui
        .add(slider(&mut p.orbit.semi_major_axis, 0.02..=5.0, "distance", " AU").logarithmic(true))
        .changed();
    changed |= ui
        .add(slider(&mut p.orbit.eccentricity, 0.0..=0.9, "eccentricity", ""))
        .on_hover_text("0 is circular. Higher values swing the planet closer to and farther from its star each year.")
        .changed();
    changed |= angle(ui, &mut p.orbit.obliquity, 0.0..=180.0, "axial tilt")
        .on_hover_text(
            "Tilt makes seasons. 0° has none; 90° turns the poles toward the star in summer.",
        )
        .changed();
    changed |= angle(
        ui,
        &mut p.orbit.perihelion_longitude,
        0.0..=360.0,
        "closest approach",
    )
    .on_hover_text(
        "Where in the seasonal cycle the planet passes closest to its star (0° = northern spring).",
    )
    .changed();
    note(
        ui,
        format!(
            "Year: {:.1} Earth days · Sunlight: {:.2}× Earth",
            p.year_seconds() / 86_400.0,
            p.mean_flux() / earth_flux
        ),
    );

    heading(ui, "Rotation");
    changed |= ui
        .checkbox(&mut p.rotation.tidally_locked, "Tidally locked")
        .on_hover_text("One side always faces the star.")
        .changed();
    ui.add_enabled_ui(!p.rotation.tidally_locked, |ui| {
        changed |= ui
            .add(
                slider(
                    &mut p.rotation.sidereal_day_hours,
                    2.0..=2_000.0,
                    "spin period",
                    " h",
                )
                .logarithmic(true),
            )
            .changed();
    });
    note(
        ui,
        match p.solar_day_seconds() {
            Some(d) => format!("Sunrise to sunrise: {:.1} hours", d / 3600.0),
            None => "The star never moves in the sky.".into(),
        },
    );

    heading(ui, "Moons and tides");
    changed |= moon_controls(ui, p);

    heading(ui, "Size");
    changed |= ui
        .add(slider(&mut p.body.radius_km, 1_000.0..=20_000.0, "radius", " km").logarithmic(true))
        .changed();
    changed |= ui
        .add(slider(
            &mut p.body.density,
            1_000.0..=12_000.0,
            "density",
            " kg/m³",
        ))
        .on_hover_text("Rock is ~3,000–5,500; iron-rich worlds are denser.")
        .changed();
    let escape = p.body.escape_velocity() / 1000.0;
    note(
        ui,
        format!(
            "Gravity {:.2} g · escape velocity {:.1} km/s",
            p.body.gravity() / EARTH_GRAVITY,
            escape
        ),
    );
    if escape < 5.0 {
        ui.label(
            RichText::new(
                "⚠ Gravity this weak would let a thick atmosphere leak into space over time.",
            )
            .small()
            .color(ui.visuals().warn_fg_color),
        );
    }

    heading(ui, "Sea");
    let mut salt = p.terrain.ocean_salinity * 1e3;
    if ui
        .add(
            egui::Slider::new(&mut salt, 0.0..=250.0)
                .logarithmic(true)
                .smallest_positive(0.1)
                .text("salt")
                .suffix(" g/kg"),
        )
        .on_hover_text("Earth's sea has 35 g of salt per kg. Saltier water freezes later and evaporates more slowly. Moving this resets every sea.")
        .changed()
    {
        p.terrain.ocean_salinity = salt / 1e3;
        changed = true;
    }

    heading(ui, "Atmosphere (partial pressures)");
    let gases: [(&mut f64, &str, f64, &str); 5] = [
        (
            &mut p.atmosphere.n2,
            "nitrogen",
            10.0,
            "Inert filler: thickens the air and spreads heat.",
        ),
        (
            &mut p.atmosphere.o2,
            "oxygen",
            2.0,
            "Starts near zero on a world without life.",
        ),
        (
            &mut p.atmosphere.co2,
            "CO₂",
            10.0,
            "The main long-lived greenhouse gas.",
        ),
        (
            &mut p.atmosphere.ch4,
            "methane",
            0.1,
            "A strong greenhouse gas; life can make it.",
        ),
        (&mut p.atmosphere.argon, "argon", 1.0, "Inert."),
    ];
    for (value, name, max, help) in gases {
        changed |= ui
            .add(
                egui::Slider::new(value, 0.0..=max)
                    .logarithmic(true)
                    .smallest_positive(1e-7)
                    .text(name)
                    .custom_formatter(|v, _| bar(v)),
            )
            .on_hover_text(help)
            .changed();
    }
    note(
        ui,
        format!(
            "Surface pressure {} · CO₂ {} ppm",
            bar(p.atmosphere.pressure_bar()),
            crate::overlay::group(p.atmosphere.ppm(p.atmosphere.co2) as f32)
        ),
    );
    changed
}

/// Moons, and what they do to the sea.
fn moon_controls(ui: &mut egui::Ui, p: &mut PlanetParams) -> bool {
    let mut changed = false;
    let (nearest, farthest) = p.moon_range_km();
    let day = 86_400.0;
    let mut gone = None;
    for k in 0..p.moons.len() {
        ui.push_id(k, |ui| {
            ui.horizontal(|ui| {
                ui.label(format!("Moon {}", k + 1));
                if ui.small_button("Remove").clicked() {
                    gone = Some(k);
                }
            });
            let moon = &mut p.moons[k];
            changed |= ui
                .add(slider(&mut moon.mass, 0.001..=10.0, "mass", "× the Moon").logarithmic(true))
                .changed();
            changed |= ui
                .add(
                    slider(&mut moon.distance_km, 5_000.0..=2_000_000.0, "distance", " km")
                        .logarithmic(true),
                )
                .on_hover_text("Earth's Moon is 384,400 km away. Half as far makes tides eight times as high.")
                .changed();
            let moon = p.moons[k];
            if moon.distance_km < nearest {
                warn(ui, format!("Torn apart: this planet's pull breaks up any moon closer than {} km. It raises no tides.", km(nearest)));
            } else if moon.distance_km > farthest {
                warn(ui, format!("Lost: beyond {} km the star pulls moons away. It raises no tides.", km(farthest)));
            } else {
                note(ui, format!("Circles in {:.1} Earth days", moon.period(p) / day));
            }
        });
    }
    if let Some(k) = gone {
        p.moons.remove(k);
        changed = true;
    }
    if p.moons.len() < 4 && ui.button("Add a moon").clicked() {
        // Earth's own distance where it fits, or the middle of the room there is.
        let distance_km = if (nearest..farthest).contains(&LUNA_DISTANCE) {
            LUNA_DISTANCE
        } else {
            (nearest * farthest).sqrt()
        };
        p.moons.push(Moon {
            mass: 1.0,
            distance_km,
        });
        changed = true;
    }
    let tides = p.tides();
    note(
        ui,
        if tides.period > 0.0 {
            format!(
                "The open sea rises and falls {:.2} m at spring tides and {:.2} m at neap tides, every {:.1} hours. Coasts multiply that.",
                tides.spring,
                tides.neap,
                tides.period / 3600.0
            )
        } else {
            "No tides: nothing moves across this sky to pull at the sea.".into()
        },
    );
    changed
}

fn km(x: f64) -> String {
    crate::overlay::group(x as f32)
}

fn warn(ui: &mut egui::Ui, text: String) {
    let colour = ui.visuals().warn_fg_color;
    ui.label(RichText::new(text).small().color(colour));
}

fn slider<'a>(
    v: &'a mut f64,
    range: std::ops::RangeInclusive<f64>,
    text: &str,
    suffix: &str,
) -> egui::Slider<'a> {
    egui::Slider::new(v, range).text(text).suffix(suffix)
}

/// Slider over an angle stored in radians but shown in degrees.
fn angle(
    ui: &mut egui::Ui,
    radians: &mut f64,
    range: std::ops::RangeInclusive<f64>,
    text: &str,
) -> egui::Response {
    let mut deg = radians.to_degrees();
    let r = ui.add(egui::Slider::new(&mut deg, range).text(text).suffix("°"));
    if r.changed() {
        *radians = deg.to_radians();
    }
    r
}

fn heading(ui: &mut egui::Ui, text: &str) {
    ui.add_space(6.0);
    ui.label(RichText::new(text).strong());
}

fn note(ui: &mut egui::Ui, text: String) {
    ui.label(RichText::new(text).weak().small());
}

/// Pressure with a readable unit: bar, mbar or µbar.
fn bar(v: f64) -> String {
    if v == 0.0 {
        "0 bar".into()
    } else if v >= 0.1 {
        format!("{v:.2} bar")
    } else if v >= 1e-3 {
        format!("{:.2} mbar", v * 1e3)
    } else {
        format!("{:.2} µbar", v * 1e6)
    }
}
