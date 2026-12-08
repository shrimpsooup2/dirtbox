//! More than one sun, and the colour of their light (design §3.1).
//!
//! A planet can have a second star in one of two stable arrangements:
//! - **Close pair** (circumbinary, like Kepler-16): the two stars circle each
//!   other in days to weeks, and the planet circles both from well outside.
//!   Two suns rise together and sometimes eclipse each other.
//! - **Distant companion** (like α Centauri): the planet circles its own star,
//!   and the companion swings around far out on an orbit of decades to
//!   centuries, a brilliant point that can light up the night.
//!
//! Stability limits are the empirical fits of Holman & Wiegert (1999); a
//! planet inside them would be flung out, so such systems are refused.
//!
//! Light is followed as a spectrum: each star shines as a blackbody at its
//! own temperature, the air scatters blue light away (Rayleigh), and what
//! reaches the ground is split into bands. Life uses the bands its pigments
//! absorb; snow and the sky respond to the colour too.

use std::f64::consts::{PI, TAU};

use dirtbox_core::consts::{AU, G, SOLAR_MASS, STEFAN_BOLTZMANN};

use crate::astronomy::{SunState, eccentric_anomaly};
use crate::params::{PlanetParams, Star};

/// How the second star is arranged.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arrangement {
    /// The stars orbit each other closely; the planet orbits both.
    Close,
    /// The planet orbits the primary; the companion is far away.
    Distant,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Companion {
    pub star: Star,
    pub arrangement: Arrangement,
    /// Semi-major axis of the two stars' orbit about each other, AU.
    pub separation: f64,
    pub eccentricity: f64,
    /// Where the stars are on their mutual orbit at t = 0 (mean anomaly, radians).
    pub phase: f64,
}

impl Companion {
    /// Mass ratio m₂ / (m₁ + m₂).
    fn mass_ratio(&self, primary: &Star) -> f64 {
        self.star.mass / (self.star.mass + primary.mass)
    }

    /// Period of the two stars' mutual orbit, s.
    pub fn period(&self, primary: &Star) -> f64 {
        let a = self.separation * AU;
        TAU * (a.powi(3) / (G * (primary.mass + self.star.mass) * SOLAR_MASS)).sqrt()
    }

    /// For a close pair, the innermost stable circumbinary orbit; for a
    /// distant companion, the outermost stable orbit around the primary, AU
    /// (Holman & Wiegert 1999).
    pub fn stability_limit(&self, primary: &Star) -> f64 {
        let (mu, e) = (self.mass_ratio(primary), self.eccentricity);
        self.separation
            * match self.arrangement {
                Arrangement::Close => {
                    1.60 + 5.10 * e - 2.22 * e * e + 4.12 * mu - 4.27 * e * mu - 5.09 * mu * mu
                        + 4.61 * e * e * mu * mu
                }
                Arrangement::Distant => {
                    0.464 - 0.380 * mu - 0.631 * e + 0.586 * mu * e + 0.150 * e * e
                        - 0.198 * mu * e * e
                }
            }
    }

    pub(crate) fn validate(&self, planet: &PlanetParams) -> Result<(), String> {
        let s = &self.star;
        if !(0.08..=20.0).contains(&s.mass) {
            return Err("second star's mass must be 0.08–20 solar masses".into());
        }
        if s.luminosity_factor <= 0.0 || !(0.0..=1.0).contains(&s.activity) {
            return Err("second star's brightness must be > 0 and activity 0–1".into());
        }
        if !(0.0..0.9).contains(&self.eccentricity) {
            return Err("the stars' orbit eccentricity must be 0–0.9".into());
        }
        let limit = self.stability_limit(&planet.star);
        let a = planet.orbit.semi_major_axis;
        match self.arrangement {
            Arrangement::Close => {
                if !(0.005..=2.0).contains(&self.separation) {
                    return Err("a close pair must be 0.005–2 AU apart".into());
                }
                // The stars can't touch.
                let touching = (planet.star.radius() + s.radius()) / AU;
                if self.separation * (1.0 - self.eccentricity) < 1.5 * touching {
                    return Err("the two stars would touch: move them apart".into());
                }
                if a < limit {
                    return Err(format!(
                        "unstable: a planet circling both stars must orbit beyond {limit:.2} AU (it's at {a:.2} AU)"
                    ));
                }
            }
            Arrangement::Distant => {
                if !(2.0..=5000.0).contains(&self.separation) {
                    return Err("a distant companion must be 2–5,000 AU away".into());
                }
                if a > limit {
                    return Err(format!(
                        "unstable: the companion would pull the planet away beyond {limit:.2} AU (it's at {a:.2} AU)"
                    ));
                }
            }
        }
        Ok(())
    }

    /// The companion's position relative to the primary (close pair: the
    /// second star relative to the first) in the orbital plane, m.
    fn relative_position(&self, primary: &Star, planet_seconds: f64) -> (f64, f64) {
        let e = self.eccentricity;
        let m = self.phase + TAU * planet_seconds / self.period(primary);
        let ea = eccentric_anomaly(m, e);
        let a = self.separation * AU;
        (a * (ea.cos() - e), a * (1.0 - e * e).sqrt() * ea.sin())
    }
}

impl PlanetParams {
    /// Every star in the sky right now, with its direction, flux (after any
    /// eclipse) and temperature. The first entry is the primary.
    pub fn suns(&self, planet_seconds: f64) -> Vec<SunState> {
        let centre = self.sun_state(planet_seconds);
        let Some(c) = &self.companion else {
            return vec![centre];
        };
        // The planet sits opposite the star direction, at ecliptic longitude
        // λ + π, distance D from what it orbits.
        let (sl, cl) = centre.solar_longitude.sin_cos();
        let planet = (-centre.distance * cl, -centre.distance * sl);
        let (rx, ry) = c.relative_position(&self.star, planet_seconds);
        let (first, second) = match c.arrangement {
            Arrangement::Close => {
                // Both stars move about their barycentre, which the planet orbits.
                let mu = c.mass_ratio(&self.star);
                ((-mu * rx, -mu * ry), ((1.0 - mu) * rx, (1.0 - mu) * ry))
            }
            Arrangement::Distant => ((0.0, 0.0), (rx, ry)),
        };
        let mut suns: Vec<SunState> = [(&self.star, first), (&c.star, second)]
            .iter()
            .map(|(star, (x, y))| {
                let (dx, dy) = (x - planet.0, y - planet.1);
                let distance = (dx * dx + dy * dy).sqrt();
                let lambda = dy.atan2(dx).rem_euclid(TAU);
                self.sun_toward(
                    planet_seconds,
                    lambda,
                    distance,
                    star.luminosity() / (4.0 * PI * distance * distance),
                    star.temperature(),
                    star.radius() / distance,
                )
            })
            .collect();
        // A close pair, seen edge-on, eclipses itself: the nearer star hides
        // part of the farther one's disc.
        let separation = angle_between(suns[0].solar_longitude, suns[1].solar_longitude);
        let (near, far) = if suns[0].distance < suns[1].distance {
            (0, 1)
        } else {
            (1, 0)
        };
        let hidden = disc_overlap(
            suns[near].angular_radius,
            suns[far].angular_radius,
            separation,
        ) / (PI * suns[far].angular_radius.powi(2)).max(1e-300);
        suns[far].flux *= 1.0 - hidden.clamp(0.0, 1.0);
        suns
    }

    /// The light arriving from every star now, as a spectrum (see [`Spectrum`]).
    pub fn spectrum(&self, planet_seconds: f64) -> Spectrum {
        let suns = self.suns(planet_seconds);
        let stars: Vec<&Star> = std::iter::once(&self.star)
            .chain(self.companion.as_ref().map(|c| &c.star))
            .collect();
        Spectrum::from_stars(
            suns.iter()
                .zip(&stars)
                .map(|(s, star)| (s.flux, s.temperature, star.activity)),
            self.atmosphere.pressure_bar(),
        )
    }
}

/// Smallest angle between two longitudes, radians.
fn angle_between(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

/// Overlap area of two discs of radii r1, r2 whose centres are d apart.
fn disc_overlap(r1: f64, r2: f64, d: f64) -> f64 {
    if d >= r1 + r2 {
        return 0.0;
    }
    if d <= (r1 - r2).abs() {
        return PI * r1.min(r2).powi(2);
    }
    let a1 = ((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1))
        .clamp(-1.0, 1.0)
        .acos();
    let a2 = ((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2))
        .clamp(-1.0, 1.0)
        .acos();
    r1 * r1 * (a1 - a1.sin() * a1.cos()) + r2 * r2 * (a2 - a2.sin() * a2.cos())
}

// --- Spectra ---------------------------------------------------------------

/// Bands used for light that life can use: 300–1,100 nm in 50 nm steps.
pub const BANDS: usize = 16;
pub const BAND_START_NM: f64 = 300.0;
pub const BAND_WIDTH_NM: f64 = 50.0;

/// Centre wavelength of band `b`, nm.
pub fn band_centre(b: usize) -> f64 {
    BAND_START_NM + (b as f64 + 0.5) * BAND_WIDTH_NM
}

/// Fraction of blackbody power between two wavelengths (m).
pub fn planck_band_fraction(temperature: f64, lo: f64, hi: f64) -> f64 {
    // Integrate B_λ numerically and normalise by σT⁴/π.
    const H: f64 = 6.626_070_15e-34;
    const C: f64 = 2.997_924_58e8;
    const K: f64 = 1.380_649e-23;
    // Midpoint rule in ln λ (dλ = λ·du), so wide ranges stay accurate.
    let span = (hi / lo).ln();
    let steps = (span * 300.0).ceil().clamp(8.0, 4000.0) as usize;
    let du = span / steps as f64;
    let mut sum = 0.0;
    for i in 0..steps {
        let l = lo * ((i as f64 + 0.5) * du).exp();
        let x = H * C / (l * K * temperature);
        if x < 700.0 {
            sum += 2.0 * H * C * C / l.powi(5) / x.exp_m1() * l * du;
        }
    }
    sum * PI / (STEFAN_BOLTZMANN * temperature.powi(4))
}

/// Linear RGB of a blackbody's visible light, brightest channel = 1.
pub fn blackbody_rgb(temperature: f64) -> [f64; 3] {
    let channel = |lo: f64, hi: f64| planck_band_fraction(temperature, lo * 1e-9, hi * 1e-9);
    let rgb = [
        channel(600.0, 700.0),
        channel(500.0, 600.0),
        channel(400.0, 500.0),
    ];
    let max = rgb.iter().copied().fold(1e-300, f64::max);
    rgb.map(|c| c / max)
}

/// Ultraviolet (200–315 nm) share of a star's light: its blackbody part plus
/// what magnetic activity adds.
fn ultraviolet_share(temperature: f64, activity: f64) -> f64 {
    planck_band_fraction(temperature, 200e-9, 315e-9) + ACTIVITY_UV * activity
}

/// Extra ultraviolet share at full magnetic activity.
const ACTIVITY_UV: f64 = 0.005;
/// Earth's sunlight today, W m⁻², and the Sun's temperature, K.
const EARTH_FLUX: f64 = 1361.0;
const SUN_TEMPERATURE: f64 = 5772.0;
const SUN_ACTIVITY: f64 = 0.1;

/// The colour of the light reaching a planet.
#[derive(Clone, Debug, PartialEq)]
pub struct Spectrum {
    /// Share of the total light arriving at the top of the atmosphere in each
    /// band (sums with `ultraviolet` and `infrared` to 1).
    pub top: [f64; BANDS],
    /// Share of the top-of-atmosphere total that reaches the ground in each
    /// band, after the air scatters some away (bluer light more).
    pub surface: [f64; BANDS],
    /// Shares below 300 nm and above 1,100 nm at the top of the atmosphere.
    pub ultraviolet: f64,
    pub infrared: f64,
    /// Harsh ultraviolet (200–315 nm) arriving, relative to Earth's today.
    pub uv_relative: f64,
}

impl Spectrum {
    /// Combines stars given as (flux at the planet W m⁻², temperature K,
    /// activity 0–1) under an atmosphere of `pressure_bar`.
    pub fn from_stars(stars: impl IntoIterator<Item = (f64, f64, f64)>, pressure_bar: f64) -> Self {
        let mut top = [0.0; BANDS];
        let (mut uv, mut ir, mut total, mut harsh) = (0.0, 0.0, 0.0, 0.0);
        for (flux, temperature, activity) in stars {
            if flux <= 0.0 {
                continue;
            }
            total += flux;
            for (b, t) in top.iter_mut().enumerate() {
                let lo = (BAND_START_NM + b as f64 * BAND_WIDTH_NM) * 1e-9;
                *t += flux * planck_band_fraction(temperature, lo, lo + BAND_WIDTH_NM * 1e-9);
            }
            uv += flux * planck_band_fraction(temperature, 50e-9, BAND_START_NM * 1e-9);
            ir += flux
                * planck_band_fraction(
                    temperature,
                    (BAND_START_NM + BANDS as f64 * BAND_WIDTH_NM) * 1e-9,
                    1e-3,
                );
            harsh += flux * ultraviolet_share(temperature, activity);
        }
        let total = total.max(1e-300);
        let top = top.map(|t| t / total);
        // Rayleigh scattering, τ ≈ 0.0088·λ[µm]^−4.05 per bar; about half the
        // scattered light still reaches the ground as skylight.
        let mut surface = [0.0; BANDS];
        for b in 0..BANDS {
            let tau = 0.0088 * (band_centre(b) / 1000.0).powf(-4.05) * pressure_bar;
            surface[b] = top[b] * (-0.5 * 1.66 * tau).exp();
        }
        let reference = EARTH_FLUX * ultraviolet_share(SUN_TEMPERATURE, SUN_ACTIVITY);
        Spectrum {
            top,
            surface,
            ultraviolet: uv / total,
            infrared: ir / total,
            uv_relative: harsh / reference,
        }
    }

    /// Today's Sun seen through Earth's air.
    pub fn sunlight() -> Self {
        Self::from_stars([(EARTH_FLUX, SUN_TEMPERATURE, SUN_ACTIVITY)], 1.0)
    }

    /// Effective albedo of fresh snow and ice under this light, relative to
    /// under sunlight. Snow is white in visible light but dark in the near
    /// infrared, so ice reflects less of a red star's light.
    pub fn snow_albedo_factor(&self) -> f64 {
        snow_albedo(self) / sunlight_reference().0
    }

    /// How strongly the sky scatters this light back to space, relative to
    /// sunlight (Rayleigh scattering goes as λ⁻⁴).
    pub fn rayleigh_factor(&self) -> f64 {
        rayleigh(self) / sunlight_reference().1
    }

    /// Share of the top-of-atmosphere light that a pigment can use at the
    /// ground, in photon-weighted units (see [`pigment_response`]).
    pub fn usable(&self, pigment_nm: f64, red_limit_nm: f64) -> f64 {
        (0..BANDS)
            .map(|b| self.surface[b] * band_response(b, pigment_nm, red_limit_nm))
            .sum()
    }

    /// The pigment centre (nm) that catches the most usable light, for a
    /// reaction centre with the given red limit.
    pub fn best_pigment(&self, red_limit_nm: f64) -> f64 {
        (350..=950)
            .step_by(5)
            .map(|p| p as f64)
            .max_by(|&a, &b| {
                self.usable(a, red_limit_nm)
                    .total_cmp(&self.usable(b, red_limit_nm))
            })
            .unwrap_or(550.0)
    }
}

/// Snow albedo and Rayleigh scattering under today's sunlight (computed once).
fn sunlight_reference() -> (f64, f64) {
    static REFERENCE: std::sync::OnceLock<(f64, f64)> = std::sync::OnceLock::new();
    *REFERENCE.get_or_init(|| {
        let s = Spectrum::sunlight();
        (snow_albedo(&s), rayleigh(&s))
    })
}

fn snow_albedo(s: &Spectrum) -> f64 {
    // Snow: ~0.95 in visible light, falling through the near infrared.
    let spectral = |nm: f64| {
        if nm < 700.0 {
            0.95
        } else {
            (0.95 - 0.6 * (nm - 700.0) / 400.0).max(0.35)
        }
    };
    0.9 * s.ultraviolet
        + (0..BANDS)
            .map(|b| s.top[b] * spectral(band_centre(b)))
            .sum::<f64>()
        + 0.15 * s.infrared
}

fn rayleigh(s: &Spectrum) -> f64 {
    (0..BANDS)
        .map(|b| s.top[b] * (band_centre(b) / 550.0).powi(-4))
        .sum::<f64>()
        + s.ultraviolet * (280.0f64 / 550.0).powi(-4)
}

/// Separation of a pigment set's two absorption peaks from its centre, nm
/// (chlorophylls absorb blue and red and leave a gap around green).
pub const PEAK_OFFSET_NM: f64 = 100.0;
/// Width (standard deviation) of each absorption peak, nm.
const PEAK_WIDTH_NM: f64 = 40.0;
/// Bluest light photosynthesis uses (shorter wavelengths do damage), nm.
pub const BLUE_LIMIT_NM: f64 = 350.0;
/// Reddest light that can drive oxygenic photosynthesis: each photon must
/// carry ~1.65 eV to help split water, nm.
pub const OXYGENIC_RED_LIMIT_NM: f64 = 750.0;
/// Reddest light anoxygenic photosynthesis (bacteriochlorophylls) can use, nm.
pub const ANOXYGENIC_RED_LIMIT_NM: f64 = 1100.0;

/// How much a photosynthetic pigment set centred on `pigment_nm` gets out of
/// light at `wavelength_nm`, per watt, relative to green light at 550 nm.
///
/// The set absorbs in two peaks either side of its centre (as chlorophylls
/// do in blue and red), weakly between them, and nothing beyond the reaction
/// centre's red limit. Redder photons carry less energy, so a watt of red
/// light holds more of them; each photon drives photosynthesis the same, so
/// the yield per watt grows with wavelength. Earth's plants (centred at
/// 550 nm) absorb mainly around 450 and 650 nm.
pub fn pigment_response(wavelength_nm: f64, pigment_nm: f64, red_limit_nm: f64) -> f64 {
    pigment_absorption(wavelength_nm, pigment_nm, red_limit_nm) * wavelength_nm / 550.0
}

/// Relative absorption of a pigment set (it integrates to the same total as
/// a flat 300 nm band at 1).
pub fn pigment_absorption(wavelength_nm: f64, pigment_nm: f64, red_limit_nm: f64) -> f64 {
    let peak = |centre: f64, width: f64| (-0.5 * ((wavelength_nm - centre) / width).powi(2)).exp();
    // 300 / (2·40·√(2π) + 0.35·60·√(2π)).
    const SCALE: f64 = 1.186;
    let shape = peak(pigment_nm - PEAK_OFFSET_NM, PEAK_WIDTH_NM)
        + peak(pigment_nm + PEAK_OFFSET_NM, PEAK_WIDTH_NM)
        + 0.35 * peak(pigment_nm, 60.0);
    // Soft edges at the blue and red limits.
    let red = 1.0 / (1.0 + ((wavelength_nm - red_limit_nm) / 8.0).exp());
    let blue = 1.0 / (1.0 + ((BLUE_LIMIT_NM - wavelength_nm) / 8.0).exp());
    SCALE * shape * red * blue
}

/// [`pigment_response`] averaged across band `b`.
pub fn band_response(b: usize, pigment_nm: f64, red_limit_nm: f64) -> f64 {
    const SAMPLES: usize = 5;
    let lo = BAND_START_NM + b as f64 * BAND_WIDTH_NM;
    (0..SAMPLES)
        .map(|k| {
            let nm = lo + (k as f64 + 0.5) * BAND_WIDTH_NM / SAMPLES as f64;
            pigment_response(nm, pigment_nm, red_limit_nm)
        })
        .sum::<f64>()
        / SAMPLES as f64
}

/// [`band_absorption`] for every band at once, for the two reaction centres
/// life has. Tabulated once at 1 nm steps of pigment and interpolated, so it
/// is cheap enough to call for every strain in every cell.
pub fn pigment_bands(pigment_nm: f64, red_limit_nm: f64) -> [f64; BANDS] {
    const LO: f64 = 250.0;
    const STEPS: usize = 1000;
    static OXYGENIC: std::sync::OnceLock<Vec<[f64; BANDS]>> = std::sync::OnceLock::new();
    static ANOXYGENIC: std::sync::OnceLock<Vec<[f64; BANDS]>> = std::sync::OnceLock::new();
    let build = |limit: f64| -> Vec<[f64; BANDS]> {
        (0..=STEPS)
            .map(|k| std::array::from_fn(|b| band_absorption(b, LO + k as f64, limit)))
            .collect()
    };
    let table = if red_limit_nm == OXYGENIC_RED_LIMIT_NM {
        OXYGENIC.get_or_init(|| build(OXYGENIC_RED_LIMIT_NM))
    } else if red_limit_nm == ANOXYGENIC_RED_LIMIT_NM {
        ANOXYGENIC.get_or_init(|| build(ANOXYGENIC_RED_LIMIT_NM))
    } else {
        return std::array::from_fn(|b| band_absorption(b, pigment_nm, red_limit_nm));
    };
    let x = (pigment_nm - LO).clamp(0.0, STEPS as f64 - 1e-9);
    let (i, f) = (x as usize, x.fract());
    std::array::from_fn(|b| table[i][b] * (1.0 - f) + table[i + 1][b] * f)
}

/// [`pigment_absorption`] averaged across band `b`.
pub fn band_absorption(b: usize, pigment_nm: f64, red_limit_nm: f64) -> f64 {
    const SAMPLES: usize = 5;
    let lo = BAND_START_NM + b as f64 * BAND_WIDTH_NM;
    (0..SAMPLES)
        .map(|k| {
            let nm = lo + (k as f64 + 0.5) * BAND_WIDTH_NM / SAMPLES as f64;
            pigment_absorption(nm, pigment_nm, red_limit_nm)
        })
        .sum::<f64>()
        / SAMPLES as f64
}

/// Colour (linear RGB, 0–1) of leaves or cells with a pigment centred at
/// `pigment_nm`, as an eye adapted to the planet's light would see them:
/// what the pigment doesn't absorb is reflected.
pub fn pigment_colour(pigment_nm: f64, red_limit_nm: f64) -> [f64; 3] {
    let channel = |lo: f64, hi: f64| {
        let n = 10;
        (0..n)
            .map(|k| {
                let nm = lo + (k as f64 + 0.5) * (hi - lo) / n as f64;
                1.0 - 0.85 * (pigment_absorption(nm, pigment_nm, red_limit_nm) / 1.0).min(1.0)
            })
            .sum::<f64>()
            / n as f64
    };
    [
        channel(600.0, 700.0),
        channel(500.0, 600.0),
        channel(400.0, 500.0),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::presets::Preset;

    #[test]
    fn planck_fractions_sum_to_one() {
        let total = planck_band_fraction(5772.0, 10e-9, 100e-6);
        assert!((total - 1.0).abs() < 1e-3, "{total}");
        let s = Spectrum::sunlight();
        let sum: f64 = s.top.iter().sum::<f64>() + s.ultraviolet + s.infrared;
        assert!((sum - 1.0).abs() < 1e-3, "{sum}");
        assert!((s.uv_relative - 1.0).abs() < 1e-9);
    }

    #[test]
    fn earth_plants_use_about_the_par_band() {
        let s = Spectrum::sunlight();
        let usable = s.usable(550.0, OXYGENIC_RED_LIMIT_NM);
        let par = Preset::EarthModern.params().star.par_fraction();
        // Close to PAR, a little less after the air scatters some blue away.
        assert!((0.8..1.05).contains(&(usable / par)), "{usable} vs {par}");
        assert!((s.best_pigment(OXYGENIC_RED_LIMIT_NM) - 550.0).abs() < 60.0);
    }

    #[test]
    fn red_dwarf_light_favours_redder_pigments() {
        let red = Spectrum::from_stars([(1361.0, 3200.0, 0.5)], 1.0);
        let sun = Spectrum::sunlight();
        let best_red = red.best_pigment(OXYGENIC_RED_LIMIT_NM);
        let best_sun = sun.best_pigment(OXYGENIC_RED_LIMIT_NM);
        eprintln!("best pigments: sun {best_sun}, red dwarf {best_red}");
        assert!(best_red > best_sun, "{best_red} vs {best_sun}");
        // Bacteria that reach into the infrared gain most of all.
        assert!(
            red.usable(850.0, ANOXYGENIC_RED_LIMIT_NM)
                > 2.0 * red.usable(550.0, OXYGENIC_RED_LIMIT_NM)
        );
        // Ice reflects less of it; the sky scatters less of it.
        assert!(
            red.snow_albedo_factor() < 0.85,
            "{}",
            red.snow_albedo_factor()
        );
        assert!(red.rayleigh_factor() < 0.5);
        // Hot stars bathe their planets in ultraviolet.
        let hot = Spectrum::from_stars([(1361.0, 8000.0, 0.05)], 1.0);
        assert!(hot.uv_relative > 3.0, "{}", hot.uv_relative);
        let quiet_red = Spectrum::from_stars([(1361.0, 3200.0, 0.0)], 1.0);
        assert!(quiet_red.uv_relative < 0.05);
    }

    #[test]
    fn earth_plants_look_green() {
        let [r, g, b] = pigment_colour(550.0, OXYGENIC_RED_LIMIT_NM);
        assert!(g > r && g > b, "{r} {g} {b}");
        let star = blackbody_rgb(3000.0);
        assert!(star[0] > star[2] * 3.0, "red dwarfs are orange-red");
    }

    #[test]
    fn eclipses_hide_the_far_star() {
        assert_eq!(disc_overlap(1.0, 1.0, 3.0), 0.0);
        assert!((disc_overlap(1.0, 0.5, 0.1) - PI * 0.25).abs() < 1e-12);
        let half = disc_overlap(1.0, 1.0, 1.0);
        assert!(half > 0.0 && half < PI);
    }

    #[test]
    fn twin_suns_circle_each_other_and_both_light_the_planet() {
        let p = Preset::TwinSuns.params();
        p.validate().unwrap();
        let c = p.companion.as_ref().unwrap();
        let period = c.period(&p.star);
        assert!(
            period < 30.0 * 86_400.0,
            "pair period {} days",
            period / 86_400.0
        );
        // The planet's year uses both stars' mass.
        let single = PlanetParams {
            companion: None,
            ..p.clone()
        };
        assert!(p.year_seconds() < single.year_seconds());
        // Flux wobbles as the pair turns, but averages to the sum.
        let samples: Vec<f64> = (0..200)
            .map(|k| {
                p.suns(k as f64 * period / 200.0)
                    .iter()
                    .map(|s| s.flux)
                    .sum()
            })
            .collect();
        let mean = samples.iter().sum::<f64>() / samples.len() as f64;
        assert!(
            (mean / p.mean_flux() - 1.0).abs() < 0.05,
            "{mean} vs {}",
            p.mean_flux()
        );
        let (lo, hi) = samples
            .iter()
            .fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
        assert!(hi > lo, "the pair should change the light");
    }

    #[test]
    fn unstable_systems_are_refused() {
        let mut p = Preset::TwinSuns.params();
        p.orbit.semi_major_axis = 0.15;
        assert!(p.validate().unwrap_err().contains("unstable"));
        let mut q = Preset::DistantCompanion.params();
        q.validate().unwrap();
        q.companion.as_mut().unwrap().separation = 3.0;
        assert!(q.validate().unwrap_err().contains("unstable"));
    }

    #[test]
    fn a_distant_companion_is_a_bright_point_in_the_sky() {
        let p = Preset::DistantCompanion.params();
        let suns = p.suns(1.0e6);
        assert_eq!(suns.len(), 2);
        assert!(
            suns[1].flux > 0.1 && suns[1].flux < 20.0,
            "{}",
            suns[1].flux
        );
        // Its direction differs from the primary's (it can shine at night).
        assert!(suns[0].direction.dot(suns[1].direction) < 0.999);
    }
}
