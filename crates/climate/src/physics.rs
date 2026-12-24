//! Thermodynamic and radiative relations used by the column physics.

use dirtbox_core::consts::{BAR, EARTH_GRAVITY, FREEZING_FRESH, STEFAN_BOLTZMANN};
use dirtbox_planet::Atmosphere;

/// Saturation vapour pressure over water or ice, Pa (Tetens formula).
pub fn saturation_vapour_pressure(t: f64) -> f64 {
    let c = t - FREEZING_FRESH;
    if t >= FREEZING_FRESH {
        611.0 * (17.27 * c / (t - 35.86)).exp()
    } else {
        611.0 * (21.875 * c / (t - 7.66)).exp()
    }
}

/// Relative growth of the saturation vapour pressure per kelvin, K⁻¹ (about
/// 6.5% at 288 K): how fast evaporation picks up as a surface warms.
pub fn saturation_growth(t: f64) -> f64 {
    if t >= FREEZING_FRESH {
        17.27 * (FREEZING_FRESH - 35.86) / (t - 35.86).powi(2)
    } else {
        21.875 * (FREEZING_FRESH - 7.66) / (t - 7.66).powi(2)
    }
}

/// Column water vapour at saturation, kg m⁻². Vapour falls off with height
/// much faster than air (its scale height is ~2 km against ~8 km), so the
/// column holds about a third of what a well-mixed layer would:
/// W_sat ≈ 0.35 · 0.622 · e_s / g, about 38 kg m⁻² at 288 K on Earth.
pub fn saturated_column_water(t: f64, gravity: f64) -> f64 {
    0.35 * WATER_TO_AIR * saturation_vapour_pressure(t) / gravity
}

/// Saturation specific humidity at the surface, kg kg⁻¹.
pub fn saturation_specific_humidity(t: f64, pressure: f64) -> f64 {
    (WATER_TO_AIR * saturation_vapour_pressure(t) / pressure.max(1.0)).min(1.0)
}

/// Mass of a mol of water relative to a mol of air.
pub const WATER_TO_AIR: f64 = 0.622;
/// Even in saturated air, leaves in the sun are a little warmer than the air
/// around them, and lose water to it: the least dryness that they feel, as a
/// share of the air's molecules.
const LEAST_DRYNESS: f64 = 1.0e-3;

/// Dryness that leaves feel in air at temperature `t` (K) and relative humidity
/// `humidity`: the water vapour the air lacks, as a share of its molecules.
pub fn leaf_dryness(t: f64, humidity: f64, pressure: f64) -> f64 {
    let lacks = saturation_vapour_pressure(t) * (1.0 - humidity).max(0.0) / pressure.max(1.0);
    lacks.max(LEAST_DRYNESS)
}

/// Gray infrared optical depth of the atmosphere.
///
/// Calibrated to pre-industrial Earth's greenhouse budget: about half from
/// water vapour, a quarter from clouds, a fifth from CO₂ (280 ppm), the rest
/// from methane. With ~25 kg m⁻² of vapour and 60% cloud this gives τ ≈ 0.82,
/// and with OLR = σT⁴/(1 + ¾τ) a 288 K mean at Earth's 0.30 albedo. Gas terms
/// grow logarithmically with partial pressure and are pressure-broadened, so
/// thin air (Mars) has a weak greenhouse even when it is nearly pure CO₂.
pub fn optical_depth(atm: &Atmosphere, column_water: f64, cloud_fraction: f64) -> f64 {
    let p = atm.pressure_bar();
    let broadening = p.max(1e-6).powf(0.6);
    let co2 = 0.08 * (1.0 + atm.co2 / 4e-5).ln() * broadening;
    let ch4 = 0.01 * (1.0 + atm.ch4 / 1e-7).ln() * broadening;
    // W^0.35 rather than √W: a gentler water-vapour feedback that stands in for
    // the offsetting lapse-rate feedback a single-layer model lacks.
    let h2o = 0.152 * column_water.max(0.0).powf(0.35) * p.max(1e-6).powf(0.3);
    let cloud = 0.35 * cloud_fraction;
    co2 + ch4 + h2o + cloud
}

/// Outgoing longwave radiation of a column, W m⁻².
#[derive(Clone, Copy, Debug)]
pub struct Longwave {
    /// Heat sent to space.
    pub flux: f64,
    /// Its growth per kelvin of surface warming, W m⁻² K⁻¹.
    pub slope: f64,
}

/// Heat a column sends to space with its surface at `t` K, for gray optical
/// depth `tau` and `column_water` kg m⁻² of vapour.
///
/// Part of a surface's glow escapes through the infrared window that water
/// vapour leaves open near 10 µm. Vapour in quantity closes it (its continuum
/// absorbs with the square of the amount). Space then sees only the top of
/// the steam, and saturation fixes the temperature there however hot the
/// ground gets. That is the runaway greenhouse limit (Simpson 1927; Nakajima
/// et al. 1992): a planet that takes in more than [`steam_glow`] cannot
/// balance until its seas are gone.
pub fn outgoing_longwave(t: f64, tau: f64, column_water: f64, gravity: f64) -> Longwave {
    let flux = STEFAN_BOLTZMANN * t.powi(4) / (1.0 + 0.75 * tau);
    let slope = 4.0 * flux / t;
    let steam = steam_glow(gravity);
    if flux <= steam {
        return Longwave { flux, slope };
    }
    let window = (-(column_water / WINDOW_WATER).powi(2)).exp();
    Longwave {
        flux: steam + (flux - steam) * window,
        slope: slope * window,
    }
}

/// Vapour that closes the infrared window to 1/e, kg m⁻².
const WINDOW_WATER: f64 = 70.0;

/// The most heat a steamy sky can send to space, W m⁻²: ~282 on Earth
/// (Goldblatt et al. 2013). Steam turns opaque under a fixed mass of vapour,
/// whose pressure grows with gravity, so heavier worlds glow a little more.
pub fn steam_glow(gravity: f64) -> f64 {
    // Vapour pressure at the glowing level, Pa, and the temperature at which
    // air is saturated at it (Tetens over ice, solved for T).
    let x = (315.0 * gravity / EARTH_GRAVITY / 611.0).ln() / 21.875;
    let t = (FREEZING_FRESH - 7.66 * x) / (1.0 - x);
    STEFAN_BOLTZMANN * t.powi(4)
}

/// Clear-sky scattering albedo of the air itself (Rayleigh), growing with pressure.
pub fn rayleigh_albedo(atm: &Atmosphere) -> f64 {
    (0.04 * (atm.pressure() / BAR).sqrt()).min(0.3)
}

#[cfg(test)]
mod tests {
    use super::*;
    use dirtbox_planet::Preset;

    #[test]
    fn saturation_vapour_pressure_known_points() {
        assert!((saturation_vapour_pressure(273.15) - 611.0).abs() < 1.0);
        assert!((saturation_vapour_pressure(293.15) - 2339.0).abs() < 30.0);
        assert!((saturation_vapour_pressure(373.15) - 101_325.0).abs() < 3000.0);
    }

    #[test]
    fn saturation_growth_is_the_slope_of_the_vapour_pressure() {
        for t in [250.0, 288.0, 310.0] {
            let (a, b) = (
                saturation_vapour_pressure(t - 0.01),
                saturation_vapour_pressure(t + 0.01),
            );
            let slope = (b / a).ln() / 0.02;
            assert!((saturation_growth(t) / slope - 1.0).abs() < 1e-3, "{t}");
        }
    }

    #[test]
    fn clausius_clapeyron_about_seven_percent_per_kelvin() {
        let r = saturated_column_water(289.0, 9.81) / saturated_column_water(288.0, 9.81);
        assert!((1.06..1.075).contains(&r), "{r}");
    }

    #[test]
    fn earth_greenhouse_gives_288_kelvin() {
        let atm = Preset::EarthModern.params().atmosphere;
        let tau = optical_depth(&atm, 25.0, 0.6);
        assert!((0.8..0.9).contains(&tau), "{tau}");
        // Global balance: 1361/4 · (1 − 0.30) = σT⁴/(1 + ¾τ).
        let absorbed: f64 = 1361.0 / 4.0 * 0.70;
        let t = (absorbed * (1.0 + 0.75 * tau) / STEFAN_BOLTZMANN).powf(0.25);
        assert!((t - 288.0).abs() < 3.0, "{t}");
    }

    #[test]
    fn a_steamy_sky_cannot_shed_more_than_its_limit() {
        let glow = steam_glow(EARTH_GRAVITY);
        assert!((275.0..290.0).contains(&glow), "{glow}");
        assert!(steam_glow(2.0 * EARTH_GRAVITY) > glow);
        let atm = Preset::EarthModern.params().atmosphere;
        let sky = |t: f64, humidity: f64| {
            let w = humidity * saturated_column_water(t, EARTH_GRAVITY);
            outgoing_longwave(t, optical_depth(&atm, w, 0.6), w, EARTH_GRAVITY).flux
        };
        // Today's range grows by ~2 W m⁻² per kelvin (Koll & Cronin 2018).
        let slope = (sky(298.0, 0.7) - sky(278.0, 0.7)) / 20.0;
        assert!((1.6..2.6).contains(&slope), "{slope}");
        // Hot, humid air is at the limit; hot, dry air shines past it.
        assert!((sky(345.0, 0.7) - glow).abs() < 5.0);
        assert!(sky(320.0, 0.1) > glow + 50.0);
    }

    #[test]
    fn thin_co2_air_has_a_weak_greenhouse() {
        let mars = Preset::ColdDesert.params().atmosphere;
        assert!(optical_depth(&mars, 0.0, 0.0) < 0.1);
    }
}
