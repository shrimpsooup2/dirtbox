//! Moons, and the tides that moons and stars raise (design §4.10).
//!
//! Every body in the sky stretches the planet along the line between them, by
//! an amount that grows with its mass and falls with the cube of its distance.
//! The planet turns under that bulge, so its seas rise and fall twice a turn.
//! A world that keeps one face to the body that pulls it has no tides from it.

use std::f64::consts::{PI, TAU};

use dirtbox_core::consts::{AU, G};

use crate::params::PlanetParams;
use crate::stars::Arrangement;

/// Mass of Earth's Moon, kg, and its mean distance, km.
pub const LUNA_MASS: f64 = 7.342e22;
pub const LUNA_DISTANCE: f64 = 384_400.0;
/// Density of a rocky moon, kg m⁻³.
const MOON_DENSITY: f64 = 3_340.0;
/// How much of the pull shows as tides: the solid planet yields too.
const SOLID_YIELDS: f64 = 0.69;

/// A moon on a circular orbit above the equator, circling with the planet's spin.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moon {
    /// Mass relative to Earth's Moon.
    pub mass: f64,
    /// Distance between the centres, km.
    pub distance_km: f64,
}

impl Moon {
    pub fn luna() -> Self {
        Self {
            mass: 1.0,
            distance_km: LUNA_DISTANCE,
        }
    }

    /// Radius of a rocky moon of this mass, m.
    pub fn radius(&self) -> f64 {
        (3.0 * self.mass * LUNA_MASS / (4.0 * PI * MOON_DENSITY)).cbrt()
    }

    /// Time to circle the planet once, s.
    pub fn period(&self, planet: &PlanetParams) -> f64 {
        let gm = G * (planet.body.mass() + self.mass * LUNA_MASS);
        TAU * ((self.distance_km * 1e3).powi(3) / gm).sqrt()
    }
}

/// The tides of the open sea.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Tides {
    /// Height between low and high water when all bodies pull together (spring
    /// tides), and when they pull against each other (neap tides), m.
    pub spring: f64,
    pub neap: f64,
    /// Time between high waters of the strongest tide, s (0 without tides).
    pub period: f64,
}

impl PlanetParams {
    /// Closest and farthest that a moon can orbit, km: inside the first the
    /// planet's pull tears it apart (Roche), and beyond the second the star
    /// pulls it away (half the Hill radius).
    pub fn moon_range_km(&self) -> (f64, f64) {
        let nearest = 2.44 * self.body.radius_km * (self.body.density / MOON_DENSITY).cbrt();
        let closest = self.orbit.semi_major_axis * AU * (1.0 - self.orbit.eccentricity);
        let hill = closest * (G * self.body.mass() / (3.0 * self.central_gm())).cbrt();
        (nearest, 0.5 * hill / 1e3)
    }

    /// The tides that this planet's moons and stars raise on its open sea.
    pub fn tides(&self) -> Tides {
        let radius = self.body.radius();
        let spin = self.rotation_rate();
        // Height range and rate, rad s⁻¹, of each body's tide.
        let pull = |gm: f64, distance: f64, orbits: f64| {
            let range = 1.5 * SOLID_YIELDS * radius * gm / (G * self.body.mass())
                * (radius / distance).powi(3);
            (range, (spin - orbits).abs())
        };
        let year = TAU / self.year_seconds();
        let mut pulls = vec![pull(
            self.central_gm(),
            self.orbit.semi_major_axis * AU,
            year,
        )];
        if let Some(c) = &self.companion
            && c.arrangement == Arrangement::Distant
        {
            pulls.push(pull(c.star.gm(), c.separation * AU, 0.0));
        }
        for moon in self.bound_moons() {
            pulls.push(pull(
                G * moon.mass * LUNA_MASS,
                moon.distance_km * 1e3,
                TAU / moon.period(self),
            ));
        }
        // A bulge that never moves is no tide.
        pulls.retain(|&(_, rate)| rate > 1e-9);
        let Some(&(strongest, rate)) = pulls.iter().max_by(|a, b| a.0.total_cmp(&b.0)) else {
            return Tides::default();
        };
        let spring: f64 = pulls.iter().map(|p| p.0).sum();
        Tides {
            spring,
            neap: (2.0 * strongest - spring).max(0.0),
            period: PI / rate,
        }
    }

    /// The moons that the planet can keep; see [`Self::moon_range_km`].
    pub fn bound_moons(&self) -> impl Iterator<Item = &Moon> {
        let (nearest, farthest) = self.moon_range_km();
        self.moons
            .iter()
            .filter(move |m| (nearest..=farthest).contains(&m.distance_km))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Preset;

    #[test]
    fn earth_has_its_tides() {
        let p = Preset::EarthModern.params();
        let t = p.tides();
        // The Moon raises 0.54 m and the Sun 0.25 m, less what the rock yields.
        assert!((t.spring - 0.69 * 0.78).abs() < 0.03, "{t:?}");
        assert!((t.neap - 0.69 * 0.29).abs() < 0.03, "{t:?}");
        assert!((t.period / 3600.0 - 12.42).abs() < 0.05, "{t:?}");
        let month = p.moons[0].period(&p) / 86_400.0;
        assert!((month - 27.4).abs() < 0.3, "{month}");
    }

    #[test]
    fn a_locked_world_without_a_moon_has_no_tides() {
        let mut p = Preset::TidallyLocked.params();
        assert_eq!(p.tides(), Tides::default());
        // Its star is so close that a moon has little room, but some.
        let (near, far) = p.moon_range_km();
        assert!(near < far, "{near} {far}");
        p.moons.push(Moon {
            mass: 0.1,
            distance_km: 0.5 * (near + far),
        });
        p.validate().unwrap();
        assert!(p.tides().spring > 0.0);
    }

    #[test]
    fn a_closer_moon_pulls_harder() {
        let mut p = Preset::EarthModern.params();
        let far = p.tides().spring;
        p.moons[0].distance_km *= 0.5;
        assert!(p.tides().spring > 4.0 * far);
        // Torn apart, or lost to the star: only the star's own tide is left.
        for gone in [10_000.0, 1.5e6] {
            p.moons[0].distance_km = gone;
            assert_eq!(p.bound_moons().count(), 0);
            assert!((p.tides().period / 3600.0 - 12.0).abs() < 0.01);
        }
    }
}
