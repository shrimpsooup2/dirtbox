//! Old slabs in the lower mantle, and the flow they drive.
//!
//! A slab lets go of its plate at the bottom of the upper mantle, but goes on
//! sinking for another ~180 Myr, down to the core. All that cold rock draws
//! the mantle above it in, and with it the plates: about half of what drives
//! Earth's plates (Conrad & Lithgow-Bertelloni 2002). It is also a planet's
//! memory of its old trenches. Continents gather over them, and while the
//! flow lasts it keeps squeezing and stretching plates that have stalled.

use std::sync::OnceLock;

use rayon::prelude::*;

use dirtbox_core::Vec3;
use dirtbox_grid::GeodesicGrid;

use crate::physics::{MYR, Physics};

/// Layers the lower mantle is divided into.
const LAYERS: usize = 4;
/// Grid the slabs are gathered on (cells ~900 km wide; flow at such depths
/// is smoother than that).
const SUBDIVISION: u32 = 8;
/// Depth of the core, as a share of the planet's radius (Earth: 2,890 km).
const CORE_DEPTH: f64 = 0.4536;
/// Viscosity of Earth's lower mantle, Pa s.
const LOWER_VISCOSITY: f64 = 3.0e22;
/// Speed at which slabs sink through it, m s⁻¹ (1.2 cm a year, from old
/// slabs seen by seismic tomography: van der Meer et al. 2010).
const SINKING_SPEED: f64 = 3.8e-10;

#[derive(Clone, Debug)]
pub struct DeepMantle {
    /// Weight of cold rock in each layer under each coarse cell, N.
    sinking: Vec<[f64; LAYERS]>,
    /// Velocity of the mantle right under the plates at each world cell,
    /// m s⁻¹.
    pub flow: Vec<Vec3>,
}

fn coarse() -> &'static GeodesicGrid {
    static GRID: OnceLock<GeodesicGrid> = OnceLock::new();
    GRID.get_or_init(|| GeodesicGrid::new(SUBDIVISION))
}

/// Thickness of a layer, m.
fn thickness(physics: &Physics) -> f64 {
    (CORE_DEPTH * physics.radius - physics.slab_reach()) / LAYERS as f64
}

fn sinking_speed(physics: &Physics, temperature: f64) -> f64 {
    SINKING_SPEED / physics.relative_viscosity(temperature)
}

impl DeepMantle {
    pub fn new(cells: usize) -> Self {
        Self {
            sinking: vec![[0.0; LAYERS]; coarse().cell_count()],
            flow: vec![Vec3::ZERO; cells],
        }
    }

    /// A slab of the given weight (N) enters the lower mantle at `x`.
    pub(crate) fn add(&mut self, x: Vec3, weight: f64) {
        self.sinking[coarse().locate(x) as usize][0] += weight;
    }

    /// Fills the lower mantle at `x` with what a trench there would have sent
    /// down for as long as slabs take to reach the core. `rate` is the weight
    /// it sends down, N s⁻¹.
    pub(crate) fn add_past(&mut self, x: Vec3, rate: f64, physics: &Physics, temperature: f64) {
        let stay = thickness(physics) / sinking_speed(physics, temperature);
        for w in &mut self.sinking[coarse().locate(x) as usize] {
            *w += rate * stay;
        }
    }

    /// Slabs sink for `dt` Myr. They have warmed up by the time they reach
    /// the core.
    pub(crate) fn sink(&mut self, physics: &Physics, temperature: f64, dt: f64) {
        let way = sinking_speed(physics, temperature) * dt * MYR;
        let leaving = 1.0 - (-way / thickness(physics)).exp();
        for w in &mut self.sinking {
            for k in (0..LAYERS).rev() {
                let down = w[k] * leaving;
                w[k] -= down;
                if k + 1 < LAYERS {
                    w[k + 1] += down;
                }
            }
        }
    }

    /// Works out the flow under the plates: slow viscous (Stokes) flow
    /// towards every sinking weight, below a surface free to slide.
    pub(crate) fn refresh_flow(
        &mut self,
        grid: &GeodesicGrid,
        physics: &Physics,
        temperature: f64,
    ) {
        let grid8 = coarse();
        let radius = physics.radius;
        let viscosity = LOWER_VISCOSITY * physics.relative_viscosity(temperature);
        let sources: Vec<(Vec3, f64, f64)> = grid8
            .cells()
            .flat_map(|c| {
                let layers = self.sinking[c as usize];
                (0..LAYERS).filter(move |&k| layers[k] > 0.0).map(move |k| {
                    let depth = physics.slab_reach() + (k as f64 + 0.5) * thickness(physics);
                    (grid8.position(c), depth, layers[k])
                })
            })
            .collect();
        let at: Vec<Vec3> = (0..grid8.cell_count())
            .into_par_iter()
            .map(|i| {
                let x = grid8.position(i as u32);
                sources.iter().fold(Vec3::ZERO, |sum, &(s, depth, weight)| {
                    // A point force F at depth d and its mirror image draw
                    // the surface in at F·r·d / (4πη·R³).
                    let to = s * (radius - depth) - x * radius;
                    let along = to - x * to.dot(x);
                    let far = to.length();
                    sum + along
                        * (weight * depth / (4.0 * std::f64::consts::PI * viscosity * far.powi(3)))
                })
            })
            .collect();
        self.flow = (0..grid.cell_count())
            .into_par_iter()
            .map(|i| {
                let x = grid.position(i as u32);
                let (cells, weights) = crate::corners_around(grid8, grid8.locate(x), x);
                let v = cells
                    .iter()
                    .zip(weights)
                    .fold(Vec3::ZERO, |v, (&c, w)| v + at[c as usize] * w);
                v - x * v.dot(x)
            })
            .collect();
    }

    /// All cold rock on its way down, N.
    pub fn weight(&self) -> f64 {
        self.sinking.iter().flatten().sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use dirtbox_planet::Preset;

    #[test]
    fn old_slabs_draw_the_mantle_in_at_plate_speeds() {
        let physics = Physics::new(&Preset::EarthModern.params(), 2_700.0);
        let t = crate::physics::EARTH_MANTLE_TEMPERATURE;
        let grid = GeodesicGrid::new(16);
        let mut deep = DeepMantle::new(grid.cell_count());
        // A trench 6,000 km long, taking in 5 cm of old plate a year.
        let per_metre = physics.slab_weight(90e3, t) * 5.0 * 0.01 / 3.156e7;
        for k in 0..12 {
            let a = (k as f64 - 5.5) * 500e3 / physics.radius;
            deep.add_past(
                Vec3::new(a.cos(), 0.0, a.sin()),
                per_metre * 500e3,
                &physics,
                t,
            );
        }
        deep.refresh_flow(&grid, &physics, t);
        let speed = |lon: f64| {
            let x = Vec3::new(lon.cos(), lon.sin(), 0.0);
            let v = deep.flow[grid.locate(x) as usize];
            // Towards the trench is towards smaller longitude.
            v.dot(Vec3::new(lon.sin(), -lon.cos(), 0.0)) * 3.156e9
        };
        let (near, far) = (speed(0.25), speed(1.5));
        assert!((0.5..8.0).contains(&near), "{near} cm/yr near the trench");
        assert!(far > 0.0 && far < 0.4 * near, "{far} cm/yr far away");
        // It dies away once the last slab has reached the core.
        let before = deep.weight();
        deep.sink(&physics, t, 40.0);
        assert!(deep.weight() > 0.6 * before);
        for _ in 0..50 {
            deep.sink(&physics, t, 10.0);
        }
        assert!(deep.weight() < 0.05 * before);
    }
}
