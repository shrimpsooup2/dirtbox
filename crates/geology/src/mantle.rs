//! The mantle: its heat over the planet's life, warm and cool regions under
//! the plates, and the plumes that rise from its base.

use dirtbox_core::{Rng, Vec3};
use dirtbox_grid::GeodesicGrid;
use dirtbox_planet::PlanetParams;

use crate::deep::DeepMantle;
use crate::physics::{
    CONDUCTIVITY, MANTLE_DENSITY, MYR, Physics, ROCK_HEAT_CAPACITY, radiogenic_heat,
};

/// Share of a rocky planet's mass that is mantle.
const MANTLE_SHARE: f64 = 0.675;
/// Specific heat of the mantle, J kg⁻¹ K⁻¹.
const MANTLE_HEAT_CAPACITY: f64 = 1_200.0;
/// Radioactive heating of Earth's mantle today, W kg⁻¹ (~32 TW in all).
/// Measurements suggest a little less (15–25 TW); simple cooling laws need
/// this much to arrive at today's mantle temperature.
const EARTH_RADIOGENIC: f64 = 7.9e-12;
/// Mantle temperature soon after the planet formed, K.
const PRIMORDIAL_TEMPERATURE: f64 = 2_050.0;
/// Moving plates carry this many times more heat out than a stagnant lid
/// passes, because young ocean floor is thin and hot.
const PLATE_COOLING: f64 = 1.9;
/// Depth of the layer whose warmth is tracked cell by cell, m.
const WARM_LAYER: f64 = 660e3;
/// Depth range whose thermal swelling lifts the surface, m.
const LIFT_LAYER: f64 = 300e3;
/// How fast mantle flow evens out warm and cool regions, m² s⁻¹.
const STIRRING: f64 = 1.0e-3;
/// Plumes rising per Myr on Earth, and how long they last, Myr.
const PLUME_BIRTHS: f64 = 1.0 / 13.0;
const PLUME_LIFE: f64 = 130.0;
/// Heat carried by a middling plume, W (Hawaii ~3e11).
const PLUME_HEAT: f64 = 1.6e11;
/// Melt made per joule of plume heat under thin lithosphere, kg.
const MELT_PER_JOULE: f64 = 5.0e-8;
/// Melt in a middling plume head, kg (~1 million km³ of flood basalt).
const HEAD_MELT: f64 = 3.0e18;

/// A narrow column of hot rock rising from the base of the mantle.
#[derive(Clone, Debug)]
pub struct Plume {
    /// Unique number.
    pub id: u32,
    /// Where it reaches the lithosphere (unit vector, fixed in the mantle).
    pub position: Vec3,
    /// Heat it carries, W.
    pub heat: f64,
    pub born: f64,
    pub dies: f64,
    /// Melt still to erupt from its mushroom-shaped head, kg.
    pub head: f64,
}

impl Plume {
    /// Melt from the plume's tail under lithosphere `lid` m thick, kg s⁻¹.
    /// A thick lid stops the plume deep down, where it hardly melts.
    pub fn melt_rate(&self, lid: f64) -> f64 {
        self.heat * MELT_PER_JOULE * (1.6 * (1.0 - lid / 150e3)).max(0.03)
    }
}

#[derive(Clone, Debug)]
pub struct Mantle {
    /// Potential temperature of the mantle, K.
    pub temperature: f64,
    /// Age of the planet, Gyr.
    pub age: f64,
    /// Radioactive elements relative to Earth's.
    pub radiogenic: f64,
    /// How much warmer than average the upper mantle is under each world
    /// cell, K.
    pub warmth: Vec<f64>,
    pub plumes: Vec<Plume>,
    pub(crate) next_plume: u32,
    /// Rock taken in at trenches minus rock melted out, kg.
    pub rock: f64,
    /// Carbon taken in at trenches minus carbon breathed out, mol.
    pub carbon: f64,
    /// Mean heat flow through the surface, W m⁻².
    pub heat_flow: f64,
    /// Old slabs in the lower mantle and the flow they drive.
    pub deep: DeepMantle,
}

impl Mantle {
    /// The mantle of a planet of the given age, from its thermal history:
    /// it starts hot, and loses heat through moving plates or a stagnant lid
    /// while its radioactive elements decay.
    pub fn new(grid: &GeodesicGrid, planet: &PlanetParams, physics: &Physics) -> Self {
        let mass = MANTLE_SHARE * planet.body.mass();
        let area = planet.body.surface_area();
        let step: f64 = 0.005; // Gyr
        let mut t = PRIMORDIAL_TEMPERATURE;
        let mut age = 0.05;
        while age < planet.interior.age {
            let dt = step.min(planet.interior.age - age).max(1e-6);
            let heating = EARTH_RADIOGENIC * planet.interior.radiogenic * radiogenic_heat(age);
            let loss = physics.basal_heat(t) * smooth_regime(physics.mobility(t)) * area / mass;
            t += (heating - loss) / MANTLE_HEAT_CAPACITY * dt * 1e3 * MYR;
            age += dt;
        }
        Self {
            temperature: t,
            age: planet.interior.age,
            radiogenic: planet.interior.radiogenic,
            warmth: vec![0.0; grid.cell_count()],
            plumes: Vec::new(),
            next_plume: 0,
            rock: 0.0,
            carbon: 0.0,
            heat_flow: physics.basal_heat(t) * smooth_regime(physics.mobility(t)),
            deep: DeepMantle::new(grid.cell_count()),
        }
    }

    /// Heat of radioactive decay in the mantle, W kg⁻¹.
    pub fn heating(&self) -> f64 {
        EARTH_RADIOGENIC * self.radiogenic * radiogenic_heat(self.age)
    }

    /// Height the surface is held up by a warm mantle beneath, m.
    pub fn lift(&self, warmth: f64) -> f64 {
        crate::physics::EXPANSIVITY * warmth * LIFT_LAYER
    }

    /// Advances the mantle by `dt` Myr. `lid` is the lithosphere thickness
    /// over each world cell, m, and `chill` the heat that sinking slabs took
    /// from the upper mantle there, J.
    pub(crate) fn step(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        physics: &Physics,
        lid: &[f64],
        chill: &[f64],
        dt: f64,
    ) {
        let seconds = dt * MYR;
        let r2 = physics.radius * physics.radius;
        let span = self.temperature - physics.surface_temperature;
        let n = grid.cell_count();
        let total_area: f64 = grid.cells().map(|c| grid.area(c)).sum();
        let flow: Vec<f64> = lid.iter().map(|&l| CONDUCTIVITY * span / l).collect();
        let mean_flow = grid
            .cells()
            .map(|c| flow[c as usize] * grid.area(c))
            .sum::<f64>()
            / total_area;
        self.heat_flow = mean_flow;

        // The whole mantle: decay heats it, the surface cools it.
        let mass = MANTLE_SHARE * planet.body.mass();
        let net = self.heating() * mass - mean_flow * total_area * r2;
        self.temperature += net / (mass * MANTLE_HEAT_CAPACITY) * seconds;
        self.age += dt * 1e-3;

        // Region by region. A young plate's heat comes out of the plate
        // itself as it cools, not from the mantle beneath it. What cools the
        // upper mantle is dripping from the base of old plates and, above
        // all, cold slabs sinking through it. Where neither happens, as under
        // a great continent far from any trench, it slowly warms.
        let capacity = MANTLE_DENSITY * ROCK_HEAT_CAPACITY * WARM_LAYER;
        for c in grid.cells() {
            let i = c as usize;
            let lost = physics.heat_from_below(lid[i], self.temperature, self.warmth[i]);
            self.warmth[i] -= (lost * seconds + chill[i] / (grid.area(c) * r2)) / capacity;
        }
        for p in &self.plumes {
            let c = grid.locate(p.position);
            self.warmth[c as usize] += p.heat * seconds / (capacity * grid.area(c) * r2);
        }
        // Stirring by mantle flow (explicit diffusion in stable sub-steps).
        let spacing = (4.0 * std::f64::consts::PI / n as f64).sqrt() * physics.radius;
        let stirring = STIRRING * physics.vigour;
        let steps = (stirring * seconds * 5.0 / (spacing * spacing))
            .ceil()
            .max(1.0) as usize;
        let h = seconds / steps as f64;
        for _ in 0..steps {
            let old = self.warmth.clone();
            for c in grid.cells() {
                let i = c as usize;
                let range = grid.neighbour_range(c);
                let mut flux = 0.0;
                for k in range {
                    let j = grid.neighbour_ids()[k] as usize;
                    flux += (old[j] - old[i]) * grid.edge_lengths()[k] / grid.centre_distances()[k];
                }
                self.warmth[i] += stirring * h * flux / (grid.area(c) * r2);
            }
        }
        let mean = grid
            .cells()
            .map(|c| self.warmth[c as usize] * grid.area(c))
            .sum::<f64>()
            / total_area;
        self.warmth.iter_mut().for_each(|w| *w -= mean);
    }

    /// Plumes fade and new ones rise. Returns the ids of the new ones.
    pub(crate) fn step_plumes(
        &mut self,
        physics: &Physics,
        now: f64,
        dt: f64,
        rng: &mut Rng,
    ) -> Vec<u32> {
        self.plumes.retain(|p| p.dies > now);
        // Plumes carry heat from the core; a larger planet has a larger core
        // boundary, and an old cold one feeds fewer.
        let size = (physics.radius / dirtbox_core::consts::EARTH_RADIUS).powi(2);
        let heat = (self.radiogenic * radiogenic_heat(self.age))
            .sqrt()
            .min(3.0);
        let mut expected = PLUME_BIRTHS * size * heat * physics.vigour * dt;
        let mut born = Vec::new();
        while expected > 0.0 {
            if rng.chance(expected.min(1.0)) {
                let z = rng.range_f64(-1.0, 1.0);
                let lon = rng.range_f64(0.0, std::f64::consts::TAU);
                let r = (1.0 - z * z).sqrt();
                let position = Vec3::new(r * lon.cos(), r * lon.sin(), z);
                let strength = (0.6 * rng.normal()).exp();
                let head = HEAD_MELT * (0.8 * rng.normal()).exp();
                let life = PLUME_LIFE * rng.range_f64(0.4, 1.6);
                born.push(self.add_plume(position, strength, head, now, life));
            }
            expected -= 1.0;
        }
        born
    }

    /// Starts a plume of `strength` (1 = middling) with `head` kg of melt in
    /// its head. Returns its id.
    pub fn add_plume(
        &mut self,
        position: Vec3,
        strength: f64,
        head: f64,
        now: f64,
        life: f64,
    ) -> u32 {
        let id = self.next_plume;
        self.next_plume += 1;
        self.plumes.push(Plume {
            id,
            position: position.normalized(),
            heat: PLUME_HEAT * strength,
            born: now,
            dies: now + life,
            head,
        });
        id
    }
}

/// Heat-loss multiplier between a stagnant lid (1) and moving plates.
fn smooth_regime(mobility: f64) -> f64 {
    let x = (mobility - 1.0).clamp(0.0, 0.5) / 0.5;
    1.0 + (PLATE_COOLING - 1.0) * x
}

#[cfg(test)]
mod tests {
    use super::*;
    use dirtbox_planet::Preset;

    fn mantle(preset: Preset, water: f64) -> (Mantle, Physics) {
        let planet = preset.params();
        let physics = Physics::new(&planet, water);
        (
            Mantle::new(&GeodesicGrid::new(2), &planet, &physics),
            physics,
        )
    }

    #[test]
    fn thermal_history_ends_near_earths_mantle_temperature() {
        let (m, p) = mantle(Preset::EarthModern, 2_700.0);
        assert!(
            (m.temperature - crate::physics::EARTH_MANTLE_TEMPERATURE).abs() < 30.0,
            "{}",
            m.temperature
        );
        assert!((0.06..0.10).contains(&m.heat_flow), "{}", m.heat_flow);
        assert!(p.mobility(m.temperature) > 2.0);
        // The young Earth was 100–300 K hotter inside.
        let (young, _) = mantle(Preset::EarlyEarth, 2_700.0);
        let hotter = young.temperature - m.temperature;
        assert!((80.0..320.0).contains(&hotter), "{hotter}");
    }

    #[test]
    fn small_dry_worlds_lock_up() {
        let (m, p) = mantle(Preset::ColdDesert, 50.0);
        assert!(p.mobility(m.temperature) < 1.0, "{} K", m.temperature);
        let (m, p) = mantle(Preset::SuperEarth, 2_700.0);
        assert!(p.mobility(m.temperature) > 2.0, "{} K", m.temperature);
    }
}
