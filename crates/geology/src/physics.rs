//! The physics of floating, cooling, flowing rock (SI units throughout).
//!
//! The lithosphere is a stiff, cold lid on a hot, slowly flowing mantle. Its
//! height follows from isostasy (light or thick crust floats higher; a thick
//! cold lid pulls it down). Its driving and resisting forces follow from its
//! density and strength.

use dirtbox_core::consts::{EARTH_GRAVITY, SEA_WATER_DENSITY};
use dirtbox_planet::PlanetParams;

use crate::rock::{BASALT, Column, DENSITY, ROCKS};

/// Seconds in a million years.
pub const MYR: f64 = 3.155_76e13;

/// Density of the hot mantle that everything floats on, kg m⁻³.
pub const MANTLE_DENSITY: f64 = 3_300.0;
/// Thermal expansivity of the mantle, K⁻¹.
pub const EXPANSIVITY: f64 = 3.2e-5;
/// Thermal conductivity of the lithosphere, W m⁻¹ K⁻¹.
pub const CONDUCTIVITY: f64 = 3.5;
/// Specific heat of rock, J kg⁻¹ K⁻¹.
pub const ROCK_HEAT_CAPACITY: f64 = 1_170.0;
/// Potential temperature of Earth's mantle today, K (1,350 °C).
pub const EARTH_MANTLE_TEMPERATURE: f64 = 1_623.0;
/// Mean surface temperature assumed when no climate is given, K.
pub const SURFACE_TEMPERATURE: f64 = 288.0;
/// Average viscosity of the mantle that sinking slabs push through, on Earth
/// today, Pa s.
const EARTH_MANTLE_VISCOSITY: f64 = 3.0e21;
/// Viscosity of the weak layer under the plates (asthenosphere), Pa s.
const EARTH_ASTHENOSPHERE_VISCOSITY: f64 = 1.2e20;
/// Depth of the bottom of the asthenosphere, m.
const ASTHENOSPHERE_BASE: f64 = 350e3;
/// Activation energy of mantle creep, J mol⁻¹.
const CREEP_ACTIVATION: f64 = 300e3;
const GAS_CONSTANT: f64 = 8.314;
/// Heat that small-scale convection feeds into the base of a plate on Earth
/// today, W m⁻². Balancing conduction, it sets how thick old plates get
/// (~110 km).
const EARTH_BASAL_HEAT: f64 = 0.042;
/// Thickness of ocean crust melted at Earth's ridges today, m.
const EARTH_RIDGE_CRUST: f64 = 7_000.0;
/// Extra mantle heat (K) that doubles the melt at a ridge.
const RIDGE_MELT_RANGE: f64 = 110.0;
/// Friction on faults in dry rock (Byerlee's law).
const DRY_FRICTION: f64 = 0.6;
/// Effective friction on plate-boundary faults soaked in water: high fluid
/// pressure and weak wet minerals (clays, serpentine) lubricate them. Gives
/// the 2–3 × 10¹² N per metre measured on Earth's trenches.
const WET_FRICTION: f64 = 0.045;
/// Share of friction that ordinary groundwater pressure takes off in rock
/// that no fault has weakened.
const PORE_RELIEF: f64 = 0.37;
/// Strength of a lithosphere L thick: friction carries the cold top 40%,
/// and creep of the warmer rock below bears about as much again, so the
/// force is 2 · ½ · μ ρ g (0.4 L)².
const STRENGTH_SHAPE: f64 = 0.16;
/// Water layer (spread over the whole planet) at which rocks are half way
/// to soaked, m.
const HYDRATION_DEPTH: f64 = 200.0;
/// Rock is about this much weaker pulled apart than pushed together.
pub const TENSILE_STRENGTH: f64 = 0.45;
/// How deep slabs reach before the stiffer lower mantle carries them, as a
/// share of the planet's radius (Earth: 660 km).
const SLAB_REACH: f64 = 0.1036;
/// Pressure at which basalt turns into dense eclogite, Pa.
const ECLOGITE_PRESSURE: f64 = 1.5e9;
/// Temperature at which crustal rock starts to flow, K.
const CRUST_FLOWS_AT: f64 = 900.0;

/// Radioactive heat of granite, W m⁻³.
pub const GRANITE_HEAT: f64 = 1.1e-6;

/// Constants of one planet, derived from its parameters.
#[derive(Clone, Debug)]
pub struct Physics {
    /// Planet radius, m.
    pub radius: f64,
    /// Gravity, m s⁻².
    pub gravity: f64,
    /// Mean surface temperature, K.
    pub surface_temperature: f64,
    /// Friction coefficient on plate-boundary faults, from how wet the
    /// planet is.
    pub friction: f64,
    /// Friction coefficient of rock without such faults.
    pub intact_friction: f64,
    /// Player's multiplier on mantle flow.
    pub vigour: f64,
}

impl Physics {
    /// `water_layer` is the planet's surface water spread evenly, m.
    pub fn new(planet: &PlanetParams, water_layer: f64) -> Self {
        let wet = water_layer.max(0.0) / (water_layer.max(0.0) + HYDRATION_DEPTH);
        Self {
            radius: planet.body.radius(),
            gravity: planet.body.gravity(),
            surface_temperature: SURFACE_TEMPERATURE,
            friction: DRY_FRICTION * (WET_FRICTION / DRY_FRICTION).powf(wet),
            intact_friction: DRY_FRICTION * (1.0 - PORE_RELIEF * wet),
            vigour: planet.interior.vigour,
        }
    }

    /// Share of a layer's thickness that shows above the mantle: buoyancy of
    /// the crust as extra height, m.
    pub fn crust_buoyancy(&self, column: &Column) -> f64 {
        (0..ROCKS)
            .map(|i| column.0[i] * (1.0 / DENSITY[i] - 1.0 / MANTLE_DENSITY))
            .sum()
    }

    /// Shrinkage of the cooling lithosphere per metre of its thickness
    /// (its geotherm runs from the surface to the mantle temperature).
    pub fn contraction(&self, mantle_temperature: f64) -> f64 {
        0.5 * EXPANSIVITY * (mantle_temperature - self.surface_temperature).max(0.0)
    }

    /// Height of the rock surface above the free surface of the mantle, with
    /// no water on it, m.
    pub fn dry_height(&self, column: &Column, lid: f64, mantle_temperature: f64) -> f64 {
        self.crust_buoyancy(column) - lid * self.contraction(mantle_temperature)
    }

    /// Height once the sea has pressed the crust down, m. `sea` is the sea
    /// surface on the same scale.
    pub fn wet_height(&self, dry: f64, sea: f64) -> f64 {
        if dry >= sea {
            dry
        } else {
            let r = SEA_WATER_DENSITY / MANTLE_DENSITY;
            (dry - r * sea) / (1.0 - r)
        }
    }

    /// Inverse of [`wet_height`](Self::wet_height).
    pub fn unload(&self, height: f64, sea: f64) -> f64 {
        if height >= sea {
            height
        } else {
            let r = SEA_WATER_DENSITY / MANTLE_DENSITY;
            height * (1.0 - r) + r * sea
        }
    }

    /// Gravitational push of a column on its neighbours, N per metre of
    /// boundary, relative to bare mantle: ridges and plateaus push outward,
    /// old ocean floor is pushed on. `height` is the rock surface and `sea`
    /// the sea surface above the free mantle surface, m; `lift` is the part
    /// of the height held up by hot mantle beneath.
    pub fn push(
        &self,
        column: &Column,
        lid: f64,
        height: f64,
        sea: f64,
        lift: f64,
        mantle_temperature: f64,
    ) -> f64 {
        // First moment of density anomalies about the free mantle surface.
        let mut moment = 0.0;
        if height < sea {
            moment += SEA_WATER_DENSITY * (sea * sea - height * height) / 2.0;
        }
        let mut top = height;
        // Light cover on top, dense basalt at the bottom.
        for r in [
            crate::rock::SEDIMENT,
            crate::rock::CARBONATE,
            crate::rock::GRANITE,
            BASALT,
        ] {
            let bottom = top - column.0[r] / DENSITY[r];
            moment += DENSITY[r] * (top * top - bottom * bottom) / 2.0;
            top = bottom;
        }
        moment += MANTLE_DENSITY * top * top / 2.0;
        let cold = MANTLE_DENSITY * self.contraction(mantle_temperature) * lid;
        moment += cold * (height - lid / 3.0);
        // Hot, light mantle under a swell is a mass deficit ~200 km down.
        moment += MANTLE_DENSITY * lift * 200e3;
        moment * self.gravity
    }

    /// Mantle viscosity relative to Earth's today.
    pub fn relative_viscosity(&self, temperature: f64) -> f64 {
        (CREEP_ACTIVATION / GAS_CONSTANT * (1.0 / temperature - 1.0 / EARTH_MANTLE_TEMPERATURE))
            .exp()
            / self.vigour
    }

    /// Heat delivered to the base of the lithosphere, W m⁻² (boundary-layer
    /// theory: ∝ ΔT^4/3 (g/η)^1/3).
    pub fn basal_heat(&self, temperature: f64) -> f64 {
        let dt = (temperature / EARTH_MANTLE_TEMPERATURE).max(0.0);
        EARTH_BASAL_HEAT
            * dt.powf(8.0 / 3.0)
            * (self.gravity / EARTH_GRAVITY / self.relative_viscosity(temperature)).cbrt()
    }

    /// Lithosphere thickness where conduction balances `basal_heat`, m.
    pub fn settled_lid(&self, temperature: f64) -> f64 {
        CONDUCTIVITY * (temperature - self.surface_temperature).max(1.0)
            / self.basal_heat(temperature)
    }

    /// Advances the thickness of a cooling lithosphere by `dt` seconds.
    /// Conduction thickens it (∝ √age when young) and heat from below thins
    /// it, so it settles at a balance. Mantle flow under a plate only sets in
    /// once the cold layer is thick enough to drip: its Rayleigh number grows
    /// as L³, so young plates cool almost undisturbed.
    pub fn cool_lid(&self, lid: f64, temperature: f64, heat_below: f64, dt: f64) -> f64 {
        let span = (temperature - self.surface_temperature).max(1.0);
        let c = 2.0 / (MANTLE_DENSITY * ROCK_HEAT_CAPACITY * span);
        // d(L²)/dt = 2c(kΔT − qL): exact for L² with q·L held over the step,
        // solved implicitly so it cannot overshoot the balance.
        let a = 2.0 * c * CONDUCTIVITY * span * dt;
        let settled = CONDUCTIVITY * span / heat_below.max(1e-6);
        let onset = (lid / settled).min(1.0).powi(3);
        let b = c * heat_below * onset * dt;
        // L'² + 2bL' − (L² + a) = 0
        -b + (b * b + lid * lid + a).sqrt()
    }

    /// Heat the mantle gives to a lithosphere `lid` thick above a region
    /// `warmth` K warmer than average, W m⁻² (see [`cool_lid`](Self::cool_lid)).
    pub fn heat_from_below(&self, lid: f64, temperature: f64, warmth: f64) -> f64 {
        let heat = self.basal_heat(temperature + warmth);
        let settled = CONDUCTIVITY * (temperature - self.surface_temperature).max(1.0) / heat;
        heat * (lid / settled).min(1.0).powi(3)
    }

    /// Heat a slab of the given weight (N) in the mantle still needs to warm
    /// up to its surroundings, J.
    pub fn slab_cold(&self, weight: f64) -> f64 {
        weight / self.gravity * ROCK_HEAT_CAPACITY / EXPANSIVITY
    }

    /// Thickness of ocean crust that melts out at a spreading ridge, m.
    /// Hotter mantle melts more; stronger gravity squeezes melting shallower.
    pub fn ridge_crust(&self, temperature: f64) -> f64 {
        let melt = 1.0 + (temperature - EARTH_MANTLE_TEMPERATURE) / RIDGE_MELT_RANGE;
        EARTH_RIDGE_CRUST * melt.max(0.05) * EARTH_GRAVITY / self.gravity
    }

    /// Carbon in ridge magma relative to Earth's today. The column that
    /// melts and the share of it that melts both grow in step, so the crust
    /// grows with the square of the column its carbon comes from.
    pub fn ridge_dilution(&self, temperature: f64) -> f64 {
        (EARTH_RIDGE_CRUST / self.ridge_crust(temperature)).sqrt()
    }

    /// Force per metre needed to slide on a plate-boundary fault through a
    /// lithosphere `lid` thick, N m⁻¹.
    pub fn strength(&self, lid: f64) -> f64 {
        STRENGTH_SHAPE * self.friction * MANTLE_DENSITY * self.gravity * lid * lid
    }

    /// Force per metre needed to break unfaulted lithosphere, N m⁻¹.
    pub fn intact_strength(&self, lid: f64) -> f64 {
        STRENGTH_SHAPE * self.intact_friction * MANTLE_DENSITY * self.gravity * lid * lid
    }

    /// Drag of the mantle on a plate's base, Pa per (m s⁻¹). Thick continental
    /// roots leave a thinner weak layer to slide on.
    pub fn basal_drag(&self, lid: f64, temperature: f64) -> f64 {
        let channel = (ASTHENOSPHERE_BASE - lid).max(60e3);
        EARTH_ASTHENOSPHERE_VISCOSITY * self.relative_viscosity(temperature) / channel
    }

    /// Resistance of the mantle to a sinking slab, Pa s per metre of trench.
    pub fn slab_drag(&self, temperature: f64) -> f64 {
        6.0 * EARTH_MANTLE_VISCOSITY * self.relative_viscosity(temperature)
    }

    /// Weight of cold lithosphere in the hot mantle, N per m² of plate.
    pub fn slab_weight(&self, lid: f64, temperature: f64) -> f64 {
        MANTLE_DENSITY * self.contraction(temperature) * lid * self.gravity
    }

    /// Depth to which slabs pull on their plates, m.
    pub fn slab_reach(&self) -> f64 {
        SLAB_REACH * self.radius
    }

    /// Crustal depth below which basalt turns to eclogite, denser than the
    /// mantle, m.
    pub fn eclogite_depth(&self) -> f64 {
        ECLOGITE_PRESSURE / (2_850.0 * self.gravity)
    }

    /// Depth below which crust is hot enough to flow, m. Heat comes from the
    /// mantle below and from the radioactivity of `granite` metres of granite,
    /// which is why doubled crust softens inside and spreads into plateaus.
    pub fn flowing_depth(&self, lid: f64, granite: f64, temperature: f64) -> f64 {
        let need = CRUST_FLOWS_AT - self.surface_temperature;
        let slope = (temperature - self.surface_temperature).max(1.0) / lid;
        // Steady geotherm: T = Ts + slope·z + A(G z − z²/2)/k inside the
        // granite, and T = Ts + slope·z + A G²/2k below it.
        let a = GRANITE_HEAT / (2.0 * CONDUCTIVITY);
        let below = (need - a * granite * granite) / slope;
        if below >= granite {
            return below;
        }
        let b = slope + 2.0 * a * granite;
        (b - (b * b - 4.0 * a * need).max(0.0).sqrt()) / (2.0 * a)
    }

    /// How easily plates move here: the pull a slab can pass on to its plate
    /// over the strength of the fault it has to slide on. The pull is the
    /// slab's weight, or less if the plate would tear first. Above 1 plates
    /// can move; below it slabs tear off, and the planet locks under one
    /// stagnant lid. Only water-weakened faults are weak enough beside
    /// unbroken plate.
    pub fn mobility(&self, temperature: f64) -> f64 {
        let lid = self.settled_lid(temperature);
        let weight = self.slab_weight(lid, temperature) * self.slab_reach();
        let holds = TENSILE_STRENGTH * self.intact_strength(lid);
        weight.min(holds) / self.strength(lid)
    }
}

/// Radioactive heating of the mantle relative to Earth today, for a planet
/// `age` Gyr old with Earth's elements.
pub fn radiogenic_heat(age: f64) -> f64 {
    // (share of today's heat, half-life in Gyr): ²³⁸U, ²³⁵U, ²³²Th, ⁴⁰K.
    const ISOTOPES: [(f64, f64); 4] =
        [(0.40, 4.468), (0.017, 0.704), (0.418, 14.05), (0.165, 1.25)];
    ISOTOPES
        .iter()
        .map(|&(share, half)| share * ((4.5 - age) / half).exp2())
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rock::Column;
    use dirtbox_planet::Preset;

    fn earth() -> Physics {
        Physics::new(&Preset::EarthModern.params(), 2_700.0)
    }

    #[test]
    fn ocean_floor_sinks_with_the_square_root_of_age() {
        let p = earth();
        let t = EARTH_MANTLE_TEMPERATURE;
        let crust = Column::from_thickness([0.0, p.ridge_crust(t), 0.0, 0.0]);
        let q = p.basal_heat(t);
        let mut lid = 5_000.0;
        let mut depth = Vec::new();
        let sea = p.dry_height(&crust, lid, t) + 1_790.0; // ridge crest ~2.6 km deep
        for _ in 0..150 {
            depth.push(sea - p.wet_height(p.dry_height(&crust, lid, t), sea));
            lid = p.cool_lid(lid, t, q, MYR);
        }
        assert!((2_400.0..2_800.0).contains(&depth[0]), "{}", depth[0]);
        // ~350 m per √Myr while young (Parsons & Sclater 1977), flattening
        // when old.
        let slope = (depth[50] - depth[10]) / (50f64.sqrt() - 10f64.sqrt());
        assert!((230.0..400.0).contains(&slope), "{slope} m/√Myr");
        assert!((4_600.0..5_800.0).contains(&depth[120]), "{}", depth[120]);
        assert!(depth[149] - depth[120] < 0.15 * (depth[31] - depth[2]));
    }

    #[test]
    fn continents_float_above_ocean_floor() {
        let p = earth();
        let t = EARTH_MANTLE_TEMPERATURE;
        let lid = p.settled_lid(t);
        assert!((90e3..130e3).contains(&lid), "{lid}");
        let ocean = Column::from_thickness([0.0, 7_000.0, 300.0, 0.0]);
        let land = Column::from_thickness([25_000.0, 11_000.0, 1_000.0, 0.0]);
        let gap = p.dry_height(&land, lid, t) - p.dry_height(&ocean, lid, t);
        assert!((3_000.0..5_000.0).contains(&gap), "{gap}");
        // A doubled crust stands several km higher: Tibet.
        let plateau = land.scaled(1.9);
        let rise = p.dry_height(&plateau, lid, t) - p.dry_height(&land, lid, t);
        assert!((3_500.0..6_500.0).contains(&rise), "{rise}");
    }

    #[test]
    fn thick_crust_softens_inside() {
        let p = earth();
        let t = EARTH_MANTLE_TEMPERATURE;
        // Ordinary continental crust (~36 km) is stiff to its base...
        assert!(p.flowing_depth(110e3, 25e3, t) > 38e3);
        // ...a doubled one flows below ~20 km, as under Tibet.
        let plateau = p.flowing_depth(100e3, 65e3, t);
        assert!((12e3..30e3).contains(&plateau), "{plateau}");
    }

    #[test]
    fn forces_have_the_right_size() {
        let p = earth();
        let t = EARTH_MANTLE_TEMPERATURE;
        let crust = Column::from_thickness([0.0, 7_000.0, 0.0, 0.0]);
        let sea = p.dry_height(&crust, 5_000.0, t) + 1_790.0;
        let at = |lid: f64| {
            let h = p.wet_height(p.dry_height(&crust, lid, t), sea);
            p.push(&crust, lid, h, sea, 0.0, t)
        };
        // Ridge push ~2–4e12 N/m (Turcotte & Schubert).
        let ridge = at(5e3) - at(90e3);
        assert!((1e12..5e12).contains(&ridge), "ridge push {ridge:e}");
        // Slab pull ~3–5e13 N/m for a full slab.
        let slab = p.slab_weight(90e3, t) * p.slab_reach();
        assert!((2e13..6e13).contains(&slab), "slab pull {slab:e}");
    }

    #[test]
    fn plates_need_heat_and_water() {
        let t = EARTH_MANTLE_TEMPERATURE;
        let mobility =
            |preset: Preset, water: f64| Physics::new(&preset.params(), water).mobility(t);
        assert!(mobility(Preset::EarthModern, 2_700.0) > 2.0);
        assert!(
            mobility(Preset::EarthModern, 0.0) < 1.0,
            "a dry Earth locks"
        );
        assert!(
            mobility(Preset::ColdDesert, 50.0) < 1.0,
            "a small dry world locks"
        );
        assert!(mobility(Preset::SuperEarth, 2_700.0) > 2.0);
        // A cold, old interior is stiff, which slows its plates.
        assert!(earth().relative_viscosity(1_450.0) > 5.0);
    }

    #[test]
    fn young_planets_are_more_radioactive() {
        assert!((radiogenic_heat(4.5) - 1.0).abs() < 1e-9);
        assert!((2.5..3.5).contains(&radiogenic_heat(1.0)));
        assert!(radiogenic_heat(9.0) < 0.7);
    }
}
