//! Phase W2 exit checks (design §4.10): the chemistry of inland waters.
//! Wetlands must emit methane and build peat, warm lakes that stay parted must
//! lose the oxygen in their depths, and salt lakes must fall to the strains
//! that love salt.

use std::collections::BTreeMap;

use dirtbox_chemistry::{Biosphere, Habitat, Module, moles_per_bar, pool};
use dirtbox_climate::{ClimateParams, StepMode, spin_up};
use dirtbox_core::SimTime;
use dirtbox_grid::CellId;
use dirtbox_organism::PlantGenome;
use dirtbox_planet::{Preset, Terrain};
use dirtbox_sim::{Landscape, World, WorldConfig};

fn earth(subdivision: u32, seed: u64, spin_up: f64) -> World {
    let config = WorldConfig {
        seed,
        grid_subdivision: subdivision,
        landscape: Landscape::Noise,
        ..WorldConfig::from_preset(Preset::EarthModern)
    };
    let mut w = World::with_spin_up(config, spin_up, &mut |_| {}).unwrap();
    w.set_climate_mode(StepMode::DailyMean);
    w
}

fn plant(w: &mut World) {
    let s = w.state();
    let land: Vec<CellId> = s.grid.cells().filter(|&c| !s.terrain.is_ocean(c)).collect();
    for g in [
        PlantGenome::moss(),
        PlantGenome::grass(),
        PlantGenome::tree(),
    ] {
        w.state_mut().introduce_plants(&land, g, 0.05);
    }
}

fn run_years(w: &mut World, years: f64) {
    let s = w.state();
    let year = s.calendar().year_length / s.time_model().season_speed;
    let end = SimTime::from_seconds_ceil(s.now().seconds() + years * year);
    w.run_until(end);
}

/// An Earth with plants and microbes after six years.
fn green_earth() -> World {
    let mut w = earth(12, 3, 3.0);
    plant(&mut w);
    run_years(&mut w, 6.0);
    w
}

/// The oxygen in lakes, mg/L: in the surface layer on average, and the least
/// below it, over a year.
struct Breath {
    above: f64,
    below: f64,
    /// Share of the year in which the lake was parted.
    parted: f64,
    depth: f64,
}

/// Follows every lake that covers most of a cell for a year.
fn breathe(w: &mut World) -> Vec<(CellId, Breath)> {
    const LOOKS: usize = 40;
    let mut lakes = BTreeMap::<CellId, Breath>::new();
    for _ in 0..LOOKS {
        run_years(w, 1.0 / LOOKS as f64);
        let s = w.state();
        for c in s.grid.cells().filter(|&c| s.life.shape(c).lake > 0.5) {
            let i = c as usize;
            let depth = s.climate.land.lake_depth(s.climate.geometry(), i);
            let top = s.climate.lakes.top[i].min(depth);
            let oxygen = |h, d: f64| s.life.pool_in(c, h, pool::O2) / d * 32.0;
            let b = lakes.entry(c).or_insert(Breath {
                above: 0.0,
                below: f64::MAX,
                parted: 0.0,
                depth,
            });
            b.above += oxygen(Habitat::Lake, top) / LOOKS as f64;
            if depth - top > 0.05 * depth {
                b.below = b.below.min(oxygen(Habitat::Depths, depth - top));
                b.parted += 1.0 / LOOKS as f64;
            }
        }
    }
    lakes.into_iter().collect()
}

/// Methane from the world's marshes, mol a year.
fn marsh_gas(w: &World) -> f64 {
    let methane = w.state().life.stats().methane;
    methane[Habitat::Marsh.index()] + methane[Habitat::Mud.index()]
}

#[test]
fn methane_makers_last_in_airless_mud_under_airy_water() {
    let mut w = earth(8, 3, 3.0);
    plant(&mut w);
    run_years(&mut w, 3.0);
    let early = marsh_gas(&w);
    run_years(&mut w, 6.0);
    let late = marsh_gas(&w);
    eprintln!("marsh gas {early:.2e} mol/yr after 3 years, {late:.2e} after 9");
    assert!((0.5..2.0).contains(&(late / early)), "{early:e} {late:e}");

    // Where the gas comes from, the mud holds no oxygen to speak of and the
    // water above it plenty: per m³, weighted by the gas.
    let s = w.state();
    let area = &s.climate.geometry().area;
    let mut sum = [0.0; 3];
    for c in s.grid.cells() {
        if s.life.shape(c).marsh > 0.0 {
            let gas = s.life.methane(c) * area[c as usize];
            let oxygen = |h, depth: f64| s.life.pool_in(c, h, pool::O2) / depth;
            sum[0] += gas;
            sum[1] += gas * oxygen(Habitat::Marsh, 0.15);
            sum[2] += gas * oxygen(Habitat::Mud, 0.3);
        }
    }
    let (water, mud) = (sum[1] / sum[0], sum[2] / sum[0]);
    eprintln!("oxygen, mol/m³: {water:.3} in the water, {mud:.3} in the mud");
    assert!(water > 0.15 && mud < 0.2 * water, "{water} {mud}");
}

#[test]
fn wetlands_emit_methane_and_build_peat() {
    let w = green_earth();
    let s = w.state();
    let marshes = marsh_gas(&w);
    let all: f64 = s.life.stats().methane.iter().sum();
    let v = s.vegetation.stats();
    let peat = v.peat * 12e-15;
    eprintln!(
        "methane {:.1} Tmol/yr, {:.1} of it from wetlands; {peat:.1} Gt C of peat after {} plant years",
        all / 1e12,
        marshes / 1e12,
        v.plant_years
    );
    // Earth's wetlands give off about 9 × 10¹² mol a year (Saunois 2020).
    assert!((2e12..4e13).contains(&marshes), "{marshes:e}");
    assert!(marshes > 0.8 * all);
    // Northern peat has gathered about 0.05 Gt C a year since the ice.
    assert!(peat / v.plant_years as f64 > 0.01, "{peat}");
    // Peat lies in cool wet places, not in dry ones.
    let mut wet = 0;
    for c in s.grid.cells() {
        let d = s.vegetation.dead(c);
        if d.peat > 0.0 {
            wet += 1;
            assert!(d.peatland > 0.0);
        }
    }
    assert!(wet > 10);
}

#[test]
fn fertile_lakes_suffocate_at_depth_and_poor_ones_do_not() {
    let mut w = earth(14, 8, 3.0);
    run_years(&mut w, 2.0);
    let poor = breathe(&mut w);
    // As much phosphorus as in Lake Victoria today, about 3 mmol m⁻³.
    let s = w.state_mut();
    for &(c, _) in &poor {
        let i = c as usize;
        let (geo, lakes) = (s.climate.geometry(), &s.climate.lakes);
        let depth = s.climate.land.lake_depth(geo, i);
        let top = lakes.top[i].min(depth);
        s.life.fertilise(geo, i, Habitat::Lake, 3e-3 * top);
        s.life
            .fertilise(geo, i, Habitat::Depths, 3e-3 * (depth - top));
    }
    run_years(&mut w, 1.0);
    let rich = breathe(&mut w);
    let mut warm = 0;
    for ((c, a), (_, b)) in poor.iter().zip(&rich) {
        let s = w.state();
        let lat = s.grid.latitude(*c).to_degrees();
        eprintln!(
            "{lat:.0}°, {:.0} m deep, parted {:.0}% of the year: oxygen {:.1} mg/L above and at least {:.1} below, or {:.1} and {:.1} once fertilised",
            a.depth,
            100.0 * a.parted,
            a.above,
            a.below,
            b.above,
            b.below
        );
        // A deep lake holds more oxygen than it can use up in a year.
        if lat.abs() < 20.0 && a.parted > 0.5 && a.depth < 100.0 {
            warm += 1;
            assert!(a.below > 4.0 && a.above > 6.0, "a poor lake suffocated");
            // Fish and most other animals die below 2 mg/L (Diaz & Rosenberg
            // 2008).
            assert!(b.below < 2.0 && b.above > 6.0, "a fertile lake did not");
        }
    }
    assert!(warm > 0, "no warm lake to look at");
}

/// One continent with two bowls in it, as in the W1 exit checks: a lake under
/// the equatorial rains stays fresh, and one under the dry air of the
/// subtropics turns to brine.
#[test]
fn salt_lakes_fall_to_those_that_love_salt() {
    let mut w = earth(24, 5, 0.0);
    let s = w.state_mut();
    let elevation = s
        .grid
        .cells()
        .map(|c| {
            let lat = s.grid.latitude(c).to_degrees();
            let lon = s.grid.longitude(c).to_degrees();
            let edge = ((lat - 15.0).abs() - 35.0).max(lon.abs() - 35.0);
            if edge > 0.0 {
                return (-200.0 - 400.0 * edge).max(-4_000.0);
            }
            let dip = |y: f64| 500.0 * (1.0 - (lat - y).hypot(lon) / 8.0).max(0.0);
            200.0 + 15.0 * -edge - dip(0.0).max(dip(27.0))
        })
        .collect();
    s.geology = None;
    s.terrain = Terrain::from_elevation(&s.grid, elevation, 0.0);
    let planet = s.planet().clone();
    s.climate = spin_up(
        &s.grid,
        &planet,
        &s.terrain,
        ClimateParams::default(),
        false,
        6.0,
        &mut |_| {},
    );
    let (params, seed) = (s.life.params.clone(), s.seed());
    s.life = Biosphere::new(&s.grid, &s.terrain, &s.climate, &planet, params, seed);
    s.seed_life();
    run_years(&mut w, 3.0);

    let s = w.state();
    let lake = |lat: f64| {
        let v = dirtbox_core::Vec3::new(lat.to_radians().cos(), 0.0, lat.to_radians().sin());
        let c = s.grid.locate(v);
        // Where most of its water lies.
        let cells = s.climate.land.lake_cells(c as usize).expect("no hollow");
        let water = |c: CellId| s.climate.land.lake[c as usize];
        let c = *cells
            .iter()
            .max_by(|&&a, &&b| water(a).total_cmp(&water(b)))
            .unwrap();
        let lives = s.life.strains_at(c, Habitat::Lake);
        let total: f64 = lives.iter().map(|l| l.1).sum();
        let salt = |id| s.life.strain(id).unwrap().genome.salinity as f64;
        let made_for = lives.iter().map(|&(id, b)| salt(id) * b).sum::<f64>() / total;
        (
            s.climate.salt.lake_salinity[c as usize] * 1e3,
            made_for,
            total / s.life.shape(c).lake,
        )
    };
    let (fresh, brine) = (lake(0.0), lake(27.0));
    eprintln!(
        "(g/kg of salt, g/kg that its microbes are made for, mol C m⁻²): {fresh:?}, {brine:?}"
    );
    assert!(
        fresh.0 < 1.0 && fresh.1 < 5.0 && fresh.2 > 1e-2,
        "{fresh:?}"
    );
    assert!(
        brine.0 > 50.0 && brine.1 > 50.0 && brine.2 > 1e-3,
        "{brine:?}"
    );
}

#[test]
fn carbon_nitrogen_and_phosphorus_are_conserved() {
    let mut w = earth(8, 7, 2.0);
    plant(&mut w);
    let books = |w: &World| {
        let s = w.state();
        let geo = s.climate.geometry();
        let air = &s.planet().atmosphere;
        let mpb = moles_per_bar(s.planet());
        let [n, p] = s.life.nutrient_inventory(geo);
        let [vent_n, new_p] = s.life.nutrients_supplied();
        let plants_n = s.vegetation.nitrogen_inventory(geo);
        let carbon = (air.co2 + air.ch4) * mpb
            + s.sea_carbon.carbon
            + s.life.carbon_inventory(geo)
            + s.vegetation.carbon_inventory(geo);
        let nitrogen = n + plants_n + 2.0 * air.n2 * mpb - vent_n;
        let phosphorus =
            p + plants_n * dirtbox_organism::P_PER_N - new_p - s.vegetation.phosphorus_from_rock();
        ([carbon, nitrogen, phosphorus], n + plants_n)
    };
    let (before, fixed) = books(&w);
    run_years(&mut w, 3.0);
    let (after, _) = books(&w);
    let lost: Vec<f64> = before.iter().zip(&after).map(|(a, b)| b - a).collect();
    eprintln!("lost: {lost:?} of {before:?}");
    assert!(lost[0].abs() < 1e-10 * before[0], "carbon");
    assert!(lost[1].abs() < 1e-8 * fixed, "nitrogen");
    assert!(lost[2].abs() < 1e-10 * before[2], "phosphorus");
    // Life of every kind the test is about took part.
    let s = w.state();
    let oxygenic = s.life.stats().module_established[Module::OxygenicPhotosynthesis.index()];
    assert!(oxygenic > 0.0);
}

#[test]
fn water_life_replays_exactly() {
    let hash = || {
        let mut w = earth(8, 11, 1.0);
        plant(&mut w);
        run_years(&mut w, 1.0);
        w.state_hash()
    };
    assert_eq!(hash(), hash());
}
