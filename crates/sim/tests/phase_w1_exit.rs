//! Phase W1 exit checks (design §4.10): water in the landscape. Lakes, bogs,
//! rivers and glaciers must turn up where the climate and the ground put them.

use dirtbox_climate::{Climate, ClimateParams, StepInputs, StepMode, spin_up};
use dirtbox_core::SimTime;
use dirtbox_grid::GeodesicGrid;
use dirtbox_planet::{PlanetParams, Preset, Terrain};
use dirtbox_sim::{World, WorldConfig};

const YEAR: f64 = 3.155_76e7;

/// A climate on fixed ground, without the rest of the world.
struct Bench {
    grid: GeodesicGrid,
    planet: PlanetParams,
    terrain: Terrain,
    climate: Climate,
    t: f64,
}

impl Bench {
    fn new(planet: PlanetParams, grid: GeodesicGrid, terrain: Terrain, years: f64) -> Self {
        let params = ClimateParams::default();
        let climate = spin_up(&grid, &planet, &terrain, params, false, years, &mut |_| {});
        Self {
            grid,
            planet,
            terrain,
            climate,
            t: 0.0,
        }
    }

    fn earth(subdivision: u32, seed: u64, co2: f64, years: f64) -> Self {
        let mut planet = Preset::EarthModern.params();
        planet.atmosphere.co2 *= co2;
        let grid = GeodesicGrid::new(subdivision);
        let terrain = Terrain::generate(&grid, &planet, seed);
        Self::new(planet, grid, terrain, years)
    }

    /// One day, on a geologic clock of 1,000 years a year.
    fn day(&mut self) {
        self.climate.step(&StepInputs {
            grid: &self.grid,
            planet: &self.planet,
            terrain: &self.terrain,
            start: self.t,
            dt: 86_400.0,
            mode: StepMode::DailyMean,
            geologic_rate: 1_000.0 / YEAR,
        });
        self.t += 86_400.0;
    }

    fn land(&self) -> Vec<usize> {
        let ocean = self.terrain.ocean_mask();
        (0..ocean.len()).filter(|&i| !ocean[i]).collect()
    }
}

/// A modern Earth grown by plate tectonics, without life.
fn tectonic_earth(seed: u64) -> World {
    let config = WorldConfig {
        seed,
        grid_subdivision: 24,
        run_life: false,
        seed_life: false,
        ..WorldConfig::from_preset(Preset::EarthModern)
    };
    World::with_spin_up(config, 6.0, &mut |_| {}).unwrap()
}

fn mean(values: impl IntoIterator<Item = f64>) -> f64 {
    let (sum, count) = values
        .into_iter()
        .fold((0.0, 0.0), |(s, n), v| (s + v, n + 1.0));
    sum / f64::max(count, 1.0)
}

#[test]
fn water_and_salt_are_conserved_even_as_the_sea_falls() {
    let mut b = Bench::earth(12, 4, 1.0, 1.0);
    let held = b.climate.reservoirs(&b.terrain).total();
    let (water, salt) = (b.climate.total_water(), b.climate.salt.total());
    let check = |b: &Bench, when: &str| {
        let lost = (b.climate.total_water() - water).abs() / held;
        assert!(lost < 1e-12, "water {when}: {lost:e}");
        let lost = (b.climate.salt.total() / salt - 1.0).abs();
        assert!(lost < 1e-10, "salt {when}: {lost:e}");
    };
    for _ in 0..500 {
        b.day();
    }
    check(&b, "after 500 days");
    // The sea falls by 1,500 m. What is left of it is saltier, and hollows on
    // its floor keep salt lakes.
    let before = b.terrain.clone();
    let was = b.climate.salt.seas[0].salinity();
    let elevation = b.terrain.elevation.clone();
    b.terrain = Terrain::from_elevation(&b.grid, elevation, before.sea_level() - 1_500.0);
    b.climate
        .terrain_changed(&b.grid, &b.planet, &before, &b.terrain);
    check(&b, "as the sea fell");
    let seas = &b.climate.salt.seas;
    let main = seas
        .iter()
        .max_by(|a, b| a.water.total_cmp(&b.water))
        .unwrap();
    assert!(main.salinity() > 1.2 * was, "{}", main.salinity());
    for _ in 0..200 {
        b.day();
    }
    check(&b, "200 days later");
}

#[test]
fn dry_basins_hold_salt_lakes_and_wet_ones_fresh_lakes() {
    // One continent with two bowls in it: one under the equatorial rains, one
    // under the dry air that sinks in the subtropics.
    let grid = GeodesicGrid::new(24);
    let bowls = [(0.0, 0.0), (27.0, 0.0)];
    let elevation = grid
        .cells()
        .map(|c| {
            let lat = grid.latitude(c).to_degrees();
            let lon = grid.longitude(c).to_degrees();
            let edge = ((lat - 15.0).abs() - 35.0).max(lon.abs() - 35.0);
            if edge > 0.0 {
                return (-200.0 - 400.0 * edge).max(-4_000.0);
            }
            // The ground rises gently inland and dips in the bowls.
            let ground = 200.0 + 15.0 * -edge;
            let dip = bowls
                .iter()
                .map(|(y, x): &(f64, f64)| {
                    let far = (lat - y).hypot((lon - x) * lat.to_radians().cos());
                    500.0 * (1.0 - far / 8.0).max(0.0)
                })
                .fold(0.0, f64::max);
            ground - dip
        })
        .collect();
    let terrain = Terrain::from_elevation(&grid, elevation, 0.0);
    let b = Bench::new(Preset::EarthModern.params(), grid, terrain, 6.0);
    let lake = |lat: f64| {
        let v = dirtbox_core::Vec3::new(lat.to_radians().cos(), 0.0, lat.to_radians().sin());
        let c = b.grid.locate(v) as usize;
        let cells = b.climate.land.lake_cells(c).expect("no hollow");
        let outlet = cells[0] as usize;
        let water: f64 = cells.iter().map(|&i| b.climate.land.lake[i as usize]).sum();
        (
            b.climate.land.annual_discharge(outlet),
            b.climate.salt.lake_salinity[outlet] * 1e3,
            water / 1e12,
        )
    };
    let (wet, dry) = (lake(0.0), lake(27.0));
    eprintln!("(outflow m³/s, g/kg, km³): equator {wet:?}, subtropics {dry:?}");
    assert!(wet.0 > 100.0 && wet.1 < 0.5, "{wet:?}");
    assert!(dry.0 < 1.0 && dry.1 > 20.0, "{dry:?}");
}

#[test]
fn glaciers_grow_in_the_cold_and_retreat_when_warmed() {
    let ice = |co2: f64| {
        let b = Bench::earth(16, 2, co2, 8.0);
        let c = &b.climate;
        let land = b.land();
        let volume: f64 = c.reservoirs(&b.terrain).glaciers / 1e18;
        let share = |keep: &dyn Fn(usize) -> bool| {
            mean(
                land.iter()
                    .filter(|&&i| keep(i))
                    .map(|&i| c.glaciers.share(i)),
            )
        };
        let cold = |i: usize| c.temperature[i] < 273.15;
        (volume, share(&|i| cold(i)), share(&|i| !cold(i)))
    };
    let (now, cold, warm) = ice(1.0);
    let (hot, ..) = ice(8.0);
    eprintln!(
        "glaciers {now:.1} million km³, {hot:.1} with 8 × CO₂; {cold:.2} of cold land, {warm:.3} of warm"
    );
    assert!((1.0..80.0).contains(&now), "{now}");
    assert!(cold > 10.0 * warm, "{cold} {warm}");
    assert!(hot < 0.5 * now, "{hot} {now}");
}

#[test]
fn only_rivers_fed_by_groundwater_run_through_the_dry_season() {
    let mut b = Bench::earth(16, 3, 1.0, 5.0);
    let land = b.land();
    let mut least = vec![f64::MAX; b.grid.cell_count()];
    for d in 0..2 * 365 {
        b.day();
        if d >= 365 {
            for &i in &land {
                least[i] = least[i].min(b.climate.land.discharge[i]);
            }
        }
    }
    // Rivers that rise in the cell itself, so that its own ground feeds them.
    let water = &b.climate.land;
    let mut rivers: Vec<(f64, f64)> = land
        .iter()
        .filter(|&&i| {
            let own = water.annual_runoff(i) * b.climate.cell_area(i as u32) / 1_000.0;
            let flows = water.annual_discharge(i);
            flows > 20.0 && own > 0.8 * flows && water.frost[i] == 0.0
        })
        .map(|&i| {
            let fed = water.annual_baseflow(i) / water.annual_runoff(i);
            (fed, least[i] / water.annual_discharge(i))
        })
        .collect();
    rivers.sort_by(|a, b| a.0.total_cmp(&b.0));
    let third = rivers.len() / 3;
    let lows = |r: &[(f64, f64)]| mean(r.iter().map(|x| x.1));
    let (flashy, fed) = (lows(&rivers[..third]), lows(&rivers[2 * third..]));
    eprintln!(
        "{} rivers: lowest flow {flashy:.3} of the mean where rain runs off, {fed:.3} where groundwater feeds them",
        rivers.len()
    );
    assert!(third >= 10, "{}", rivers.len());
    assert!(fed > 2.0 * flashy, "{fed} {flashy}");
}

#[test]
fn earths_waters_come_out_in_proportion() {
    let worlds: Vec<World> = std::thread::scope(|sc| {
        let grown: Vec<_> = (1..4)
            .map(|seed| sc.spawn(move || tectonic_earth(seed)))
            .collect();
        grown.into_iter().map(|w| w.join().unwrap()).collect()
    });
    // Million km³, against Earth's (Shiklomanov 1993).
    let stores: Vec<_> = worlds
        .iter()
        .map(|w| {
            let s = w.state();
            s.climate.reservoirs(&s.terrain)
        })
        .collect();
    let of = |f: fn(&dirtbox_climate::Reservoirs) -> f64| mean(stores.iter().map(f)) / 1e18;
    for (name, here, earth, factor) in [
        ("sea", of(|r| r.sea), 1_338.0, 1.5),
        ("glaciers", of(|r| r.glaciers), 24.0, 3.0),
        ("groundwater", of(|r| r.ground), 23.4, 1.5),
        // Few lakes hold most of the water, so this is mostly luck.
        ("lakes", of(|r| r.fresh_lakes + r.salt_lakes), 0.176, 15.0),
        ("soil", of(|r| r.soil), 0.0165, 2.0),
        ("air", of(|r| r.air), 0.0129, 1.5),
        ("rivers", of(|r| r.rivers), 0.00212, 3.0),
    ] {
        eprintln!("{name:<12} {here:>12.5} million km³ (Earth {earth})");
        assert!(
            (earth / factor..earth * factor).contains(&here),
            "{name}: {here}"
        );
    }

    let (mut tundra, mut flat, mut steep, mut parched) = (vec![], vec![], vec![], vec![]);
    let mut coast = vec![];
    for w in &worlds {
        let s = w.state();
        let c = &s.climate;
        let land: Vec<usize> = (0..s.grid.cell_count())
            .filter(|&i| !s.terrain.is_ocean(i as u32))
            .collect();
        for i in land {
            let wet = c.land.wetland[i];
            let rain = c.stats.last_year.as_ref().unwrap().annual_precipitation(i);
            let level = c.land.spread(i) < 500.0;
            if c.glaciers.share(i) > 0.1 {
                continue;
            }
            if rain < 200.0 && !c.land.permafrost(i) {
                parched.push(wet);
            } else if c.land.permafrost(i) {
                tundra.push(wet);
            } else if rain > 700.0 && level {
                flat.push(wet);
            } else if rain > 700.0 {
                steep.push(wet);
            }
            if c.coasts.range[i] > 0.0 {
                coast.push(c.coasts.range[i]);
            }
        }
    }
    let shares = [tundra, flat, steep, parched].map(mean);
    eprintln!("wetland: tundra, wet lowland, wet highland, desert {shares:.3?}");
    assert!(shares[0] > 3.0 * shares[3], "tundra {shares:?}");
    assert!(shares[1] > 2.0 * shares[2], "lowland {shares:?}");
    assert!(shares[1] > 5.0 * shares[3], "lowland {shares:?}");
    let tide = mean(coast);
    assert!((1.0..5.0).contains(&tide), "spring tides {tide} m");
}

#[test]
fn a_new_moon_raises_tides_at_once() {
    let mut config = WorldConfig {
        grid_subdivision: 12,
        run_life: false,
        seed_life: false,
        ..WorldConfig::from_preset(Preset::TidallyLocked)
    };
    config.landscape = dirtbox_sim::Landscape::Noise;
    let mut w = World::with_spin_up(config, 1.0, &mut |_| {}).unwrap();
    let highest = |w: &World| {
        let range = &w.state().climate.coasts.range;
        range.iter().copied().fold(0.0, f64::max)
    };
    assert_eq!(highest(&w), 0.0);
    let mut planet = w.state().planet().clone();
    let (near, far) = planet.moon_range_km();
    planet.moons.push(dirtbox_planet::Moon {
        mass: 0.5,
        distance_km: 0.5 * (near + far),
    });
    w.set_planet(planet).unwrap();
    let later = w.state().now().seconds() + 3.0 * 86_400.0;
    w.run_until(SimTime::from_seconds_ceil(later));
    assert!(highest(&w) > 0.1, "{}", highest(&w));
}
