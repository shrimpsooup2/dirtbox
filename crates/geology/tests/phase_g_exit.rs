//! Exit checks of Phase G (design §4.9): the geology of a whole planet, run
//! for hundreds of millions of years.

use std::sync::OnceLock;

use dirtbox_geology::{
    Boundary, EventKind, GenerateOptions, Geology, NONE, Rotation, Weather, rock::BASALT,
};
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::{PlanetParams, Preset, Terrain};

struct Planet {
    grid: GeodesicGrid,
    params: PlanetParams,
    geology: Geology,
    terrain: Terrain,
    weather: Weather,
}

impl Planet {
    fn grow(params: PlanetParams, seed: u64, subdivision: u32, history: f64) -> Self {
        let grid = GeodesicGrid::new(subdivision);
        let options = GenerateOptions {
            history,
            ..Default::default()
        };
        let (geology, terrain) = Geology::generate(&grid, &params, seed, &options, &mut |_| {});
        let weather = Weather::uniform(grid.cell_count(), params.terrain.ocean_fraction);
        Self {
            grid,
            params,
            geology,
            terrain,
            weather,
        }
    }

    fn advance(&mut self, myr: f64) {
        self.geology.advance_closed(
            &self.grid,
            &self.params,
            &mut self.terrain,
            &self.weather,
            myr,
        );
    }

    /// Steps from each cell to the nearest one for which `is` holds.
    fn steps_from(&self, is: impl Fn(CellId) -> bool) -> Vec<u32> {
        let mut steps = vec![u32::MAX; self.grid.cell_count()];
        let mut front: Vec<CellId> = self.grid.cells().filter(|&c| is(c)).collect();
        front.iter().for_each(|&c| steps[c as usize] = 0);
        let mut k = 0;
        while !front.is_empty() {
            k += 1;
            let mut next = Vec::new();
            for c in front {
                for &nb in self.grid.neighbours(c) {
                    if steps[nb as usize] == u32::MAX {
                        steps[nb as usize] = k;
                        next.push(nb);
                    }
                }
            }
            front = next;
        }
        steps
    }

    fn height(&self, c: CellId) -> f64 {
        self.terrain.height_above_sea(c)
    }
}

/// An Earth after 300 million years, shared by the tests that only look.
fn earth() -> &'static Planet {
    static EARTH: OnceLock<Planet> = OnceLock::new();
    EARTH.get_or_init(|| Planet::grow(Preset::EarthModern.params(), 2, 24, 300.0))
}

fn mean(values: impl Iterator<Item = f64>) -> f64 {
    let (sum, n) = values.fold((0.0, 0), |(s, n), v| (s + v, n + 1));
    sum / n as f64
}

#[test]
fn earth_looks_like_earth() {
    let e = earth();
    let s = &e.geology.stats;
    eprintln!("{s:#?}");
    assert!((6..=80).contains(&s.plates), "{} plates", s.plates);
    // Plates average 1–10 cm a year.
    assert!(
        (0.005..0.10).contains(&s.mean_speed),
        "{} m/yr",
        s.mean_speed
    );
    // Earth makes ~3.4 km² of ocean floor a year.
    assert!((1e6..1e7).contains(&s.spreading), "{} m²/yr", s.spreading);
    assert!((0.2..2.5).contains(&s.activity), "activity {}", s.activity);
    // Mountains of a few km (cells are ~320 km wide), deep oceans.
    assert!((2_000.0..9_000.0).contains(&s.highest), "{} m", s.highest);
    let sea = mean(
        e.grid
            .cells()
            .filter(|&c| e.terrain.is_ocean(c))
            .map(|c| -e.height(c)),
    );
    assert!((3_000.0..5_500.0).contains(&sea), "mean depth {sea} m");
    let land = 1.0 - e.terrain.ocean_fraction(&e.grid);
    assert!((0.24..0.34).contains(&land), "land {land}");
    assert!(
        e.terrain.vents.iter().any(|&v| v > 0.3),
        "ridges have vents"
    );
}

#[test]
fn ocean_floor_is_older_and_deeper_away_from_ridges() {
    let e = earth();
    let g = &e.geology;
    let ridge = e.steps_from(|c| g.map.boundary[c as usize] == Boundary::Divergent);
    // Floor made since the history began (older floor has no ridge to match).
    let floor: Vec<(u32, f64, f64)> = e
        .grid
        .cells()
        .filter(|&c| e.terrain.is_ocean(c))
        .filter_map(|c| {
            let p = g.parcel_at(c)?;
            // Ordinary floor: no seamounts, no deltas. Its depth without
            // the mud on it, as geologists compare it: mud fills the sea by
            // its thickness and sinks the floor under its weight.
            let mud = p.column.thickness() - p.column.thickness_of(BASALT);
            let weight = p.column.silicate_mass() - p.column.0[BASALT];
            let bare = mud - (weight - 1_030.0 * mud) / (3_300.0 - 1_030.0);
            let plain = p.column.thickness_of(BASALT) < 9_000.0 && mud < 2_000.0;
            (plain && p.formed > 0.0)
                .then(|| (ridge[c as usize], g.time - p.formed, bare - e.height(c)))
        })
        .collect();
    let age_at = |k: u32| mean(floor.iter().filter(|f| f.0 == k).map(|f| f.1));
    let ages: Vec<f64> = (0..5).map(age_at).collect();
    eprintln!("mean age by cells from a ridge: {ages:.0?} Myr");
    assert!(ages.windows(2).all(|w| w[1] > w[0]), "{ages:?}");
    // Depth against √age, 4–80 Myr: ~350 m per √Myr on Earth.
    let young: Vec<(f64, f64)> = floor
        .iter()
        .filter(|f| (4.0..80.0).contains(&f.1))
        .map(|f| (f.1.sqrt(), f.2))
        .collect();
    let (mx, my) = (
        mean(young.iter().map(|p| p.0)),
        mean(young.iter().map(|p| p.1)),
    );
    let slope = young.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>()
        / young.iter().map(|p| (p.0 - mx).powi(2)).sum::<f64>();
    eprintln!("{} cells, depth grows {slope:.0} m per √Myr", young.len());
    assert!((180.0..450.0).contains(&slope), "{slope}");
}

#[test]
fn mountains_stand_where_plates_meet() {
    let e = earth();
    let g = &e.geology;
    let meet = e.steps_from(|c| {
        matches!(
            g.map.boundary[c as usize],
            Boundary::Collision | Boundary::Overriding
        )
    });
    let land = |near: bool| {
        mean(
            e.grid
                .cells()
                .filter(|&c| !e.terrain.is_ocean(c) && (meet[c as usize] <= 1) == near)
                .map(|c| e.height(c)),
        )
    };
    let (near, far) = (land(true), land(false));
    eprintln!("mean land height: {near:.0} m where plates meet, {far:.0} m elsewhere");
    assert!(near > far + 300.0);
    // Nearly all the highest ground was raised at such a boundary, now or a
    // little while ago.
    let mut cells: Vec<CellId> = e.grid.cells().collect();
    cells.sort_by(|&a, &b| e.height(b).total_cmp(&e.height(a)));
    let top = &cells[..20];
    let beside = top.iter().filter(|&&c| meet[c as usize] <= 2).count();
    assert!(beside >= 12, "{beside} of the 20 highest cells");
}

#[test]
fn mountains_wear_down_once_plates_stop() {
    // A planet whose mantle hardly flows, so nothing moves, with a mountain
    // range on it.
    let mut params = Preset::EarthModern.params();
    params.interior.vigour = 0.01;
    let mut e = Planet::grow(params, 3, 16, 0.0);
    let range = e
        .grid
        .cells()
        .filter(|&c| !e.terrain.is_ocean(c))
        .max_by(|&a, &b| {
            let inland = |c: CellId| {
                e.grid
                    .neighbours(c)
                    .iter()
                    .filter(|&&n| !e.terrain.is_ocean(n))
                    .count()
            };
            inland(a).cmp(&inland(b)).then(b.cmp(&a))
        })
        .unwrap();
    let mut peak = e.terrain.elevation.clone();
    peak[range as usize] += 5_000.0;
    let sea = e.terrain.sea_level();
    e.terrain.reshape(&e.grid, &peak, sea);
    e.geology
        .match_terrain(&e.grid, &e.params, &mut e.terrain, 0.0);
    let start = e.height(range);
    let mut heights = vec![start];
    for _ in 0..4 {
        e.advance(40.0);
        heights.push(e.height(range));
    }
    eprintln!("a mountain range every 40 Myr: {heights:.0?} m");
    assert!(start > 4_000.0, "{start}");
    assert!(heights[4] < 0.6 * start, "{heights:?}");
    assert!(
        heights[4] > -500.0,
        "it should not sink beneath the sea floor"
    );
}

#[test]
fn hotspots_leave_chains_of_islands_in_order_of_age() {
    let mut e = Planet::grow(Preset::EarthModern.params(), 2, 24, 150.0);
    // On each plate, the stretch of ocean floor that will pass over one spot
    // for longest: go back along the plate's motion and see how far it lasts.
    let lasts = |c: CellId| {
        let g = &e.geology;
        let p = g.parcel_at(c).unwrap().plate as usize;
        let back = Rotation::from_vector(g.plates[p].spin * -4.0);
        let mut x = e.grid.position(c);
        let mut km = 0.0;
        for _ in 0..12 {
            let next = back.apply(x);
            let q = g.parcel_at(e.grid.locate(next)).unwrap();
            if q.plate as usize != p || q.column.is_continental() {
                break;
            }
            km += (next - x).length() * 6_371.0;
            x = next;
        }
        km
    };
    let mut best: Vec<(f64, CellId)> = vec![(0.0, 0); e.geology.plates.len()];
    for c in e.grid.cells() {
        let (p, km) = (e.geology.map.plate[c as usize] as usize, lasts(c));
        if km > best[p].0 {
            best[p] = (km, c);
        }
    }
    best.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    best.truncate(12);
    // Where each plate stood over its hotspot at each moment, in its own
    // frame, for as long as it is the same plate.
    let under = |e: &Planet, x| {
        let p = e.geology.map.plate[e.grid.locate(x) as usize] as usize;
        e.geology.plates[p].clone()
    };
    let mut tracks: Vec<_> = best
        .iter()
        .map(|&(_, c)| {
            let x = e.grid.position(c);
            e.geology.add_hotspot(&e.grid, c, 3.0, 100.0);
            (x, under(&e, x).id, Vec::new(), true)
        })
        .collect();
    // Basalt on ordinary ocean floor, km (the median).
    let floor = |e: &Planet| {
        let g = &e.geology;
        let mut all: Vec<f64> = e
            .grid
            .cells()
            .filter_map(|c| g.parcel_at(c))
            .filter(|p| !p.column.is_continental())
            .map(|p| p.column.thickness_of(BASALT) / 1e3)
            .collect();
        all.sort_by(f64::total_cmp);
        all[all.len() / 2]
    };
    let mut chains = Vec::new();
    for _ in 0..15 {
        for (x, id, track, riding) in &mut tracks {
            let plate = under(&e, *x);
            *riding &= plate.id == *id;
            if *riding {
                track.push((e.geology.time, plate.rotation.inverse().apply(*x)));
            }
        }
        e.advance(4.0);
    }
    // Where those places are now, oldest first.
    for (x, id, track, riding) in &tracks {
        if !riding {
            continue; // the plate broke up or moved off
        }
        let Some(plate) = e.geology.plates.iter().find(|p| p.id == *id) else {
            continue;
        };
        let mut chain: Vec<(f64, f64, f64)> = Vec::new();
        for (time, y) in track {
            let at = plate.rotation.apply(*y);
            let q = e.geology.parcel_at(e.grid.locate(at)).unwrap();
            if e.geology.plates[q.plate as usize].id == *id {
                let km = at.dot(*x).clamp(-1.0, 1.0).acos() * 6_371.0;
                chain.push((
                    e.geology.time - time,
                    km,
                    q.column.thickness_of(BASALT) / 1e3,
                ));
            }
        }
        if chain.len() >= 5 && chain[0].1 > 500.0 {
            eprintln!("age Myr, distance km, basalt km: {chain:.0?}");
            chains.push(chain);
        }
    }
    let ordinary = floor(&e);
    eprintln!("ordinary floor: {ordinary:.1} km");
    assert!(chains.len() >= 2, "{} long chains", chains.len());
    for chain in &chains {
        assert!(
            chain.windows(2).all(|w| w[1].1 < w[0].1 + 30.0),
            "older volcanoes lie further from the hotspot"
        );
        // A fast plate's volcanoes are spread thinner than a slow one's, so
        // judge the chain as a whole, against this world's own sea floor.
        let built = chain.iter().filter(|c| c.2 > ordinary).count();
        assert!(built * 3 >= chain.len() * 2, "{built} of {}", chain.len());
        let thick = mean(chain.iter().map(|c| c.2));
        assert!(thick > 1.5 * ordinary, "{thick} km");
    }
}

#[test]
fn continents_gather_and_break_up() {
    let mut e = Planet::grow(Preset::EarthModern.params(), 3, 16, 100.0);
    // Share of all continental crust in the largest connected continent.
    let largest = |e: &Planet| {
        let g = &e.geology;
        let land = |c: CellId| {
            g.map.parcel[c as usize] != NONE && g.parcel_at(c).unwrap().column.is_continental()
        };
        let mut seen = vec![false; e.grid.cell_count()];
        let (mut best, mut all) = (0, 0);
        for c in e.grid.cells().filter(|&c| land(c)) {
            if seen[c as usize] {
                continue;
            }
            seen[c as usize] = true;
            let mut piece = vec![c];
            let mut k = 0;
            while k < piece.len() {
                for &nb in e.grid.neighbours(piece[k]) {
                    if land(nb) && !seen[nb as usize] {
                        seen[nb as usize] = true;
                        piece.push(nb);
                    }
                }
                k += 1;
            }
            best = best.max(piece.len());
            all += piece.len();
        }
        best as f64 / all as f64
    };
    let (mut rifts, mut welds) = (0, 0);
    let mut shares = vec![largest(&e)];
    for _ in 0..25 {
        e.geology.events.clear();
        e.advance(20.0);
        for ev in &e.geology.events {
            match ev.kind {
                EventKind::PlateRifted => rifts += 1,
                EventKind::PlatesJoined => welds += 1,
                _ => {}
            }
        }
        shares.push(largest(&e));
    }
    eprintln!("largest continent, share of all, every 20 Myr: {shares:.2?}");
    eprintln!("{rifts} rifts, {welds} joins");
    // It must both grow and shrink by a lot, whichever comes first.
    let (mut rise, mut fall) = (0f64, 0f64);
    for i in 0..shares.len() {
        for j in i..shares.len() {
            rise = rise.max(shares[j] - shares[i]);
            fall = fall.max(shares[i] - shares[j]);
        }
    }
    assert!(rise > 0.2 && fall > 0.2, "rise {rise:.2}, fall {fall:.2}");
    assert!(rifts > 0 && welds > 0);
}

#[test]
fn small_or_dry_worlds_lock_under_one_lid() {
    let mut dry = Preset::EarthModern.params();
    dry.terrain.ocean_fraction = 0.0;
    let speed = |params: PlanetParams| {
        let mut e = Planet::grow(params, 1, 16, 60.0);
        e.advance(20.0);
        e.geology.stats
    };
    let desert = speed(Preset::ColdDesert.params());
    let dry = speed(dry);
    let wet = speed(Preset::EarthModern.params());
    eprintln!(
        "mean speeds, cm/yr: desert {:.4}, dry Earth {:.4}, Earth {:.2}",
        desert.mean_speed * 100.0,
        dry.mean_speed * 100.0,
        wet.mean_speed * 100.0
    );
    assert!(desert.mean_speed < 5e-4 && dry.mean_speed < 5e-4);
    assert!(wet.mean_speed > 3e-3);
    // Without trenches and ridges volcanism falls to what plumes supply.
    assert!(desert.activity < 0.1 * wet.activity.max(0.2));
}

#[test]
fn rock_carbon_and_water_are_conserved() {
    let mut e = Planet::grow(Preset::EarthModern.params(), 5, 16, 50.0);
    let count = |e: &Planet| {
        (
            e.geology.crust_mass(&e.grid) + e.geology.mantle.rock,
            e.geology.crust_carbon(&e.grid) + e.geology.mantle.carbon,
            e.geology.water,
        )
    };
    let (rock, carbon, water) = count(&e);
    let crust = e.geology.crust_mass(&e.grid);
    let lime = e.geology.crust_carbon(&e.grid);
    e.advance(200.0);
    let (rock1, carbon1, water1) = count(&e);
    let moved = (e.geology.crust_mass(&e.grid) - crust).abs() / crust;
    eprintln!(
        "rock drift {:.1e}, carbon drift {:.1e}; crust itself changed by {:.1}%",
        (rock1 - rock) / crust,
        (carbon1 - carbon) / lime,
        moved * 100.0
    );
    assert!(((rock1 - rock) / crust).abs() < 1e-11);
    assert!(((carbon1 - carbon) / lime).abs() < 1e-9);
    assert_eq!(water, water1);
    // The sea level found holds exactly that water.
    let r2 = e.params.body.radius().powi(2);
    let held: f64 = e
        .grid
        .cells()
        .map(|c| (-e.height(c)).max(0.0) * e.grid.area(c) * r2)
        .sum();
    assert!(
        (held / water - 1.0).abs() < 1e-6,
        "{held:e} of {water:e} m³"
    );
}

#[test]
fn the_same_seed_gives_the_same_history() {
    let hash = |seed: u64| {
        let mut e = Planet::grow(Preset::EarthModern.params(), seed, 12, 60.0);
        e.advance(30.0);
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        e.geology
            .hash_words(&mut |w| h = (h ^ w).wrapping_mul(0x0100_0000_01b3).rotate_left(17));
        h
    };
    assert_eq!(hash(4), hash(4));
    assert_ne!(hash(4), hash(5));
}

#[test]
fn fine_grids_keep_the_shape_of_the_world() {
    // Worlds finer than the grid their history ran on.
    let grid = GeodesicGrid::new(40);
    let options = GenerateOptions {
        history: 30.0,
        ..Default::default()
    };
    let params = Preset::EarthModern.params();
    let (g, t) = Geology::generate(&grid, &params, 1, &options, &mut |_| {});
    let covered: f64 = g.parcels.iter().map(|p| grid.area(p.cell)).sum();
    let share = covered / (4.0 * std::f64::consts::PI);
    assert!((0.97..1.03).contains(&share), "crust covers {share}");
    let land = 1.0 - t.ocean_fraction(&grid);
    assert!((0.24..0.34).contains(&land), "land {land}");
    assert!(g.map.parcel.iter().all(|&a| a != NONE));
}

#[test]
fn the_players_tools_work() {
    let mut e = Planet::grow(Preset::EarthModern.params(), 2, 16, 40.0);
    let (rock, carbon) = (
        e.geology.crust_mass(&e.grid) + e.geology.mantle.rock,
        e.geology.crust_carbon(&e.grid) + e.geology.mantle.carbon,
    );
    // Split the largest plate through its middle.
    let big = (0..e.geology.plates.len())
        .max_by(|&a, &b| {
            e.geology.plates[a]
                .area
                .total_cmp(&e.geology.plates[b].area)
        })
        .unwrap();
    let cell = e
        .grid
        .cells()
        .filter(|&c| e.geology.map.plate[c as usize] == big as u32)
        .max_by_key(|&c| {
            let near = dirtbox_planet::terrain::cells_within(&e.grid, e.grid.position(c), 0.5);
            near.iter()
                .filter(|&&k| e.geology.map.plate[k as usize] == big as u32)
                .count()
        })
        .unwrap();
    let count = e.geology.plates.len();
    assert!(
        e.geology
            .split_plate(&e.grid, &e.params, &mut e.terrain, cell, 0.0, 20.0)
    );
    assert_eq!(e.geology.plates.len(), count + 1);
    // Lava floods land elsewhere: a twin world without it shows how much.
    let spot = e.grid.locate(-e.grid.position(cell));
    let (mut twin, mut land) = (e.geology.clone(), e.terrain.clone());
    e.geology.flood_basalt(&e.grid, spot, 2e6);
    e.advance(2.0);
    twin.advance_closed(&e.grid, &e.params, &mut land, &e.weather, 2.0);
    let added = e.geology.crust_mass(&e.grid) - twin.crust_mass(&e.grid);
    let lava = 2e6 * 1e9 * 2_950.0;
    eprintln!("crust gained {:.2} of the lava", added / lava);
    assert!((0.7..1.3).contains(&(added / lava)));
    let gas = e
        .geology
        .supervolcano(&e.grid, &e.params, &mut e.terrain, spot, 3_000.0);
    assert!(gas > 1e14, "{gas:e} mol of CO₂");
    e.advance(5.0);
    assert!(
        e.geology.map.boundary.contains(&Boundary::Divergent),
        "the halves pull apart"
    );
    let (rock1, carbon1) = (
        e.geology.crust_mass(&e.grid) + e.geology.mantle.rock,
        e.geology.crust_carbon(&e.grid) + e.geology.mantle.carbon,
    );
    assert!(((rock1 - rock) / rock).abs() < 1e-11);
    assert!(((carbon1 - carbon) / e.geology.crust_carbon(&e.grid)).abs() < 1e-9);
}
