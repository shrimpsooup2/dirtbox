//! Prints a planet's tectonic history and writes maps (PPM) for a look.
//! `cargo run --release -p dirtbox-geology --example history -- earth 1 32 400 /tmp/maps`

use std::io::Write;

use dirtbox_core::Vec3;
use dirtbox_geology::{Boundary, GenerateOptions, Geology, Weather};
use dirtbox_grid::GeodesicGrid;
use dirtbox_planet::{Preset, Terrain};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let arg = |i: usize, d: &str| args.get(i).cloned().unwrap_or(d.to_string());
    let preset = match arg(0, "earth").as_str() {
        "early" => Preset::EarlyEarth,
        "desert" => Preset::ColdDesert,
        "super" => Preset::SuperEarth,
        "ocean" => Preset::OceanWorld,
        _ => Preset::EarthModern,
    };
    let seed: u64 = arg(1, "1").parse().unwrap();
    let grid = GeodesicGrid::new(arg(2, "32").parse().unwrap());
    let history: f64 = arg(3, "400").parse().unwrap();
    let out = args.get(4).cloned();
    let planet = preset.params();
    let weather = Weather::uniform(grid.cell_count(), planet.terrain.ocean_fraction);
    let started = std::time::Instant::now();
    let options = GenerateOptions {
        history: 0.0,
        ..Default::default()
    };
    let (mut g, mut terrain) = Geology::generate(&grid, &planet, seed, &options, &mut |_| {});
    g.quakes_logged = false;
    let (rock0, carbon0) = (
        g.crust_mass(&grid) + g.mantle.rock,
        g.crust_carbon(&grid) + g.mantle.carbon,
    );
    println!(
        "Myr plates cont% speed max spread sub age gas act | high low land% sea | T_m W/m² | ridge arc plume km³/yr erode Gt"
    );
    let mut t = 0.0;
    let step = (history / 16.0).max(10.0);
    while t < history {
        g.advance_closed(&grid, &planet, &mut terrain, &weather, step);
        t += step;
        let s = &g.stats;
        println!(
            "{t:4.0} {:3} {:5.1} {:5.2} {:5.2} {:5.2} {:5.2} {:5.0} {:7.1e} {:4.2} | {:6.0} {:6.0} {:4.1} {:6.0} | {:5.0} {:.3} | {:5.1} {:5.2} {:5.2} {:5.1}",
            s.plates,
            s.continental_area * 100.0,
            s.mean_speed * 100.0,
            s.max_speed * 100.0,
            s.spreading / 1e6,
            s.subduction / 1e6,
            s.ocean_age,
            s.outgassing,
            s.activity,
            s.highest,
            s.lowest,
            (1.0 - terrain.ocean_fraction(&grid)) * 100.0,
            terrain.sea_level(),
            g.mantle.temperature,
            g.mantle.heat_flow,
            s.ridge_magma / 1e9,
            s.arc_magma / 1e9,
            s.plume_magma / 1e9,
            s.eroded / 1e12,
        );
        if let Some(dir) = &out {
            maps(&g, &terrain, &grid, dir, t);
        }
    }
    let rock = g.crust_mass(&grid) + g.mantle.rock;
    let carbon = g.crust_carbon(&grid) + g.mantle.carbon;
    println!(
        "rock drift {:.1e}, carbon drift {:.1e} of crust, {:.1} s",
        (rock - rock0) / rock0,
        (carbon - carbon0) / g.crust_carbon(&grid),
        started.elapsed().as_secs_f64()
    );
    let area: f64 = g.parcels.iter().map(|p| grid.area(p.cell)).sum();
    println!(
        "parcel area / sphere: {:.3}",
        area / (4.0 * std::f64::consts::PI)
    );
    let mut order: Vec<u32> = grid.cells().collect();
    order.sort_by(|&a, &b| terrain.elevation[b as usize].total_cmp(&terrain.elevation[a as usize]));
    for &c in order.iter().take(8) {
        let p = g.parcel_at(c).unwrap();
        let t: Vec<i64> = (0..4).map(|r| p.column.thickness_of(r) as i64).collect();
        println!(
            "high cell {c}: {:.0} m rock {t:?} lid {:.0} km {} lift {:.0}",
            terrain.height_above_sea(c),
            p.lid / 1e3,
            g.map.boundary[c as usize].label(),
            g.mantle.lift(g.mantle.warmth[c as usize])
        );
    }
    let mut heights: Vec<f64> = grid.cells().map(|c| terrain.height_above_sea(c)).collect();
    heights.sort_by(f64::total_cmp);
    print!("hypsometry:");
    for q in [0.01, 0.1, 0.25, 0.5, 0.65, 0.75, 0.85, 0.95, 0.99] {
        print!(
            " {:.0}%={:.0}",
            q * 100.0,
            heights[(q * heights.len() as f64) as usize]
        );
    }
    println!();
    for e in g.events.iter().rev().take(25).rev() {
        println!("{:6.1} Myr {}", e.time, e.describe());
    }
}

fn maps(g: &Geology, terrain: &Terrain, grid: &GeodesicGrid, dir: &str, t: f64) {
    std::fs::create_dir_all(dir).unwrap();
    let (w, h) = (720usize, 360usize);
    let mut img = vec![0u8; w * h * 3 * 3];
    for y in 0..h {
        for x in 0..w {
            let lat = (0.5 - (y as f64 + 0.5) / h as f64) * std::f64::consts::PI;
            let lon = ((x as f64 + 0.5) / w as f64 * 2.0 - 1.0) * std::f64::consts::PI;
            let c = grid.locate(Vec3::from_lat_lon(lat, lon));
            let e = terrain.height_above_sea(c);
            let i = c as usize;
            let height = if terrain.is_ocean(c) {
                let d = (-e / 6_000.0).clamp(0.0, 1.0);
                [
                    40.0 * (1.0 - d),
                    140.0 * (1.0 - d) + 20.0,
                    230.0 - 130.0 * d,
                ]
            } else {
                let u = (e / 5_000.0).clamp(0.0, 1.0);
                [80.0 + 170.0 * u, 150.0 + 60.0 * u, 60.0 + 170.0 * u]
            };
            let pl = g.plates[g.map.plate[i] as usize].id as f64;
            let mut plate = [
                128.0 + 100.0 * (pl * 2.1).sin(),
                128.0 + 100.0 * (pl * 3.7 + 1.0).sin(),
                128.0 + 100.0 * (pl * 5.3 + 2.0).sin(),
            ];
            if g.parcel_at(c).unwrap().column.is_continental() {
                plate = plate.map(|v| v * 0.55);
            }
            match g.map.boundary[i] {
                Boundary::Divergent => plate = [255.0, 60.0, 40.0],
                Boundary::Trench => plate = [30.0, 60.0, 255.0],
                Boundary::Collision => plate = [255.0, 255.0, 60.0],
                Boundary::Overriding => plate = [120.0, 200.0, 255.0],
                _ => {}
            }
            let age = g.age_at(c);
            let a = (age / 180.0).clamp(0.0, 1.0);
            let age = if g.parcel_at(c).unwrap().column.is_continental() {
                [90.0, 90.0, 90.0]
            } else {
                [
                    255.0 * (1.0 - a),
                    255.0 * (1.0 - (2.0 * a - 1.0).abs()),
                    255.0 * a,
                ]
            };
            for (k, col) in [height, plate, age].into_iter().enumerate() {
                let at = ((y + k * h) * w + x) * 3;
                for (j, v) in col.into_iter().enumerate() {
                    img[at + j] = v.clamp(0.0, 255.0) as u8;
                }
            }
        }
    }
    let mut f = std::fs::File::create(format!("{dir}/t{t:04.0}.ppm")).unwrap();
    write!(f, "P6\n{w} {}\n255\n", h * 3).unwrap();
    f.write_all(&img).unwrap();
}
