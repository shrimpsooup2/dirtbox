//! Phase W3 exit checks (design §4.10): plants and water. Trees and grass must
//! share savannas by drawing on different depths, the tallest forests must
//! stand where it is wet and mild, plants of wet ground must evolve there,
//! salt-bearing plants must ring salt lakes, and fleshy plants must belong to
//! seasonal deserts.

use dirtbox_climate::{StepMode, TOPSOIL};
use dirtbox_core::SimTime;
use dirtbox_grid::CellId;
use dirtbox_organism::{Cohort, GrowthForm, Place, PlantGenome, SLA};
use dirtbox_planet::Preset;
use dirtbox_sim::{EvolutionSettings, Landscape, World, WorldConfig};

fn earth(subdivision: u32, seed: u64) -> World {
    let config = WorldConfig {
        seed,
        grid_subdivision: subdivision,
        landscape: Landscape::Noise,
        seed_life: false,
        ..WorldConfig::from_preset(Preset::EarthModern)
    };
    let mut w = World::with_spin_up(config, 3.0, &mut |_| {}).unwrap();
    w.set_climate_mode(StepMode::DailyMean);
    w
}

fn plant(w: &mut World, kinds: &[PlantGenome]) {
    let s = w.state();
    let land: Vec<CellId> = s.grid.cells().filter(|&c| !s.terrain.is_ocean(c)).collect();
    for g in kinds {
        w.state_mut().introduce_plants(&land, g.clone(), 0.05);
    }
}

fn run_years(w: &mut World, years: f64) {
    let s = w.state();
    let year = s.calendar().year_length / s.time_model().season_speed;
    let end = SimTime::from_seconds_ceil(s.now().seconds() + years * year);
    w.run_until(end);
}

/// A land cell and its weather.
struct Spot {
    cell: CellId,
    /// Rain and snow of the last year, mm.
    rain: f64,
    /// Mean temperature of the last year, °C.
    warmth: f64,
}

fn land(w: &World) -> Vec<Spot> {
    let s = w.state();
    let year = s.climate.stats.last_year.as_ref().unwrap();
    s.grid
        .cells()
        .filter(|&c| !s.terrain.is_ocean(c))
        .map(|c| Spot {
            cell: c,
            rain: year.annual_precipitation(c as usize),
            warmth: year.annual_mean_temperature(c as usize) - 273.15,
        })
        .collect()
}

/// Leaf area of the plants of `place` that `pick` chooses, m² per m² of it.
fn leaves(w: &World, c: CellId, place: Place, pick: impl Fn(&PlantGenome, &Cohort) -> bool) -> f64 {
    let v = &w.state().vegetation;
    let share = v.site(c).shares[place.index()];
    if share <= 0.0 {
        return 0.0;
    }
    v.cohorts(c)
        .iter()
        .filter(|k| k.place == place && pick(&v.lineage(k.lineage).unwrap().genome, k))
        .map(|k| k.leaf * SLA / share)
        .sum()
}

fn mean(values: impl IntoIterator<Item = f64>) -> f64 {
    let (n, sum) = values
        .into_iter()
        .fold((0.0, 0.0), |(n, sum), v| (n + 1.0, sum + v));
    if n > 0.0 { sum / n } else { 0.0 }
}

/// Leaf area that a form has on average over these cells, m² per m² of `place`.
fn cover<'a>(
    w: &World,
    spots: impl IntoIterator<Item = &'a Spot>,
    place: Place,
    form: GrowthForm,
) -> f64 {
    mean(
        spots
            .into_iter()
            .map(|p| leaves(w, p.cell, place, |g, _| g.form() == form)),
    )
}

#[test]
fn every_kind_of_plant_finds_the_water_that_suits_it() {
    let mut w = earth(12, 3);
    plant(&mut w, &PlantGenome::modern());
    run_years(&mut w, 8.0);
    let (w, spots) = (&w, land(&w));
    let (s, ground) = (w.state(), Place::Ground);
    let v = &s.vegetation;
    let warm = |low: f64, high: f64| -> Vec<&Spot> {
        spots
            .iter()
            .filter(|p| p.warmth > 10.0 && (low..high).contains(&p.rain))
            .collect()
    };

    // Between desert and forest, trees and grass share the ground, and the
    // trees look for water deeper down. Without fire, trees close ranks from
    // about 600 mm up (Bond et al. 2005).
    let savannas = warm(200.0, 600.0);
    let shared: Vec<&&Spot> = savannas
        .iter()
        .filter(|p| {
            [GrowthForm::Tree, GrowthForm::Herb]
                .iter()
                .all(|&f| cover(w, [**p], ground, f) > 0.3)
        })
        .collect();
    let deep = |form: GrowthForm| {
        let (mut below, mut all) = (0.0, 0.0);
        for p in &shared {
            let bottom = v.site(p.cell).soil;
            for k in v.cohorts(p.cell).iter().filter(|k| k.place == ground) {
                let g = &v.lineage(k.lineage).unwrap().genome;
                if g.form() == form {
                    below += k.leaf * (1.0 - g.root_layers(TOPSOIL.min(bottom), bottom)[0]);
                    all += k.leaf;
                }
            }
        }
        below / all
    };
    let (trees, grass) = (deep(GrowthForm::Tree), deep(GrowthForm::Herb));
    eprintln!(
        "trees and grass share {} of {} cells with 200–600 mm; {:.0}% of tree roots and {:.0}% of grass roots lie below the topsoil",
        shared.len(),
        savannas.len(),
        100.0 * trees,
        100.0 * grass
    );
    assert!(shared.len() >= 4, "{}", shared.len());
    assert!(trees > grass);

    // The tallest forests stand where it is wet and mild.
    let mut tall: Vec<&Spot> = spots.iter().collect();
    tall.sort_by(|a, b| {
        v.canopy_height(b.cell)
            .total_cmp(&v.canopy_height(a.cell))
            .then(a.cell.cmp(&b.cell))
    });
    tall.truncate(spots.len() / 20);
    let height = mean(tall.iter().map(|p| v.canopy_height(p.cell)));
    let rain = mean(tall.iter().map(|p| p.rain));
    let warmth = mean(tall.iter().map(|p| p.warmth));
    let usual = mean(spots.iter().map(|p| p.rain));
    eprintln!(
        "the tallest twentieth of the land: {height:.1} m, {rain:.0} mm (all land {usual:.0}), {warmth:.1} °C"
    );
    assert!(height > 15.0, "{height}");
    assert!(rain > 1.2 * usual, "{rain} of {usual}");
    assert!((5.0..22.0).contains(&warmth), "{warmth}");

    // Fleshy plants belong to the edges of deserts, and deserts proper are
    // bare.
    let fleshy = |cells: &[&Spot]| {
        let all = mean(cells.iter().map(|p| leaves(w, p.cell, ground, |_, _| true)));
        let these = cover(w, cells.iter().copied(), ground, GrowthForm::Succulent);
        (these, these / all)
    };
    let (dry, dry_share) = fleshy(&warm(100.0, 300.0));
    let (_, wet_share) = fleshy(&warm(900.0, 1e9));
    eprintln!(
        "succulents have {dry:.2} m² of leaf per m² at 100–300 mm, {:.0}% of all there, and {:.0}% above 900 mm",
        100.0 * dry_share,
        100.0 * wet_share
    );
    assert!(dry > 0.1 && dry_share > 5.0 * wet_share);
    let desert = mean(
        warm(0.0, 50.0)
            .iter()
            .map(|p| leaves(w, p.cell, ground, |_, _| true)),
    );
    assert!(desert < 0.05, "{desert}");

    // Reeds and mangroves hold the marshes and tidal shores of warm, wet coasts.
    for (place, least) in [(Place::Marsh, 1.0), (Place::Shore, 0.2)] {
        let here: Vec<&Spot> = warm(450.0, 1e9)
            .into_iter()
            .filter(|p| v.site(p.cell).shares[place.index()] > 0.01)
            .collect();
        let of = |form| cover(w, here.iter().copied(), place, form);
        let built = of(GrowthForm::Reed) + of(GrowthForm::Mangrove);
        let all = mean(here.iter().map(|p| leaves(w, p.cell, place, |_, _| true)));
        eprintln!(
            "{}: reeds {:.2}, mangroves {:.2}, all plants {all:.2}",
            place.label(),
            of(GrowthForm::Reed),
            of(GrowthForm::Mangrove)
        );
        assert!(built > least && built > 0.9 * all, "{built} of {all}");
    }

    // Salt lakes away from the sea have a ring of plants that bear salt.
    let mut ringed = 0;
    for p in &spots {
        let site = v.site(p.cell);
        let [_, brine] = site.salt[Place::Shallows.index()];
        let inland = s.climate.coasts.flats[p.cell as usize] <= 0.0;
        if brine < 35.0 || site.shares[Place::Shore.index()] <= 0.0 || !inland {
            continue;
        }
        let of = |salty: bool| {
            leaves(w, p.cell, Place::Shore, |g, _| {
                (g.salt_tolerance >= 20.0) == salty
            })
        };
        let (bearing, tender) = (of(true), of(false));
        eprintln!(
            "salt lake at {} ({:.0} mm, {:.0} °C, {brine:.0} g/kg): {bearing:.2} of salt-bearing plants, {tender:.2} of others",
            p.cell, p.rain, p.warmth
        );
        ringed += u32::from(bearing > 0.2 && bearing > 2.0 * tender);
    }
    assert!(ringed >= 2, "{ringed}");
}

/// What the plants of a place are like on average, weighted by their leaves.
fn typical(w: &World, place: Place, gene: impl Fn(&PlantGenome) -> f64) -> f64 {
    let s = w.state();
    let geo = s.climate.geometry();
    let (mut sum, mut all) = (0.0, 0.0);
    for c in s.grid.cells().filter(|&c| !s.terrain.is_ocean(c)) {
        for k in s.vegetation.cohorts(c).iter().filter(|k| k.place == place) {
            let leaf = k.leaf * geo.area[c as usize];
            sum += leaf * gene(&s.vegetation.lineage(k.lineage).unwrap().genome);
            all += leaf;
        }
    }
    sum / all
}

#[test]
fn dry_land_plants_evolve_to_live_in_marshes_and_on_shores() {
    let mut w = earth(8, 5);
    let settlers = [
        PlantGenome::grass(),
        PlantGenome::savanna_grass(),
        PlantGenome::tree(),
    ];
    assert!(
        settlers
            .iter()
            .all(|g| g.air_channels == 0.0 && g.buoyancy == 0.0)
    );
    plant(&mut w, &settlers);
    w.state_mut().set_vegetation_time_lapse(100.0);
    let faster = EvolutionSettings {
        mutation_multiplier: 10.0,
        ..w.state().evolution().clone()
    };
    w.set_evolution(faster).unwrap();
    let wet = |w: &World| {
        w.state().vegetation.stats().place_biomass[1..3]
            .iter()
            .sum::<f64>()
    };
    run_years(&mut w, 1.0);
    let settled = wet(&w);
    run_years(&mut w, 6.0);
    let of = |gene: fn(&PlantGenome) -> f64| Place::ALL.map(|p| typical(&w, p, gene));
    let air = of(|g| g.air_channels as f64);
    let salt = of(|g| g.salt_tolerance as f64);
    eprintln!(
        "after {} plant years: air channels {:.2} on open ground, {:.2} in marshes, {:.2} on shores; they bear {:.1}, {:.1} and {:.1} g/kg of salt; {:.1} times the plants on wet ground",
        w.state().vegetation.stats().plant_years,
        air[0],
        air[1],
        air[2],
        salt[0],
        salt[1],
        salt[2],
        wet(&w) / settled
    );
    assert!(air[1] > 0.3 && air[2] > 0.2 && air[0] < 0.15, "{air:?}");
    assert!(salt[2] > 2.0 * salt[0], "{salt:?}");
    assert!(wet(&w) > 5.0 * settled);
}
