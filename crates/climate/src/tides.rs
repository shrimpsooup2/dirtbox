//! Tides along the coasts (design §4.10).
//!
//! The open sea rises and falls by well under a metre. What reaches the coast
//! depends on the way there: waves of tide steepen as the water shoals
//! (Green's law), swell where a shelf is wide enough to resonate and die out
//! beyond that, and crowd together in bays. Seas too small for the pull to
//! work on have hardly any.

use dirtbox_planet::Terrain;
use dirtbox_planet::moons::Tides;

use crate::land::LandWater;
use crate::transport::Geometry;

/// Depth of the water off a coast where the tide is measured, m.
const COAST_DEPTH: f64 = 20.0;
/// Depth that parts the shelf from the deep sea, m.
const SHELF_EDGE: f64 = 1_000.0;
/// Friction on shelves, as the share of a tide lost per radian of its phase.
const FRICTION: f64 = 0.3;
/// Speed of the tide's edge over gently sloping flats, m s⁻¹.
const FLOOD_SPEED: f64 = 0.5;

/// The tides of every coast.
#[derive(Clone, Debug, Default)]
pub struct Coasts {
    /// Height between low and high water at spring tides, m: in the sea, and
    /// on the shores of land cells.
    pub range: Vec<f64>,
    /// Share of each land cell that the tide covers and bares.
    pub flats: Vec<f64>,
}

impl Coasts {
    pub fn map(
        geo: &Geometry,
        terrain: &Terrain,
        land: &LandWater,
        tides: &Tides,
        gravity: f64,
    ) -> Self {
        let ocean = terrain.ocean_mask();
        let n = ocean.len();
        let mut out = Self {
            range: vec![0.0; n],
            flats: vec![0.0; n],
        };
        if tides.spring <= 0.0 {
            return out;
        }
        let depth: Vec<f64> = (0..n)
            .map(|i| (terrain.sea_level() - terrain.elevation[i]).max(COAST_DEPTH))
            .collect();
        // Time a wave of tide needs from the deep sea to each cell, s.
        let mut time: Vec<f64> = (0..n)
            .map(|i| {
                if ocean[i] && depth[i] >= SHELF_EDGE {
                    0.0
                } else {
                    f64::INFINITY
                }
            })
            .collect();
        let mut wave: Vec<usize> = (0..n).filter(|&i| time[i] == 0.0).collect();
        while !wave.is_empty() {
            let mut next = Vec::new();
            for &i in &wave {
                for e in geo.edges(i) {
                    let j = geo.neighbour[e];
                    if !ocean[j] {
                        continue;
                    }
                    let speed = (gravity * 0.5 * (depth[i] + depth[j])).sqrt();
                    let t = time[i] + geo.edge_length[e] / geo.conductance[e] / speed;
                    if t < time[j] - 1e-6 {
                        time[j] = t;
                        next.push(j);
                    }
                }
            }
            wave = next;
        }
        // Size and mean depth of each sea.
        let mut size = vec![(0.0, 0.0); n];
        let mut seen = vec![false; n];
        for start in 0..n {
            if !ocean[start] || seen[start] {
                continue;
            }
            let (mut area, mut volume) = (0.0, 0.0);
            let mut cells = vec![start];
            seen[start] = true;
            let mut k = 0;
            while k < cells.len() {
                let i = cells[k];
                k += 1;
                area += geo.area[i];
                volume += geo.area[i] * depth[i];
                for e in geo.edges(i) {
                    let j = geo.neighbour[e];
                    if ocean[j] && !seen[j] {
                        seen[j] = true;
                        cells.push(j);
                    }
                }
            }
            for i in cells {
                size[i] = (area, volume / area);
            }
        }
        let whole: f64 = geo.area.iter().sum();
        let radius = (whole / (4.0 * std::f64::consts::PI)).sqrt();
        for i in (0..n).filter(|&i| ocean[i]) {
            let (area, mean_depth) = size[i];
            // A small sea feels nearly the same pull from shore to shore.
            let felt = (area.sqrt() / radius).min(1.0);
            // Without a deep sea, the tide has no way in but its own.
            let phase = if time[i].is_finite() {
                std::f64::consts::TAU * time[i] / tides.period
            } else {
                0.0
            };
            let swell = 1.0 / (phase.cos().powi(2) + (FRICTION * phase).powi(2)).sqrt();
            let shoals = (mean_depth / depth[i]).powf(0.25);
            out.range[i] = tides.spring * felt * swell * shoals;
        }
        let quarter = 0.25 * tides.period;
        for i in (0..n).filter(|&i| !ocean[i]) {
            let (mut shore, mut range) = (0.0, 0.0f64);
            for e in geo.edges(i) {
                let j = geo.neighbour[e];
                if !ocean[j] {
                    continue;
                }
                shore += geo.edge_length[e];
                // Half open water lies before a straight coast; at the head of
                // a bay there is less, and the tide crowds in.
                let around = geo.edges(j).count() as f64;
                let open = geo.edges(j).filter(|&k| ocean[geo.neighbour[k]]).count() as f64;
                let crowds = (0.5 * around / open.max(0.5)).sqrt();
                let shoals = (depth[j] / COAST_DEPTH).powf(0.25);
                range = range.max(out.range[j] * crowds * shoals);
            }
            if shore == 0.0 {
                continue;
            }
            out.range[i] = range;
            // The flood runs up the shore until it is as high as the tide, or
            // until the tide turns.
            let slope = land.spread(i) / geo.area[i].sqrt();
            let width = (range / slope).min(FLOOD_SPEED * quarter);
            out.flats[i] = (shore * width / geo.area[i]).min(1.0);
        }
        out
    }
}
