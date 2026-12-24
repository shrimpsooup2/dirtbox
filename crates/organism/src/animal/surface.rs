//! The lie of the land on the living surface (design §4.10): where within a
//! cell its lakes, marshes, shores and dry ground are, and where its rivers
//! run.
//!
//! The climate knows what share of a cell is under water, not where. This map
//! says where, once and for all: every spot has a *rank*, the share of its cell
//! that lies lower than it. Water fills a cell from the bottom, so a lake that
//! covers a tenth of it stands on all spots with a rank below 0.1, and spreads
//! uphill when it rises. The shares are always those of the cell.
//!
//! Animals live on a scaled-down surface, but a river keeps its real width: it
//! is a line on the map, and whoever crosses it has all of it to cross.

use dirtbox_climate::Climate;
use dirtbox_climate::land::River;
use dirtbox_core::Vec3;
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::Terrain;
use dirtbox_planet::noise::Noise3;

use crate::places::{Place, Site};

/// Width of hills and hollows, relative to a cell's radius.
const HOLLOWS: f64 = 0.5;
/// Spots of each cell that are looked at to rank the others.
const LOOKS: usize = 64;
/// Seed of the map, beside the world's.
const MAP: u64 = 0x11E0;

/// The hills and hollows of every cell.
pub struct Relief {
    noise: Noise3,
    /// Hollows per unit of length on the unit sphere.
    pitch: f64,
    /// Heights of [`LOOKS`] spots of each cell, sorted.
    heights: Vec<[f32; LOOKS]>,
}

/// What an animal stands on or swims in.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Stand {
    Sea,
    /// A lake, and how deep it is here, m.
    Lake {
        depth: f64,
    },
    /// Dry or waterlogged ground.
    Land(Place),
    /// A glacier, or a frozen lake or sea.
    Ice,
}

impl Stand {
    pub fn is_water(self) -> bool {
        matches!(self, Stand::Sea | Stand::Lake { .. })
    }

    pub fn label(self) -> &'static str {
        match self {
            Stand::Sea => "in the sea",
            Stand::Lake { .. } => "in a lake",
            Stand::Land(Place::Marsh) => "in a marsh",
            Stand::Land(Place::Shore) => "on a shore",
            Stand::Land(_) => "on dry ground",
            Stand::Ice => "on ice",
        }
    }
}

/// A stretch of river within one cell: from the cell's centre to the edge that
/// it shares with `to`, on flat ground around the centre (m on the living
/// surface).
#[derive(Clone, Copy, Debug)]
pub struct Reach {
    /// The far end: the middle of the edge.
    pub end: [f64; 2],
    /// The cell that the river comes from, and whether it runs from the centre
    /// to the end or the other way.
    pub source: CellId,
    pub outward: bool,
    pub river: River,
}

/// Where a walk first meets a river.
#[derive(Clone, Copy, Debug)]
pub struct Meeting {
    /// Share of the walk done by then.
    pub at: f64,
    /// The river, and whether the walk leads to its left bank.
    pub reach: Reach,
    pub leftward: bool,
}

/// Flat ground around a cell's centre, m east and north of it on a living
/// surface of `radius` m.
#[derive(Clone, Copy, Debug)]
pub struct Flat {
    centre: Vec3,
    east: Vec3,
    north: Vec3,
    radius: f64,
}

impl Flat {
    pub fn around(grid: &GeodesicGrid, cell: CellId, radius: f64) -> Self {
        let (east, north) = grid.east_north(cell);
        Self {
            centre: grid.position(cell),
            east,
            north,
            radius,
        }
    }

    pub fn of(&self, p: Vec3) -> [f64; 2] {
        let k = self.radius / self.centre.dot(p).max(1e-9);
        [self.east.dot(p) * k, self.north.dot(p) * k]
    }
}

impl Relief {
    pub fn new(grid: &GeodesicGrid, seed: u64) -> Self {
        let mean_radius = (4.0 / grid.cell_count() as f64).sqrt();
        let mut relief = Self {
            noise: Noise3::new(seed ^ MAP),
            pitch: 1.0 / (HOLLOWS * mean_radius),
            heights: Vec::new(),
        };
        relief.heights = grid
            .cells()
            .map(|c| {
                let centre = grid.position(c);
                let (east, north) = grid.east_north(c);
                let radius = (grid.area(c) / std::f64::consts::PI).sqrt();
                let mut heights: [f32; LOOKS] = std::array::from_fn(|k| {
                    // Evenly spread over the cell, like the seeds of a sunflower.
                    let r = radius * ((k as f64 + 0.5) / LOOKS as f64).sqrt();
                    let a = k as f64 * 2.399_963;
                    relief.height(
                        (centre + east * (r * a.cos()) + north * (r * a.sin())).normalized(),
                    ) as f32
                });
                heights.sort_unstable_by(f32::total_cmp);
                heights
            })
            .collect();
        relief
    }

    fn height(&self, p: Vec3) -> f64 {
        let q = p * self.pitch;
        self.noise.fbm(q.x, q.y, q.z, 2, 0.4)
    }

    /// Share of `cell` that lies lower than the spot at `p`, 0–1.
    pub fn rank(&self, cell: CellId, p: Vec3) -> f64 {
        let h = self.height(p) as f32;
        let sorted = &self.heights[cell as usize];
        let above = sorted.partition_point(|&x| x < h);
        // Between the heights of the two spots around it.
        let part = if above == 0 || above == LOOKS {
            0.5
        } else {
            let (low, high) = (sorted[above - 1], sorted[above]);
            ((h - low) / (high - low).max(1e-12)) as f64
        };
        ((above as f64 - 0.5 + part) / LOOKS as f64).clamp(0.0, 1.0)
    }
}

/// What lies at the spot of `rank` in `cell`: lakes in the lowest places, then
/// marshes, then shores, then dry ground, and glaciers on top.
pub fn stand(terrain: &Terrain, climate: &Climate, site: &Site, cell: CellId, rank: f64) -> Stand {
    if terrain.is_ocean(cell) {
        return Stand::Sea;
    }
    let i = cell as usize;
    let lake = climate.land.lake_share[i].clamp(0.0, 1.0);
    if rank < lake {
        // Lakes are deepest in the middle, and as much of them lies at every
        // depth down to twice the mean.
        let mean = climate.land.lake_depth(climate.geometry(), i);
        return Stand::Lake {
            depth: 2.0 * mean * (1.0 - rank / lake),
        };
    }
    let marsh = lake + climate.land.wetland[i].min(1.0 - lake);
    if rank < marsh {
        return Stand::Land(Place::Marsh);
    }
    if rank < marsh + site.shares[Place::Shore.index()] {
        return Stand::Land(Place::Shore);
    }
    if rank > 1.0 - climate.glaciers.share(i) {
        return Stand::Ice;
    }
    Stand::Land(Place::Ground)
}

/// The rivers in `cell` that are wider than `least` m: its own, on its way out,
/// and those of its neighbours that flow into it. Inside a lake, the river is
/// the lake.
pub fn rivers(
    grid: &GeodesicGrid,
    terrain: &Terrain,
    climate: &Climate,
    flat: &Flat,
    cell: CellId,
    least: f64,
) -> impl Iterator<Item = Reach> {
    let receiver = &climate.drainage().receiver;
    let centre = grid.position(cell);
    let reach = move |from: CellId, to: CellId, outward: bool| {
        let river = climate.land.river(from as usize);
        let other = if outward { to } else { from };
        (river.width > least).then(|| Reach {
            end: flat.of((centre + grid.position(other)).normalized()),
            source: from,
            outward,
            river,
        })
    };
    let land = !terrain.is_ocean(cell);
    let own = receiver[cell as usize]
        .filter(|_| land)
        .and_then(|to| reach(cell, to, true));
    let others = grid
        .neighbours(cell)
        .iter()
        .filter(move |&&j| land && receiver[j as usize] == Some(cell))
        .filter_map(move |&j| reach(j, cell, false));
    own.into_iter().chain(others)
}

/// Where a straight walk from `a` to `b` first meets any of `rivers`.
pub fn meets(rivers: impl Iterator<Item = Reach>, a: [f64; 2], b: [f64; 2]) -> Option<Meeting> {
    let walk = [b[0] - a[0], b[1] - a[1]];
    let cross = |p: [f64; 2], q: [f64; 2]| p[0] * q[1] - p[1] * q[0];
    rivers
        .filter_map(|r| {
            // a + t·walk = s·end, with the river from the centre (0) to its end.
            let across = cross(walk, r.end);
            if across == 0.0 {
                return None;
            }
            let t = -cross(a, r.end) / across;
            let s = -cross(a, walk) / across;
            if !(0.0..=1.0).contains(&t) || !(0.0..=1.0).contains(&s) {
                return None;
            }
            Some(Meeting {
                at: t,
                reach: r,
                leftward: (across < 0.0) == r.outward,
            })
        })
        .min_by(|p, q| p.at.total_cmp(&q.at))
}

/// Where a river that comes from cell `source` carries what drifts in it for
/// `way` m on a living surface of `radius` m, from `p` on its course above or
/// below the edge of that cell: the place, and the way the river runs there. A
/// lake or the sea ends the trip.
#[allow(clippy::too_many_arguments)]
pub fn downstream(
    grid: &GeodesicGrid,
    climate: &Climate,
    still: impl Fn(CellId, Vec3) -> bool,
    radius: f64,
    mut source: CellId,
    mut above: bool,
    mut p: Vec3,
    way: f64,
) -> (Vec3, Vec3) {
    let receiver = &climate.drainage().receiver;
    let mut left = way / radius;
    let mut runs = Vec3::ZERO;
    loop {
        // The next bend: the edge of the cell, or the middle of the next.
        let Some(to) = receiver[source as usize] else {
            return (p, runs);
        };
        let next = if above {
            (grid.position(source) + grid.position(to)).normalized()
        } else {
            grid.position(to)
        };
        let far = p.dot(next).clamp(-1.0, 1.0).acos();
        if far > 1e-12 {
            runs = (next - p * p.dot(next)).normalized();
        }
        if left <= far {
            let q = (p * left.cos() + runs * left.sin()).normalized();
            return (q, (runs - q * q.dot(runs)).normalized());
        }
        left -= far;
        p = next;
        runs = (runs - p * p.dot(runs)).normalized();
        if still(if above { source } else { to }, p) {
            return (p, runs);
        }
        if above {
            above = false;
        } else {
            (source, above) = (to, true);
        }
    }
}

/// Distance from `p` to the nearest of `rivers`, m, and the river.
pub fn nearest(rivers: impl Iterator<Item = Reach>, p: [f64; 2]) -> Option<(f64, River)> {
    rivers
        .map(|r| {
            let [x, y] = r.end;
            let s = ((p[0] * x + p[1] * y) / (x * x + y * y).max(1e-300)).clamp(0.0, 1.0);
            ((p[0] - s * x).hypot(p[1] - s * y), r.river)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use dirtbox_core::Rng;

    #[test]
    fn ranks_share_out_every_cell_evenly() {
        let grid = GeodesicGrid::new(8);
        let relief = Relief::new(&grid, 7);
        let mut rng = Rng::from_seed(1);
        let mut below = [0; 10];
        let mut worst: f64 = 0.0;
        for c in grid.cells() {
            let mut low = 0;
            let mut seen = 0;
            while seen < 200 {
                let (e, n) = grid.east_north(c);
                let r = 1.4 * (grid.area(c) / std::f64::consts::PI).sqrt();
                let p = grid.position(c)
                    + e * (r * (2.0 * rng.f64() - 1.0))
                    + n * (r * (2.0 * rng.f64() - 1.0));
                let p = p.normalized();
                if grid.locate(p) != c {
                    continue;
                }
                seen += 1;
                let rank = relief.rank(c, p);
                below[(rank * 10.0).min(9.0) as usize] += 1;
                low += (rank < 0.3) as usize;
            }
            worst = worst.max((low as f64 / 200.0 - 0.3).abs());
        }
        let all: usize = below.iter().sum();
        for b in below {
            let share = b as f64 / all as f64;
            assert!((0.085..0.115).contains(&share), "{share}");
        }
        assert!(worst < 0.2, "{worst}");
    }

    #[test]
    fn a_walk_meets_the_rivers_in_its_way() {
        let river = River {
            width: 100.0,
            depth: 2.0,
            speed: 1.0,
        };
        let reaches = [
            Reach {
                end: [100.0, 0.0],
                source: 1,
                outward: true,
                river,
            },
            Reach {
                end: [0.0, 100.0],
                source: 2,
                outward: false,
                river,
            },
        ];
        let from = |a, b| meets(reaches.iter().copied(), a, b);
        let m = from([50.0, -10.0], [50.0, 30.0]).unwrap();
        assert!((m.at - 0.25).abs() < 1e-12);
        assert!(m.reach.source == 1 && m.leftward);
        assert!(!from([50.0, 30.0], [50.0, -10.0]).unwrap().leftward);
        // The one it meets first, if both lie in its way.
        let m = from([30.0, -1.0], [-1.0, 60.0]).unwrap();
        assert_eq!(m.reach.source, 1);
        // One flows in from the north, so its water runs south.
        let m = from([10.0, 50.0], [-10.0, 50.0]).unwrap();
        assert!(m.reach.source == 2 && !m.leftward);
        assert!(from([-10.0, -10.0], [-50.0, 90.0]).is_none());
        let (far, _) = nearest(reaches.iter().copied(), [50.0, -7.0]).unwrap();
        assert!((far - 7.0).abs() < 1e-12);
    }
}
