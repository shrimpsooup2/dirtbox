//! The places inside a cell where microbes live (design §4.10, stage W2).
//!
//! A sea cell is one habitat, its sunlit surface water. A land cell is split
//! into soil, marshes with water over mud, and lakes, whose depths are a habitat
//! of their own while the lake is parted into layers. The shares come from the
//! climate's water, and shift with it: what lives and lies on ground that
//! changes hands goes with the ground.

use dirtbox_climate::Climate;
use dirtbox_core::Rng;
use dirtbox_planet::Terrain;

use crate::metabolism::{MIN_BIOMASS, N_PER_C, NIT, OM, P_PER_C, PHOS, POOLS, SLOTS};
use crate::registry::{EMPTY, Registry, StrainId};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Habitat {
    /// The sea's surface water, or on land the soil.
    Ground = 0,
    /// The shallow water that stands in bogs, fens, marshes and swamps.
    Marsh = 1,
    /// The dark, waterlogged ground beneath it.
    Mud = 2,
    /// Lakes down to the depth that the wind stirs.
    Lake = 3,
    /// The still water below.
    Depths = 4,
}

pub const HABITATS: usize = 5;

impl Habitat {
    pub const ALL: [Habitat; HABITATS] = [
        Habitat::Ground,
        Habitat::Marsh,
        Habitat::Mud,
        Habitat::Lake,
        Habitat::Depths,
    ];

    pub fn index(self) -> usize {
        self as usize
    }

    /// What to call it on a map.
    pub fn label(self, ocean: bool) -> &'static str {
        match self {
            Habitat::Ground if ocean => "Sea",
            Habitat::Ground => "Soil",
            Habitat::Marsh => "Marsh water",
            Habitat::Mud => "Marsh mud",
            Habitat::Lake => "Lakes",
            Habitat::Depths => "Lake depths",
        }
    }
}

/// Habitats that cover less of a cell than this are left out, and so are
/// surface layers' depths that hold less of a lake.
const LEAST_SHARE: f64 = 1.0e-3;
/// Genomes closer than this (see [`crate::Genome::distance`]) live in the same
/// way: one more or one less module is a distance of 1.
const TWINS: f64 = 0.8;
/// Migrants smaller than this die on arrival, mol C m⁻² of cell.
pub(crate) const MIN_IMMIGRANT: f64 = 1.0e-8;

/// How a land cell is divided. The rest of it is soil.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Shape {
    /// Shares of the cell's area.
    pub marsh: f64,
    pub lake: f64,
    /// Share of the lakes' water below the layer that the wind stirs.
    pub deep: f64,
}

impl Shape {
    /// The shape of cell `i` now.
    pub fn of(climate: &Climate, terrain: &Terrain, i: usize) -> Self {
        if terrain.ocean_mask()[i] {
            return Self::default();
        }
        let land = &climate.land;
        let known = |x: f64| if x < LEAST_SHARE { 0.0 } else { x };
        let mut lake = known(land.lake_share[i]).min(1.0);
        let mut marsh = known(land.wetland[i]).min(1.0 - lake);
        // No room for soil: the water takes the last of it.
        if 1.0 - lake - marsh < LEAST_SHARE {
            if lake >= marsh {
                lake = 1.0 - marsh;
            } else {
                marsh = 1.0 - lake;
            }
        }
        let depth = land.lake_depth(climate.geometry(), i);
        let deep = if lake > 0.0 {
            known(climate.lakes.deep_share(i, depth))
        } else {
            0.0
        };
        Self { marsh, lake, deep }
    }

    /// Share of the cell that a habitat covers. The depths lie under the lake.
    pub fn share(&self, habitat: Habitat) -> f64 {
        match habitat {
            Habitat::Ground => {
                let rest = 1.0 - self.marsh - self.lake;
                if rest < 0.5 * LEAST_SHARE { 0.0 } else { rest }
            }
            // The mud lies under the water.
            Habitat::Marsh | Habitat::Mud => self.marsh,
            Habitat::Lake => self.lake,
            Habitat::Depths if self.deep > 0.0 => self.lake,
            Habitat::Depths => 0.0,
        }
    }
}

/// One habitat across the planet. All amounts are per m² of the whole cell, so
/// that they add up whatever the habitat's share.
#[derive(Clone)]
pub(crate) struct Layer {
    /// Strain slot ids and biomass (mol C m⁻²), `SLOTS` per cell.
    pub ids: Vec<StrainId>,
    pub bio: Vec<f64>,
    /// Dissolved pools, mol m⁻² (see `metabolism::OM` etc.).
    pub pools: Vec<[f64; POOLS]>,
}

impl Layer {
    pub fn new(cells: usize) -> Self {
        Self {
            ids: vec![EMPTY; cells * SLOTS],
            bio: vec![0.0; cells * SLOTS],
            pools: vec![[0.0; POOLS]; cells],
        }
    }

    pub fn spot(&mut self, c: usize) -> Spot<'_> {
        let slots = c * SLOTS..(c + 1) * SLOTS;
        Spot {
            ids: &mut self.ids[slots.clone()],
            bio: &mut self.bio[slots],
            pools: &mut self.pools[c],
        }
    }

    /// Living biomass in a cell, mol C m⁻².
    pub fn biomass(&self, c: usize) -> f64 {
        self.bio[c * SLOTS..(c + 1) * SLOTS].iter().sum()
    }

    /// The strains in a cell with their biomass, in slot order.
    pub fn strains(&self, c: usize) -> impl Iterator<Item = (StrainId, f64)> + '_ {
        let slots = c * SLOTS..(c + 1) * SLOTS;
        self.ids[slots.clone()]
            .iter()
            .copied()
            .zip(self.bio[slots].iter().copied())
            .filter(|s| s.0 != EMPTY)
    }

    /// Every cell of the layer, for parallel work.
    pub fn split(&mut self) -> impl rayon::iter::IndexedParallelIterator<Item = Spot<'_>> {
        use rayon::prelude::*;
        self.ids
            .par_chunks_mut(SLOTS)
            .zip(self.bio.par_chunks_mut(SLOTS))
            .zip(self.pools.par_iter_mut())
            .map(|((ids, bio), pools)| Spot { ids, bio, pools })
    }
}

/// One habitat in one cell.
pub(crate) struct Spot<'a> {
    pub ids: &'a mut [StrainId],
    pub bio: &'a mut [f64],
    pub pools: &'a mut [f64; POOLS],
}

/// Water, soil or mud on the move, with what lives in it. Per m² of cell, or
/// for whole cells, as its user likes.
#[derive(Clone, Default)]
pub(crate) struct Parcel {
    pub pools: [f64; POOLS],
    pub strains: Vec<(StrainId, f64)>,
}

impl Parcel {
    pub fn is_empty(&self) -> bool {
        self.strains.is_empty() && self.pools == [0.0; POOLS]
    }

    /// Adds `amount` of a strain.
    pub fn board(&mut self, id: StrainId, amount: f64) {
        match self.strains.iter_mut().find(|s| s.0 == id) {
            Some(s) => s.1 += amount,
            None => self.strains.push((id, amount)),
        }
    }

    pub fn add(&mut self, other: &Parcel, times: f64) {
        for (a, b) in self.pools.iter_mut().zip(other.pools) {
            *a += b * times;
        }
        for &(id, amount) in &other.strains {
            self.board(id, amount * times);
        }
    }

    /// Lets go of all but the `most` largest strains; the rest rot.
    pub fn crowd(&mut self, most: usize) {
        if self.strains.len() > most {
            self.strains
                .sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
            for (_, amount) in self.strains.drain(most..) {
                rot(&mut self.pools, amount);
            }
        }
    }
}

/// Dead cells break down into the pools.
fn rot(pools: &mut [f64; POOLS], amount: f64) {
    pools[OM] += amount;
    pools[NIT] += amount * N_PER_C;
    pools[PHOS] += amount * P_PER_C;
}

/// A number from 0 to 1 drawn from the strains and amount at hand, so that
/// the same world draws the same.
fn drawn(a: StrainId, b: StrainId, amount: f64) -> f64 {
    let names = (a as u64) << 32 | b as u64;
    Rng::from_seed(amount.to_bits() ^ names.rotate_left(17)).f64()
}

impl Spot<'_> {
    /// Adds a new mutant. It lives beside its parent until the next one
    /// comes, so that selection can tell the two apart: in a full place, it is
    /// one of the residents that makes room, as in [`Self::place`].
    pub fn found(&mut self, reg: &Registry, id: StrainId, amount: f64) {
        self.settle(reg, id, amount, true);
    }

    /// Adds `amount` of strain `id`, making room if needed by merging two
    /// strains. What is lost least goes first: the rarest of those that have a
    /// near twin here (the newcomer included) joins its nearest relative. Only
    /// where no two are alike does the rarest of all give way. So a rare kind
    /// that lives in its own way isn't crowded out by a common one's mutants.
    ///
    /// Which of two twins the merged strain takes after is drawn by their
    /// numbers, as genetic drift does it. On average this changes no gene's
    /// share, so that rare genes get their chance in a full place too.
    pub fn place(&mut self, reg: &Registry, id: StrainId, amount: f64) {
        self.settle(reg, id, amount, false);
    }

    fn settle(&mut self, reg: &Registry, id: StrainId, amount: f64, stays: bool) {
        if let Some(k) = self.ids.iter().position(|&x| x == id) {
            self.bio[k] += amount;
            return;
        }
        if let Some(k) = self.ids.iter().position(|&x| x == EMPTY) {
            self.ids[k] = id;
            self.bio[k] = amount;
            return;
        }
        // The residents, and the newcomer last.
        let new = self.ids.len();
        let who = |k: usize| if k == new { id } else { self.ids[k] };
        let much = |k: usize| if k == new { amount } else { self.bio[k] };
        let far = |a: usize, b: usize| reg.genome(who(a)).distance(reg.genome(who(b)));
        let nearest = |k: usize| {
            (0..=new)
                .filter(|&j| j != k)
                .map(|j| (j, far(k, j)))
                .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
                .unwrap()
        };
        let mut order: Vec<usize> = (0..=new).filter(|&k| k != new || !stays).collect();
        order.sort_by(|&a, &b| much(a).total_cmp(&much(b)).then(b.cmp(&a)));
        let (gone, (kept, _)) = order
            .iter()
            .map(|&k| (k, nearest(k)))
            .find(|(_, (_, d))| *d < TWINS)
            .unwrap_or_else(|| (order[0], nearest(order[0])));
        let (few, many) = (much(gone), much(kept));
        let twins = far(gone, kept) < TWINS;
        let heir = if twins && drawn(who(gone), who(kept), few) * (few + many) < few {
            who(gone)
        } else {
            who(kept)
        };
        // The merged strain takes one of the residents' places, and the
        // newcomer, if it stays apart, the other.
        let (place, free) = if kept == new {
            (gone, new)
        } else {
            (kept, gone)
        };
        if free != new {
            self.ids[free] = id;
            self.bio[free] = amount;
        }
        self.ids[place] = heir;
        self.bio[place] = few + many;
    }

    /// Takes in migrants. Those too few to settle die, unless their kind
    /// already lives here.
    pub fn welcome(&mut self, reg: &Registry, id: StrainId, amount: f64) {
        if amount >= MIN_IMMIGRANT || self.ids.contains(&id) {
            self.place(reg, id, amount);
        } else {
            rot(self.pools, amount.max(0.0));
        }
    }

    /// Adds `times` a parcel.
    pub fn take_in(&mut self, reg: &Registry, parcel: &Parcel, times: f64) {
        for (a, b) in self.pools.iter_mut().zip(parcel.pools) {
            *a += b * times;
        }
        for &(id, amount) in &parcel.strains {
            self.welcome(reg, id, amount * times);
        }
    }

    /// Gives up `share` of each pool in `shares` and of every strain.
    pub fn give_up(&mut self, shares: &[f64; POOLS], strains: f64) -> Parcel {
        let mut parcel = Parcel::default();
        for ((gone, pool), share) in parcel.pools.iter_mut().zip(&mut *self.pools).zip(shares) {
            *gone = *pool * share;
            *pool -= *gone;
        }
        if strains > 0.0 {
            for k in 0..self.ids.len() {
                if self.ids[k] == EMPTY {
                    continue;
                }
                let amount = self.bio[k] * strains;
                parcel.strains.push((self.ids[k], amount));
                self.bio[k] -= amount;
                if self.bio[k] < MIN_BIOMASS {
                    rot(self.pools, self.bio[k].max(0.0));
                    self.bio[k] = 0.0;
                    self.ids[k] = EMPTY;
                }
            }
        }
        parcel
    }

    fn give_all(&mut self, share: f64) -> Parcel {
        self.give_up(&[share; POOLS], share)
    }

    pub fn is_empty(&self) -> bool {
        self.ids.iter().all(|&id| id == EMPTY) && *self.pools == [0.0; POOLS]
    }
}

/// Moves what lives and lies in a cell's habitats as their borders shift.
///
/// Between soil and marsh, ground changes hands with all that is in it. When
/// a lake moves its shore, only living things cross: the ground keeps its
/// nutrients under water as mud, and the water keeps what is dissolved in it.
pub(crate) fn reshape(reg: &Registry, spots: &mut [Spot; HABITATS], old: &Shape, new: &Shape) {
    if old == new {
        return;
    }
    let [ground, marsh, mud, lake, depths] = spots;
    const LAND: [Habitat; 3] = [Habitat::Ground, Habitat::Marsh, Habitat::Lake];
    let change = LAND.map(|h| new.share(h) - old.share(h));
    let grown = change.map(|c| c.max(0.0));
    let total: f64 = grown.iter().sum();
    let dry_grown = grown[0] + grown[1];
    let mut loose = Parcel::default();
    for (h, change) in LAND.into_iter().zip(change) {
        if change >= 0.0 {
            continue;
        }
        let share = -change / old.share(h);
        let gone = new.share(h) <= 0.0;
        let mut leave = |spot: &mut Spot, pools: f64| {
            if !spot.is_empty() {
                loose.add(&spot.give_up(&[pools; POOLS], share), 1.0);
            }
        };
        match h {
            // What the lake floods stays where it is, as mud.
            Habitat::Ground => leave(ground, share * dry_grown / total),
            Habitat::Marsh => {
                let pools = if gone { 1.0 } else { share * dry_grown / total };
                leave(marsh, pools);
                leave(mud, pools);
            }
            _ => {
                let pools = if gone { 1.0 } else { 0.0 };
                leave(lake, pools);
                leave(depths, pools);
            }
        }
    }
    if !loose.is_empty() {
        let lives = std::mem::take(&mut loose.strains);
        for ((spot, grown), h) in [&mut *ground, &mut *mud, &mut *lake]
            .into_iter()
            .zip(grown)
            .zip(LAND)
        {
            let part = match h {
                Habitat::Lake => 0.0,
                _ if dry_grown > 0.0 => grown / dry_grown,
                // Everything was flooded.
                Habitat::Ground => 1.0,
                _ => 0.0,
            };
            for (a, b) in spot.pools.iter_mut().zip(loose.pools) {
                *a += b * part;
            }
            if grown > 0.0 {
                // Ground that is flooded turns to mud, and half of what lived
                // on it to life in the water.
                let floats = if h == Habitat::Marsh { 0.5 } else { 0.0 };
                for &(id, amount) in &lives {
                    let amount = amount * grown / total;
                    spot.welcome(reg, id, amount * (1.0 - floats));
                    if floats > 0.0 {
                        marsh.welcome(reg, id, amount * floats);
                    }
                }
            }
        }
    }
    // The border between a lake's layers.
    if new.deep > old.deep {
        let parcel = lake.give_all((new.deep - old.deep) / (1.0 - old.deep));
        depths.take_in(reg, &parcel, 1.0);
    } else if new.deep < old.deep {
        let parcel = depths.give_all((old.deep - new.deep) / old.deep);
        lake.take_in(reg, &parcel, 1.0);
    }
}

/// Lets a marsh's water and its mud trade what is dissolved, and cells.
/// `sinks` and `rises` are the shares of each pool that go down from the water
/// and up from the mud, and `cells` those of the living.
pub(crate) fn seep(
    reg: &Registry,
    [water, mud]: [&mut Spot; 2],
    sinks: &[f64; POOLS],
    rises: &[f64; POOLS],
    cells: [f64; 2],
) {
    let sinking = water.give_up(sinks, cells[0]);
    let rising = mud.give_up(rises, cells[1]);
    mud.take_in(reg, &sinking, 1.0);
    water.take_in(reg, &rising, 1.0);
}

/// Mixes water between two layers of a lake: `up` and `down` are the shares of
/// the lower and upper layer's water that change places.
pub(crate) fn stir(reg: &Registry, upper: &mut Spot, lower: &mut Spot, down: f64, up: f64) {
    let sinking = upper.give_all(down);
    let rising = lower.give_all(up);
    lower.take_in(reg, &sinking, 1.0);
    upper.take_in(reg, &rising, 1.0);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genome::Genome;

    /// Carbon, nitrogen and phosphorus in a cell's habitats, mol m⁻².
    fn held(layers: &[Layer]) -> [f64; 3] {
        let mut sum = [0.0; 3];
        for l in layers {
            let b = l.biomass(0);
            sum[0] += l.pools[0][OM] + b;
            sum[1] += l.pools[0][NIT] + b * N_PER_C;
            sum[2] += l.pools[0][PHOS] + b * P_PER_C;
        }
        sum
    }

    #[test]
    fn shifting_shores_move_life_without_losing_any() {
        let mut reg = Registry::default();
        let ids: Vec<StrainId> = (0..20)
            .map(|k| {
                let mut g = Genome::base_bacterium();
                g.temp_optimum = 280.0 + k as f32;
                reg.insert(g, None, 0.0)
            })
            .collect();
        let mut layers = vec![Layer::new(1); HABITATS];
        for (h, layer) in layers.iter_mut().enumerate() {
            let mut spot = layer.spot(0);
            for k in 0..6 {
                spot.place(&reg, ids[3 * h + k], 0.01 * (k + 1) as f64);
            }
            for (k, p) in spot.pools.iter_mut().enumerate() {
                *p = 0.1 * (h + k + 1) as f64;
            }
        }
        let shapes = [
            (0.1, 0.2, 0.5),
            (0.3, 0.2, 0.5),
            (0.3, 0.25, 0.7),
            (0.0, 0.6, 0.0),
            (0.3, 0.7, 0.2),
            (0.0, 0.0, 0.0),
            (0.2, 0.1, 0.4),
        ]
        .map(|(marsh, lake, deep)| Shape { marsh, lake, deep });
        let before = held(&layers);
        for w in shapes.windows(2) {
            {
                let mut iter = layers.iter_mut();
                let mut spots: [Spot; HABITATS] =
                    std::array::from_fn(|_| iter.next().unwrap().spot(0));
                reshape(&reg, &mut spots, &w[0], &w[1]);
            }
            for (a, b) in held(&layers).into_iter().zip(before) {
                assert!((a / b - 1.0).abs() < 1e-12, "{a} {b} at {:?}", w[1]);
            }
            for h in Habitat::ALL {
                // Drowned soil keeps its nutrients.
                if w[1].share(h) == 0.0 && h != Habitat::Ground {
                    let l = &layers[h.index()];
                    assert!(
                        l.biomass(0) == 0.0 && l.pools[0][NIT].abs() < 1e-12,
                        "{h:?}"
                    );
                }
            }
        }
    }
}
