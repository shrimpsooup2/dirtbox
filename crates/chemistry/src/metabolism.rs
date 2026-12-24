//! One grid cell's microbial community over one step: who can grow on what,
//! how they share food, light and nutrients, who eats whom, who dies, and
//! which new strains arise (design §6.1).
//!
//! Every module is a real redox reaction, and every mole is booked: carbon
//! moves between the atmosphere (CO₂, CH₄), dissolved organics and biomass;
//! nitrogen and phosphorus move between dissolved pools and biomass in the
//! Redfield ratio (C:N:P = 106:16:1).

use dirtbox_core::Rng;

use dirtbox_planet::stars::{
    ANOXYGENIC_RED_LIMIT_NM, BANDS, OXYGENIC_RED_LIMIT_NM, band_centre, pigment_bands,
};

use crate::genome::{Genome, MODULE_COUNT, Module, salt_scale};
use crate::registry::{EMPTY, Registry, StrainId};

/// Strain slots per cell (design §6.1: K).
pub const SLOTS: usize = 8;

pub const DAY: f64 = 86_400.0;
pub const YEAR: f64 = 365.25 * DAY;

/// Nitrogen and phosphorus per carbon in biomass (Redfield).
pub const N_PER_C: f64 = 16.0 / 106.0;
pub const P_PER_C: f64 = 1.0 / 106.0;

/// Dissolved O₂ in the mixed layer at today's air (0.21 bar), mol m⁻³.
pub const O2_SATURATION: f64 = 0.25;
/// Today's oxygen partial pressure, bar.
pub const O2_TODAY: f64 = 0.21;

/// Indices into a cell's pool array.
pub const OM: usize = 0;
pub const H2: usize = 1;
pub const RED: usize = 2;
pub const O2: usize = 3;
pub const NIT: usize = 4;
pub const PHOS: usize = 5;
/// Stored per cell.
pub const POOLS: usize = 6;
/// Working copy only: this cell's share of atmospheric CO₂ for the step.
pub const CO2: usize = 6;
const WORK: usize = 7;

/// Below this, a population is gone, mol C m⁻².
pub const MIN_BIOMASS: f64 = 1.0e-9;

// --- Physiology ---------------------------------------------------------
// Maximum specific growth rates at full efficiency, per day.
const MU_FERMENT: f64 = 1.0;
const MU_AEROBIC: f64 = 2.0;
const MU_METHANOGEN: f64 = 0.6;
const MU_CHEMO: f64 = 0.8;
const MU_ANOXYGENIC: f64 = 0.8;
const MU_OXYGENIC: f64 = 1.0;
const MU_PHAGO: f64 = 1.0;

// Growth yields, mol biomass C per mol substrate. They follow the energy
// each reaction releases: respiring organics with O₂ yields ~14× more
// energy than fermenting them.
const Y_FERMENT: f64 = 0.1;
const Y_AEROBIC: f64 = 0.5;
/// Per mol H₂ (4 H₂ + CO₂ → CH₄ releases little energy).
const Y_METHANOGEN: f64 = 0.015;
/// Per mol O₂-equivalent of reductant, with and without oxygen to burn it.
const Y_CHEMO_OXIC: f64 = 0.25;
const Y_CHEMO_ANOXIC: f64 = 0.05;
const Y_PHAGO: f64 = 0.35;
/// H₂ released per mol organic C fermented.
const H2_PER_FERMENT: f64 = 0.67;

// Half-saturation constants, mol m⁻² of the mixed layer.
const K_ORGANICS: f64 = 0.002;
const K_H2: f64 = 0.002;
const K_REDUCTANT: f64 = 0.01;
const K_O2: f64 = 0.05;
const K_PREY: f64 = 0.005;
/// Phototroph biomass that absorbs 63% of the light, mol C m⁻².
pub const SHADING_BIOMASS: f64 = 0.05;
/// Best-case photosynthesis: ~10 photons per CO₂ at ~0.22 MJ per mol of
/// photons, mol C per J of usable light.
const QUANTUM_YIELD: f64 = 4.5e-7;

// Death, per day.
const BASE_DEATH: f64 = 0.01;
const MAINTENANCE: f64 = 0.01;
const COLD_HEAT_DEATH: f64 = 0.15;
const DROUGHT_DEATH: f64 = 0.1;
const OXYGEN_DEATH: f64 = 0.5;
const TOXIN_DEATH: f64 = 0.4;
/// Pace at which a fully dormant cell lives, relative to one awake: what keeps
/// cells alive takes about a thousandth of what growth does (Price & Sowers
/// 2004). Oxygen and other poisons work through a cell's own metabolism, so
/// they too harm it that much more slowly.
const RESTING: f64 = 1.0e-3;
/// Pores with necks finer than this keep out whatever is bigger, µm (Wright et
/// al. 1995).
const FINE_PORES: f64 = 3.0;

/// Hydrothermal fluid temperature at the heart of a vent field, K.
const VENT_FLUID: f64 = 360.0;
/// Temperature tolerance with no specialist/generalist penalty, K.
const TOLERANCE_REF: f64 = 10.0;
/// Share of nutrients from dead cells that sinks below the mixed layer.
pub const EXPORT_FRACTION: f64 = 0.15;

/// A new strain takes this share of its parent's local population.
const SPAWN_SHARE: f64 = 0.02;
/// Populations this size or larger mutate at the full rate, mol C m⁻².
const MUTATION_REF: f64 = 1.0e-3;

/// What a cell offers its microbes this step.
#[derive(Clone, Copy, Debug)]
pub struct CellEnv {
    /// Share of dead cells' nutrients, and of their carbon, that sinks out of
    /// this layer of water.
    pub sinks: f64,
    pub sinks_carbon: f64,
    /// Depth of the water, relative to the sea's mixed layer: food for the
    /// taking per litre is what cells feel, not per m². 1 in soil.
    pub column: f64,
    /// Salt in the water, g/kg.
    pub salinity: f64,
    /// Share of the place where its water meets water of another salinity
    /// (estuaries, salt-sprayed shores), and that other salinity, g/kg.
    pub brackish: f64,
    pub meets: f64,
    /// Light that the water itself takes, as an optical depth.
    pub murk: f64,
    /// Cells that the finest pores shelter from their hunters, mol C m⁻².
    pub shelter: f64,
    /// Water temperature (liquid under ice), or ground temperature on land, K.
    pub temperature: f64,
    /// 1 in water; soil moisture on land.
    pub wetness: f64,
    /// Pace of life: 1, or next to nothing in ice, which keeps cells as they
    /// are rather than killing them.
    pub pace: f64,
    /// Starlight reaching the surface, all wavelengths, W m⁻² (daily mean).
    pub light: f64,
    /// Share of that light (relative to the top of the atmosphere) in each
    /// band of [`dirtbox_planet::stars`].
    pub bands: [f64; BANDS],
    /// Hydrothermal vent strength; at 1, warm water covers half the cell.
    pub vent: f64,
    /// Oxygen relative to water saturated with today's air (land: air), and
    /// the share of the place that it reaches: all of it where water or air is
    /// stirred, but only the top of still mud.
    pub oxygen: f64,
    pub oxic: f64,
    /// CO₂ limitation of carbon fixation, 0–1.
    pub co2_factor: f64,
    /// Step length, s.
    pub dt: f64,
    /// Geologic years this step stands for (mutation).
    pub geologic_years: f64,
}

/// A new strain that arose in this cell.
pub struct Spawn {
    pub parent: StrainId,
    pub genome: Genome,
    pub biomass: f64,
}

/// What the cell exchanged with the world outside its own pools.
#[derive(Default)]
pub struct CellExchange {
    /// Methane released, mol m⁻².
    pub ch4: f64,
    /// Oxygen that went straight to the air, mol m⁻².
    pub o2: f64,
    /// Nitrogen fixed from N₂, mol N m⁻².
    pub n_fixed: f64,
    /// Nutrients and carbon that sank out of the layer, mol m⁻².
    pub export_n: f64,
    pub export_p: f64,
    pub export_c: f64,
    /// Carbon fixed by autotrophs, mol C m⁻² (for productivity stats).
    pub fixed: f64,
    pub spawns: Vec<Spawn>,
}

fn gaussian(t: f64, optimum: f64, sigma: f64) -> f64 {
    let z = (t - optimum) / sigma;
    (-0.5 * z * z).exp()
}

/// How well a genome copes with a cell's temperatures, 0–1. Vents add a hot
/// gradient (from the water's temperature up to the vent fluid's) covering
/// half the cell at full strength; a strain whose optimum lies anywhere along
/// it finds a comfortable spot there.
pub fn thermal_fitness(g: &Genome, env: &CellEnv) -> f64 {
    let opt = g.temp_optimum as f64;
    let tol = g.temp_tolerance as f64;
    // Generalists pay for their breadth.
    let peak = (TOLERANCE_REF / tol).sqrt().min(1.2);
    // At most the whole cell.
    let hot = (0.5 * env.vent).min(1.0);
    let t = env.temperature;
    let ambient = gaussian(t, opt, tol);
    let gradient = if hot > 0.0 {
        gaussian(opt.clamp(t.min(VENT_FLUID), VENT_FLUID), opt, tol)
    } else {
        0.0
    };
    (peak * ((1.0 - hot) * ambient + hot * gradient)).min(1.0)
}

/// Spread of the salinities that a cell balanced for one of them can bear, on
/// [`salt_scale`].
const SALT_TOLERANCE: f64 = 0.5;
/// Water this salty, g/kg, is too dry for any cell.
const DEAD_SALT: f64 = 380.0;

/// How well a genome copes with the salt where it lives, 0–1. Where fresh and
/// salty water meet, every salinity between them is to be found somewhere.
pub fn salt_fitness(g: &Genome, env: &CellEnv) -> f64 {
    let made_for = g.salinity as f64;
    let copes = |salt: f64| {
        let fits = gaussian(salt_scale(salt), salt_scale(made_for), SALT_TOLERANCE);
        // Brine holds on to its water: everyone in it is slow.
        fits * (1.0 - salt / DEAD_SALT).max(0.0)
    };
    let (here, there) = (env.salinity, env.meets);
    let between = copes(made_for.clamp(here.min(there), here.max(there)));
    (1.0 - env.brackish) * copes(here) + env.brackish * between
}

/// How well a genome suits water of a temperature (K) and salinity (g/kg)
/// that are the same everywhere, 0–1.
pub fn suits(g: &Genome, temperature: f64, salinity: f64) -> f64 {
    gaussian(temperature, g.temp_optimum as f64, g.temp_tolerance as f64)
        * gaussian(
            salt_scale(salinity),
            salt_scale(g.salinity as f64),
            SALT_TOLERANCE,
        )
}

/// Oxygen in water in balance with today's air (0.2095 atm), mol m⁻³, at
/// `celsius` °C and `salinity` g/kg (Weiss 1970). Warm and salty water holds
/// less.
pub fn oxygen_solubility(celsius: f64, salinity: f64) -> f64 {
    let t = (celsius.clamp(-2.0, 100.0) + 273.15) / 100.0;
    let ln = -173.4292 + 249.6339 / t + 143.3483 * t.ln() - 21.8492 * t
        + salinity * (-0.033096 + 0.014259 * t - 0.0017 * t * t);
    // From mL of gas per litre.
    ln.exp() * 0.04466
}

/// Oxygen stress on a strain, 0–1.
pub fn oxygen_stress(g: &Genome, oxygen: f64) -> f64 {
    let x = oxygen.max(0.0);
    x / (x + 0.02) * (1.0 - g.oxygen_tolerance as f64)
}

/// Fraction of growth a strain loses to its traits' upkeep (≥ 1).
fn upkeep(g: &Genome) -> f64 {
    1.0 + 0.3 * g.motility as f64
        + 0.15 * g.dormancy as f64
        + 0.2 * g.adhesion as f64
        + 0.4 * g.toxin as f64
        + 0.15 * g.differentiation as f64
        + 0.1 * (g.module_count().saturating_sub(1)) as f64
        // Holding water against salt, relative to the sea's.
        + (g.salinity as f64 - 35.0) / 350.0
        + if g.complex { 0.1 } else { 0.0 }
}

/// Share of a cell's enzyme budget that goes to module `m`: carrying many
/// pathways means running each one slower. Square-rooted, so a weak new
/// module costs its owner little at first.
fn allocation(g: &Genome, m: Module) -> f64 {
    let total: f64 = Module::ALL
        .iter()
        .filter(|&&k| k != Module::NitrogenFixation)
        .map(|&k| g.efficiency(k))
        .sum();
    if total > 0.0 {
        (g.efficiency(m) / total).min(1.0).sqrt()
    } else {
        0.0
    }
}

/// How easily `pred` can engulf `prey`, 0–1.
fn edibility(pred: &Genome, prey: &Genome) -> f64 {
    let ratio = pred.size as f64 / prey.size as f64;
    ((ratio - 1.5) / 1.5).clamp(0.0, 1.0) * (1.0 - 0.8 * prey.adhesion as f64)
}

/// Per-strain working values for one step.
#[derive(Clone, Copy, Default)]
struct Work {
    // Reaction extents for the step, in each reaction's substrate units.
    ferment: f64,
    aerobic: f64,
    methanogen: f64,
    chemo: f64,
    /// Share of chemosynthesis that burns O₂.
    chemo_oxic: f64,
    anoxygenic: f64,
    oxygenic: f64,
    /// Gross new biomass before upkeep, mol C m⁻².
    growth: f64,
    /// Share of its nitrogen the strain can fix itself.
    fixing: f64,
    activity: f64,
    comfort: f64,
    /// Pace of life: slower in ice, and the more of the strain that rests.
    pace: f64,
    /// Harm from oxygen, 0–1, at that pace.
    stress_o2: f64,
}

/// Advances one cell. `pools` holds the cell's stored pools plus the
/// working CO₂ share; the caller turns the change in that share into an
/// atmospheric flux.
// Bands are indexed across several strains' arrays at once.
#[allow(clippy::needless_range_loop)]
pub fn step_cell(
    registry: &Registry,
    env: &CellEnv,
    ids: &mut [StrainId],
    bio: &mut [f64],
    pools: &mut [f64; 7],
    rates: &crate::params::MutationRates,
    rng: &mut Rng,
) -> CellExchange {
    let mut out = CellExchange::default();
    let days = env.dt / DAY;
    let live: Vec<usize> = (0..ids.len())
        .filter(|&s| ids[s] != EMPTY && bio[s] > 0.0)
        .collect();
    if live.is_empty() {
        return out;
    }
    let genome = |s: usize| registry.genome(ids[s]);
    let mut w = [Work::default(); SLOTS];

    // --- Conditions each strain feels -----------------------------------
    for &s in &live {
        let g = genome(s);
        let fit = thermal_fitness(g, env) * salt_fitness(g, env);
        let stress = oxygen_stress(g, env.oxygen);
        let comfort = (fit / 0.3).min(1.0);
        // The worse the place, the more a strain that can rest does so, which
        // slows down whatever it does: eating as well as dying. Those out of
        // the oxygen's reach needn't rest from it.
        let pace = |stress: f64| {
            let hardship = 1.0 - comfort * env.wetness * (1.0 - stress);
            env.pace * RESTING.powf(g.dormancy as f64 * hardship)
        };
        let (aired, airless) = (env.oxic * pace(stress), (1.0 - env.oxic) * pace(0.0));
        w[s].comfort = comfort;
        w[s].pace = aired + airless;
        w[s].stress_o2 = aired * stress;
        w[s].activity = fit * env.wetness * (aired * (1.0 - stress) + airless);
    }

    // --- Light, band by band -----------------------------------------------
    // Phototrophs shade each other only where their pigments overlap, so a
    // strain absorbing in the infrared can live under one absorbing red.
    // Mats and colonies hold their place at the top and catch more.
    const PHOTO: [(Module, f64); 2] = [
        (Module::AnoxygenicPhotosynthesis, ANOXYGENIC_RED_LIMIT_NM),
        (Module::OxygenicPhotosynthesis, OXYGENIC_RED_LIMIT_NM),
    ];
    let mut weight = [[[0.0f64; BANDS]; 2]; SLOTS];
    let mut photosynthesisers = false;
    for &s in &live {
        let g = genome(s);
        for (k, &(m, limit)) in PHOTO.iter().enumerate() {
            if g.has(m) {
                let amount = bio[s] * (1.0 + g.colony()) * g.efficiency(m);
                let absorption = pigment_bands(g.pigment as f64, limit);
                for (w, a) in weight[s][k].iter_mut().zip(absorption) {
                    *w = amount * a;
                }
                photosynthesisers = true;
            }
        }
    }
    // Photon-weighted light caught by each strain's photosynthesis modules, J m⁻².
    let mut caught = [[0.0f64; 2]; SLOTS];
    if photosynthesisers {
        for b in 0..BANDS {
            let total: f64 = live
                .iter()
                .map(|&s| weight[s][0][b] + weight[s][1][b])
                .sum();
            if total <= 0.0 {
                continue;
            }
            // Cells and the water around them share out the light.
            let cells = total / SHADING_BIOMASS;
            let all = cells + env.murk;
            let absorbed = env.light * env.dt * env.bands[b] * (1.0 - (-all).exp()) * (cells / all);
            let photons = band_centre(b) / 550.0;
            for &s in &live {
                for k in 0..2 {
                    caught[s][k] += absorbed * weight[s][k][b] / total * photons;
                }
            }
        }
    }

    // --- Potential reaction extents -------------------------------------
    let sat = |x: f64, k: f64| x.max(0.0) / (x.max(0.0) + k);
    let o2_avail = pools[O2].max(0.0);
    let column = env.column;
    let oxic_share = sat(o2_avail, K_O2 * column);
    for &s in &live {
        let g = genome(s);
        let b = bio[s];
        let a = w[s].activity;
        if a <= 0.0 {
            continue;
        }
        let affinity = (1.0 + 2.0 * g.motility as f64) / column;
        let speed = (g.size as f64).powf(-0.25) * a * b * days;
        let e = |m: Module| g.efficiency(m) * allocation(g, m);
        if g.has(Module::Fermentation) {
            w[s].ferment = MU_FERMENT
                * e(Module::Fermentation)
                * speed
                * sat(pools[OM], K_ORGANICS / affinity)
                / Y_FERMENT;
        }
        if g.has(Module::AerobicRespiration) {
            w[s].aerobic = MU_AEROBIC
                * e(Module::AerobicRespiration)
                * speed
                * sat(pools[OM], K_ORGANICS / affinity)
                * oxic_share
                / Y_AEROBIC;
        }
        if g.has(Module::Methanogenesis) {
            w[s].methanogen = MU_METHANOGEN
                * e(Module::Methanogenesis)
                * speed
                * sat(pools[H2], K_H2 / affinity)
                * env.co2_factor
                / Y_METHANOGEN;
        }
        if g.has(Module::Chemosynthesis) {
            let y = Y_CHEMO_ANOXIC + (Y_CHEMO_OXIC - Y_CHEMO_ANOXIC) * oxic_share;
            w[s].chemo_oxic = oxic_share;
            w[s].chemo = MU_CHEMO
                * e(Module::Chemosynthesis)
                * speed
                * (0.25 + 0.75 * oxic_share)
                * sat(pools[RED], K_REDUCTANT / affinity)
                * env.co2_factor
                / y;
        }
        if photosynthesisers {
            for (k, (m, mu, slot)) in [
                (
                    Module::AnoxygenicPhotosynthesis,
                    MU_ANOXYGENIC,
                    &mut w[s].anoxygenic,
                ),
                (
                    Module::OxygenicPhotosynthesis,
                    MU_OXYGENIC,
                    &mut w[s].oxygenic,
                ),
            ]
            .into_iter()
            .enumerate()
            {
                if g.has(m) {
                    let light_limited =
                        caught[s][k] * QUANTUM_YIELD * g.efficiency(m) * a * env.co2_factor;
                    let capacity = mu * e(m) * speed * env.co2_factor;
                    *slot = light_limited.min(capacity);
                }
            }
            if w[s].anoxygenic > 0.0 {
                w[s].anoxygenic *= sat(pools[RED], K_REDUCTANT / affinity);
            }
        }
        if g.has(Module::NitrogenFixation) {
            // Specialised cells (heterocysts) keep oxygen away from nitrogenase,
            // best when the cells stick together.
            let shielded = 0.8 * g.differentiation as f64 * (0.3 + 0.7 * g.adhesion as f64);
            let inhibition = env.oxic * env.oxygen / (env.oxygen + 0.05)
                * (1.0 - 0.7 * g.oxygen_tolerance as f64)
                * (1.0 - shielded);
            w[s].fixing = e(Module::NitrogenFixation) * (1.0 - inhibition).max(0.0);
        }
    }

    // --- Competition for shared substrates -------------------------------
    let mut demand = [0.0; WORK];
    for &s in &live {
        let x = &w[s];
        demand[OM] += x.ferment + x.aerobic;
        demand[H2] += x.methanogen;
        demand[RED] += x.chemo + x.anoxygenic;
        demand[O2] += x.aerobic * (1.0 - Y_AEROBIC) + x.chemo * x.chemo_oxic;
        demand[CO2] += x.methanogen * (0.25 + Y_METHANOGEN)
            + x.chemo * (Y_CHEMO_ANOXIC + (Y_CHEMO_OXIC - Y_CHEMO_ANOXIC) * x.chemo_oxic)
            + x.anoxygenic
            + x.oxygenic;
    }
    let mut scale = [1.0; WORK];
    for k in 0..WORK {
        if demand[k] > 0.0 {
            scale[k] = (0.95 * pools[k].max(0.0) / demand[k]).min(1.0);
        }
    }
    for &s in &live {
        let x = &mut w[s];
        x.ferment *= scale[OM];
        x.aerobic *= scale[OM].min(scale[O2]);
        x.methanogen *= scale[H2].min(scale[CO2]);
        x.chemo *= scale[RED]
            .min(scale[CO2])
            .min(if x.chemo_oxic > 0.0 { scale[O2] } else { 1.0 });
        x.anoxygenic *= scale[RED].min(scale[CO2]);
        x.oxygenic *= scale[CO2];
        let y_chemo = Y_CHEMO_ANOXIC + (Y_CHEMO_OXIC - Y_CHEMO_ANOXIC) * x.chemo_oxic;
        x.growth = x.ferment * Y_FERMENT
            + x.aerobic * Y_AEROBIC
            + x.methanogen * Y_METHANOGEN
            + x.chemo * y_chemo
            + x.anoxygenic
            + x.oxygenic;
    }

    // --- Nutrients: N then P limit everyone's growth ---------------------
    let net =
        |s: usize, w: &[Work; SLOTS]| w[s].growth / (upkeep(genome(s)) * (1.0 + 0.3 * w[s].fixing));
    let n_demand: f64 = live
        .iter()
        .map(|&s| net(s, &w) * N_PER_C * (1.0 - w[s].fixing))
        .sum();
    let n_scale = if n_demand > 0.0 {
        (pools[NIT].max(0.0) / n_demand).min(1.0)
    } else {
        1.0
    };
    let mut limit = [1.0; SLOTS];
    for &s in &live {
        limit[s] = w[s].fixing + (1.0 - w[s].fixing) * n_scale;
    }
    let p_demand: f64 = live.iter().map(|&s| net(s, &w) * limit[s] * P_PER_C).sum();
    let p_scale = if p_demand > 0.0 {
        (pools[PHOS].max(0.0) / p_demand).min(1.0)
    } else {
        1.0
    };

    // --- Apply metabolism -------------------------------------------------
    for &s in &live {
        let r = limit[s] * p_scale;
        let x = &mut w[s];
        x.ferment *= r;
        x.aerobic *= r;
        x.methanogen *= r;
        x.chemo *= r;
        x.anoxygenic *= r;
        x.oxygenic *= r;
        x.growth *= r;
        let x = *x;
        let gained = net(s, &w);
        let y_chemo = Y_CHEMO_ANOXIC + (Y_CHEMO_OXIC - Y_CHEMO_ANOXIC) * x.chemo_oxic;

        pools[OM] -= x.ferment + x.aerobic;
        pools[H2] += x.ferment * (1.0 - Y_FERMENT) * H2_PER_FERMENT - x.methanogen;
        pools[RED] -= x.chemo + x.anoxygenic;
        pools[O2] -= x.aerobic * (1.0 - Y_AEROBIC) + x.chemo * x.chemo_oxic;
        pools[O2] += x.oxygenic;
        let fixed_c = x.methanogen * Y_METHANOGEN + x.chemo * y_chemo + x.anoxygenic + x.oxygenic;
        pools[CO2] += (x.ferment + x.aerobic) * 1.0 - x.methanogen * 0.25 - fixed_c
            // heterotrophs: the carbon they assimilated is not respired
            - (x.ferment * Y_FERMENT + x.aerobic * Y_AEROBIC);
        burn(pools, x.growth - gained);
        out.ch4 += x.methanogen * 0.25;
        out.fixed += fixed_c;

        let n_needed = gained * N_PER_C;
        let n_self = n_needed * (x.fixing / limit[s].max(1e-12)).min(1.0);
        out.n_fixed += n_self;
        pools[NIT] -= n_needed - n_self;
        pools[PHOS] -= gained * P_PER_C;
        bio[s] += gained;
    }

    // --- Predation --------------------------------------------------------
    let mut eaten = [[0.0; SLOTS]; SLOTS];
    let mut loss = [0.0; SLOTS];
    // The share of each strain that hunters can get at: the smallest cells fill
    // the finest pores first.
    let small = |s: usize| (genome(s).size as f64) < FINE_PORES;
    let crowd: f64 = live.iter().filter(|&&s| small(s)).map(|&s| bio[s]).sum();
    let mut open = [1.0; SLOTS];
    for &s in live.iter().filter(|&&s| small(s)) {
        open[s] = 1.0 - (env.shelter / crowd).min(1.0);
    }
    for &i in &live {
        let g = genome(i);
        if !g.has(Module::Phagocytosis) || w[i].activity <= 0.0 {
            continue;
        }
        let prey_total: f64 = live
            .iter()
            .filter(|&&j| j != i)
            .map(|&j| edibility(g, genome(j)) * open[j] * bio[j])
            .sum();
        if prey_total <= 0.0 {
            continue;
        }
        let affinity = (1.0 + 2.0 * g.motility as f64) / column;
        let intake = MU_PHAGO
            * g.efficiency(Module::Phagocytosis)
            * allocation(g, Module::Phagocytosis)
            * (g.size as f64).powf(-0.25)
            * w[i].activity
            * bio[i]
            * days
            * sat(prey_total, K_PREY / affinity)
            / Y_PHAGO;
        for &j in &live {
            if j != i {
                let prey = genome(j);
                let share = edibility(g, prey) * open[j] * bio[j] / prey_total;
                eaten[i][j] = intake * share;
                loss[j] += intake * share;
            }
        }
    }
    for &j in &live {
        // Guard: some of what can be caught gets away.
        let most = 0.9 * open[j] * bio[j];
        if loss[j] > most {
            let f = most / loss[j];
            for &i in &live {
                eaten[i][j] *= f;
            }
        }
    }
    for &i in &live {
        let total: f64 = live.iter().map(|&j| eaten[i][j]).sum();
        if total <= 0.0 {
            continue;
        }
        for &j in &live {
            bio[j] -= eaten[i][j];
        }
        let gained = total * Y_PHAGO / upkeep(genome(i));
        bio[i] += gained;
        burn(pools, total - gained);
        release(pools, &mut out, env.sinks, total - gained);
        // Endosymbiosis: now and then, a meal stays on as a partner.
        let p = rates.endosymbiosis * env.geologic_years * (total / bio[i]).min(1.0);
        if p > 0.0 && rng.chance(1.0 - (-p).exp()) {
            let mut pick = rng.f64() * total;
            let partner = live.iter().copied().find(|&j| {
                pick -= eaten[i][j];
                pick < 0.0
            });
            if let Some(g) = partner.and_then(|j| genome(i).with_symbiont(genome(j), rng)) {
                let b = bio[i] * SPAWN_SHARE * 5.0;
                bio[i] -= b;
                out.spawns.push(Spawn {
                    parent: ids[i],
                    genome: g,
                    biomass: b,
                });
            }
        }
    }

    // --- Toxins, stress and death ------------------------------------------
    let toxin_mass: f64 = live.iter().map(|&s| genome(s).toxin as f64 * bio[s]).sum();
    let total_mass: f64 = live.iter().map(|&s| bio[s]).sum();
    for &s in &live {
        let g = genome(s);
        let x = &w[s];
        let own_toxin = g.toxin as f64 * bio[s];
        let poison = (toxin_mass - own_toxin) / (total_mass + 0.01);
        let death = BASE_DEATH * (g.size as f64).powf(-0.2) * (1.0 - 0.3 * g.adhesion as f64)
            + COLD_HEAT_DEATH * (1.0 - x.comfort).powi(2)
            + DROUGHT_DEATH * (1.0 - env.wetness) * (1.0 - 0.6 * g.adhesion as f64)
            + TOXIN_DEATH * poison;
        let death = death * x.pace + OXYGEN_DEATH * x.stress_o2;
        let upkeep_rate = MAINTENANCE * x.pace * (1.0 + g.motility as f64);
        let dead = bio[s] * (1.0 - (-death * days).exp());
        let burned = (bio[s] - dead) * (1.0 - (-upkeep_rate * days).exp());
        bio[s] -= dead + burned;
        let sunk = dead * env.sinks_carbon;
        pools[OM] += dead - sunk;
        out.export_c += sunk;
        burn(pools, burned);
        release(pools, &mut out, env.sinks, dead + burned);
    }

    // --- Mutation ---------------------------------------------------------
    for &s in &live {
        let b = bio[s];
        if b < 1e3 * MIN_BIOMASS {
            continue;
        }
        let size = (b / (b + MUTATION_REF)).sqrt();
        for structural in [false, true] {
            let rate = if structural {
                rates.structural
            } else {
                rates.point
            };
            let p = rate * env.geologic_years * size;
            if p > 0.0 && rng.chance(1.0 - (-p).exp()) {
                let parent = genome(s);
                let g = if structural {
                    parent.structural_mutant(rng)
                } else {
                    parent.point_mutant(rng)
                };
                if &g != parent {
                    let take = bio[s] * SPAWN_SHARE;
                    bio[s] -= take;
                    out.spawns.push(Spawn {
                        parent: ids[s],
                        genome: g,
                        biomass: take,
                    });
                }
            }
        }
    }

    // --- Populations that died out -----------------------------------------
    for &s in &live {
        if bio[s] < MIN_BIOMASS {
            let b = bio[s].max(0.0);
            pools[OM] += b;
            release(pools, &mut out, env.sinks, b);
            bio[s] = 0.0;
            ids[s] = EMPTY;
        }
    }
    out
}

/// Burns `carbon` mol for energy: with oxygen while there is any, and by
/// fermenting it beyond that.
fn burn(pools: &mut [f64; 7], carbon: f64) {
    pools[CO2] += carbon;
    let oxygen = carbon.min(pools[O2].max(0.0));
    pools[O2] -= oxygen;
    pools[H2] += (carbon - oxygen) * H2_PER_FERMENT;
}

/// Returns the nutrients in `carbon` mol of broken-down biomass: most to the
/// cell's dissolved pools, the share `sink` out of this layer of water.
fn release(pools: &mut [f64; 7], out: &mut CellExchange, sink: f64, carbon: f64) {
    let n = carbon * N_PER_C;
    let p = carbon * P_PER_C;
    pools[NIT] += n * (1.0 - sink);
    pools[PHOS] += p * (1.0 - sink);
    out.export_n += n * sink;
    out.export_p += p * sink;
}

/// Working pool array for a cell: its stored pools plus a CO₂ share.
pub fn working_pools(stored: &[f64; POOLS], co2_share: f64) -> [f64; 7] {
    let mut w = [0.0; 7];
    w[..POOLS].copy_from_slice(stored);
    w[CO2] = co2_share;
    w
}

/// Splits a working array back into stored pools and the CO₂ left.
pub fn split_pools(work: &[f64; 7], stored: &mut [f64; POOLS]) -> f64 {
    stored.copy_from_slice(&work[..POOLS]);
    work[CO2]
}

#[allow(dead_code)]
const _: () = assert!(MODULE_COUNT == 8);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::MutationRates;
    use dirtbox_planet::stars::Spectrum;

    fn env(temperature: f64, vent: f64) -> CellEnv {
        CellEnv {
            sinks: EXPORT_FRACTION,
            sinks_carbon: 0.0,
            column: 1.0,
            salinity: 35.0,
            brackish: 0.0,
            meets: 35.0,
            murk: 0.0,
            shelter: 0.0,
            pace: 1.0,
            oxic: 1.0,
            temperature,
            wetness: 1.0,
            light: 130.0,
            bands: Spectrum::sunlight().surface,
            vent,
            oxygen: 0.0,
            co2_factor: 1.0,
            dt: DAY,
            geologic_years: 0.0,
        }
    }

    #[test]
    fn base_bacteria_need_vents_on_a_temperate_planet() {
        let g = Genome::base_bacterium();
        let cold = thermal_fitness(&g, &env(285.0, 0.0));
        let vent = thermal_fitness(&g, &env(285.0, 1.0));
        assert!(cold < 0.1, "{cold}");
        assert!(vent > 4.0 * cold, "{vent}");
        // A strain adapted to cool water does well away from vents.
        let mut cool = g.clone();
        cool.temp_optimum = 288.0;
        assert!(thermal_fitness(&cool, &env(285.0, 0.0)) > 0.8);
    }

    fn one_strain(g: Genome, b: f64) -> (Registry, Vec<StrainId>, Vec<f64>) {
        let mut reg = Registry::default();
        let id = reg.insert(g, None, 0.0);
        let mut ids = vec![EMPTY; SLOTS];
        let mut bio = vec![0.0; SLOTS];
        ids[0] = id;
        bio[0] = b;
        (reg, ids, bio)
    }

    fn total_carbon(pools: &[f64; 7], bio: &[f64], ch4: f64) -> f64 {
        pools[OM] + pools[CO2] + bio.iter().sum::<f64>() + ch4
    }

    #[test]
    fn fermenters_grow_on_organics_and_conserve_carbon_and_nutrients() {
        let mut g = Genome::base_bacterium();
        g.temp_optimum = 290.0;
        let (reg, mut ids, mut bio) = one_strain(g, 1e-3);
        let mut pools = [0.0; 7];
        pools[OM] = 0.5;
        pools[NIT] = 0.1;
        pools[PHOS] = 0.01;
        pools[CO2] = 10.0;
        let c0 = total_carbon(&pools, &bio, 0.0);
        let n0 = pools[NIT] + bio.iter().sum::<f64>() * N_PER_C;
        let p0 = pools[PHOS] + bio.iter().sum::<f64>() * P_PER_C;
        let mut rng = Rng::from_seed(1);
        let rates = MutationRates::default();
        let e = env(290.0, 0.0);
        let mut ch4 = 0.0;
        let mut export = (0.0, 0.0);
        for _ in 0..30 {
            let x = step_cell(&reg, &e, &mut ids, &mut bio, &mut pools, &rates, &mut rng);
            ch4 += x.ch4;
            export.0 += x.export_n;
            export.1 += x.export_p;
        }
        assert!(bio[0] > 1e-2, "fermenters should bloom: {}", bio[0]);
        assert!(pools[H2] > 0.0, "fermentation releases hydrogen");
        let c1 = total_carbon(&pools, &bio, ch4);
        assert!((c1 - c0).abs() < 1e-12 * c0.max(1.0), "carbon {c0} → {c1}");
        let n1 = pools[NIT] + bio.iter().sum::<f64>() * N_PER_C + export.0;
        let p1 = pools[PHOS] + bio.iter().sum::<f64>() * P_PER_C + export.1;
        assert!((n1 - n0).abs() < 1e-12, "nitrogen {n0} → {n1}");
        assert!((p1 - p0).abs() < 1e-12, "phosphorus {p0} → {p1}");
    }

    #[test]
    fn oxygenic_photosynthesis_makes_oxygen_and_is_light_limited() {
        let mut g = Genome::base_bacterium();
        g.modules = [0.0; MODULE_COUNT];
        g.modules[Module::OxygenicPhotosynthesis.index()] = 0.8;
        g.temp_optimum = 290.0;
        g.oxygen_tolerance = 1.0;
        let run = |light: f64| {
            let (reg, mut ids, mut bio) = one_strain(g.clone(), 1e-2);
            let mut pools = [0.0; 7];
            pools[NIT] = 1.0;
            pools[PHOS] = 0.1;
            pools[CO2] = 100.0;
            let mut e = env(290.0, 0.0);
            e.light = light;
            let mut rng = Rng::from_seed(2);
            let mut fixed = 0.0;
            for _ in 0..20 {
                fixed += step_cell(
                    &reg,
                    &e,
                    &mut ids,
                    &mut bio,
                    &mut pools,
                    &MutationRates::default(),
                    &mut rng,
                )
                .fixed;
            }
            // Carbon that is still fixed, after what the algae burned again.
            (fixed, 100.0 - pools[CO2], pools[O2])
        };
        let (dim, _, o2_dim) = run(5.0);
        let (bright, stays, o2_bright) = run(80.0);
        assert!(bright > 2.0 * dim, "{dim} vs {bright}");
        assert!(o2_bright > o2_dim && o2_dim > 0.0);
        // Fixing a carbon releases one O₂, and burning it takes that back.
        assert!(stays < bright);
        assert!((o2_bright - stays).abs() < 1e-9 * bright);
    }

    /// Light-limited growth of strain `b` over a few days, alone or beside
    /// strain `a` (which is given a head start of biomass).
    fn fixed_by(b: &Genome, beside: Option<&Genome>) -> f64 {
        let mut reg = Registry::default();
        let mut ids = vec![EMPTY; SLOTS];
        let mut bio = vec![0.0; SLOTS];
        ids[0] = reg.insert(b.clone(), None, 0.0);
        bio[0] = 0.02;
        if let Some(a) = beside {
            ids[1] = reg.insert(a.clone(), None, 0.0);
            bio[1] = 0.3;
        }
        let mut pools = [0.0; 7];
        pools[NIT] = 10.0;
        pools[PHOS] = 1.0;
        pools[RED] = 100.0;
        pools[CO2] = 100.0;
        // Dim light, so growth is limited by light rather than enzymes.
        let mut e = env(290.0, 0.0);
        e.light = 5.0;
        e.bands = Spectrum::from_stars([(1361.0, 3200.0, 0.3)], 1.0).surface;
        let mut rng = Rng::from_seed(6);
        let before = bio[0];
        step_cell(
            &reg,
            &e,
            &mut ids,
            &mut bio,
            &mut pools,
            &MutationRates::default(),
            &mut rng,
        );
        bio[0] - before
    }

    #[test]
    fn pigments_share_light_only_where_they_overlap() {
        let phototroph = |m: Module, pigment: f32| {
            let mut g = Genome::base_bacterium();
            g.modules = [0.0; MODULE_COUNT];
            g.modules[m.index()] = 0.8;
            g.temp_optimum = 290.0;
            g.oxygen_tolerance = 1.0;
            g.pigment = pigment;
            g
        };
        // Under a red dwarf, an infrared-absorbing purple bacterium...
        let purple = phototroph(Module::AnoxygenicPhotosynthesis, 900.0);
        let alone = fixed_by(&purple, None);
        // ...barely notices a dense layer of red-light algae above it...
        let algae = phototroph(Module::OxygenicPhotosynthesis, 600.0);
        let with_algae = fixed_by(&purple, Some(&algae));
        // ...but suffers under a rival with its own pigment.
        let rival = phototroph(Module::AnoxygenicPhotosynthesis, 900.0);
        let with_rival = fixed_by(&purple, Some(&rival));
        assert!(with_algae > 0.8 * alone, "{with_algae} vs {alone}");
        assert!(with_rival < 0.5 * alone, "{with_rival} vs {alone}");
    }

    #[test]
    fn salt_keeps_out_all_but_its_own() {
        let mut fresh = Genome::base_bacterium();
        fresh.salinity = 0.1;
        let sea = Genome::base_bacterium();
        let mut brine = Genome::base_bacterium();
        brine.salinity = 200.0;
        let at = |salinity: f64| {
            let e = CellEnv {
                salinity,
                ..env(290.0, 0.0)
            };
            [&fresh, &sea, &brine].map(|g| salt_fitness(g, &e))
        };
        let (river, ocean, lake) = (at(0.05), at(35.0), at(200.0));
        assert!(
            river[0] > 0.9 && river[1] < 0.05 && river[2] < 0.01,
            "{river:?}"
        );
        assert!(
            ocean[1] > 0.8 && ocean[0] < 0.05 && ocean[2] < 0.5,
            "{ocean:?}"
        );
        assert!(
            lake[2] > 1.5 * lake[1] && lake[2] > 100.0 * lake[0],
            "{lake:?}"
        );
        // An estuary has a place for what neither the river nor the sea suits.
        let mut half = Genome::base_bacterium();
        half.salinity = 6.0;
        let mouth = CellEnv {
            brackish: 0.3,
            meets: 0.05,
            ..env(290.0, 0.0)
        };
        assert!(salt_fitness(&half, &mouth) > salt_fitness(&half, &env(290.0, 0.0)) + 0.1);
    }

    #[test]
    fn strains_adapt_as_their_water_turns_to_brine() {
        // Algae in a sea that is cut off and dries up over 60,000 years.
        let mut g = Genome::base_bacterium();
        g.modules = [0.0; MODULE_COUNT];
        g.modules[Module::OxygenicPhotosynthesis.index()] = 0.8;
        g.temp_optimum = 290.0;
        g.oxygen_tolerance = 1.0;
        let (mut reg, mut ids, mut bio) = one_strain(g, 0.1);
        let mut pools = [0.0; 7];
        pools[NIT] = 0.1;
        pools[PHOS] = 0.01;
        let mut rng = Rng::from_seed(9);
        // The geologic clock runs 1,000 years to the planet year.
        let steps = 60 * 365;
        let mut e = env(290.0, 0.0);
        e.geologic_years = 60_000.0 / steps as f64;
        e.sinks = 0.0;
        for step in 0..steps {
            e.salinity = 35.0 + 165.0 * step as f64 / steps as f64;
            pools[CO2] = 10.0;
            let rates = MutationRates::default();
            let x = step_cell(&reg, &e, &mut ids, &mut bio, &mut pools, &rates, &mut rng);
            for s in x.spawns {
                let id = reg.insert(s.genome, None, 0.0);
                let mut spot = crate::habitat::Spot {
                    ids: &mut ids,
                    bio: &mut bio,
                    pools: (&mut pools[..POOLS]).try_into().unwrap(),
                };
                spot.found(&reg, id, s.biomass);
            }
        }
        let total: f64 = bio.iter().sum();
        let lives = ids.iter().zip(&bio).filter(|(id, _)| **id != EMPTY);
        let mean = lives
            .map(|(&id, b)| reg.genome(id).salinity as f64 * b)
            .sum::<f64>()
            / total;
        assert!(total > 1e-3, "{total}");
        // At least twice as much as they came with, if behind the water's 200.
        assert!((70.0..300.0).contains(&mean), "{mean} g/kg");
    }

    #[test]
    fn warm_and_salty_water_holds_less_oxygen() {
        // 14.6, 9.1 and 7.6 mg/L in fresh water at 0, 20 and 30 °C.
        for (celsius, salt, real) in [
            (0.0, 0.0, 14.6),
            (20.0, 0.0, 9.1),
            (30.0, 0.0, 7.6),
            (20.0, 35.0, 7.4),
        ] {
            let mg = oxygen_solubility(celsius, salt) * 32.0;
            assert!(
                (mg / real - 1.0).abs() < 0.02,
                "{mg} mg/L at {celsius} °C, {salt} g/kg"
            );
        }
    }

    #[test]
    fn oxygen_poisons_anaerobes() {
        let mut g = Genome::base_bacterium();
        g.temp_optimum = 290.0;
        let run = |oxygen: f64| {
            let (reg, mut ids, mut bio) = one_strain(g.clone(), 1e-2);
            let mut pools = [0.0; 7];
            pools[OM] = 0.5;
            pools[NIT] = 0.1;
            pools[PHOS] = 0.01;
            pools[O2] = oxygen * O2_SATURATION * 50.0;
            pools[CO2] = 10.0;
            let mut e = env(290.0, 0.0);
            e.oxygen = oxygen;
            let mut rng = Rng::from_seed(3);
            for _ in 0..30 {
                step_cell(
                    &reg,
                    &e,
                    &mut ids,
                    &mut bio,
                    &mut pools,
                    &MutationRates::default(),
                    &mut rng,
                );
            }
            bio[0]
        };
        assert!(run(1.0) < 1e-3 * run(0.0));
    }

    #[test]
    fn spores_wait_for_the_air_to_go() {
        // A year in air, then a month without. Returns what lives after each.
        let live = |dormancy: f32| {
            let mut g = Genome::base_bacterium();
            g.temp_optimum = 290.0;
            g.dormancy = dormancy;
            let (reg, mut ids, mut bio) = one_strain(g, 1e-3);
            let mut pools = [0.0; 7];
            pools[OM] = 5.0;
            pools[NIT] = 1.0;
            pools[PHOS] = 0.1;
            pools[CO2] = 10.0;
            let mut e = env(290.0, 0.0);
            let mut rng = Rng::from_seed(3);
            [(1.0, 365), (0.0, 30)].map(|(oxygen, days)| {
                e.oxygen = oxygen;
                for _ in 0..days {
                    step_cell(
                        &reg,
                        &e,
                        &mut ids,
                        &mut bio,
                        &mut pools,
                        &MutationRates::default(),
                        &mut rng,
                    );
                }
                bio[0]
            })
        };
        assert_eq!(live(0.0), [0.0; 2]);
        let [rested, woke] = live(0.9);
        assert!((1e-4..1e-3).contains(&rested), "{rested:e}");
        assert!(woke > 10.0 * rested, "{woke:e}");
    }

    #[test]
    fn fine_pores_shelter_cells_from_hunters() {
        let hunted = |shelter: f64| {
            let mut reg = Registry::default();
            let mut small = Genome::base_bacterium();
            small.temp_optimum = 290.0;
            let mut big = small.clone();
            big.size = 5.0;
            big.modules = [0.0; MODULE_COUNT];
            big.modules[Module::Phagocytosis.index()] = 0.8;
            let mut ids = vec![EMPTY; SLOTS];
            let mut bio = vec![0.0; SLOTS];
            ids[0] = reg.insert(small, None, 0.0);
            ids[1] = reg.insert(big, None, 0.0);
            (bio[0], bio[1]) = (0.1, 0.1);
            let mut pools = [0.0; 7];
            let mut e = env(290.0, 0.0);
            e.shelter = shelter;
            let mut rng = Rng::from_seed(4);
            for _ in 0..10 {
                step_cell(
                    &reg,
                    &e,
                    &mut ids,
                    &mut bio,
                    &mut pools,
                    &MutationRates::default(),
                    &mut rng,
                );
            }
            bio[0]
        };
        assert!(hunted(0.0) < 0.02, "{}", hunted(0.0));
        // What dies in there is little: the hunters get none of it.
        assert!(hunted(0.07) > 0.05, "{}", hunted(0.07));
    }

    #[test]
    fn predators_eat_smaller_cells() {
        let mut reg = Registry::default();
        let mut small = Genome::base_bacterium();
        small.temp_optimum = 290.0;
        let mut big = small.clone();
        big.size = 5.0;
        big.modules[Module::Phagocytosis.index()] = 0.8;
        let prey = reg.insert(small, None, 0.0);
        let pred = reg.insert(big, None, 0.0);
        let mut ids = vec![EMPTY; SLOTS];
        let mut bio = vec![0.0; SLOTS];
        ids[0] = prey;
        ids[1] = pred;
        bio[0] = 0.05;
        bio[1] = 1e-3;
        let mut pools = [0.0; 7];
        pools[NIT] = 0.1;
        pools[PHOS] = 0.01;
        pools[CO2] = 10.0;
        let mut rng = Rng::from_seed(4);
        let e = env(290.0, 0.0);
        for _ in 0..10 {
            step_cell(
                &reg,
                &e,
                &mut ids,
                &mut bio,
                &mut pools,
                &MutationRates::default(),
                &mut rng,
            );
        }
        assert!(bio[1] > 3e-3, "predator grew: {}", bio[1]);
        assert!(bio[0] < 0.05);
    }

    #[test]
    fn mutation_spawns_new_strains_at_the_geologic_rate() {
        let mut g = Genome::base_bacterium();
        g.temp_optimum = 290.0;
        let (reg, mut ids, mut bio) = one_strain(g, 0.1);
        let mut pools = [0.0; 7];
        pools[OM] = 0.5;
        pools[NIT] = 0.1;
        pools[PHOS] = 0.01;
        pools[CO2] = 10.0;
        let mut e = env(290.0, 0.0);
        let mut rng = Rng::from_seed(5);
        let none = step_cell(
            &reg,
            &e,
            &mut ids,
            &mut bio,
            &mut pools,
            &MutationRates::default(),
            &mut rng,
        );
        assert!(none.spawns.is_empty(), "no geologic time, no mutation");
        e.geologic_years = 1000.0;
        let some = step_cell(
            &reg,
            &e,
            &mut ids,
            &mut bio,
            &mut pools,
            &MutationRates::default(),
            &mut rng,
        );
        assert!(!some.spawns.is_empty());
    }
}
