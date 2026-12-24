//! One animal: its body's pools and the energy budget that moves matter
//! between them (design §7.5). Every joule absorbed ends up stored, burned or
//! handed to offspring, and every mole of carbon and nitrogen and every drop of
//! water is accounted for, so the budgets can be checked exactly.

use dirtbox_core::Vec3;
use dirtbox_core::lineage::LineageId;
use dirtbox_grid::CellId;

use super::body::{
    BODY_TEMPERATURE, BUILD_J_PER_KG, COMPONENTS, ENERGY_PER_C, FAT, FAT_J_PER_C, FAT_KG_PER_C,
    FIBRE, FoodKind, GLYCOGEN_PER_KG, LEAN_C_PER_KG, LEAN_J_PER_KG, LEAN_N_PER_KG, LEAN_PROTEIN_C,
    LEAN_SUGAR_C, LIPOGENESIS, Medium, PROTEIN, PROTEIN_C_PER_N, PROTEIN_J_PER_C, Physiology,
    SUGAR, SUGAR_J_PER_C,
};
use super::brain::Mind;
use super::genome::{AnimalGenome, PartKind};
use super::water::{
    self, Around, BODY_HEAT, FAT_WATER, LATENT_HEAT, LEAN_WATER, PROTEIN_WATER, Posture,
    SUGAR_WATER, WaterLedger,
};

/// Fat made from a mol C of sugar, mol C (the rest of the carbon is burned).
pub const FAT_PER_SUGAR: f64 = LIPOGENESIS * SUGAR_J_PER_C / FAT_J_PER_C;
/// Sugar burned and built in per kg of lean tissue, mol C.
const SUGAR_PER_KG_BUILT: f64 = LEAN_SUGAR_C + BUILD_J_PER_KG / SUGAR_J_PER_C;
/// Most a body can grow, relative to its resting power: a well-fed young
/// mammal puts on ~1.5 W of tissue-building per W of upkeep (West et al.
/// 2001 ontogenetic growth: a 60 kg deer reaches adult size in ~2 years).
const GROWTH_SCALE: f64 = 1.5;
/// Share of a body's sugar store it keeps in reserve before growing or
/// breeding.
const RESERVE: f64 = 0.5;
/// Share of its fat store a parent keeps before provisioning offspring, and
/// the share of its own fat store a newborn is given.
const PROVISION: f64 = 0.3;
/// Lifetime energy turnover per kg that brings ageing damage to 1, J kg⁻¹
/// (mammals turn over ~10⁹ J kg⁻¹ in a life: Rubner's rate of living).
const DAMAGE_SCALE: f64 = 4.0e8;
/// How steeply the hazard of dying rises with damage (Gompertz).
const GOMPERTZ: f64 = 4.0;
/// Share of its peak lean mass a starving body can lose and live.
pub const STARVATION_LIMIT: f64 = 0.6;
/// Embryos grow by the same metabolic law as the young, a little faster per
/// unit of upkeep (West et al. 2001: a 4 kg fawn takes ~7 months).
const EMBRYO_SCALE: f64 = 1.5;
/// Size of a fertilised egg relative to the newborn it becomes.
const EGG_SHARE: f64 = 1e-6;
/// Mass of young a clutch holds per kg of gonad.
const CLUTCH_PER_GONAD: f64 = 2.0;
/// Upkeep of a body that has shut down, relative to one at rest at the same
/// temperature (Guppy & Withers 1999).
const DORMANT: f64 = 0.15;
/// How many times more heat a warm body can let go of by spreading out and
/// flushing its skin than when it is curled up in the cold.
const OPENS_UP: f64 = 4.0;
/// Body temperature above its own at which a warm-blooded animal dies, K.
const HEAT_STROKE: f64 = 6.0;
/// Most heat that shivering makes, relative to rest, when muscle is all of the
/// body (people reach five times their resting power, Eyolfson et al. 2001).
const SHIVERS: f64 = 10.0;
/// Power that a body can live on by fermenting alone, W per kg^¾: enough for a
/// snail or a resting frog, but not for the brain of a warm body.
const MAKES_DO: f64 = 0.5;
/// Oxygen that blood and muscle hold in store, as the energy it sets free, J
/// per kg of body (20 mL per kg).
const HELD_BREATH: f64 = 400.0;
/// How far a warm-blooded body can cool before its heart stops, K. The hearts
/// of those that shut down in hard times beat on at up to so many K less.
const HEART_STOPS: f64 = 12.0;
const HEART_LEARNS: f64 = 25.0;
/// Poison in a body that makes it sick, per kg of it, counted as the food (mol C)
/// of the most poisonous kind that held it; and how many times as much kills.
/// The dose that kills is commonly 3–10 times the one that sickens.
const SICKENS: f64 = 0.1;
const KILLS: f64 = 4.0;
/// Strength that a body loses when it is sick, and the share of its food that
/// an upset gut lets pass.
const WEAKENS: f64 = 0.5;
const UPSETS: f64 = 0.5;
/// Time in which poison goes from the gut into the blood, relative to the time
/// that food stays there.
const SOAKS_IN: f64 = 0.1;
/// Energy spent on taking poison apart, J per unit of it (a tenth of what the
/// food that holds it yields).
const TAKES_APART: f64 = 5e4;
/// Share of the energy in sugar that fermenting it sets free without oxygen.
const FERMENTS: f64 = 1.0 / 15.0;
/// Dry matter that holds a mol of carbon, kg.
pub const DRY_PER_C: f64 = 0.024;
/// Salts in dry food, as grams of sea salt that pull on water as hard, per mol
/// of its carbon (leaves are about 8% ash, half of it potassium salts).
pub const FOOD_SALT: f64 = 0.5;
/// Time that kidneys take to rid the body of salt, s.
const KIDNEYS_TAKE: f64 = 3600.0;
/// Share of its water that a body keeps back from growth.
const KEPT_FROM_GROWTH: f64 = 0.8;
/// Share of the water it can lose that must still be there for full strength.
pub const FULL_STRENGTH: f64 = 0.5;

/// A clutch of offspring being built, carried by its parent until they are
/// ready. Amounts are totals for the clutch.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Brood {
    /// How many young.
    pub count: u32,
    /// Lean tissue built so far, kg.
    pub lean: f64,
    /// Reserves handed over, mol C.
    pub glycogen: f64,
    pub fat: f64,
}

impl Brood {
    /// The clutch split into its young; the last takes any rounding, so
    /// matter stays exact.
    pub fn young(&self) -> Vec<Brood> {
        let n = self.count.max(1);
        let one = Brood {
            count: 1,
            lean: self.lean / n as f64,
            glycogen: self.glycogen / n as f64,
            fat: self.fat / n as f64,
        };
        let mut v = vec![one; n as usize];
        let k = n as f64 - 1.0;
        v[n as usize - 1] = Brood {
            count: 1,
            lean: self.lean - k * one.lean,
            glycogen: self.glycogen - k * one.glycogen,
            fat: self.fat - k * one.fat,
        };
        v
    }

    pub fn carbon(&self) -> f64 {
        self.lean * LEAN_C_PER_KG + self.glycogen + self.fat
    }

    pub fn nitrogen(&self) -> f64 {
        self.lean * LEAN_N_PER_KG
    }

    pub fn energy(&self) -> f64 {
        self.lean * LEAN_J_PER_KG + self.glycogen * SUGAR_J_PER_C + self.fat * FAT_J_PER_C
    }

    /// Water in their tissue, kg.
    pub fn water(&self) -> f64 {
        self.lean * LEAN_WATER
    }

    /// Water that burning them would form, kg.
    fn bound_water(&self) -> f64 {
        bound_water(self.lean, self.glycogen, self.fat, 0.0)
    }
}

/// Water that burning `lean` kg of dry lean tissue and stores of glycogen, fat
/// and amino acids (mol C) would form, kg.
fn bound_water(lean: f64, glycogen: f64, fat: f64, amino: f64) -> f64 {
    (lean * LEAN_PROTEIN_C + amino) * PROTEIN_WATER
        + (lean * LEAN_SUGAR_C + glycogen) * SUGAR_WATER
        + fat * FAT_WATER
}

/// Where an animal's energy (J) and carbon (mol C) went over its life.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Ledger {
    /// Energy in the body at birth.
    pub inherited: f64,
    /// Energy absorbed from food.
    pub absorbed: f64,
    /// Upkeep at rest (cells, repair).
    pub resting: f64,
    /// Extra heat made to stay warm.
    pub heating: f64,
    /// Work of moving.
    pub moving: f64,
    /// Building tissue and turning sugar into fat.
    pub building: f64,
    /// Making urea or uric acid, moving salt against its gradient, and taking
    /// poisons apart.
    pub balancing: f64,
    /// Wasted by fermenting sugar for want of oxygen.
    pub fermenting: f64,
    /// Surplus burned off when every store was full.
    pub surplus: f64,
    /// Handed to offspring.
    pub offspring: f64,
    /// Carbon in the body at birth, eaten since, breathed out, passed in
    /// dung, and handed to offspring.
    pub born_carbon: f64,
    pub eaten_carbon: f64,
    pub respired: f64,
    pub egested: f64,
    pub passed_on: f64,
}

impl Ledger {
    /// Energy spent on living (everything but storage and offspring), J.
    pub fn spent(&self) -> f64 {
        self.resting
            + self.heating
            + self.moving
            + self.building
            + self.balancing
            + self.fermenting
            + self.surplus
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Death {
    /// Lost too much of its own tissue.
    Starved,
    /// Ageing damage caught up with it.
    Aged,
    /// Lost too much of its water.
    Dried,
    /// Could not shed its heat.
    Overheated,
    /// Could not keep warm.
    Chilled,
    /// Ran out of oxygen, or of the sugar to do without it.
    Suffocated,
    /// Ate too much of what plants defend themselves with.
    Poisoned,
}

impl Death {
    /// How many died of it, in words: "12 starved".
    pub fn label(self) -> &'static str {
        match self {
            Death::Starved => "starved",
            Death::Aged => "of age",
            Death::Dried => "dried out",
            Death::Overheated => "of heat",
            Death::Chilled => "of cold",
            Death::Suffocated => "suffocated",
            Death::Poisoned => "poisoned",
        }
    }
}

/// What happens to the world in one step of an animal's metabolism.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Flows {
    /// Carbon breathed out, mol C.
    pub co2: f64,
    /// Dung: carbon and nitrogen, mol.
    pub faeces_c: f64,
    pub faeces_n: f64,
    /// Nitrogen excreted as urea or ammonia, mol N.
    pub excreted_n: f64,
    /// Water lost to the air, kg.
    pub evaporated: f64,
    /// An offspring ready to be born.
    pub birth: Option<Brood>,
    pub death: Option<Death>,
}

/// The surroundings of one step.
#[derive(Clone, Copy, Debug)]
pub struct Conditions {
    /// Step length, s.
    pub dt: f64,
    pub around: Around,
    /// Distance moved in the step, m.
    pub moved: f64,
    /// Heat that snow took to melt and warm up inside it, J.
    pub snow_melted: f64,
}

/// A river that an animal is crossing. While it does, its position is the place
/// where it went in.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ford {
    /// Water still ahead of it, m.
    pub left: f64,
    /// Speed of the current, m s⁻¹, and how far it has carried the animal, m.
    pub current: f64,
    pub swept: f64,
    /// Whether its feet reach the bed.
    pub wades: bool,
    /// The cell that the river comes from, and whether the animal went in there
    /// or in the next cell down.
    pub source: CellId,
    pub above: bool,
    /// Whether it heads for the bank on the left of someone who looks
    /// downstream.
    pub leftward: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Animal {
    /// Unique, never reused.
    pub serial: u64,
    pub lineage: LineageId,
    pub generation: u32,
    /// Where it is on the living surface (unit vector) and which way it
    /// faces (unit tangent).
    pub position: Vec3,
    pub heading: Vec3,
    pub cell: CellId,
    /// Share of the cell that lies lower than where it is, 0–1 (see
    /// [`super::surface`]).
    pub rank: f64,
    /// The river it is crossing, if any.
    pub ford: Option<Ford>,
    /// Whether it stands before a bank or shore that it hasn't crossed, and the
    /// salt in the water there, g/kg, if it can drink it.
    pub edge: bool,
    pub bank: Option<f64>,
    /// Share of the food within its reach that it has eaten since it came to
    /// where it stands.
    pub bared: f64,
    /// Step level (`StepLevel`), and the sim times (quanta) of its last and
    /// next steps.
    pub level: u8,
    pub last: u64,
    pub next: u64,
    /// Lean tissue, kg, and the most it has had.
    pub lean: f64,
    pub peak_lean: f64,
    /// Stored fat, glycogen and free amino acids, mol C.
    pub fat: f64,
    pub glycogen: f64,
    pub amino: f64,
    /// Food in the gut by component, mol C.
    pub gut: [f64; COMPONENTS],
    pub brood: Brood,
    /// Water in the body, kg, and salt in it, g.
    pub water: f64,
    pub salt: f64,
    /// Whether it has shut down to wait for water.
    pub dormant: bool,
    /// Energy that it has drawn from the oxygen in its blood and muscle and not
    /// breathed back in yet, J.
    pub breathless: f64,
    /// Poison in its gut and in its body (see [`Animal::sickness`]).
    pub poison_eaten: f64,
    pub poison: f64,
    pub mind: Mind,
    /// Age, s.
    pub age: f64,
    /// Ageing damage (1 ≈ a typical life's worth), the hazard built up from
    /// it, and the hazard at which it dies (drawn at birth).
    pub damage: f64,
    pub hazard: f64,
    pub fate: f64,
    /// Body temperature, K.
    pub temperature: f64,
    pub ledger: Ledger,
    pub waters: WaterLedger,
}

impl AnimalGenome {
    /// Share of adult body mass that is lean tissue.
    pub fn lean_share(&self) -> f64 {
        (1.0 - self.shares()[PartKind::Fat.index()]).max(1e-6)
    }

    /// Lean mass of an adult and of a newborn, kg.
    pub fn adult_lean(&self) -> f64 {
        self.adult_mass as f64 * self.lean_share()
    }

    pub fn offspring_lean(&self) -> f64 {
        self.offspring_mass as f64 * self.lean_share()
    }

    /// Fat stores a body of `lean` kg can hold, mol C.
    pub fn fat_capacity(&self, lean: f64) -> f64 {
        let share = self.lean_share();
        (1.0 - share) / share * lean / FAT_KG_PER_C
    }

    /// What a parent must build for one offspring: lean tissue, glycogen and
    /// fat. Its energy and matter are what breeding costs.
    pub fn offspring_needs(&self) -> Brood {
        let lean = self.offspring_lean();
        Brood {
            count: 1,
            lean,
            glycogen: GLYCOGEN_PER_KG * lean,
            fat: PROVISION * self.fat_capacity(lean),
        }
    }
}

impl Animal {
    /// A new animal made from `brood`.
    #[allow(clippy::too_many_arguments)]
    pub fn born(
        g: &AnimalGenome,
        serial: u64,
        lineage: LineageId,
        generation: u32,
        position: Vec3,
        heading: Vec3,
        cell: CellId,
        rank: f64,
        brood: Brood,
        fate: f64,
        temperature: f64,
        now: u64,
    ) -> Self {
        Animal {
            serial,
            lineage,
            generation,
            position,
            heading,
            cell,
            rank,
            ford: None,
            edge: false,
            bank: None,
            bared: 0.0,
            level: 0,
            last: now,
            next: now,
            lean: brood.lean,
            peak_lean: brood.lean,
            fat: brood.fat,
            glycogen: brood.glycogen,
            amino: 0.0,
            gut: [0.0; COMPONENTS],
            brood: Brood::default(),
            water: brood.water(),
            salt: brood.water() * g.fluids as f64,
            dormant: false,
            breathless: 0.0,
            poison_eaten: 0.0,
            poison: 0.0,
            mind: Mind::new(&g.brain),
            age: 0.0,
            damage: 0.0,
            hazard: 0.0,
            fate,
            temperature,
            ledger: Ledger {
                inherited: brood.energy(),
                born_carbon: brood.carbon(),
                ..Ledger::default()
            },
            waters: WaterLedger {
                born: brood.water(),
                ..WaterLedger::default()
            },
        }
    }

    /// Body mass, kg.
    pub fn mass(&self) -> f64 {
        self.lean * (1.0 - LEAN_WATER) + self.water + self.fat * FAT_KG_PER_C
    }

    /// Water that its tissues hold when it lacks none, kg.
    pub fn full_water(&self) -> f64 {
        self.lean * LEAN_WATER
    }

    /// Water in the body and its brood, kg.
    pub fn all_water(&self) -> f64 {
        self.water + self.brood.water()
    }

    /// Salt in its body fluids, g/kg.
    pub fn saltiness(&self) -> f64 {
        self.salt / self.water.max(1e-300)
    }

    /// Water in its cells, relative to their fill. They shrink when the body
    /// loses water, and just as much when the fluid around them grows saltier.
    pub fn cells_full(&self, g: &AnimalGenome) -> f64 {
        let volume = self.water / self.full_water().max(1e-300);
        volume.min(g.fluids as f64 / self.saltiness().max(1e-300))
    }

    /// How much is left of the water that it can lose and live, 0–1.
    pub fn water_left(&self, g: &AnimalGenome) -> f64 {
        let short = 1.0 - self.cells_full(g);
        1.0 - short.max(0.0) / g.drying.max(1e-3) as f64
    }

    /// Water that it would drink if it could, kg: enough to fill its cells.
    pub fn thirst(&self, g: &AnimalGenome) -> f64 {
        let fill = self.full_water().max(self.salt / g.fluids as f64);
        (fill - self.water).max(0.0)
    }

    /// How sick the poison in its body makes it: 1 is very sick.
    pub fn sickness(&self) -> f64 {
        self.poison / (SICKENS * self.mass())
    }

    /// How breathless it is, relative to the oxygen that it can hold, 0–1.
    pub fn out_of_breath(&self) -> f64 {
        (self.breathless / (HELD_BREATH * self.mass())).min(1.0)
    }

    /// Strength of a thirsty or sick body, 0–1: it falls once half of the water
    /// that it can spare is gone.
    pub fn vigour(&self, g: &AnimalGenome) -> f64 {
        (self.water_left(g) / FULL_STRENGTH).clamp(0.0, 1.0)
            * (1.0 - WEAKENS * self.sickness().min(1.0))
    }

    pub fn posture(&self) -> Posture {
        if self.dormant {
            Posture::Dormant
        } else {
            Posture::Awake
        }
    }

    /// Carbon in the body (with gut contents and brood), mol C.
    pub fn carbon(&self) -> f64 {
        self.lean * LEAN_C_PER_KG
            + self.fat
            + self.glycogen
            + self.amino
            + self.gut.iter().sum::<f64>()
            + self.brood.carbon()
    }

    /// Nitrogen in the body (with gut contents and brood), mol N.
    pub fn nitrogen(&self) -> f64 {
        self.lean * LEAN_N_PER_KG
            + (self.amino + self.gut[PROTEIN]) / PROTEIN_C_PER_N
            + self.brood.nitrogen()
    }

    /// Energy held in the body's tissues and stores (not yet in the gut), J.
    pub fn energy(&self) -> f64 {
        self.lean * LEAN_J_PER_KG
            + self.fat * FAT_J_PER_C
            + self.glycogen * SUGAR_J_PER_C
            + self.amino * PROTEIN_J_PER_C
            + self.brood.energy()
    }

    /// Whether it has no appetite: what its gut still holds will pay its upkeep
    /// until it is digested, and fill its stores of energy and of protein.
    pub fn sated(&self, g: &AnimalGenome, phys: &Physiology) -> bool {
        let upkeep = phys.resting * Physiology::thermal_factor(g, self.temperature) * phys.transit;
        let room = (phys.glycogen_capacity - self.glycogen) * SUGAR_J_PER_C
            + (phys.fat_capacity - self.fat) * FAT_J_PER_C;
        let coming: f64 = (0..COMPONENTS)
            .map(|k| self.gut[k] * phys.absorption[k] * ENERGY_PER_C[k])
            .sum();
        let protein = self.amino + self.gut[PROTEIN] * phys.absorption[PROTEIN];
        coming >= room + upkeep && protein >= phys.amino_capacity
    }

    /// Swallows `carbon` mol C of food holding `n_per_c` mol N per mol C, with
    /// `juice` kg of water that has `salinity` g/kg of salt in it.
    pub fn eat(&mut self, kind: FoodKind, carbon: f64, n_per_c: f64, juice: f64, salinity: f64) {
        if carbon <= 0.0 {
            return;
        }
        for (g, s) in self.gut.iter_mut().zip(kind.composition(n_per_c)) {
            *g += carbon * s;
        }
        self.ledger.eaten_carbon += carbon;
        self.water += juice;
        self.salt += carbon * FOOD_SALT + juice * salinity;
        self.waters.food += juice;
    }

    /// Drinks up to `most` kg of water with `salinity` g/kg of salt, over `dt`
    /// s, until it has all the water that it needs. It leaves water so salty
    /// that shedding the salt would cost it more water than it gains. Returns
    /// what it drank, kg.
    pub fn drink(
        &mut self,
        g: &AnimalGenome,
        phys: &Physiology,
        salinity: f64,
        most: f64,
        dt: f64,
    ) -> f64 {
        let mut kg = self.thirst(g).min(most);
        if kg <= 0.0 {
            return 0.0;
        }
        if salinity >= phys.water.loops * self.saltiness().max(g.fluids as f64) {
            // Salt that it lacks, or that its glands can shed.
            let lacks = g.fluids as f64 * self.full_water() - self.salt;
            kg = kg.min((lacks.max(0.0) + phys.water.pumps * dt) / salinity);
        }
        self.water += kg;
        self.salt += kg * salinity;
        self.waters.drunk += kg;
        kg
    }

    /// Digests, pays upkeep, grows, breeds and ages over one step.
    pub fn metabolise(&mut self, g: &AnimalGenome, phys: &Physiology, c: &Conditions) -> Flows {
        let dt = c.dt;
        let mut f = Flows::default();
        if dt <= 0.0 {
            return f;
        }
        let start = self.ledger;
        let (works, around) = (&phys.water, &c.around);
        let posture = self.posture();
        let pace = if self.dormant { DORMANT } else { 1.0 };
        let mut bound = self.bound_water();

        // Digestion: food leaves the gut over its transit time; what the gut
        // absorbs feeds the stores, the rest is dung.
        let settled = 1.0 - UPSETS * self.sickness().min(1.0);
        let pass = 1.0 - (-dt * pace / phys.transit.max(1.0)).exp();
        #[allow(clippy::needless_range_loop)]
        for k in 0..COMPONENTS {
            let out = self.gut[k] * pass;
            self.gut[k] -= out;
            let absorbed = out * phys.absorption[k] * settled;
            f.faeces_c += out - absorbed;
            if k == PROTEIN {
                f.faeces_n += (out - absorbed) / PROTEIN_C_PER_N;
            }
            self.ledger.absorbed += absorbed * ENERGY_PER_C[k];
            match k {
                SUGAR | FIBRE => {
                    self.glycogen += absorbed;
                    bound += absorbed * SUGAR_WATER;
                }
                PROTEIN => {
                    self.amino += absorbed;
                    bound += absorbed * PROTEIN_WATER;
                }
                FAT => {
                    self.fat += absorbed;
                    bound += absorbed * FAT_WATER;
                }
                _ => {}
            }
        }

        // Upkeep. Warm-blooded bodies hold 37 °C: they burn extra heat when
        // their own leaks away faster than they make it, as fast as their
        // breath allows, and evaporate water when it doesn't leak fast enough.
        // What they can't make up for cools or warms them. Cold-blooded ones, and all that
        // have shut down, take the temperature of their surroundings, less what
        // their wet skin cools them, and run at whatever pace that allows.
        let moving = phys.moving_at(c.moved / dt) * dt;
        let moving_power = moving / dt;
        let warm = g.endothermy >= 0.5 && !self.dormant;
        let (resting, heating, mut sweat) = if warm {
            let body = self.temperature;
            // A cold body runs slowly, and so makes less heat.
            let slows = Physiology::thermal_factor(g, body.min(BODY_TEMPERATURE));
            let resting = phys.resting * slows;
            let made = resting + moving_power;
            let wet = (works.through_skin(body, around, posture)
                + works.in_breath(made, body, around, posture))
                * LATENT_HEAT
                + c.snow_melted / dt;
            let cooler = BODY_TEMPERATURE - around.temperature;
            // Heat that keeps it at 37 °C, or brings it back there by the end of
            // the step, and what shivering makes on its spare breath.
            let leaks = phys.conductance.max(1e-12);
            let holds = BODY_HEAT * phys.mass;
            let fades = (-leaks * dt / holds).exp();
            let lacks = (BODY_TEMPERATURE - body).max(0.0) * fades / (1.0 - fades).max(1e-12);
            let asks = (leaks * (cooler + lacks) + wet - made).max(0.0);
            let spare = works.breathes(around, posture) * slows - made;
            let shivers = SHIVERS * phys.lean_shares[PartKind::Muscle.index()] * resting;
            let heating = asks.min(spare.max(0.0)).min(shivers);
            let mut sweat = 0.0;
            self.temperature = BODY_TEMPERATURE;
            if heating < asks {
                let rest = around.temperature + (made + heating - wet) / leaks;
                self.temperature = (rest + (body - rest) * fades).min(BODY_TEMPERATURE);
            } else if heating <= 0.0 {
                let opened = phys.conductance
                    * match around.medium {
                        Medium::Land => OPENS_UP,
                        Medium::Water => 1.0,
                    };
                let most = works.sweats(body, around);
                let excess = (made - wet - opened * cooler).max(0.0);
                if body > BODY_TEMPERATURE || excess > most * LATENT_HEAT {
                    // It warms, or cools down again, toward the temperature at
                    // which it would shed all that it makes.
                    let rest =
                        around.temperature + (made - wet - most * LATENT_HEAT) / opened.max(1e-12);
                    let fades = (-opened * dt / (BODY_HEAT * phys.mass)).exp();
                    self.temperature = (rest + (body - rest) * fades).max(BODY_TEMPERATURE);
                    sweat = most;
                } else {
                    sweat = excess / LATENT_HEAT;
                }
            }
            (resting, heating, sweat)
        } else {
            let rest = phys.resting * pace;
            let guess = rest * Physiology::thermal_factor(g, around.temperature);
            self.temperature =
                works.settles_at(guess + moving_power, phys.conductance, around, posture);
            (
                rest * Physiology::thermal_factor(g, self.temperature),
                0.0,
                0.0,
            )
        };
        self.ledger.resting += resting * dt;
        self.ledger.heating += heating * dt;
        self.ledger.moving += moving;
        let need = (resting + heating) * dt + moving;
        let breathed = works.breathes(around, posture) * dt;
        let lacks = (need - breathed).max(0.0);
        // It holds its breath as long as it can, and ferments after that. Spare
        // breath fills its stores again.
        let held = lacks.min((HELD_BREATH * phys.mass - self.breathless).max(0.0));
        let refill = (breathed - need).max(0.0);
        self.breathless = (self.breathless + held - refill).max(0.0);
        let lacks = lacks - held;
        let gasping = self.ferment(lacks, &mut f);
        let suffocated = gasping.1 || lacks > MAKES_DO * phys.mass.powf(0.75) * dt;
        // Fat that finds no room in its stores is the first to burn.
        let spare_fat = (self.fat - phys.fat_capacity).max(0.0);
        let fat = spare_fat.min((need - gasping.0) / FAT_J_PER_C);
        self.fat -= fat;
        f.co2 += fat;
        self.burn(need - gasping.0 - fat * FAT_J_PER_C, &mut f);

        // Poison soaks from the gut into the body, and the liver takes it apart
        // at the pace that the body runs at.
        let soaks = self.poison_eaten * -(-dt * pace / (SOAKS_IN * phys.transit).max(1.0)).exp_m1();
        self.poison_eaten -= soaks;
        let cleared = (self.poison + soaks) * -(-phys.liver * resting / phys.resting * dt).exp_m1();
        self.poison += soaks - cleared;
        self.balance(cleared * TAKES_APART, &mut f);

        // Free amino acids beyond what the body holds are stripped of their
        // nitrogen and kept as sugar.
        let over = self.amino - phys.amino_capacity;
        if over > 0.0 {
            self.deaminate(over, &mut f);
        }

        // Growth and breeding, paid from sugar above the reserve.
        let adult = g.adult_lean();
        let grows = g.growth_rate as f64 / g.growth_upkeep() * GROWTH_SCALE * resting;
        let capacity = grows / (LEAN_J_PER_KG + BUILD_J_PER_KG);
        let size_room = (1.0 - (self.lean / adult).powf(0.25)).max(0.0);
        // Building takes oxygen and water too.
        let breath_left = (breathed - need).max(0.0) / BUILD_J_PER_KG;
        let grow = if self.dormant {
            0.0
        } else {
            self.buildable(phys, (capacity * size_room * dt).min(breath_left))
        };
        if grow > 0.0 {
            self.build(grow, &mut f);
            self.lean += grow;
        }
        let gonads = phys.lean_shares[PartKind::Gonad.index()];
        if self.lean >= g.maturity as f64 * adult && gonads > 0.0 && !self.dormant {
            self.breed(g, phys, grows, gonads, dt, &mut f);
        }

        // Sugar beyond the glycogen store becomes fat; once fat is full too,
        // the surplus is burned off as heat.
        let over = self.glycogen - phys.glycogen_capacity;
        if over > 0.0 {
            self.glycogen -= over;
            let room = (phys.fat_capacity - self.fat).max(0.0);
            let to_fat = over.min(room / FAT_PER_SUGAR);
            self.fat += to_fat * FAT_PER_SUGAR;
            f.co2 += to_fat * (1.0 - FAT_PER_SUGAR);
            self.ledger.building += to_fat * SUGAR_J_PER_C * (1.0 - LIPOGENESIS);
            let rest = over - to_fat;
            f.co2 += rest;
            self.ledger.surplus += rest * SUGAR_J_PER_C;
        }
        let over = self.fat - phys.fat_capacity;
        if over > 0.0 {
            self.fat -= over;
            f.co2 += over;
            self.ledger.surplus += over * FAT_J_PER_C;
        }

        // Water: what evaporates, what soaks in or is drawn out, and the urine
        // that waste and salt need.
        let forms = g.waste_forms();
        let costs: f64 = forms
            .iter()
            .zip(water::WASTE_COSTS)
            .map(|(s, c)| s * c)
            .sum();
        self.balance(costs * f.excreted_n, &mut f);
        let skin = works.through_skin(self.temperature, around, posture) * dt;
        let breath =
            works.in_breath((need - gasping.0) / dt, self.temperature, around, posture) * dt;
        sweat *= dt;
        let dung = f.faeces_c * DRY_PER_C * works.dung;
        self.water -= skin + breath + sweat + dung;
        let soaked = self.soak(phys, around, posture, dt, &mut f);
        let urine = self.urinate(g, phys, around.medium, forms, dt, &mut f);
        let made = bound - self.bound_water() - f.birth.map_or(0.0, |b| b.bound_water());
        self.water += made;
        let w = &mut self.waters;
        w.skin += skin;
        w.breath += breath;
        w.sweat += sweat;
        w.dung += dung;
        w.soaked += soaked;
        w.urine += urine;
        w.made += made;
        f.evaporated = skin + breath + sweat;
        let left = self.water_left(g);
        let ready = g.dormancy as f64;
        self.dormant = if self.dormant {
            left < 0.5 * (1.0 + ready)
        } else {
            left.max(0.0) < ready
        };

        // Ageing: damage builds with the energy turned over per kg, less
        // what repair undoes; the hazard of dying rises exponentially with
        // it (Gompertz).
        let turnover = self.ledger.spent() - start.spent();
        let d0 = self.damage;
        self.damage += turnover / phys.mass * (1.0 - 0.9 * g.repair as f64) / DAMAGE_SCALE;
        self.hazard +=
            ((GOMPERTZ * (self.damage - 1.0)).exp() - (GOMPERTZ * (d0 - 1.0)).exp()) / GOMPERTZ;
        self.age += dt;
        self.peak_lean = self.peak_lean.max(self.lean);
        if self.lean < STARVATION_LIMIT * self.peak_lean {
            f.death = Some(Death::Starved);
        } else if left <= 0.0 {
            f.death = Some(Death::Dried);
        } else if suffocated {
            f.death = Some(Death::Suffocated);
        } else if self.sickness() >= KILLS {
            f.death = Some(Death::Poisoned);
        } else if warm && self.temperature > BODY_TEMPERATURE + HEAT_STROKE {
            f.death = Some(Death::Overheated);
        } else if warm
            && self.temperature < BODY_TEMPERATURE - HEART_STOPS - HEART_LEARNS * g.dormancy as f64
        {
            f.death = Some(Death::Chilled);
        } else if self.hazard >= self.fate {
            f.death = Some(Death::Aged);
        }
        self.ledger.respired += f.co2;
        self.ledger.egested += f.faeces_c;
        f
    }

    /// Builds a clutch: embryos grow by their own metabolic law at the pace of
    /// the parent, whose tissue `grows` with up to so many W, then the parent
    /// provisions them from its spare stores, then they are born.
    fn breed(
        &mut self,
        g: &AnimalGenome,
        phys: &Physiology,
        grows: f64,
        gonads: f64,
        dt: f64,
        f: &mut Flows,
    ) {
        let one = g.offspring_needs();
        if self.brood.count == 0 {
            // A new clutch: as many young as the gonads can carry.
            let carry = CLUTCH_PER_GONAD * gonads * self.lean / one.lean.max(1e-12);
            let count = carry.floor().clamp(1.0, u32::MAX as f64) as u32;
            let egg = self.buildable(phys, EGG_SHARE * one.lean * count as f64);
            if egg <= 0.0 {
                return;
            }
            self.build(egg, f);
            self.give_water(g, egg);
            self.brood = Brood {
                count,
                lean: egg,
                ..Brood::default()
            };
            return;
        }
        let n = self.brood.count as f64;
        let needs = Brood {
            count: self.brood.count,
            lean: one.lean * n,
            glycogen: one.glycogen * n,
            fat: one.fat * n,
        };
        if self.brood.lean < needs.lean {
            let embryo = self.brood.lean / n;
            let per_power = grows / self.lean.max(1e-12).powf(0.75);
            let room = (1.0 - (embryo / (1.1 * one.lean)).powf(0.25)).max(0.0);
            let rate = n * EMBRYO_SCALE * per_power * embryo.powf(0.75) * room
                / (LEAN_J_PER_KG + BUILD_J_PER_KG);
            let b = self.buildable(phys, (rate * dt).min(needs.lean - self.brood.lean));
            if b > 0.0 {
                self.build(b, f);
                self.give_water(g, b);
                self.brood.lean += b;
            }
            return;
        }
        let spare_sugar = (self.glycogen - RESERVE * phys.glycogen_capacity).max(0.0);
        let give = (needs.glycogen - self.brood.glycogen).clamp(0.0, spare_sugar);
        self.glycogen -= give;
        self.brood.glycogen += give;
        let spare_fat = (self.fat - PROVISION * phys.fat_capacity).max(0.0);
        let give = (needs.fat - self.brood.fat).clamp(0.0, spare_fat);
        self.fat -= give;
        self.brood.fat += give;
        if self.brood.glycogen >= needs.glycogen * (1.0 - 1e-9)
            && self.brood.fat >= needs.fat * (1.0 - 1e-9)
        {
            let brood = std::mem::take(&mut self.brood);
            self.ledger.offspring += brood.energy();
            self.ledger.passed_on += brood.carbon();
            self.waters.passed_on += brood.water();
            f.birth = Some(brood);
        }
    }

    /// Water that burning the body's stores and tissue would form, kg.
    fn bound_water(&self) -> f64 {
        bound_water(self.lean, self.glycogen, self.fat, self.amino) + self.brood.bound_water()
    }

    /// Water and salt for `kg` of an embryo's tissue.
    fn give_water(&mut self, g: &AnimalGenome, kg: f64) {
        let water = kg * LEAN_WATER;
        self.water -= water;
        self.salt = (self.salt - water * g.fluids as f64).max(0.0);
    }

    /// Water that flows in or out through skin and gills in the sea or a lake
    /// within `dt` s, kg. Salt that floods out with what flows in has to be
    /// won back.
    fn soak(
        &mut self,
        phys: &Physiology,
        around: &Around,
        posture: Posture,
        dt: f64,
        f: &mut Flows,
    ) -> f64 {
        let fluids = self.saltiness();
        let mut kg = phys.water.soaks(fluids, around, posture) * dt;
        if around.salinity > 0.0 {
            // Guard: the flow stops when both sides are as salty.
            let even = self.salt / around.salinity - self.water;
            kg = kg.clamp(even.min(0.0), even.max(0.0));
        }
        self.water += kg;
        self.balance(kg.max(0.0) * fluids * water::PUMPING, f);
        kg
    }

    /// Passes the water that waste nitrogen and spare salt need to leave with,
    /// and any that the body holds beyond its fill. Returns the urine, kg.
    fn urinate(
        &mut self,
        g: &AnimalGenome,
        phys: &Physiology,
        medium: Medium,
        forms: [f64; 3],
        dt: f64,
        f: &mut Flows,
    ) -> f64 {
        let full = self.full_water();
        let nitrogen = f.excreted_n;
        let [ammonia, urea, uric] = forms.map(|s| s * nitrogen);
        // In water, ammonia slips out through skin and gills.
        let diluted = match medium {
            Medium::Land => ammonia * water::AMMONIA_WATER,
            Medium::Water => 0.0,
        } + uric * water::URIC_WATER;
        let loops = phys.water.loops;
        let strongest = loops * self.saltiness().max(g.fluids as f64);
        let waste = diluted + urea * water::UREA_PULLS / strongest;
        let mut salt = (self.salt - g.fluids as f64 * full).max(0.0);
        // Spare water takes salt along for nothing.
        let spare = (self.water - full - waste).max(0.0);
        let mut leaves = salt.min(spare * strongest);
        salt -= leaves;
        // Glands shed what is left without water, and kidneys that make urine
        // saltier than the body fluids with some. Others would lose as much
        // water as they win.
        let shed = salt.min(phys.water.pumps * dt);
        salt -= shed;
        let passed = salt * -(-(1.0 - 1.0 / loops) * dt / KIDNEYS_TAKE).exp_m1();
        leaves += passed;
        let urine = (waste + passed / strongest)
            .max(self.water - full)
            .min(self.water.max(0.0));
        self.water -= urine;
        self.salt -= leaves + shed;
        self.balance(shed * water::PUMPING, f);
        urine
    }

    /// Pays `joules` for keeping its water, salt and nitrogen in balance.
    fn balance(&mut self, joules: f64, f: &mut Flows) {
        if joules > 0.0 {
            self.ledger.balancing += joules;
            self.burn(joules, f);
        }
    }

    /// Finds `short` J without oxygen by fermenting sugar, which wastes most of
    /// it. Returns what it found, J, and whether it ran out.
    fn ferment(&mut self, short: f64, f: &mut Flows) -> (f64, bool) {
        if short <= 0.0 {
            return (0.0, false);
        }
        let wanted = short / (SUGAR_J_PER_C * FERMENTS);
        let taken = wanted.min(self.glycogen.max(0.0));
        self.glycogen -= taken;
        f.co2 += taken;
        self.ledger.fermenting += taken * SUGAR_J_PER_C * (1.0 - FERMENTS);
        (taken * SUGAR_J_PER_C * FERMENTS, taken < wanted)
    }

    /// Pays `need` J from glycogen, then fat, then free amino acids, then by
    /// breaking down its own lean tissue.
    fn burn(&mut self, mut need: f64, f: &mut Flows) {
        let take = (need / SUGAR_J_PER_C).min(self.glycogen.max(0.0));
        self.glycogen -= take;
        f.co2 += take;
        need -= take * SUGAR_J_PER_C;
        if need <= 0.0 {
            return;
        }
        let take = (need / FAT_J_PER_C).min(self.fat.max(0.0));
        self.fat -= take;
        f.co2 += take;
        need -= take * FAT_J_PER_C;
        if need <= 0.0 {
            return;
        }
        let take = (need / PROTEIN_J_PER_C).min(self.amino.max(0.0));
        self.amino -= take;
        f.co2 += take;
        f.excreted_n += take / PROTEIN_C_PER_N;
        need -= take * PROTEIN_J_PER_C;
        if need <= 0.0 {
            return;
        }
        let available = self.lean.max(0.0);
        let kg = (need / LEAN_J_PER_KG).min(available);
        self.lean -= kg;
        f.co2 += kg * LEAN_C_PER_KG;
        f.excreted_n += kg * LEAN_N_PER_KG;
        need -= kg * LEAN_J_PER_KG;
        if kg >= available && need > 0.0 {
            // Nothing left to burn: the body is spent. What it could not pay
            // was never spent.
            self.ledger.resting -= need;
        }
    }

    /// Strips the nitrogen from `amount` mol C of amino acids and keeps their
    /// energy as sugar.
    fn deaminate(&mut self, amount: f64, f: &mut Flows) {
        let kept = amount * PROTEIN_J_PER_C / SUGAR_J_PER_C;
        self.amino -= amount;
        self.glycogen += kept;
        f.co2 += amount - kept;
        f.excreted_n += amount / PROTEIN_C_PER_N;
    }

    /// How much lean tissue (kg, up to `wanted`) the stores can pay for.
    fn buildable(&self, phys: &Physiology, wanted: f64) -> f64 {
        let spare = (self.glycogen - RESERVE * phys.glycogen_capacity).max(0.0);
        let water = self.water - KEPT_FROM_GROWTH * self.full_water();
        wanted
            .min(self.amino.max(0.0) / LEAN_PROTEIN_C)
            .min(spare / SUGAR_PER_KG_BUILT)
            .min(water / LEAN_WATER)
            .max(0.0)
    }

    /// Takes the amino acids and sugar for `kg` of lean tissue from the
    /// stores and burns the cost of building it.
    fn build(&mut self, kg: f64, f: &mut Flows) {
        self.amino -= kg * LEAN_PROTEIN_C;
        self.glycogen -= kg * SUGAR_PER_KG_BUILT;
        f.co2 += kg * (SUGAR_PER_KG_BUILT - LEAN_SUGAR_C);
        self.ledger.building += kg * BUILD_J_PER_KG;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn newborn(g: &AnimalGenome) -> Animal {
        Animal::born(
            g,
            1,
            0,
            0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            0,
            0.5,
            g.offspring_needs(),
            1e9,
            if g.endothermy >= 0.5 { 310.0 } else { 300.0 },
            0,
        )
    }

    /// Water in leaves, kg per mol of their carbon.
    const JUICE: f64 = 0.06;

    /// Feeds an animal leaves on demand (up to its gut) for `days`, with water
    /// to drink, in mild air.
    fn raise(a: &mut Animal, g: &AnimalGenome, days: f64, dt: f64, fed: bool) -> Vec<Flows> {
        let around = Around::air(288.0, 0.7);
        keep(a, g, &around, days, dt, fed.then_some(JUICE), Some(0.0))
    }

    /// Keeps an animal in `around` for `days`: on leaves with so much water in
    /// them, kg per mol C, and by water with so much salt in it, g/kg.
    fn keep(
        a: &mut Animal,
        g: &AnimalGenome,
        around: &Around,
        days: f64,
        dt: f64,
        leaves: Option<f64>,
        water: Option<f64>,
    ) -> Vec<Flows> {
        let mut out = Vec::new();
        let steps = (days * 86_400.0 / dt) as usize;
        for _ in 0..steps {
            let phys = Physiology::new(g, a.lean, a.fat, around.medium, 1.0);
            if let Some(juice) = leaves
                && !a.sated(g, &phys)
                && !a.dormant
            {
                let room = (phys.gut_capacity - a.gut.iter().sum::<f64>()).max(0.0);
                let bite = room.min(phys.bite_rate * dt * a.vigour(g));
                a.eat(FoodKind::Leaves, bite, 1.0 / 25.0, bite * juice, 0.0);
            }
            if let Some(salinity) = water {
                a.drink(g, &phys, salinity, f64::MAX, dt);
            }
            let f = a.metabolise(
                g,
                &phys,
                &Conditions {
                    dt,
                    around: *around,
                    moved: if phys.top_speed > 0.0 && !a.dormant {
                        0.03 * phys.top_speed * dt
                    } else {
                        0.0
                    },
                    snow_melted: 0.0,
                },
            );
            let dead = f.death.is_some();
            out.push(f);
            if dead {
                break;
            }
        }
        out
    }

    fn check_ledger(a: &Animal) {
        let l = &a.ledger;
        let energy_in = l.inherited + l.absorbed;
        let energy_out = a.energy() + l.spent() + l.offspring;
        assert!(
            (energy_in - energy_out).abs() < 1e-9 * energy_in,
            "energy {energy_in} vs {energy_out}"
        );
        let carbon_in = l.born_carbon + l.eaten_carbon;
        let carbon_out = a.carbon() + l.respired + l.egested + l.passed_on;
        assert!(
            (carbon_in - carbon_out).abs() < 1e-9 * carbon_in,
            "carbon {carbon_in} vs {carbon_out}"
        );
        let w = &a.waters;
        let kept = a.all_water() + w.lost();
        assert!(
            (w.gained() - kept).abs() < 1e-9 * w.gained(),
            "water {} vs {kept}",
            w.gained()
        );
    }

    #[test]
    fn a_fed_deer_grows_up_breeds_and_balances_its_books() {
        let g = AnimalGenome::browser();
        let mut a = newborn(&g);
        let n0 = a.nitrogen();
        let flows = raise(&mut a, &g, 2.5 * 365.0, 600.0, true);
        assert!(flows.iter().all(|f| f.death.is_none()));
        check_ledger(&a);
        // Nitrogen: what came in with food = body + dung + urine + young.
        let n_out: f64 = flows
            .iter()
            .map(|f| f.faeces_n + f.excreted_n + f.birth.map_or(0.0, |b| b.nitrogen()))
            .sum();
        let n_in = a.ledger.eaten_carbon / 25.0;
        assert!((n0 + n_in - a.nitrogen() - n_out).abs() < 1e-9 * n_in);
        // It grew to near adult size within ~2 years, and bred.
        assert!(
            a.lean > 0.85 * g.adult_lean(),
            "{} of {}",
            a.lean,
            g.adult_lean()
        );
        // Gestation takes months: one or two fawns a year once mature.
        let young: u32 = flows.iter().filter_map(|f| f.birth.map(|b| b.count)).sum();
        assert!((1..=4).contains(&young), "{young} young");
        // It eats a few percent of its body mass (dry) a day: ~2–4 kg for a deer.
        let eaten_per_day = a.ledger.eaten_carbon / (2.5 * 365.0) * 0.024;
        assert!(
            (0.8..5.0).contains(&eaten_per_day),
            "{eaten_per_day} kg/day"
        );
    }

    /// A well-fed adult with full stores.
    fn adult(g: &AnimalGenome) -> Animal {
        let mut a = newborn(g);
        let lean = g.adult_lean();
        a.lean = lean;
        a.peak_lean = lean;
        a.fat = g.fat_capacity(lean);
        a.glycogen = GLYCOGEN_PER_KG * lean;
        a.water = a.full_water();
        a.salt = a.water * g.fluids as f64;
        a.waters.born = a.water;
        a.ledger.inherited = a.energy();
        a.ledger.born_carbon = a.carbon();
        a
    }

    /// How a full-grown animal fares over `days`: how long it lived, what killed
    /// it if anything did, and the animal.
    fn fares(
        g: &AnimalGenome,
        around: Around,
        days: f64,
        leaves: Option<f64>,
        water: Option<f64>,
    ) -> (f64, Option<Death>, Animal) {
        const STEP: f64 = 300.0;
        let mut a = adult(g);
        let flows = keep(&mut a, g, &around, days, STEP, leaves, water);
        check_ledger(&a);
        let lived = flows.len() as f64 * STEP / 86_400.0;
        (lived, flows.last().unwrap().death, a)
    }

    fn celsius(t: f64) -> f64 {
        273.15 + t
    }

    #[test]
    fn warm_bodies_cool_by_degrees_when_they_cannot_keep_up() {
        let hours = |g: &AnimalGenome, around: Around| {
            let (days, death, a) = fares(g, around, 2.0, Some(JUICE), Some(0.0));
            (days * 24.0, death, a.temperature)
        };
        let deer = AnimalGenome::browser();
        let mut naked = AnimalGenome::browser();
        for p in &mut naked.parts {
            if p.kind == PartKind::Integument {
                p.a = 0.0;
            }
        }
        // A deer stands a hard frost, but not a body of its size without fur.
        let frost = Around::air(celsius(-25.0), 0.7);
        let (_, death, warmth) = hours(&deer, frost);
        assert_eq!((death, warmth), (None, BODY_TEMPERATURE));
        let (lasts, death, _) = hours(&naked, Around::water(celsius(5.0), 0.0));
        assert_eq!(death, Some(Death::Chilled));
        // Naked people last one to three hours in water at 5 °C.
        assert!((0.5..5.0).contains(&lasts), "{lasts} h");
        let (longer, _, _) = hours(&naked, Around::water(celsius(20.0), 0.0));
        assert!(
            longer > 3.0 * lasts,
            "{longer} h at 20 °C, {lasts} h at 5 °C"
        );
        // The small lose heat faster.
        naked.adult_mass = 1.0;
        naked.offspring_mass = 0.1;
        let (small, _, _) = hours(&naked, Around::water(celsius(5.0), 0.0));
        assert!(small < 0.5 * lasts, "{small} h against {lasts} h");
    }

    #[test]
    fn a_snail_dries_out_in_dry_air_unless_it_shuts_itself_in() {
        let restless = AnimalGenome {
            dormancy: 0.0,
            ..AnimalGenome::grazer()
        };
        let lasts = |g: &AnimalGenome, humidity: f64| {
            fares(
                g,
                Around::air(celsius(15.0), humidity),
                90.0,
                Some(JUICE),
                None,
            )
        };
        // With leaves to eat but nothing to drink.
        let (dry, death, _) = lasts(&restless, 0.3);
        assert_eq!(death, Some(Death::Dried));
        assert!((2.0..12.0).contains(&dry), "{dry} days");
        let (damp, _, _) = lasts(&restless, 0.95);
        assert!(damp > 6.0 * dry, "{damp} days against {dry}");
        // One that can shut its door waits for months (Schmidt-Nielsen et al.
        // 1971).
        let (_, death, waiting) = lasts(&AnimalGenome::grazer(), 0.3);
        assert_eq!(death, None);
        assert!(waiting.dormant && waiting.water_left(&AnimalGenome::grazer()) > 0.1);
        // Its first drink wakes it.
        let g = AnimalGenome::grazer();
        let mut a = waiting;
        let mild = Around::air(celsius(15.0), 0.9);
        keep(&mut a, &g, &mild, 1.0, 300.0, Some(JUICE), Some(0.0));
        assert!(!a.dormant);
    }

    #[test]
    fn deer_drink_as_much_as_deer_do_and_die_of_thirst_in_days() {
        let g = AnimalGenome::browser();
        let turnover = |t: f64| {
            let (_, death, a) = fares(
                &g,
                Around::air(celsius(t), 0.5),
                20.0,
                Some(JUICE),
                Some(0.0),
            );
            assert_eq!(death, None);
            (a.waters.drunk + a.waters.food + a.waters.made) / a.mass() / 20.0
        };
        // Grazers and browsers of its size turn over 5–10% of their mass a day in
        // mild weather, and twice that in heat (Nagy & Peterson 1988).
        let mild = turnover(15.0);
        assert!((0.04..0.10).contains(&mild), "{mild}");
        let hot = turnover(38.0);
        assert!(hot > 1.4 * mild, "{hot} against {mild}");
        // In a hot, dry desert it lasts a few days on leaves alone, and not much
        // less on nothing.
        let desert = Around::air(celsius(38.0), 0.15);
        let (thirsty, death, _) = fares(&g, desert, 60.0, Some(JUICE), None);
        assert_eq!(death, Some(Death::Dried));
        assert!((2.0..8.0).contains(&thirsty), "{thirsty} days");
    }

    #[test]
    fn a_body_built_for_the_desert_lives_without_drinking() {
        // The leaves of dry places hold little water: 55%.
        let (air, dry_leaves) = (Around::air(celsius(28.0), 0.25), 0.03);
        let plain = AnimalGenome {
            adult_mass: 3.0,
            offspring_mass: 0.2,
            ..AnimalGenome::browser()
        };
        let desert = AnimalGenome::desert_hare();
        let (days, death, _) = fares(&plain, air, 120.0, Some(dry_leaves), None);
        assert_eq!(death, Some(Death::Dried), "after {days} days");
        let (_, death, a) = fares(&desert, air, 120.0, Some(dry_leaves), None);
        assert_eq!(death, None);
        assert!(a.water_left(&desert) > 0.5, "{}", a.water_left(&desert));
        assert_eq!(a.waters.drunk, 0.0);
    }

    /// A fish of 1 kg with a third of the sea's salt in its body.
    fn fish(pumps: f32) -> AnimalGenome {
        let mut g = AnimalGenome {
            adult_mass: 1.0,
            offspring_mass: 0.01,
            endothermy: 0.0,
            temp_optimum: 288.0,
            waste: 0.0,
            ..AnimalGenome::browser()
        };
        g.parts
            .retain(|p| !matches!(p.kind, PartKind::Lung | PartKind::Leg));
        for p in &mut g.parts {
            match p.kind {
                PartKind::Integument => (p.a, p.b) = (0.0, 0.6),
                PartKind::Kidney => p.a = 0.0,
                _ => {}
            }
        }
        let part = |kind, weight, b| super::super::genome::PartGene {
            kind,
            weight,
            a: 0.0,
            b,
        };
        g.parts.push(part(PartKind::Fin, 0.08, 0.0));
        g.parts.push(part(PartKind::Gill, 0.03, pumps));
        g
    }

    #[test]
    fn sea_and_river_are_apart_for_those_who_cannot_pump_salt() {
        let cool = celsius(15.0);
        let share = |a: &Animal| a.ledger.balancing / a.ledger.resting;
        // Ditchwater floods in; pumping salt back costs a few percent.
        let river = Around::water(cool, 0.1);
        let (_, death, a) = fares(&fish(0.0), river, 60.0, Some(JUICE), Some(0.1));
        assert_eq!(death, None);
        assert!(
            a.waters.soaked > 0.0 && (0.005..0.3).contains(&share(&a)),
            "{}",
            share(&a)
        );
        // The sea draws the water out of it, and drinking only makes it worse.
        let sea = Around::water(cool, 35.0);
        let (days, death, _) = fares(&fish(0.0), sea, 60.0, Some(JUICE), Some(35.0));
        assert_eq!(death, Some(Death::Dried), "after {days} days");
        assert!(days < 15.0, "{days}");
        // With salt pumps in its gills it drinks the sea, and pays.
        let (_, death, b) = fares(&fish(0.6), sea, 60.0, Some(JUICE), Some(35.0));
        assert_eq!(death, None);
        assert!(b.waters.soaked < 0.0 && b.waters.drunk > 0.0);
        assert!(
            share(&b) > 1.5 * share(&a),
            "{} against {}",
            share(&b),
            share(&a)
        );
        // A body as salty as the sea pays nothing there.
        let salty = AnimalGenome {
            fluids: 35.0,
            ..fish(0.0)
        };
        let (_, death, c) = fares(&salty, sea, 60.0, Some(JUICE), Some(35.0));
        assert_eq!(death, None);
        assert!(c.waters.soaked.abs() < 0.01 * a.waters.soaked);
    }

    #[test]
    fn sweat_fails_in_hot_air_that_is_full_of_water() {
        let g = AnimalGenome::browser();
        let at = |t: f64, humidity: f64| {
            let (_, death, a) = fares(
                &g,
                Around::air(celsius(t), humidity),
                5.0,
                Some(JUICE),
                Some(0.0),
            );
            (death, a.temperature - 273.15)
        };
        // Dry air at 45 °C is bearable with water to drink.
        let (death, body) = at(45.0, 0.1);
        assert_eq!(death, None);
        assert!(body < 38.0, "{body} °C");
        // Air at 39 °C that is full of vapour is not: 35 °C is the limit that a
        // resting person can bear for hours (Sherwood & Huber 2010).
        assert_eq!(at(39.0, 1.0).0, Some(Death::Overheated));
        // Bare, wet skin cools a cold body below the air, like a wet cloth.
        let mut frog = AnimalGenome::grazer();
        frog.parts.retain(|p| p.kind != PartKind::Armour);
        let (_, _, a) = fares(&frog, Around::air(celsius(25.0), 0.5), 0.1, None, Some(0.0));
        let cooled = celsius(25.0) - a.temperature;
        assert!((2.0..8.0).contains(&cooled), "{cooled} K");
    }

    #[test]
    fn every_body_needs_the_oxygen_that_its_organs_can_reach() {
        let mild = Around::air(celsius(15.0), 0.7);
        let dies = |g: &AnimalGenome, around: Around| {
            let (days, death, _) = fares(g, around, 5.0, Some(JUICE), Some(0.0));
            assert_eq!(death, Some(Death::Suffocated), "after {days} days");
            days
        };
        // No oxygen in the air, gills in air, and lungs under the ice.
        let early = Around {
            air_oxygen: 1e-6,
            ..mild
        };
        let deer = dies(&AnimalGenome::browser(), early);
        // A cold body lasts longer on what it can ferment.
        assert!(dies(&AnimalGenome::grazer(), early) > 2.0 * deer);
        dies(&fish(0.0), mild);
        let sea = Around::water(celsius(1.0), 35.0);
        dies(&AnimalGenome::browser(), Around { iced: true, ..sea });
    }

    #[test]
    fn a_fast_lineage_breeds_fast_at_a_higher_upkeep() {
        // Days to maturity and between clutches at 20 °C, and W at rest.
        let pace = |growth_rate: f32| {
            let g = AnimalGenome {
                growth_rate,
                ..AnimalGenome::grazer()
            };
            let mut a = newborn(&g);
            let damp = Around::air(celsius(20.0), 0.95);
            let (mut mature, mut births) = (None, Vec::new());
            for day in 0..1000 {
                let f = keep(&mut a, &g, &damp, 1.0, 600.0, Some(JUICE), Some(0.0));
                if mature.is_none() && a.lean >= g.maturity as f64 * g.adult_lean() {
                    mature = Some(day);
                }
                if f.iter().any(|f| f.birth.is_some()) {
                    births.push(day);
                }
                if births.len() == 3 {
                    break;
                }
            }
            check_ledger(&a);
            let rest = Physiology::new(&g, a.lean, a.fat, Medium::Land, 1.0).resting;
            (mature.unwrap(), births[2] - births[1], rest)
        };
        // Garden snails kept warm and damp mature in 2–4 months and lay every
        // few weeks.
        let (mature, clutch, rest) = pace(4.0);
        assert!((50..130).contains(&mature), "{mature} days");
        assert!((15..60).contains(&clutch), "{clutch} days");
        let (slow, slow_clutch, slow_rest) = pace(1.0);
        assert!(slow > 2 * mature && slow_clutch > 2 * clutch);
        assert!(rest > 1.5 * slow_rest);
    }

    #[test]
    fn starving_animals_live_off_their_reserves_then_die() {
        let fast = |g: &AnimalGenome| {
            let mut a = adult(g);
            let flows = raise(&mut a, g, 365.0, 600.0, false);
            assert_eq!(flows.last().unwrap().death, Some(Death::Starved));
            check_ledger(&a);
            flows.len() as f64 * 600.0 / 86_400.0
        };
        // A deer with full fat stores lasts weeks without food.
        let deer = fast(&AnimalGenome::browser());
        assert!((15.0..90.0).contains(&deer), "{deer} days");
        // Endurance goes as reserves over upkeep, ~M^1/4: a 1 kg body of the
        // same build lasts about a third as long.
        let mut small = AnimalGenome::browser();
        small.adult_mass = 1.0;
        let days = fast(&small);
        assert!(days < 0.6 * deer && days > 0.1 * deer, "{days} vs {deer}");
    }

    #[test]
    fn ageing_kills_and_repair_buys_time() {
        let lifespan = |repair: f32| {
            let mut g = AnimalGenome::browser();
            g.repair = repair;
            let mut a = newborn(&g);
            // The median fate (hazard ln 2).
            a.fate = std::f64::consts::LN_2;
            let flows = raise(&mut a, &g, 200.0 * 365.0, 3600.0, true);
            assert_eq!(flows.last().unwrap().death, Some(Death::Aged));
            check_ledger(&a);
            a.age / (365.25 * 86_400.0)
        };
        // Deer live 10–20 years.
        let typical = lifespan(0.5);
        assert!((8.0..30.0).contains(&typical), "{typical}");
        // Repair costs upkeep but slows the damage.
        assert!(lifespan(0.9) > 1.5 * typical);
    }
}
