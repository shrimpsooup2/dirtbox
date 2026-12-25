//! Brains (design §8): small recurrent networks of neurons that run in
//! continuous time, whose wiring is inherited and mutates, and whose synapses
//! can learn within a life.
//!
//! - **What goes in** is only what the body's organs sense ([`Sense`]); what
//!   comes out are generic motor commands ([`Act`]). Nothing here knows what
//!   any of it is good for.
//! - **Each neuron** follows its input with a lag of its own, so a brain can
//!   react at once, wait, or remember.
//! - **Brains are noisy.** Each model neuron stands for a population of real
//!   ones, whose number is what the body's neural tissue has room for. Large
//!   networks in little tissue are erratic, and tissue is costly to keep, so
//!   the price of thinking needs no rule of its own.
//! - **Synapses learn** when activity on both sides leaves a trace and a
//!   signal from the body follows it before the trace has faded: food that
//!   nourishes, or sickness.

use std::fmt::Write as _;

use dirtbox_core::Rng;

/// What a brain can be told, by the organ that tells it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Sense {
    /// Eyes: how light it is, and leaves and water on either side, near and far.
    Light,
    SeesFoodLeft,
    SeesFoodRight,
    SeesWaterLeft,
    SeesWaterRight,
    /// Smell: leaves and litter, and damp air, on either side close by.
    SmellsFoodLeft,
    SmellsFoodRight,
    SmellsWaterLeft,
    SmellsWaterRight,
    /// Balance: how the ground rises ahead and to the right.
    RisesAhead,
    RisesRight,
    /// From within: room for sugar, fat stored, food in the gut, water lacking,
    /// breath lacking, sickness.
    Hunger,
    Fat,
    Gut,
    Thirst,
    Breathless,
    Sick,
    /// Skin: warmth or cold, a bank or shore in its way, water around it.
    Warmth,
    Edge,
    Afloat,
    /// Mouth: water at hand, food at hand, and the taste of what it last ate.
    WaterHere,
    FoodHere,
    Juicy,
    Tough,
    Rich,
    ScentA,
    ScentB,
}

/// Number of [`Sense`]s.
pub const SENSES: usize = 27;
/// The senses of [`Sense::Juicy`] and after: the taste of one kind of food.
pub const TASTES: usize = 5;
const FIRST_TASTE: usize = Sense::Juicy as usize;

/// The senses of each organ, whose nerves grow in bundles: eyes, nose, balance,
/// innards, skin, lips, tongue, and the smell of what is in the mouth.
const ORGANS: [std::ops::Range<usize>; 8] =
    [0..5, 5..9, 9..11, 11..17, 17..20, 20..22, 22..25, 25..27];

impl Sense {
    /// The same sense on the other side of the body.
    fn mirrored(from: u16) -> Option<u16> {
        const LEFT: [Sense; 4] = [
            Sense::SeesFoodLeft,
            Sense::SeesWaterLeft,
            Sense::SmellsFoodLeft,
            Sense::SmellsWaterLeft,
        ];
        let left = LEFT.map(|s| s as u16);
        if left.contains(&from) {
            return Some(from + 1);
        }
        left.contains(&from.wrapping_sub(1)).then(|| from - 1)
    }

    pub const ALL: [Sense; SENSES] = [
        Sense::Light,
        Sense::SeesFoodLeft,
        Sense::SeesFoodRight,
        Sense::SeesWaterLeft,
        Sense::SeesWaterRight,
        Sense::SmellsFoodLeft,
        Sense::SmellsFoodRight,
        Sense::SmellsWaterLeft,
        Sense::SmellsWaterRight,
        Sense::RisesAhead,
        Sense::RisesRight,
        Sense::Hunger,
        Sense::Fat,
        Sense::Gut,
        Sense::Thirst,
        Sense::Breathless,
        Sense::Sick,
        Sense::Warmth,
        Sense::Edge,
        Sense::Afloat,
        Sense::WaterHere,
        Sense::FoodHere,
        Sense::Juicy,
        Sense::Tough,
        Sense::Rich,
        Sense::ScentA,
        Sense::ScentB,
    ];

    pub fn index(self) -> usize {
        self as usize
    }

    pub fn label(self) -> &'static str {
        match self {
            Sense::Light => "light",
            Sense::SeesFoodLeft => "sees-food-left",
            Sense::SeesFoodRight => "sees-food-right",
            Sense::SeesWaterLeft => "sees-water-left",
            Sense::SeesWaterRight => "sees-water-right",
            Sense::SmellsFoodLeft => "smells-food-left",
            Sense::SmellsFoodRight => "smells-food-right",
            Sense::SmellsWaterLeft => "smells-water-left",
            Sense::SmellsWaterRight => "smells-water-right",
            Sense::RisesAhead => "rises-ahead",
            Sense::RisesRight => "rises-right",
            Sense::Hunger => "hunger",
            Sense::Fat => "fat",
            Sense::Gut => "gut",
            Sense::Thirst => "thirst",
            Sense::Breathless => "breathless",
            Sense::Sick => "sick",
            Sense::Warmth => "warmth",
            Sense::Edge => "edge",
            Sense::Afloat => "afloat",
            Sense::WaterHere => "water-here",
            Sense::FoodHere => "food-here",
            Sense::Juicy => "juicy",
            Sense::Tough => "tough",
            Sense::Rich => "rich",
            Sense::ScentA => "scent-a",
            Sense::ScentB => "scent-b",
        }
    }
}

/// What a brain can do. The first neurons of every brain are these.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Act {
    /// Speed, from standing still to as fast as the body can go.
    Thrust,
    /// Turning, left (negative) or right.
    Turn,
    /// Whether to eat what is at hand. Every kind of food there is tasted.
    Eat,
    /// Whether to drink when there is water at hand.
    Drink,
    /// Whether to go into the water, or out of it, at a bank or shore.
    Plunge,
}

/// Number of [`Act`]s.
pub const ACTS: usize = 5;

impl Act {
    pub const ALL: [Act; ACTS] = [Act::Thrust, Act::Turn, Act::Eat, Act::Drink, Act::Plunge];

    pub fn index(self) -> usize {
        self as usize
    }

    pub fn label(self) -> &'static str {
        match self {
            Act::Thrust => "thrust",
            Act::Turn => "turn",
            Act::Eat => "eat",
            Act::Drink => "drink",
            Act::Plunge => "plunge",
        }
    }
}

/// Bounds of a neuron's lag, s.
const LAGS: [f32; 2] = [1.0, 1.0e5];
/// Bounds of how long traces last, s.
const TRACES: [f32; 2] = [10.0, 1.0e6];
/// Neurons and synapses that a brain can grow (guard for memory).
const MOST_NEURONS: usize = 60;
const MOST_SYNAPSES: usize = 400;
/// Tissue that a synapse needs, relative to a neuron.
const SYNAPSE: f64 = 0.1;
/// Noise of a neuron, squared, that has 1 kg of tissue in a body of 1 kg.
const NOISE: f64 = 1.0e-6;
/// Share of new synapses that learn.
const PLASTIC: f64 = 0.5;
/// Strongest that learning makes a synapse, relative to a weight of 1.
const LEARNS_UP_TO: f32 = 4.0;
/// How much a synapse learns when its whole trace meets a signal of 1.
const LESSON: f32 = 5.0;
/// Time for which a feast has to last to teach as much as falling very sick, s.
const FEASTS: f64 = 86_400.0;
/// Time in which what was learned fades, s (two months).
const FORGETS: f64 = 60.0 * 86_400.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Neuron {
    /// Time in which it follows its input, s.
    pub lag: f32,
    /// Input that it gives itself.
    pub bias: f32,
}

/// A connection. `from` counts the senses first, then the neurons; `to` counts
/// the neurons.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Synapse {
    pub from: u16,
    pub to: u16,
    pub weight: f32,
    /// How fast it learns, and in which direction.
    pub learning: f32,
}

impl Synapse {
    /// Whether it leads straight from a sense to an act.
    fn is_direct(&self) -> bool {
        (self.from as usize) < SENSES && (self.to as usize) < ACTS
    }
}

/// An inherited brain. Without neurons, the body moves and feeds by the
/// rhythms of its muscles alone.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BrainGene {
    pub neurons: Vec<Neuron>,
    pub synapses: Vec<Synapse>,
    /// Time in which the trace of activity fades from a synapse, s.
    pub trace: f32,
    /// What nourishment and sickness tell the synapses to do with their traces.
    pub pleasure: f32,
    pub pain: f32,
}

/// The state of a brain in a living animal.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mind {
    /// How excited each neuron is.
    pub neurons: Vec<f32>,
    /// What each synapse has learned, and its trace.
    pub learned: Vec<f32>,
    pub traces: Vec<f32>,
    /// The senses' last report, and the taste of what it last ate.
    pub senses: Vec<f32>,
    pub taste: [f32; TASTES],
}

impl Mind {
    pub fn new(g: &BrainGene) -> Self {
        Self {
            neurons: g.neurons.iter().map(|n| n.bias).collect(),
            learned: vec![0.0; g.synapses.len()],
            traces: vec![0.0; g.synapses.len()],
            senses: vec![0.0; if g.is_empty() { 0 } else { SENSES }],
            taste: [0.0; TASTES],
        }
    }

    /// How strongly it wants to do something, −1 to 1.
    pub fn wants(&self, act: Act) -> f64 {
        self.neurons.get(act.index()).map_or(0.0, |v| v.tanh()) as f64
    }

    /// Share of its top speed that it goes for, 0–1.
    pub fn thrust(&self) -> f64 {
        0.5 + 0.5 * self.wants(Act::Thrust)
    }

    /// How readily it eats food of this `taste`, 0–1. The mouth judges each
    /// kind of food by itself; the brain sets the mood that it does so in.
    pub fn accepts(&self, g: &BrainGene, taste: &[f32; TASTES]) -> f64 {
        let eat = Act::Eat as u16;
        let mut v = self.neurons.get(Act::Eat.index()).copied().unwrap_or(0.0);
        for (s, learned) in g.synapses.iter().zip(&self.learned) {
            let k = (s.from as usize).wrapping_sub(FIRST_TASTE);
            if s.to == eat && k < TASTES {
                v += (s.weight + learned) * taste[k];
            }
        }
        1.0 / (1.0 + (-2.0 * v as f64).exp())
    }

    /// Lets the brain think for `dt` seconds about what its senses report.
    /// `tissue` is the neural tissue of the body, kg per kg^¾ of its mass.
    pub fn think(&mut self, g: &BrainGene, tissue: f64, dt: f64, rng: &mut Rng) {
        let units = g.neurons.len() as f64 + SYNAPSE * g.synapses.len() as f64;
        let noise = (NOISE * units / tissue.max(1e-12)).sqrt();
        let mut input: [f32; MOST_NEURONS] = [0.0; MOST_NEURONS];
        for (s, learned) in g.synapses.iter().zip(&self.learned) {
            // Tastes reach the jaws straight from the mouth: see `accepts`.
            if s.to == Act::Eat as u16 && (FIRST_TASTE..SENSES).contains(&(s.from as usize)) {
                continue;
            }
            input[s.to as usize] += (s.weight + learned) * self.signal(s.from as usize);
        }
        for (i, n) in g.neurons.iter().enumerate() {
            let stays = (-dt / n.lag as f64).exp();
            let to = (n.bias + input[i]) as f64;
            let v = self.neurons[i] as f64;
            let jitter = noise * (1.0 - stays * stays).sqrt() * rng.normal();
            self.neurons[i] = (to + (v - to) * stays + jitter) as f32;
        }
    }

    /// What a sense reports, or how active a neuron is.
    fn signal(&self, from: usize) -> f32 {
        if from < SENSES {
            self.senses[from]
        } else {
            self.neurons[from - SENSES].tanh()
        }
    }

    /// Lets synapses learn for `dt` seconds. The body reports how well it was
    /// `fed`, 1 being a feast, and by how much it got `sicker`, 1 being from well
    /// to very sick. It is the change that teaches: what was eaten before it got
    /// worse is to blame, and what was eaten before it got better gets the
    /// credit. `ate` tells how busily it ate, 0–1: a mouth that finds nothing
    /// learns nothing.
    pub fn learn(&mut self, g: &BrainGene, ate: f64, fed: f64, sicker: f64, dt: f64) {
        if g.synapses.iter().all(|s| s.learning == 0.0) {
            return;
        }
        let fades = (-dt / g.trace.max(1.0) as f64).exp() as f32;
        let forgets = (-dt / FORGETS).exp() as f32;
        let nourished = g.pleasure as f64 * fed * dt / FEASTS;
        let signal = LESSON * (nourished - g.pain as f64 * sicker) as f32;
        for (k, s) in g.synapses.iter().enumerate() {
            if s.learning == 0.0 {
                continue;
            }
            let from = s.from as usize;
            let after = if s.to as usize == Act::Eat.index() {
                ate as f32
            } else {
                self.neurons[s.to as usize].tanh()
            };
            let before = match from.wrapping_sub(FIRST_TASTE) {
                taste if taste < TASTES => self.taste[taste],
                _ => self.signal(from),
            };
            self.traces[k] = before * after + (self.traces[k] - before * after) * fades;
            // A synapse near its strongest has little left to learn.
            let l = self.learned[k] / LEARNS_UP_TO;
            let step = s.learning * signal * self.traces[k];
            let grown = (l.clamp(-0.999, 0.999).atanh() + step / LEARNS_UP_TO).tanh();
            self.learned[k] = grown * LEARNS_UP_TO * forgets;
        }
    }

    pub fn hash_words(&self, write: &mut dyn FnMut(u64)) {
        for v in self
            .neurons
            .iter()
            .chain(&self.learned)
            .chain(&self.traces)
            .chain(&self.taste)
        {
            write(v.to_bits() as u64);
        }
    }
}

impl BrainGene {
    pub fn is_empty(&self) -> bool {
        self.neurons.is_empty()
    }

    /// A brain with nothing but its motor neurons and a few random synapses, at
    /// least so many.
    pub fn random(rng: &mut Rng, synapses: usize) -> Self {
        let mut g = BrainGene {
            neurons: (0..ACTS)
                .map(|_| Neuron {
                    lag: lag(rng),
                    bias: 0.5 * rng.normal() as f32,
                })
                .collect(),
            synapses: Vec::new(),
            trace: 7_200.0,
            pleasure: 1.0,
            pain: 1.0,
        };
        while g.synapses.len() < synapses {
            if rng.chance(0.5) {
                g.grow_nerve(rng);
            } else {
                g.grow_synapse(rng);
            }
        }
        g
    }

    /// A mix of two brains. Inner neurons mean something only within their own
    /// network, so those of `self` stay, and what the other lends is direct
    /// links from senses to acts.
    pub fn crossed(&self, other: &BrainGene, rng: &mut Rng) -> Self {
        let mut g = self.clone();
        for s in other.synapses.iter().filter(|s| s.is_direct()) {
            if !rng.chance(0.5) {
                continue;
            }
            let ends = (s.from, s.to);
            if let Some(mine) = g.synapses.iter_mut().find(|t| (t.from, t.to) == ends) {
                *mine = *s;
            } else if g.synapses.len() < MOST_SYNAPSES {
                g.synapses.push(*s);
            }
        }
        for (mine, theirs) in g.neurons.iter_mut().zip(&other.neurons).take(ACTS) {
            if rng.chance(0.5) {
                *mine = *theirs;
            }
        }
        g
    }

    /// Changes some of its numbers, or (`structural`) its wiring.
    pub fn mutate(&mut self, rng: &mut Rng, structural: bool) {
        if self.is_empty() {
            return;
        }
        if structural {
            match rng.below(6) {
                0 => self.grow_synapse(rng),
                1 | 2 => self.grow_nerve(rng),
                3 => self.grow_neuron(rng),
                4 if !self.synapses.is_empty() => {
                    let k = rng.below(self.synapses.len() as u64) as usize;
                    self.synapses.remove(k);
                }
                _ if self.neurons.len() > ACTS => {
                    let k = ACTS as u64 + rng.below((self.neurons.len() - ACTS) as u64);
                    self.lose_neuron(k as usize);
                }
                _ => {}
            }
            return;
        }
        let n = |rng: &mut Rng, sd: f64| (rng.normal() * sd) as f32;
        for _ in 0..1 + rng.below(3) {
            let synapses = self.synapses.len() as u64;
            match rng.below(10) {
                0..=5 if synapses > 0 => {
                    let k = rng.below(synapses) as usize;
                    let old = self.synapses[k];
                    let weight = old.weight + n(rng, 0.4 + 0.3 * old.weight.abs() as f64);
                    self.synapses[k].weight = weight;
                    // The two sides of a body develop alike.
                    let twin = Sense::mirrored(old.from).and_then(|from| {
                        let mut all = self.synapses.iter_mut();
                        all.find(|s| {
                            (s.from, s.to) == (from, old.to) && s.weight.abs() == old.weight.abs()
                        })
                    });
                    if let Some(twin) = twin {
                        twin.weight = if twin.weight == old.weight {
                            weight
                        } else {
                            -weight
                        };
                    }
                }
                6 if synapses > 0 => {
                    let s = &mut self.synapses[rng.below(synapses) as usize];
                    s.learning = if s.learning != 0.0 && rng.chance(0.2) {
                        0.0
                    } else {
                        s.learning + n(rng, 0.3)
                    };
                }
                7 => {
                    let k = rng.below(self.neurons.len() as u64) as usize;
                    let lag = &mut self.neurons[k].lag;
                    *lag = (*lag * n(rng, 0.5).exp()).clamp(LAGS[0], LAGS[1]);
                }
                8 => match rng.below(3) {
                    0 => self.trace = (self.trace * n(rng, 0.4).exp()).clamp(TRACES[0], TRACES[1]),
                    1 => self.pleasure += n(rng, 0.2),
                    _ => self.pain += n(rng, 0.2),
                },
                _ => {
                    let k = rng.below(self.neurons.len() as u64) as usize;
                    self.neurons[k].bias += n(rng, 0.2);
                }
            }
        }
    }

    fn grow_synapse(&mut self, rng: &mut Rng) {
        let from = rng.below((SENSES + self.neurons.len()) as u64) as u16;
        let to = self.reaches(from, rng);
        let weight = rng.normal() as f32;
        let learning = plasticity(rng);
        self.join(from, to, weight, learning);
    }

    /// A bundle of nerves from everything that one organ senses to one neuron.
    /// They are of one kind, so they all learn, or don't, by the same rule. The
    /// two sides of the body are mirror images: what makes it turn left on one
    /// side makes it turn right on the other.
    fn grow_nerve(&mut self, rng: &mut Rng) {
        let organ = ORGANS[rng.below(ORGANS.len() as u64) as usize].clone();
        let to = self.reaches(organ.start as u16, rng);
        let learning = plasticity(rng);
        let opposed = match to as usize {
            t if t == Act::Turn.index() => true,
            t if t < ACTS => false,
            _ => rng.chance(0.5),
        };
        let mut weight = 0.0;
        for from in organ.map(|s| s as u16) {
            weight = match Sense::mirrored(from) {
                Some(left) if left < from => {
                    if opposed {
                        -weight
                    } else {
                        weight
                    }
                }
                _ => 0.5 * rng.normal() as f32,
            };
            self.join(from, to, weight, learning);
        }
    }

    /// The neuron that a new nerve from `from` grows to: any, but every other
    /// nerve of the tongue and palate ends at the jaws beside them.
    fn reaches(&self, from: u16, rng: &mut Rng) -> u16 {
        if (FIRST_TASTE..SENSES).contains(&(from as usize)) && rng.chance(0.5) {
            Act::Eat as u16
        } else {
            rng.below(self.neurons.len() as u64) as u16
        }
    }

    /// Adds a synapse, or strengthens the one that is there.
    fn join(&mut self, from: u16, to: u16, weight: f32, learning: f32) {
        if self.synapses.len() >= MOST_SYNAPSES {
            return;
        }
        match self
            .synapses
            .iter_mut()
            .find(|s| (s.from, s.to) == (from, to))
        {
            Some(s) => {
                s.weight += weight;
                s.learning += learning;
            }
            None => self.synapses.push(Synapse {
                from,
                to,
                weight,
                learning,
            }),
        }
    }

    /// A new neuron in the middle of a synapse, or beside the others.
    fn grow_neuron(&mut self, rng: &mut Rng) {
        if self.neurons.len() >= MOST_NEURONS || self.synapses.is_empty() {
            return;
        }
        let k = rng.below(self.synapses.len() as u64) as usize;
        let new = self.neurons.len() as u16;
        self.neurons.push(Neuron {
            lag: lag(rng),
            bias: 0.0,
        });
        let old = self.synapses[k];
        self.synapses[k] = Synapse {
            to: new,
            weight: 1.0,
            learning: 0.0,
            ..old
        };
        self.synapses.push(Synapse {
            from: SENSES as u16 + new,
            ..old
        });
    }

    fn lose_neuron(&mut self, k: usize) {
        self.neurons.remove(k);
        let node = (SENSES + k) as u16;
        self.synapses
            .retain(|s| s.from != node && s.to as usize != k);
        for s in &mut self.synapses {
            s.from -= (s.from > node) as u16;
            s.to -= (s.to as usize > k) as u16;
        }
    }

    /// How different two brains are (0 = identical).
    pub fn distance(&self, o: &BrainGene) -> f64 {
        let find = |g: &BrainGene, s: &Synapse| {
            g.synapses
                .iter()
                .find(|t| (t.from, t.to) == (s.from, s.to))
                .map(|t| (t.weight, t.learning))
        };
        let mut d = 0.0;
        for s in &self.synapses {
            let (w, l) = find(o, s).unwrap_or((0.0, 0.0));
            d += (s.weight - w).abs() + (s.learning - l).abs();
        }
        for s in &o.synapses {
            if find(self, s).is_none() {
                d += s.weight.abs() + s.learning.abs();
            }
        }
        for (a, b) in self.neurons.iter().zip(&o.neurons) {
            d += (a.bias - b.bias).abs() + 0.2 * (a.lag / b.lag).ln().abs();
        }
        d += self.neurons.len().abs_diff(o.neurons.len()) as f32;
        0.05 * d as f64
    }

    /// Its strongest links, as the names of what they join, with their weights.
    pub fn strongest(&self, most: usize) -> Vec<(String, String, f32)> {
        let mut links: Vec<&Synapse> = self.synapses.iter().collect();
        links.sort_by(|a, b| b.weight.abs().total_cmp(&a.weight.abs()));
        let named = |s: &&Synapse| {
            let to = SENSES + s.to as usize;
            (name(s.from as usize), name(to), s.weight)
        };
        links.iter().take(most).map(named).collect()
    }

    /// How many of its synapses learn.
    pub fn plastic(&self) -> usize {
        self.synapses.iter().filter(|s| s.learning != 0.0).count()
    }

    /// The brain in words, one neuron or synapse a line (see [`Self::read`]).
    pub fn write(&self) -> String {
        let mut out = String::new();
        let _ = writeln!(
            out,
            "brain trace {:.0} pleasure {:.3} pain {:.3}",
            self.trace, self.pleasure, self.pain
        );
        for (i, n) in self.neurons.iter().enumerate() {
            let _ = writeln!(
                out,
                "neuron {} lag {:.1} bias {:.3}",
                name(SENSES + i),
                n.lag,
                n.bias
            );
        }
        for s in &self.synapses {
            let _ = write!(
                out,
                "{} -> {} {:.3}",
                name(s.from as usize),
                name(SENSES + s.to as usize),
                s.weight
            );
            if s.learning != 0.0 {
                let _ = write!(out, " learns {:.3}", s.learning);
            }
            out.push('\n');
        }
        out
    }

    /// Reads what [`Self::write`] wrote. Lines that start with `#` are notes.
    pub fn read(text: &str) -> Result<Self, String> {
        let mut g = BrainGene::default();
        for line in text.lines() {
            let line = line.trim();
            let words: Vec<&str> = line.split_whitespace().collect();
            let number = |k: usize| -> Result<f32, String> {
                let word: &str = words.get(k).ok_or_else(|| format!("'{line}' is cut off"))?;
                word.parse().map_err(|_| format!("no number in '{line}'"))
            };
            match words.as_slice() {
                [] => {}
                [first, ..] if first.starts_with('#') => {}
                ["brain", ..] => {
                    (g.trace, g.pleasure, g.pain) = (number(2)?, number(4)?, number(6)?);
                }
                ["neuron", _, ..] => g.neurons.push(Neuron {
                    lag: number(3)?,
                    bias: number(5)?,
                }),
                [from, "->", to, _, rest @ ..] => {
                    let learning = if rest.is_empty() { 0.0 } else { number(5)? };
                    let to = node(to)?
                        .checked_sub(SENSES)
                        .ok_or_else(|| format!("'{line}' ends in a sense"))?;
                    g.synapses.push(Synapse {
                        from: node(from)? as u16,
                        to: to as u16,
                        weight: number(3)?,
                        learning,
                    });
                }
                _ => return Err(format!("can't read '{line}'")),
            }
        }
        let n = g.neurons.len();
        let wired = |s: &Synapse| (s.from as usize) < SENSES + n && (s.to as usize) < n;
        if (n > 0 && n < ACTS) || n > MOST_NEURONS || !g.synapses.iter().all(wired) {
            return Err("a synapse leads to a neuron that isn't there".into());
        }
        Ok(g)
    }
}

/// How a new synapse learns, if it does. Synapses are plastic by nature; about
/// half of them learn something of use to the network, or of harm.
fn plasticity(rng: &mut Rng) -> f32 {
    if rng.chance(PLASTIC) {
        rng.normal() as f32
    } else {
        0.0
    }
}

fn lag(rng: &mut Rng) -> f32 {
    (30.0 * rng.normal().exp() as f32).clamp(LAGS[0], LAGS[1])
}

/// Name of a sense or neuron, counted as in [`Synapse::from`].
pub fn name(node: usize) -> String {
    match node.checked_sub(SENSES) {
        None => Sense::ALL[node].label().into(),
        Some(k) if k < ACTS => Act::ALL[k].label().into(),
        Some(k) => format!("n{k}"),
    }
}

fn node(name: &str) -> Result<usize, String> {
    let sense = Sense::ALL.iter().position(|s| s.label() == name);
    let act = || Act::ALL.iter().position(|a| a.label() == name);
    let hidden = || name.strip_prefix('n')?.parse().ok();
    sense
        .or_else(|| act().map(|k| SENSES + k))
        .or_else(|| hidden().map(|k: usize| SENSES + k))
        .ok_or_else(|| format!("no sense or neuron is called '{name}'"))
}

#[cfg(test)]
mod tests {
    use super::*;

    const TISSUE: f64 = 0.01;

    fn wired(synapses: &[(Sense, Act, f32, f32)]) -> BrainGene {
        let mut g = BrainGene {
            neurons: vec![
                Neuron {
                    lag: 10.0,
                    bias: 0.0
                };
                ACTS
            ],
            trace: 3_600.0,
            pleasure: 1.0,
            pain: 1.0,
            ..BrainGene::default()
        };
        for &(from, to, weight, learning) in synapses {
            g.synapses.push(Synapse {
                from: from.index() as u16,
                to: to.index() as u16,
                weight,
                learning,
            });
        }
        g
    }

    #[test]
    fn neurons_follow_their_input_at_their_own_pace() {
        let mut g = wired(&[
            (Sense::Thirst, Act::Drink, 2.0, 0.0),
            (Sense::Thirst, Act::Eat, 2.0, 0.0),
        ]);
        g.neurons[Act::Eat.index()].lag = 1_000.0;
        // Many short steps and one long one come to the same.
        let after = |steps: usize| {
            let mut rng = Rng::from_seed(1);
            let mut m = Mind::new(&g);
            m.senses[Sense::Thirst.index()] = 1.0;
            for _ in 0..steps {
                m.think(&g, 1e9, 60.0 / steps as f64, &mut rng);
            }
            (m.wants(Act::Drink), m.wants(Act::Eat))
        };
        let (quick, slow) = after(60);
        assert!(
            quick > 0.95 && (0.05..0.2).contains(&slow),
            "{quick} {slow}"
        );
        let (q, s) = after(1);
        assert!((q - quick).abs() < 1e-3 && (s - slow).abs() < 1e-3);
    }

    #[test]
    fn big_networks_in_little_tissue_are_erratic() {
        let small = wired(&[(Sense::Light, Act::Thrust, 1.0, 0.0)]);
        let mut rng = Rng::from_seed(5);
        let mut big = small.clone();
        for _ in 0..40 {
            big.grow_neuron(&mut rng);
        }
        let shakes = |g: &BrainGene, tissue: f64| {
            let mut rng = Rng::from_seed(2);
            let mut m = Mind::new(g);
            let mut sum = 0.0;
            for _ in 0..2_000 {
                m.think(g, tissue, 30.0, &mut rng);
                sum += (m.neurons[Act::Plunge.index()] as f64).powi(2);
            }
            (sum / 2_000.0).sqrt()
        };
        assert!(shakes(&small, TISSUE) < 0.05);
        assert!(shakes(&big, TISSUE) > 2.0 * shakes(&small, TISSUE));
        assert!(shakes(&small, 0.01 * TISSUE) > 5.0 * shakes(&small, TISSUE));
    }

    #[test]
    fn a_taste_that_precedes_sickness_is_refused_later() {
        let g = wired(&[
            (Sense::ScentA, Act::Eat, 0.0, 1.0),
            (Sense::ScentB, Act::Eat, 0.0, 1.0),
        ]);
        let mut m = Mind::new(&g);
        let (a, b) = ([0.0, 0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 0.0, 1.0]);
        let fresh = m.accepts(&g, &a);
        for _ in 0..6 {
            // It eats one food in the morning and is sick two hours later, and
            // the other at night, when nothing comes of it.
            for minute in 0..24 * 60 {
                let hour = minute / 60;
                let ate = match hour {
                    0 => Some(a),
                    12 => Some(b),
                    _ => None,
                };
                m.taste = ate.unwrap_or_default();
                // It falls sick within an hour and is well again after eight.
                let sicker = match hour {
                    2 => 1.0 / 60.0,
                    4..12 => -1.0 / 480.0,
                    _ => 0.0,
                };
                m.learn(&g, ate.is_some() as u32 as f64, 0.0, sicker, 60.0);
            }
        }
        let (a, b) = (m.accepts(&g, &a), m.accepts(&g, &b));
        assert!(a < 0.6 * fresh, "{a} after, {fresh} before");
        assert!(b > 0.95 * fresh, "{b} after, {fresh} before");
    }

    #[test]
    fn brains_mutate_and_can_be_written_down() {
        let mut rng = Rng::from_seed(9);
        let mut g = BrainGene::random(&mut rng, 6);
        let first = g.clone();
        for i in 0..5_000 {
            g.mutate(&mut rng, i % 5 == 0);
            assert!(g.neurons.len() >= ACTS);
            for s in &g.synapses {
                assert!((s.from as usize) < SENSES + g.neurons.len());
                assert!((s.to as usize) < g.neurons.len());
            }
        }
        assert!(g.distance(&first) > 0.0 && g.distance(&g) == 0.0);
        let copy = BrainGene::read(&g.write()).unwrap();
        assert_eq!(copy.synapses.len(), g.synapses.len());
        assert!(copy.distance(&g) < 0.05, "{}", copy.distance(&g));
        assert!(BrainGene::read("thirst -> courage 1.0").is_err());
        assert!(BrainGene::read("thirst -> n9 1.0").is_err());
    }
}
