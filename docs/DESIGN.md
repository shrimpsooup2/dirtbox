# Dirtbox — Design Plan

A planet-scale life simulator. You build and change a world: its star, orbit,
size, atmosphere, terrain and disasters. Life starts as simple bacteria, gets a
kit of physical building blocks and a neural brain, pays real energy and matter
costs for everything it does, and evolves to fit the world you made.

> Status: **design v0.14**. Phases 0 (foundations), 1 (planet and climate,
> plus terraforming), 2 (chemistry and the microbial era), 3
> (multicellularity and producers), 4 (motile bodies and metabolism), G
> (geology and plate tectonics), W (water, in five stages, §4.10.1–§4.10.5) and
> 5 (brains, §8.5) are done.

---

## 1. Design principles

1. **Simulate constraints, not behaviours.** Nothing like `if predator_near: flee`
   or `if tired: build_nest` gets written. We write physics, chemistry, costs,
   sensors and generic actuators. Fleeing, herding, migration, trees, flight,
   burrows, nests and dams either *emerge* or don't happen.
2. **Conserve energy and matter.** Every joule and every gram of carbon, nitrogen,
   phosphorus and water is accounted for. Organisms are built out of the
   environment and go back to it when they die. A debug check verifies totals
   every N ticks; a leak is a bug.
3. **Effects run both ways.** The planet shapes life, and life shapes the planet:
   plants change albedo and CO₂, oxygen-making microbes change the atmosphere,
   decomposers change soil, burrowers move earth, dam builders move water.
4. **Use real units and real-ish equations.** SI units throughout, with constants
   from physics and biology. Where we simplify, the simplification keeps the
   right *trends*.
5. **Every number is a parameter.** Every tunable lives in a typed config with
   units and a comment, so the player and we can change it.
6. **Deterministic and inspectable.** The same seed and the same inputs give the
   same world. You can click anything and see why it is the way it is.
7. **Keep the sim core headless.** The simulation is a library with no rendering
   dependency. The viewer, the CLI batch runner and tests all drive the same
   core.
8. **Detail where you are looking; speed where nothing is happening.** Slow
   stretches such as the microbial era run at a coarse level of detail by
   default. The full-detail version of every stage still exists as an option.
9. **Fix causes, not symptoms.** When the simulation does something unrealistic,
   find the missing or wrong mechanism and model it more faithfully; don't add a
   cap, clamp or fudge factor that hides the result. Plants that grew in deserts
   needed to pay water for their carbon, not a rainfall cap; thin forests needed
   shade-acclimated leaves and economic allocation, not a foliage limit. Guards
   that only keep the numerics sound (never taking more of a pool than exists)
   are fine, and are labelled as such.

---

## 2. System overview

```
┌──────────────────────────────── Player / God tools ───────────────────────────────┐
│ planet params · terraform · climate overrides · disasters · seeding · time control │
└──────────────────────────────────────────┬─────────────────────────────────────────┘
                                           ▼
 Astronomy ──► Insolation ──► Climate (temp, wind, moisture, ice) ──► Hydrology (rain, rivers, soil water)
     │                              ▲   ▲                                    │
     │                     albedo,  │   │ CO₂/O₂/H₂O/CH₄                      ▼
     │                 transpiration│   │                      Geology, soil & world material (§9)
     ▼                              │   │                                    │  ▲ dig / carry / place
 Day/night, seasons, tides          │   └──── Biogeochemistry (C, N, P, O₂, water cycles) ◄──┤  │
                                    │                       ▲      │                          │  │
                         ┌──────────┴───────────────────────┴──────▼─────────────────────┐    │  │
                         │  MICROBIAL LAYER (strain fields per cell, §6)                  │    │  │
                         │        │ multicellularity                                      │    │  │
                         │        ▼                                                       │    │  │
                         │  ORGANISMS (§7): Genome ─► Development ─► Body ─► Metabolism   │◄───┘  │
                         │                 sensors ─► Brain (§8) ─► actuators ────────────┼───────┘
                         │  Reproduction ─► Mutation/Recombination ─► Speciation          │
                         └────────────────────────────────────────────────────────────────┘
```

---

## 3. The planet (player controlled)

### 3.1 Star(s)
| Parameter | Effect |
|---|---|
| Mass M★ | Luminosity (L ∝ M★^3.5 on the main sequence), radius, temperature, colour, orbital period |
| Brightness | Multiplier on luminosity (a young faint star, or a player's ice age) |
| Activity (flares) | Ultraviolet beyond the blackbody: needs more ozone before land life |
| Second star | A close pair the planet circles (two suns, eclipses) or a distant companion (a bright point that lights the night), with separation and eccentricity |

**As built.** Stars are main-sequence blackbodies (R ∝ M^0.8). Each star is
placed on its own Kepler orbit: a close pair about its barycentre, which the
planet orbits with both stars' mass; a distant companion about the primary,
which the planet orbits. Unstable systems are refused using the Holman &
Wiegert (1999) limits. Sunlight sums over the stars, each with its own
direction (and, for a close pair, eclipses of one disc by the other).

The light is followed as a **spectrum** in 50 nm bands from 300 to 1,100 nm
(plus ultraviolet and infrared totals), passed through Rayleigh scattering
(which grows with air pressure). It drives:
- **Photosynthesis.** Microbes and plants carry a *pigment* gene: the centre
  of two absorption peaks (Earth's chlorophylls: blue and red, so plants look
  green). Each band's light is shared only among organisms that absorb it, so
  an infrared-absorbing purple bacterium can live under red-absorbing algae.
  Oxygenic photosynthesis can't use light beyond ~750 nm (each photon must
  help split water); anoxygenic reaches ~1,100 nm. Redder photons are more
  per watt. Under a red dwarf, pigments evolve redder (tested), and leaf
  colour in the viewer is what the pigment reflects.
- **Ultraviolet** at the ground: the stars' 200–315 nm light plus activity,
  relative to Earth's, times the ozone shield. Hot or flaring stars need more
  oxygen before land life.
- **Climate.** Snow and ice are dark in the near infrared, so they reflect
  less of a red star's light; the sky scatters less red light back to space.
- **Animals (Phase 4+)** will see through eyes tuned to the same bands.

### 3.2 Orbit and rotation
| Parameter | Derived / effect |
|---|---|
| Semi-major axis a | Year length T = 2π√(a³/GM★); mean stellar flux S = L/4πr² |
| Eccentricity e | Distance varies over the year (Kepler's equation solved each step) |
| Axial tilt ε | Solar declination sin δ = sin ε · sin λ, which drives seasons |
| Rotation period | Day length, Coriolis strength, number of circulation cells |
| Tidal locking | Permanent day side, night side and terminator ring |
| Moons (optional) | Tides (intertidal zones), night light, tilt stability |

Insolation at each cell comes from the solar zenith angle:
`cos z = sin φ sin δ + cos φ cos δ cos h`. Day/night, polar day and night, and
seasons follow from geometry, not from a calendar.

### 3.3 Planet body
| Parameter | Derived / effect |
|---|---|
| Radius R, mean density ρ | Mass, surface gravity g = GM/R², escape velocity (warns if the atmosphere will bleed away) |
| Gravity g | Skeleton cost, locomotion cost, max tree height, flight threshold, erosion |
| Ocean fraction, sea level | Land/ocean split, heat capacity, moisture supply |
| Terrain generator | Noise and plate seeds, continents, mountains |
| Internal heat | Volcanism, CO₂ outgassing, hydrothermal vents (energy for early life), earthquakes |

### 3.4 Atmosphere
| Parameter | Effect |
|---|---|
| Surface pressure | Heat transport, drag, sound range, how easy flight is |
| CO₂ | Greenhouse forcing (logarithmic), photosynthesis |
| O₂ | Starts near zero on a "from scratch" world; rises only if life makes it. Caps aerobic metabolism and body size; makes fire possible |
| H₂O vapour | Greenhouse, clouds, rain; emergent |
| CH₄ | Greenhouse; methanogenic microbes can produce it |

The atmosphere is a set of global, well-mixed pools. Life and geology move gas
between those pools and the surface.

---

## 4. Climate and environment

The goal is a world that *behaves* right (seasons, deserts at ~30°, monsoons,
rain shadows, ice-albedo runaway) at a cost a desktop can run. It is not a
global circulation model.

### 4.1 Spatial grid
- A **geodesic hex grid** (subdivided icosahedron; level n gives 10n²+2 cells)
  for every environmental field. It has no pole singularities, cells have similar
  areas, and each has 6 neighbours (12 have 5). *(Implemented in Phase 0.)*
- Each cell holds: elevation, soil, water, ice, temperature, humidity, wind,
  light by canopy layer, nutrients, detritus, microbial strains, producer
  cohorts, scent/sound fields.
- Physics (gravity, Coriolis, heat transport) uses the planet's real radius. The
  living surface is a scale model of it (§12.4).

### 4.2 Energy balance (per cell)
```
C · dT/dt = S_in·(1 − α) − ε_eff·σ·T⁴ + transport + latent_heat + biology_heat
```
- **C** is heat capacity; ocean is much larger than land, which gives maritime
  vs. continental climates.
- **α** is albedo from ocean, soil, vegetation, snow/ice and clouds.
- **ε_eff** is effective emissivity, lowered by greenhouse optical depth
  τ(CO₂, H₂O, CH₄, pressure).
- **Transport** is diffusion plus advection along the wind.

Ice-albedo, water-vapour and vegetation-albedo feedbacks all fall out of this.

### 4.3 Wind and circulation
Circulation bands are derived from the rotation rate and the temperature
gradient. A pressure-gradient term adds breezes and monsoons. Storm systems are
spawned stochastically where heat and moisture allow.

### 4.4 Hydrology
- Evaporation uses Clausius–Clapeyron, and wind advects the moisture.
- Rain falls when air is saturated, with orographic lift over mountains.
- Runoff routes downhill into rivers, lakes and basins. Soil water uses a bucket
  model and feeds groundwater.
- Snowpack, glaciers and seasonal floods are included. Salinity is optional.
- Water can be **blocked by placed material** (§9), so dams can work.
- The full plan for lakes, rivers, groundwater, wetlands, ice, salt and how
  life copes with water is §4.10.

### 4.5 Geology and soil
- Moving plates, rock, volcanoes, erosion and sediment are §4.9, together with
  the player's terraforming. A quick random landscape is still available.
- Soil per cell: depth, texture, mineral N/P, organic matter, hardness (how
  costly it is to dig).
- The carbon–silicate cycle (outgassing against weathering) acts as a long-term
  thermostat.
- Hydrothermal vents supply chemical energy (H₂, H₂S, Fe²⁺) for early life.

### 4.6 Light and the canopy
Light reaching each vertical layer follows `I(z) = I₀ · exp(−k · LAI_above(z))`.
Water absorbs light with depth, which gives an ocean photic zone.

### 4.7 Fire
Lightning or lava ignites dry fuel. Fire needs O₂, so a planet without oxygen
cannot burn.

### 4.8 As built in Phase 1

- **Energy balance:** one temperature per cell (surface plus boundary layer).
  - Gray greenhouse: OLR = σT⁴/(1 + ¾τ). τ comes from CO₂, CH₄, water vapour
    (∝ W^0.35) and clouds, all pressure-broadened.
  - A steamy sky sheds at most ~282 W/m² (the Simpson–Nakajima limit), because
    vapour closes the infrared window and space sees only the top of the steam.
  - An implicit column solve in which temperature and evaporation are found
    together, so steps of an hour or a day are both stable. *(Corrected in G:
    evaporation used to lag a step, which could trap a warm Earth in a false
    120 °C state.)*
  - Condensation heat stays aloft for ~5 days before it warms the ground.
- **Transport:**
  - Eddy diffusion of heat and vapour, solved implicitly with preconditioned
    conjugate gradients.
  - Upwind advection by the wind.
  - Latent heat and thermal breezes smoothed over fixed physical lengths, so
    results don't depend on grid resolution.
  - Ocean heat diffusion between ocean cells.
- **Wind:** circulation cells whose width follows Held–Hou scaling (fast
  spinners get more bands), centred on the thermal equator. Tidally locked
  worlds get flow toward the point under the star.
- **Water:** evaporation by bulk formula, rain above a humidity threshold that
  rising air and upslope flow lower, and light background rain. Snow, sea ice
  with conduction, soil bucket, rivers and lakes by priority-flood drainage.
  Water is conserved exactly, including an ocean reservoir.
- **Calibration (Earth preset, bare land):**
  - About 287 K mean, 11% ice, 64% cloud, 0.31 albedo, 2.4 mm/day of rain.
  - Doubled CO₂ gives +3.9 K.
  - An Earth started 25 °C too warm cools back within a decade.
  - 1.1× today's sunlight gives ~27 °C and 1.15× ~34 °C (bare noise terrain).
    A runaway greenhouse begins near 1.2×; 3D models put it at 1.10–1.21×.
    Past that point a few land cells overheat long before the rest.
- **Speed (4 cores):**
  - 10k-cell grid: ~9 ms per hourly step, ~19 ms per daily-mean step.
  - New worlds settle on a coarse grid first, then map onto the full grid.
  - The viewer switches to daily-mean steps at high speeds.
- **Terraforming:**
  - Brushes and sea level edit the terrain.
  - Air temperature shifts by the lapse rate with height (new mountains are
    cold, without inventing heat).
  - Rivers re-route, and climate zones re-diagnose at once.

### 4.9 Geology and plate tectonics

The planet's surface should have a history: continents that drift, collide
and split; mountains that rise where plates meet and wear down over time;
ocean floor that is young at the ridges and old at the trenches; volcanoes,
island chains and earthquakes where the physics puts them. Geology then
drives everything above it: the carbon thermostat, nutrients, vents, sea
level, climate (through where the continents sit) and evolution (through
which populations are joined or split).

**State per cell (the lithosphere)**
- Plate id; crust type (oceanic or continental); crust thickness and density;
  age of oceanic crust; heat flow.
- Rock column: fractions of basalt, granite, sediment, carbonate and
  evaporite, which set weathering, soil and nutrient (P) supply.
- Elevation comes from **isostasy** (thick or light crust floats higher; cooling
  ocean crust sinks with age, depth ∝ √age), not from noise, plus dynamic
  topography over hot mantle.

**Plates and their motion**
- Each plate is a rigid cap rotating about an Euler pole. Speeds of 1–10 cm a
  year *emerge* from a force balance: slab pull (old, dense ocean crust
  sinking at trenches), ridge push and basal drag. Nothing scripts where
  continents go.
- Crust moves with its plate (semi-Lagrangian advection on the geodesic grid).
  Boundaries are classified by relative motion:
  - **Divergent:** new oceanic crust at mid-ocean ridges, with hydrothermal
    vents along them; continental rifts that open into new oceans.
  - **Convergent:** ocean under continent or ocean (trench, volcanic arc,
    uplift); continent against continent (crust thickens into high mountains
    and plateaus).
  - **Transform:** plates slide past; earthquakes, nothing made or destroyed.
- Plates break up and new boundaries nucleate where stress and heat build
  (supercontinents insulate the mantle, warm and rift), so a **supercontinent
  cycle** can emerge.
- **Tectonic regime from the planet:** mantle heat from size, age and
  radiogenic content sets the vigour. Small or old worlds fall into a
  *stagnant lid* (one plate, volcanism only, like Mars); water weakens the
  lithosphere and favours plates. The current "tectonic activity" knob
  becomes derived, with an override.

**Volcanism and hazards**
- Arc volcanoes at subduction zones; **hotspots** (fixed mantle plumes) that
  build age-ordered island chains as plates pass over; rare **large igneous
  provinces** (huge outgassing, climate shocks, mass extinctions: Phase 8
  disasters).
- Earthquakes and tsunamis at boundaries, sized by accumulated strain.

**Surface processes**
- **Erosion** by rivers (stream-power law, E = K·A^m·S^n along the drainage
  network), hillslope creep, glaciers and coasts; **sediment** carried down
  and deposited in basins, deltas and continental shelves; isostatic
  rebound as mountains lose weight.
- **Soil** forms from parent rock, climate, time and life (roots and microbes
  speed weathering); it sets texture, water capacity and nutrients for
  plants.
- **Weathering becomes spatial:** CO₂ drawdown and P release per cell from
  rock type, runoff, temperature and plants; **outgassing** is placed at
  ridges, arcs and hotspots. The global carbon–silicate thermostat then
  emerges from geography (uplift of a great mountain range cools the planet).
- **Sea level** from ocean volume minus ridge volume (fast spreading floods
  the continents) and ice volume.

**Time and generation**
- Plate speeds are real (cm a year) on the geologic clock. At default
  acceleration that is slow to watch, so tectonics is meant for a **deep-time
  mode** (much higher geologic acceleration, annual-mean climate, life in its
  fast representations) and for **world generation**: a few hundred million
  years of tectonics (with simple erosion, no climate) replace the noise
  terrain with realistic continents, mountain belts, ocean basins with an
  age–depth profile, ridges lined with vents and island arcs.
- Terraforming brushes stay as instant edits; tectonics and erosion slowly
  rework them.

**Coupling:** terrain → climate (already), ridges → vents → microbes,
weathering → P and CO₂, sea level → coastlines and shelves (where seaweeds
live), continents joining and splitting → dispersal, invasions and
speciation by separation (Phase 6).

**Player tools:** set mantle vigour, nudge or split plates, place a hotspot,
trigger a supervolcano or flood basalt.

**Exit checks:** ocean-floor age rises away from ridges and depth follows
√age; mountains form at convergent margins and erode after collision ends; a
hotspot leaves an age-ordered island chain; continents can assemble and rift;
uplift of a range raises weathering and draws down CO₂; small or dry worlds
fall into a stagnant lid; carbon and water stay conserved.

### 4.9.1 As built in Phase G

`crates/geology` holds the rock; `crates/sim/src/world/tectonics.rs` couples it
to the climate, the air and life.

- **Rock rides on its plate.** The crust is a set of parcels, one per cell of a
  plate's own rotating frame. A parcel keeps its rock column (granite, basalt,
  sediment, limestone, in kg/m²), its lithosphere thickness and its birthday.
  Plates turn as rigid caps, so moving never blurs the rock. World cells look
  up the parcel above them.
- **Height is isostasy:** the rock's buoyancy, less the weight of cold
  lithosphere, sea water and ice, plus trenches and the pull of deep slabs.
- **Plates move by a balance of torques:** slab pull, ridge push, suction
  toward trenches, basal drag, friction on faults, and the flow that sunken
  slabs drive in the lower mantle.
  - Nothing sets a speed. Modern Earths average 2–5 cm a year with 15–50
    plates.
  - Unbroken lithosphere is much stronger than a fault, and faults heal in
    ~150 Myr. A plate splits where its pulls exceed its strength, and old
    ocean floor beside a weak fault can buckle and start to sink.
  - Slabs hang in the upper mantle, then sink through the lower mantle for
    ~180 Myr and drag the plates above. Without that memory plates stall.
- **Regimes emerge.** Dry rock keeps its strength, small or old worlds have
  thick lids and little pull, and both lock into one plate.
- **Mantle heat** comes from size, age and radioactivity. It sets viscosity,
  ridge crust thickness and plume strength. Plates carry most of it out.
- **Volcanoes:** ridges, arcs over slabs ~100 km deep, plumes (tails make
  chains, heads make flood basalts). Hydrothermal vents follow the magma each
  cell receives, so their total does not depend on the grid.
- **Collisions** thicken and stack crust. Hot, thick lower crust flows
  sideways, which holds mountains near 4–6 km. Its dense roots drop off.
- **Erosion** by rivers (E = K·A^m·S^n with the simulated runoff), sediment
  laid down in basins, on shelves and in the sea.
- **Sea level** follows the volume of the basins, the water and the ice.
- **Carbon–silicate thermostat.** Weathering is per cell, from runoff,
  temperature, rock type and erosion. Volcanic CO₂ is counted per cell.
  Raising a mountain range speeds weathering and lowers CO₂. Fresh rock also
  sets the phosphorus supply of plants and coastal water.
- **New worlds** grow from scattered old continents through a history that
  lasts as long as the planet needs to forget its start (430 Myr for Earth,
  200 for the hot early Earth). Most of it runs on a coarser grid, and rivers
  carve the detail at the end. An Earth takes 15–20 s on 4 cores, an Early
  Earth about a minute.
- **Time.** Plates move on the geologic clock, with a separate 1–10,000×
  speed. **Time jumps** move the geology millions of years at once; the
  climate settles after every 10 Myr.
- **Tools:** nudge or split a plate, place a hotspot, flood basalt,
  supervolcano, brushes and sea level (the crust takes on the player's edits),
  and starting plates under a random landscape.

Typical modern Earth (6 seeds, 10k cells): erosion 44–57 m/Myr (Earth ~50),
highest cell 4–6 km, volcanism 0.4–1.6 and weathering 0.4–1.3 of today's,
both averaging 1.

**Exit checks**, all tested (`crates/geology/tests/phase_g_exit.rs`,
`crates/sim/tests/phase_g_world.rs`): ocean floor ages away from ridges and
deepens by ~200 m per √Myr (Earth ~350 near ridges, less when old); mountains
stand at convergent margins and wear down when plates stop; hotspots leave
chains in order of age; continents gather and rift; a new range draws down
CO₂; small and dry worlds lock; rock, carbon and water are conserved; runs
replay exactly.

**Known limits**
- Grids below ~5,000 cells resolve plate edges poorly, so their plates are
  sluggish and sometimes lock.
- Two continents that collide weld by whole cells, so crust can jump by one.
- Left out: evaporite rock as part of the crust (W1 only counts its salt),
  hillslope creep and glacial erosion, soil texture, quake and tsunami damage
  (Phase 8).
- Living things stay on their world cell while the continent under them
  drifts. At real speeds that takes a very long time to matter; Phase 6 needs
  life to ride along.

### 4.10 Water: where it is, what shapes it, how life lives with it (plan; W1 to W5 built)

Water decides where life can be more often than anything else. The aim:
- every store of water is real and conserved;
- lakes, rivers, wetlands, ice and springs appear where geography and climate
  put them, never painted on;
- plants and animals pay real costs to get water, keep it, and live in it.

**What Phase 1 built, and what this replaces.** Water was conserved exactly
across air, snow, sea ice, soil and one ocean reservoir. W1 (§4.10.1) removed
its shortcuts (principle 9), except that animals still have no body water:
- Each cell's soil holds 150 kg/m² of water, whatever its soil.
- Snow beyond 20 m of water equivalent "flows away as glacier ice" at once.
- Runoff reaches the sea within a day, so there is no river storage, no
  travel time and no flood.
- A lake is a whole cell. It has no volume of its own: it evaporates from the
  global ocean and rains back into it.
- There is no groundwater, no wetland, no permafrost and no salt.
- Animals treat lakes as land and have no body water.

#### Where water is

Every reservoir below is a conserved pool. Earth's shares, for calibration
(Shiklomanov 1993):

| Reservoir | Earth | State per cell | Today |
|---|---|---|---|
| Ocean | 96.5% (1.34·10⁹ km³), residence ~3,000 years | Depth from terrain; salinity per sea basin | One global reservoir; no salt |
| Ice sheets and glaciers | 1.7%, residence 10²–10⁵ years | Ice thickness; flows downhill; calves at the coast | Snow over 20 m runs off at once |
| Groundwater | 1.7% (about half of it saline), residence 10²–10⁴ years | Aquifer storage and water-table depth; slow lateral flow | None |
| Ground ice (permafrost) | 0.02% | Frozen share of the soil and the depth of the summer thaw | None |
| Lakes | 0.013% (half of it saline) | Volume, so level and area; salinity; temperature; ice | Whole cell, yes or no |
| Soil water | 0.001% | Two layers, topsoil and subsoil; capacity from depth and texture | One 150 kg/m² bucket |
| Atmosphere | 0.001%, residence ~9 days | Vapour column | Built |
| Wetlands | 0.001% | Saturated share of the cell | None |
| Rivers | 0.0002%, residence weeks | Channel storage and discharge | Discharge only |
| Living things | 0.0001% | Body water of every organism | None |
| Crust and space | — | Water carried down at trenches and outgassed by volcanoes (§4.9); hydrogen lost to space from a moist upper atmosphere on hot worlds | None |

- A global ledger sums every row. A leak is a bug, as for carbon.
- Salt is conserved in the same way:
  - rivers carry dissolved salts from weathering (§4.9) to the sea or to
    closed basins;
  - evaporation leaves the salt behind, and freezing rejects it from sea
    ice;
  - evaporite rock (G) buries it.

#### Water inside a cell

Cells are ~200 km across, and most lakes, rivers and wetlands are far
smaller. So each land cell describes its water as shares of its area,
decided by its own relief. This is the TOPMODEL idea (Beven & Kirkby 1979).
- **Sub-cell relief.** Each cell keeps a distribution of heights and of the
  wetness index ln(upslope area / slope).
  - Before G, the distribution comes from the relief generated below the
    cell (§11.6).
  - After G, it also reflects the cell's geology: rift floors, glacial
    scour, karst.
- **Lakes** fill the cell's lowest ground. A lake's volume sets its level,
  and its level and the relief set its area, depth and shoreline.
- **Wetlands** are the share of the cell whose wetness index puts the water
  table at the surface, given the cell's mean water-table depth.
- **Rivers** have a length along the drainage network. Width follows
  discharge, about 7·Q^0.5 m (Moody & Troutman 2002), and depth and speed
  follow the same hydraulic geometry.
- **The energy balance and evaporation mix the cell's surfaces:** open
  water, wetland, ice, bare ground and canopy. A lake-dotted cell stays
  milder and moister than a dry one.
- **The zoom view (§11.6) draws these shares** where the generated relief
  puts them. It never draws more or less water than the cell holds.

#### What makes each kind of water

Nothing below is placed by hand. Each feature is the result of a rule run on
the terrain, the climate and (later) the geology.

| Feature | Forms where | What decides it |
|---|---|---|
| Fresh lake | Closed hollows in wet climates | Inflow beats evaporation, so the lake fills to its spill point and overflows downstream |
| Salt lake, salt flat | Closed basins in dry climates: rain shadows, continental interiors | Evaporation balances inflow below the spill point. Salt carried in stays and concentrates; when inflow fails the lake dries to a salt flat. About a fifth of Earth's land drains to no sea |
| Rift, crater, glacial and oxbow lakes | Rifts and volcanoes (G); ground scoured by glaciers; cut-off meanders | The hollow's origin sets depth and shape: few deep rift lakes, many small glacial ones |
| Lasting river | Wherever groundwater feeds the channel | Baseflow from the aquifer carries it through the dry season |
| Seasonal river, wadi | Dry and monsoon climates | Flows only after rain or snowmelt; between floods the bed lies dry |
| Floodplain | Gentle lower courses | Discharge above the channel's capacity (about the 1.5-year flood) spreads over the plain |
| Braided or meandering river | Steep, sediment-laden, bare banks, or gentle, vegetated banks | Stream power, sediment supply (G) and banks held by roots. Before land plants, rivers were mostly braided (Davies & Gibling 2010): life shapes rivers |
| Waterfall, rapids, gorge | Steps in a river's long profile, hard rock, uplift | Slope along the drainage network; erosion (G) cuts them back |
| Bog, fen, marsh, swamp | Flat or hollow ground with the water table at the surface: floodplains, coasts, tundra over permafrost | The saturated share of the cell; the water's source (rain → bog, groundwater → fen, floods → marsh or swamp); what grows there |
| Spring, oasis | Where the water table meets the surface: the foot of slopes, faults, desert hollows over aquifers | Groundwater head above ground level. Deep aquifers keep water from wetter past climates (fossil water) |
| Estuary, delta, lagoon | River mouths and low coasts | River discharge and sediment against waves and tides |
| Tidal flats, salt marsh, mangroves | Gentle coasts with tides | Tidal range (moons and stars, below), shelf slope; mangroves need frost-free warmth |
| Fjord | Coasts that were under ice | Glaciers cut valleys below sea level; the sea floods them when the ice retreats |
| Glacier, ice sheet, ice shelf | Wherever snow outlasts summer year after year | Mass balance (snowfall against melt and sublimation). Ice flows downhill by Glen's law (shallow-ice flux ∝ H⁵·slope³) and calves where it meets the sea. Ice sheets lower sea level and press the crust down (§4.9) |
| Permafrost, thaw lakes | Mean ground temperature below 0 °C | A ground heat store with a summer-thawed active layer. Frozen ground blocks drainage, so tundra summers are wet; thawing makes thaw lakes. About a quarter of northern land |
| Sea ice | Built | Salt is rejected as the ice freezes |
| Hot spring, geyser | Groundwater meeting heat: volcanic regions, rifts, hotspots | Heat flow (G) under an aquifer. A habitat for heat-loving microbes, and a second cradle for life beside sea-floor vents |
| Fog desert | Cold coastal water under dry, sinking air | Condensation in the cool boundary layer. Fog and dew are counted as water reaching leaves, soil and bodies (in the Namib, they water both plants and beetles) |
| Karst: sinking rivers, caves, big springs | Limestone (G) | CO₂-rich water dissolves the rock and rivers go underground. The caves are shelter (Phase 7) |

**Tides** need something to pull them. Moons join the planet editor (§3).
- *Tidal range* comes from the moons and stars, and grows on wide, shallow
  shelves and in funnel-shaped bays.
- *Worlds without tides:* a planet tidally locked to its star with no moon
  has no tides.

**Other worlds**
- *Ocean worlds:* all water is sea. A very deep ocean grows high-pressure ice
  on its floor, which cuts the water off from rock chemistry.
- *Snowball worlds:* life holds on under thin tropical ice and at vents.
- *Tidally locked worlds:* water can freeze out on the night side, and
  glaciers flow back toward the terminator (Leconte et al. 2013).
- *Hot worlds* past the moist-greenhouse limit lose their oceans to space.

#### Water as a place to live

Each water body has the properties that matter to life:
- **Salinity:**
  - fresh, below 0.5‰;
  - brackish;
  - sea, ~35‰;
  - hypersaline, above 50‰ (the Dead Sea is 340‰).
- **Temperature, with water's density maximum at 4 °C:**
  - lakes freeze from the top;
  - their deep water stays near 4 °C under the ice;
  - stratified lakes turn over in spring and autumn.
- **Dissolved O₂.** Solubility falls with warmth and salt (14.6 mg/L at
  0 °C, 7.6 at 30 °C, fresh). A stratified lake's bottom can run out of
  O₂, and waterlogged soil does within days.
- **Light with depth.** Turbidity from sediment and plankton sets how deep
  light reaches.
- **Nutrients, pH, flow speed, depth and ice cover.** Bogs are acid and
  soda lakes alkaline.

Lakes, rivers and wetlands get their own dissolved pools and strain fields,
not the ocean's. Then:
- methanogens thrive in anoxic wetland soils, which makes wetlands a methane
  source;
- peat builds up where waterlogging stalls decay (Earth's peatlands hold
  ~600 Gt C on ~3% of land);
- salt-loving strains colour salt lakes;
- mats build stromatolites in hypersaline lagoons.

A salinity-tolerance gene joins the strain genome.

#### How plants live with water

Already built (§7.6.1):
- carbon costs water (A/E);
- roots buffer the soil's drying;
- drought kills leaves kept through dry months;
- deciduous plants shed leaves in bad months;
- leaves pump soil water into the air.

New, all as genes with costs:
- **Rooting depth.** Roots reach the subsoil and groundwater, at a carbon
  cost.
  - Shallow grasses and deep-rooted trees can split the water by depth, as
    in Walter's two-layer model of savannas.
  - Phreatophytes line desert streams and oases.
- **Water storage (succulence).** Water stored in stems and leaves carries a
  plant through dry spells. It costs heavy tissue and slow growth.
- **Water-saving photosynthesis.** C4 spends energy to concentrate CO₂,
  which pays in hot, bright, low-CO₂ climates. CAM opens its pores only at
  night, which is very thrifty with water but slow. Each wins only in its
  own climate.
- **The hydraulic height limit.** Lifting water costs 0.01 MPa per metre
  against gravity, plus friction, and too much tension breaks the water
  column (embolism).
  - Height then depends on water and gravity as well as wood cost.
  - The tallest forests should arise in wet, mild, foggy climates; Earth's
    limit is ~120 m (Koch et al. 2004).
- **Waterlogging tolerance.** Flooded soil has no oxygen for roots. Air
  channels (aerenchyma) cost carbon and let roots breathe, so reeds,
  swamp trees and mangroves can evolve. Plants without them drown.
- **Salt tolerance.** Salty soil and water pull water out of roots.
  Halophytes pay to exclude or store salt, which lets them live on salt
  marshes, mangrove coasts and salt-lake shores.
- **Aquatic forms by depth.** The `land` gene gains depth zones:
  - emergent (reeds) in the shallows;
  - floating-leaved and free-floating;
  - submerged, limited by light at depth.
- **Frozen soil and snow.**
  - Frozen ground is a drought: evergreen leaves lose water that roots
    can't replace.
  - Snow insulates whatever is low enough to be buried.
- **Fog and dew.** Canopies catch fog in proportion to their leaf area.
- **Seeds by water.** Floating seeds travel down the drainage network and
  along coasts, not only to neighbouring cells.
- **Effects back on water.**
  - Roots raise infiltration and recharge and cut runoff.
  - Bank vegetation turns braided rivers into meandering ones.
  - Bogs store carbon.
  - Forests recycle rain inland.

#### How animals live with water

Lean tissue is ~70% water. Today that water is hidden inside the wet lean
mass; each animal gets it as a separate, varying **body-water pool** with an
exact ledger.

**Water in:**
- *Drinking* where the animal stands at water. *Thirst* is a sense and
  *drink* an act of its brain (§8.5); a body without a brain drinks whenever
  it lacks water.
- *Water in food:* leaves ~75%, prey ~70%, litter much less.
- *Metabolic water* from burning food: 1.07 g per g of fat, 0.56 per g of
  carbohydrate, 0.40 per g of protein. A kangaroo rat lives on this and its
  food alone.

**Water out:**
- *Through the skin.* An integument gene sets permeability: frog skin
  leaks, while waxy cuticle and scales seal.
- *In breath.* Loss rises with metabolism and dry air; nasal heat exchangers
  claw some back.
- *In urine, to carry nitrogen away.* The form of the nitrogen waste is a
  gene with real costs:

  | Waste | Water per g N | Cost to make |
  |---|---|---|
  | Ammonia | ~500 mL | None |
  | Urea | ~50 mL | ATP |
  | Uric acid | ~10 mL | More ATP |

  A *kidney* part sets how concentrated urine can be, at an upkeep cost.
- *In faeces.* A longer gut dries them.
- *Evaporative cooling* by sweating and panting: 2.4 MJ of heat per kg of
  water. This fills the Phase 4 gap, so heat stress now costs water.
- *Into eggs and young.* A shelled egg keeps its water on land.

**Life in and around water:**
- **Dehydration** slows the body, then kills. Most mammals die after
  losing ~15–20% of their body mass as water; camels, many insects and frogs
  tolerate 25–50%. It becomes a new cause of death.
- **Small bodies dry fastest** (surface over volume). Snails and frogs need
  humid air, rain, shelter or dormancy; snails seal their shells and
  aestivate. Dormancy is the planned torpor actuator (§7.5).
- **Osmoregulation.** Body fluids have a concentration set by a gene.
  - Most sea invertebrates match seawater.
  - Vertebrate-like bodies run at about a third of it.
  - The cost is the salt gradient × skin and gill permeability: fresh water
    floods in and must be pumped out, and seawater draws water out and must
    be drunk while the salt is excreted.
  - So moving between sea and river is a real barrier that needs evolved
    gills, kidneys or salt glands. Salt lakes hold only a few specialists,
    such as brine shrimp.
- **Breathing.** Water holds ~1/30 the O₂ of air and is ~800× denser and
  ~55× more viscous.
  - A *gill* part takes O₂ from water and collapses in air.
  - Lungs or skin breathing take O₂ from air.
  - Aerobic power is capped by O₂ uptake, the planned aerobic ceiling (§7.5).
  - Warm, still, oxygen-poor water favours air breathers, which is where
    lungfish evolved.
- **Moving through and around water.**
  - Rivers flow, so swimming upstream costs extra, and drifting animals and
    larvae are carried down.
  - Deep or fast water stops walkers. Ice stops air-breathers surfacing and
    is a bridge for walkers.
  - Floods drown burrows and sweep away small bodies, and shallow water
    drags at legs.
- **Effects back on water.** Dung and urine fertilise water. Wallowing and
  trampling make pools. Filter feeders clear water so light reaches deeper.
  Dams wait for Phase 7.

None of the familiar behaviour is written in: animals gathering at water
holes in the dry season, migrations following the rains, frogs breeding in
temporary ponds, fish running upstream to spawn. With water costs plus
brains, these are what the emergence checks look for.

#### Water on the living surface

Animals live on a scaled-down copy of the planet (§12.4), where a living
cell is only tens of metres across.
- **Area shares carry over.** The sub-cell water map is scaled like
  everything else, so the share of habitat that is lake, wetland or river,
  and the shoreline per animal, match the real cell. The medium (land,
  shallow water, deep water) becomes a property of the animal's position,
  not of its cell.
- **Rivers would vanish at that scale.** A real 100 m river would shrink to
  a centimetre and stop being the barrier it is (rivers separate species).
  The proposal: a river keeps its **real width, depth and current as a
  crossing**. A walker that meets a river line must swim its real width, at
  the real cost and risk, unless the river is frozen or dry. Lakes keep
  their real depth for divers.

#### Player tools and views

- **Tools:** add or remove water, which extends the sea-level slider; dam or
  drain a basin; salt or freshen a sea; melt or grow ice caps; set tides
  through moons.
- **Disasters (Phase 8):** floods, droughts, glacial-lake outbursts.
- **Overlays:** surface water and wetlands, groundwater depth, salinity,
  glaciers and permafrost, oxygen deep in lakes, methane, peat, flood
  frequency.
- **The inspector** shows each cell's water budget: where its water comes
  from and where it goes.

#### Stages and exit checks

Order:
- W1 and W2 build on G's relief, rock types and erosion (aquifers, karst,
  deltas), so they follow G. A first pass can start on today's terrain.
- W4 comes before Phase 5 (brains), so thirst exists to be sensed.

| Stage | Builds | Exit checks |
|---|---|---|
| **W1 Water in the landscape** ✓ (climate) | Sub-cell relief; two-layer soil and groundwater with lateral flow and springs; river storage and travel time; lakes with volume, spill and salt; wetland shares; glaciers with flow and calving (replacing the snow cap); permafrost; salt budgets; mixed surfaces in the energy balance; moons and tides | Water and salt conserved exactly. In a dry rain-shadow basin a salt lake or salt flat forms, while a wet one overflows fresh. Flat wet lowlands and tundra are rich in wetland. Glaciers advance in cold, wet mountains and retreat when warmed. Only rivers fed by groundwater flow in the dry season. Earth's reservoirs come out in the right proportions |
| **W2 Water chemistry** ✓ (chemistry) | Lake, river and wetland pools and strains; salinity tolerance; O₂ solubility, stratification and anoxia | Wetlands emit methane and build peat; warm stratified lakes go anoxic at depth; salt-loving strains take over salt lakes |
| **W3 Plants and water** ✓ (organism) | Rooting depth with soil layers, succulence, C4 and CAM, the hydraulic height limit, waterlogging and salt tolerance, aquatic forms, frozen-soil drought, seeds carried by water | Trees and grass coexist in savannas by rooting depth; the tallest trees grow in wet, mild climates; reeds and mangroves evolve on wet coasts; halophytes ring salt lakes; succulents appear in seasonal deserts |
| **W4 Animals and water** ✓ (organism) | Body water and its ledger; food and metabolic water; drinking; skin, breath, urine and faeces losses; nitrogen-waste and kidney genes; gills; evaporative cooling; osmoregulation; dehydration death; dormancy | Water ledgers exact. A snail in dry air dries out unless dormant and lives in humid air. A desert-built body lives without drinking. A freshwater body in the sea pays heavily or dies without salt-handling parts. Heat stress costs water |
| **W5 Water on the living surface** ✓ (organism) | Position-based medium, river crossings at real width, thirst and drink | Animals cross rivers only by swimming them; with brains, water holes concentrate animals in dry seasons (*not seen yet: in a drought they walk to greener land instead, §8.5*) |

### 4.10.1 As built in stage W1

`crates/climate` holds the water: `land.rs` (soils to lakes), `ice.rs`,
`salt.rs` and `tides.rs`. Moons live in `crates/planet/src/moons.rs`.

- **Sub-cell ground.** A cell's heights spread evenly between its lowest and
  highest ground. That spread grows with the relief its erosion rate implies
  (Montgomery & Brandon 2002). Soil is thin where erosion is fast (Heimsath
  et al. 1997).
- **Soil** has a topsoil and a subsoil. New water passes through each in
  proportion to (wetness)², and what passes both recharges the groundwater.
- **Groundwater** drains to streams the more slowly the deeper its table lies
  (TOPMODEL), which feeds about half of all river flow. It also creeps between
  cells and comes up as springs. The wetland share follows the table's depth.
- **Rivers** run along the lowest ground of their cells. They store water and
  move it by Manning's law through channels whose width follows discharge, at
  about 1.5 m/s.
- **Lakes** fill the terrain's closed hollows. Volume sets level, level sets
  area, and water above the rim spills. New worlds start with each lake at the
  level where inflow and evaporation balance.
- **Snow** lies on three height bands per cell, so peaks keep it longest.
- **Glaciers** are snow that outlasts its summers. They cover the high bands
  first and reach down until melting balances snowfall. Ice flows between cells
  by Glen's law, calves into the sea, raises the ground and so cools itself.
  This replaced the 20 m snow cap.
- **Frost** goes down in winter and thaws from the top (Stefan's law), slowed
  by snow. Where it lasts through summer it is permafrost. Water can't drain
  through it, so wherever the thawed soil is full, bog forms.
- **Salt** comes from rock and sea spray. It leaves with the water, stays
  behind when lakes evaporate, crusts out above 260 g/kg and is slowly buried
  in lake mud.
  - Each separate sea has its own salt, with a surface that rain, rivers and
    melting freshen and evaporation and freezing make saltier.
  - Small seas trade water with the largest through straits too narrow for the
    map.
  - Salt slows evaporation from brine and lowers the freezing point.
  - A sea arm that is cut off keeps its water and becomes a salt lake.
- **Tides** come from moons and stars. They grow as the water shoals, swell on
  shelves near a quarter of their wavelength wide, crowd into bays, and are
  weak in small seas. Each coast cell has a spring range and a share of tidal
  flats. A moon too close or too far is lost, and raises no tide.
- **Two clocks.** Water runs in planet time. Ice and salt take thousands of
  years to respond, so they run on the geologic clock with the balance of the
  last year. The water that a growing ice sheet needs comes out of the sea.

The old land was too wet. The causes were in the air as well as in the soil:
- vapour crossed mountains as if they weren't there;
- storms stirred the calm tropics as hard as the mid-latitudes;
- one rain belt served every longitude, so there were no monsoons;
- heat from rain stayed where it fell.

Each was modelled better, and weathering was recalibrated on the drier land.

Modern Earths at 10k cells (six seeds unless noted), against the real one:

| | Dirtbox | Earth |
|---|---|---|
| Rain on land; runoff, mm a year | 550–700; 275–360 | ~800; ~300 |
| Sea; glaciers; groundwater, million km³ (three seeds, 5,800 cells) | 1,336; 17; 22 | 1,338; 24; 23 |
| Soil water; vapour, thousand km³ (same) | 18; 12 | 17; 13 |
| Rivers, thousand km³ (same) | 0.8 | 2.1 |
| Land under glaciers; permafrost | 7–13%; 12–36% | 10%; 11–17% |
| Wetland | 3–8% | ~6% |
| Lakes, share of land | 1–9% | ~2–3% |
| Sea surface salinity, g/kg | 32–36 | 32–37 |
| Spring tide on a typical coast, m | ~2 | ~2 |

**Exit checks**, all tested (`crates/sim/tests/phase_w1_exit.rs` and unit
tests beside the code): water and salt are conserved exactly, even as the sea
falls 1,500 m; a bowl in the subtropical desert holds a salt lake while one
under the equatorial rains overflows fresh; tundra and wet lowlands are the
richest in wetland; glaciers grow in the cold and vanish under 8 × CO₂; rivers
fed by groundwater keep ~60% of their mean flow at their lowest, others ~12%;
the reservoirs come out in Earth's proportions.

**Known limits**
- **Floodplains** are left out: rivers never leave their banks, so swamp
  forests have only marshes to grow in. Together with streams too small for the
  map, they are why rivers
  hold less than half of Earth's.
- Freezing lakes and soil give off no heat.
- **Inland seas are too big on some worlds.** Colliding plates cut off deep
  basins, so lake volume varies from Earth's to 50 times that. Their beds
  should fill with sediment faster.
- Permafrost reaches too far on worlds whose land lies near the poles, since
  those worlds run 2–4 K colder than Earth.
- Sea spray falls evenly with the rain, wherever it falls.
- Fog, karst, fjords, deltas and glacial erosion are still to come.
- Shelves of ice floating on the sea are not modelled: ice calves at the shore.

### 4.10.2 As built in stage W2

Lake physics are in `crates/climate/src/lakes.rs`. Habitats and their chemistry
are in `crates/chemistry` (`habitat.rs`, `biosphere.rs`, `metabolism.rs`), and
litter and peat in `crates/organism/src/dead.rs`.

**Inside a lake**
- **Heat.** The surface layer trades heat with the weather at about 25 W/m² per
  degree (Edinger et al. 1968), so thick layers warm and cool slowly.
- **Mixing is an energy budget** (Kraus & Turner 1967). The wind and sinking
  cold water supply energy. Carrying warmth down, lifting heavy water and
  turbulence dying away use it up.
- **What follows from that:** cool lakes part in summer and under ice, and turn
  over in spring and autumn. Tropical lakes mix once a year, in the cool
  season. Shallow ones are stirred to the bed.
- **Between the layers** water trades places as fast as the lake's inner waves
  can lift it across the step in density (Osborn 1980).
- **Ice** grows by Stefan's law once the surface has cooled to freezing.

**Five habitats per cell**
- Each cell holds a *ground* layer (sea surface or soil), *marsh water* over
  *marsh mud*, the *lake surface* and *lake depths*. Each has its own pools and
  strains.
- The climate sets their shares. When borders shift, water, mud and life move
  with them and nothing is lost.
- Rivers carry nutrients, organics and microbes downstream through the lakes to
  the sea. Soil holds on to phosphorus most and organics least. Closed lakes
  keep everything that reaches them.

**Life in it**
- **Salinity is a gene.** Strains do best near the salt they are made for, on a
  logarithmic scale, and brine slows everyone. River mouths offer every
  salinity in between.
- **Oxygen** dissolves by Weiss (1970), less in warm or salty water. Upkeep,
  hunting and decay all use it up.
- **Marshes have two storeys.** The water on top, 15 cm deep, has light and
  trades gas with the air. The mud below is dark, holds roots, dead leaves and
  most nutrients, and gets oxygen only as fast as it soaks in. What is
  dissolved passes between the two by diffusion, and worms and roots stir a few
  cells up and down. The finest pores shelter some 10⁹ cells in each cm³ from
  their hunters.
- **Rest.** Spore-formers slow down where drought, frost or oxygen makes life
  hard. Everything slows alike, eating as well as dying, up to a thousandfold
  (Price & Sowers 2004). So methane-makers outlast dry seasons and airy years,
  as they do in real soils, and wake when the mud loses its oxygen.
- **Bogs and marshes** hold litter that hardly rots. A little sinks and turns to
  peat, which rots hundreds of times slower (Clymo 1984) unless it dries out.
- **Air decides how life starts.** Without oxygen, base bacteria start at vents
  as before. Air with 1% of today's oxygen or more starts with fourteen kinds of
  modern microbes, from marine algae to marsh methane-makers.
- **Land animals** can graze only on microbes that grow on top of the ground in
  the light, not on those inside the soil.

Four flaws showed up on the way, each traced to its cause:
- Strains stopped adapting once a cell's eight places were full: every mutant
  was at once merged back into its parent. Mutants now live beside their parent
  until the next one comes. When near twins merge, which genome stays is drawn
  by their numbers, as in genetic drift.
- Lakes overturned at any cool spell, even 700 m deep in the tropics, because
  their surface took on the air's temperature at once.
- Hand-made maps got the relief of average mountains everywhere. Rivers now cut
  them by slope, as on noise worlds.
- Methane from marshes faded from about 400 to 70 Mt a year in ten planet years.
  Marshes were one well-mixed layer, where algae that also hunt ate the
  fermenters and methane-makers. Parting water from mud was not enough: oxygen
  killed off nearly every methane-maker before the first plants had fed the
  mud. Rest was the missing piece.

| | Dirtbox | Earth |
|---|---|---|
| Methane from wetlands, Mt a year | 45–60, steady over ten planet years | ~150 |
| Methane in the air, ppm | 0.6–0.8 | 0.7 before industry |
| Peat gathered, Gt C a plant year | 0.01–0.04 | ~0.05–0.1 |
| Surface layer of warm lakes in their warmest weeks, m | 8–15 | 5–30 |
| Oxygen used below it in lakes under 100 m deep, g/m² a day | 0.2–1.0 | 0.1–1 |

**Exit checks**, all tested (`crates/sim/tests/phase_w2_exit.rs` and unit tests
beside the code):
- Wetlands give off nearly all methane, at about Earth's rate, and build peat.
- Tropical lakes under 100 m deep keep over 4 mg/L of oxygen at depth while
  they are poor. Fertilised to the phosphorus of today's Lake Victoria, they
  fall to zero while parted.
- In a desert basin, strains made for brine lead a lake of 260 g/kg, while
  freshwater strains hold the lake under the equatorial rains.
- Carbon, nitrogen and phosphorus are conserved, and runs replay bit for bit.

**Known limits**
- **One flexible kind of microbe is too common.** Cells that photosynthesise,
  respire and hunt make up two thirds to over 90% of microbial life on modern
  worlds. Making pathways share the cell strictly only took it from 88% to 84%
  on one world, and no new pathway evolved there in the 40 years that the
  Phase 2 check allows, so the cause lies elsewhere.
- Marshes give off about 3% of what their plants grow as methane, as real ones
  do (Whiting & Chanton 1993). But their plants grow too little, so the total is
  a third of Earth's.
- Nothing eats methane, and none forms from acetate. The two roughly cancel.
- There is no pH and no denitrification.
- Phosphorus never leaves the deep sea, so it creeps up by ~0.03% a year.
- A lake's depths are one well-stirred layer, and its salt never forms layers.
  So very deep tropical lakes mix once a year and keep some oxygen, where Lake
  Tanganyika's depths have none. They also use oxygen up several times faster
  than smaller lakes do.
- Litter didn't fall into lakes, and plants didn't live by whether their roots
  stand in a marsh. Stage W3 added both.

### 4.10.3 As built in stage W3

The code is in `crates/organism`: `water.rs` (tension, pores and ways of
photosynthesis), `places.rs` (where in a cell plants stand) and `growth.rs` (the
plant year). `land.rs` in `crates/climate` holds the root layers. All of the new
traits are genes with costs, and none of them names a biome.

**Where plants stand**
- A cell's plants live in one of four places: *open ground*, *marshes*, *shores*
  (tidal flats and the rims of salt lakes) and *lake shallows*. Each has its own
  light, nutrients and salt. When water rises or falls, plants, litter and carbon
  move with it.
- Litter that falls into lakes rots there and feeds the mud.

**One pull for all water**
- Leaves lift water by pulling on it. Dry soil, salt, height and friction add up
  to one tension in MPa, and each plant has one that breaks its water columns
  (Koch et al. 2004; Bartlett et al. 2012). Drought, salt and height are then
  one problem, and tougher vessels answer all three at the price of dense wood.
- Trees reach their limit a little above 100 m on Earth, less on heavy worlds
  and dry ground. Nothing else caps height.

**Roots by layer**
- Roots thin out with depth (Jackson et al. 1996). Those in the topsoil catch
  every shower and most nutrients. Deep ones reach the subsoil and the water
  table, but need long roots that take up nothing themselves.
- Cohorts share each layer's yearly inflow by the roots they have there, and
  what one leaves over goes to the rest. The climate and the plants use the same
  numbers, so plants never drink water that isn't there.

**Pores**
- Photosynthesis runs the common way (C3), concentrates CO₂ (C4), or takes it in
  at night (CAM), or a mix. C4 pays in heat and thin CO₂ (Ehleringer et al. 1997),
  and CAM needs fleshy tissue to store its acid (Nobel 1991).
- Leaves that half close their pores lose half their water but only a third of
  their carbon, because CO₂ inside them falls and more flows in (Farquhar et al.
  1980). They also heat up in the sun, which takes some of that gain back.
- Stored water carries plants through dry months. It costs tissue to hold it,
  sugar to keep that alive, wood to carry it, and softer cells that can't pull
  hard.

**Wet and salty ground**
- Soaked ground has no air. Roots without air channels rot; channels take up
  room where the ground is dry.
- Plants can only grow where the salt is below what they bear. Roots that keep
  salt out let water and nutrients in more slowly.
- Floating seeds ride rivers and coasts to where the water leaves them.

**Eight older flaws came to light, each traced to its cause:**
- *Forests turned to scrub overnight.* Merging averaged thousands of seedlings
  into the grown trees. The larger party now keeps its size.
- *Cacti and grass overran wet land.* Cheap leaves lasted over a year. Leaves
  built for one season now last half a year, so where it never ends they are
  replaced twice, and evergreens win (Chabot & Hicks 1982).
- *Whoever got tall first kept a cell.* The shade of a sward was spread evenly, so
  no seedling ever stood in a gap. Crowns now fill open sky before they grow
  under others (Strigul et al. 2008), and widen where there is room.
- *Young plants starved.* They spent all their sugar on leaves and kept none to
  replace them.
- *Shores stayed bare.* Salt was charged three times over.
- *Soils started with a third of the nitrogen* that roots can reach on Earth.
- *Monsoons failed at high speed.* Fast-forward ran one day of weather in every
  five, so land never warmed enough in summer to draw the rains in: one cell got
  2 mm a year instead of 970. The weather now runs every day at any speed. A run
  with life takes about a third longer.
- *Greening the land halved the CO₂.* The sea held no carbon that could make up
  for it. It does now (§5.1).

*These numbers come from modern Earth sown with every kind, after 200 plant years:*

| | Dirtbox | Earth |
|---|---|---|
| Carbon in land plants, Gt | 480 | ~450 |
| Land plants' growth, Gt C a plant year | 42 | ~56 |
| Leaves in warm forests, m² per m² | 5–6 | 5–6 |
| Tallest canopy, m | 35 | 30–50 in most tall forests, 115 at most |
| Rain at which trees take over from grass, mm | 300–450 | ~650 without fire (Sankaran et al. 2005) |
| CO₂ after the land has greened, ppm | 240 | 280 |

**Exit checks**, all tested (`crates/sim/tests/phase_w3_exit.rs` and unit tests
beside the code):
- Between desert and rainforest, trees and grass share cells, and the trees keep
  twice the share of their roots below the topsoil (66% against 33%). Only 6 of 47
  cells hold both in quantity: trees win where it is cool, and tropical grasses
  where it is hot with a long dry season.
- The tallest twentieth of the land stands 25 m high on 2,100 mm of rain at
  21 °C, where all land gets 800 mm.
- Sown only with grasses and a broadleaf tree that lack every water gene, a world
  evolves its own marsh and shore plants within 700 plant years at ten times the
  usual mutation rate. Air channels reach 0.57 in marshes against 0.12 on open
  ground (on a scale to 1), and shore plants bear 12 g/kg of salt against 3.
- Salt-bearing plants ring three of the four inland salt lakes of 130–260 g/kg,
  on the part of the shore that they can bear.
- Fleshy plants hold 7% of the leaves where 100–300 mm of rain fall and none above
  900 mm. Land with less than 50 mm is bare.
- Carbon, nitrogen and phosphorus are conserved, and runs replay bit for bit.

**Known limits**
- **No fire or browsers of saplings.** On Earth they keep trees out of much
  savanna. Here water, light and cold do all the sorting, so forests start at
  less rain and savannas are narrower.
- **Trees of dry country are too leafy:** 3–4 m² per m² on 250–300 mm of rain,
  where real woodland has about 1. More leaves behind narrower pores save water,
  and what those leaves cost is probably set too low.
- Fog, dew and rain caught on leaves are left out, so the tallest forests stand
  shorter than coastal redwoods.
- Rivers have no floodplains, so swamps are only as large as marshes.
- Floating and submerged lake plants are possible, but lakes on noise worlds are
  few and their shallows small, so almost nothing lives there yet.
- Rain comes as monthly means to plants. Short pulses that favour shallow roots
  in deserts are lost.
- A new world has no plants, so growing them takes CO₂ from the air: 280 ppm
  fall to about 240, though the sea gives most of it back (§5.1).

### 4.10.4 As built in stage W4

The code is in `crates/organism/src/animal`: `water.rs` (what a body can do with
water, salt and oxygen) and `individual.rs` (what happens to it step by step).

**Every body holds water and salt**
- Lean tissue is 73% water. Each animal has a pool of it in kg and one of salt in
  g, with a ledger that must balance: born with, drunk, in food, made by burning
  food and soaked in, against skin, breath, sweat, urine, dung and young.
- *Metabolic water* needs no constant of its own. Sugar, fat and protein each hold
  back a known mass of water, which comes free as they are burned and is taken up
  as they are built.
- *Thirst* is what the cells lack. They shrink when water leaves, and just as much
  when the fluid around them grows saltier, so drinking the sea dries a body out.

**Three new parts and five new genes**
- *Lungs* (with folds in the nose that cool the breath), *gills* (which can pump
  salt) and *kidneys* (which can concentrate urine, or carry salt glands). Skin has
  gained a gene for how tightly it is sealed.
- Genes set the salt of the body fluids, the form that waste nitrogen leaves in
  (ammonia, urea or uric acid, with the water and energy that each takes), how much
  water a body can lose and live, and when it shuts down.

**Physics sets the losses**
- Vapour leaves through still air, fur and skin in turn, driven by the difference
  between the body and the air. The same film of air carries heat, so wet skin
  cools to the wet-bulb temperature by itself, and sweat fails in hot air that is
  full of vapour. In saturated air a resting deer runs a fever from 33 °C and dies
  within hours at 38 °C, while it bears 45 °C in dry air with water to drink. For
  people the limit is put at 35 °C (Sherwood & Huber 2010). None is written in.
- Breath leaves warm and damp, as much of it as the oxygen that the body needs.
- Fresh water floods into salty bodies through skin and gills and has to be pumped
  out, and the sea draws water out of bodies that are less salty than it is.

**Oxygen caps power** (the aerobic ceiling planned in §7.5)
- Skin, lungs and gills each reach a certain power in today's air, and less when
  there is less oxygen. The cap holds for speed, growth and eating snow. What
  runs over it is fermented at a fifteenth of the yield, and an animal suffocates
  when its sugar is gone.
- Gills collapse in air, and lungs are no use under ice.

**Shutting down**
- A body that is short of water can stop: it burns 15% of its upkeep, neither moves
  nor eats, and seals itself in if it has a shell. A drink wakes it.

**Finding water**
- In the sea it drinks where it swims. On land, drops lie on everything on days of
  rain and after damp nights. In frost, warm bodies eat snow and pay the heat that
  melts it. Streams, marshes and lakes have had their own places since W5.

*Measured on single bodies in a chamber, on green leaves:*

| | Dirtbox | Real animals, roughly |
|---|---|---|
| Water lost by bare, moist skin at 25 °C and 30%, mg cm⁻² h⁻¹ | 28 | 10–60 (frogs) |
| The same through sealed scales | 0.12 | 0.05–0.3 (desert lizards) |
| Wet skin in air of 25 °C and 50% settles at, °C | 19 | 18 (wet bulb) |
| Water turned over by a deer in mild weather, % of its mass a day | 6 | 5–10 |
| Sweat of a resting deer at 38 °C, % of its mass a day | 6 | 3–8 |
| A deer without a drink in dry air of 38 °C lasts, days | 4 | 3–7 |
| Urine against body fluids: deer, desert rodent | 4×, 20× | 3–8×, 15–25× |
| A snail without a drink in dry air: awake, shut in | 5 days, months | days, months to years |

**Four older flaws came to light:**
- *Animals ate until their stores overflowed* and burned off the surplus, a third of
  a deer's food. Appetite now ends when what the gut holds will pay the upkeep
  until it is digested and fill the stores.
- *Fast growth was free*, and sped up the young but not the embryos, so a snail
  carried a clutch for five months. Embryos now keep pace, and the machinery costs
  upkeep: salmon with extra growth hormone grow 2.8 times as fast and burn half as
  much again at rest (Cook et al. 2000).
- *Upkeep* ran 18% above Kleiber's line for a deer.
- *Making urea was charged twice*, within the energy of protein and as waste.

**Exit checks**, all tested (`crates/sim/tests/phase_w4_exit.rs` and unit tests
beside the code):
- Every body's water balances to rounding, through births, in a living world.
- Snails that can't shut themselves in all dry out within 25 days in the five driest
  mild places and all live in the five wettest. Those that can live in both.
- A desert hare lives four months at 28 °C on dry leaves without a drink. An
  ordinary body of its size dries out.
- A filter feeder with a third of the sea's salt dries out in the sea within four
  days. A fish with salt pumps lives there and pays more than one in a river.
- Under a star a tenth brighter, deer in the hottest place (40 °C) sweat 2.2 kg a day
  against 0.2 on Earth (27 °C).
- On the Early Earth, deer and snails suffocate.
- Runs replay bit for bit.

**Known limits**
- What animals drink isn't taken from the climate's water, and what they lose isn't
  given back. It is under a ten-thousandth of the rain.
- **Bodies don't freeze**, and cold bodies have no lethal heat. Both need shelter
  to flee to: burrows, shade and litter (Phase 7).
- Too much salt kills only by the water it costs.
- Air has as much oxygen on mountains as at the sea.
- Animals see each day's mean temperature, so they miss the heat of noon.

### 4.10.5 As built in stage W5

Where an animal stands now decides whether it walks or swims, what there is to eat,
and whether it can drink (`crates/organism/src/animal/surface.rs`, `step.rs`).

**The lie of the land**
- Every spot of the living surface has a *rank*: the share of its cell that lies
  lower. Hills and hollows come from fixed noise, about half a cell radius wide.
- Water fills a cell from the bottom: lakes, then marshes, then shores, then dry
  ground, with glaciers on top. The shares are exactly those of the climate, so a
  lake that rises spreads uphill and one that dries up shrinks to its deepest spot.
- An animal eats the plants, litter and microbes of the place where it stands, and
  its dung and body fall there.

**Rivers**
- A river is a line on the map, from the middle of its cell over the edge to the
  next. It keeps its real width, depth and current: whoever crosses a river of
  700 m swims 700 m, even in a living cell that is no wider.
- Short legs or deep water make an animal swim; long legs in shallow water wade. The
  current carries it down the river's course meanwhile, and a lake or the sea ends
  the trip. An animal that swims too badly stays on its bank. It can jump what is
  narrower than four times its reach.
- River water has a temperature of its own and freezes by Stefan's law, as lakes
  do. A river 5 m deep takes weeks to freeze and is a bridge until spring.

**Ice** bears what is light enough (5 cm for a person). Animals that breathe air walk
on it, over lakes and the sea; those with gills stay below.

**Four flaws came to light** when otters crossed the first rivers:
- *Swimming had no drag*, so an otter swam at 20 m/s. Water now pulls at the skin
  with the square of the speed: an otter reaches about 2 m/s and a deer 1.5.
- *Warm bodies never cooled.* They burned all their sugar to stay at 37 °C. Now
  shivering makes up to five times the heat of rest (Eyolfson et al. 2001), and what
  it can't make up for cools the body, slowly for big ones. The heart stops at 25 °C,
  or colder in lineages that can shut down. A naked body of 60 kg lasts one to three
  hours in water at 5 °C.
- *Drowning took hours.* Blood and muscle hold oxygen for a few minutes. After that a
  body ferments, which is enough for a snail (10 hours) but not for a deer (5
  minutes).
- *Fat lay nine times too deep*: 5 kg of it does not wrap a deer in 3 cm.

**Exit checks** (`crates/sim/tests/phase_w5_exit.rs`), with every step of every
animal checked against the map:
- Snails by the five widest rivers of a world come to the bank and never get across,
  in 240,000 steps.
- Otters cross 69 times, and never without swimming.
- That thirst gathers animals at water was left for brains to show. It doesn't, so far:
  see the known limits of §8.5.

**Known limits**
- Rivers don't fork or meander within a cell, and floods don't leave their beds.
- Animals don't swim against a current or drift in lakes and the sea.
- Brooks too small for the map are still met by chance.

---

## 5. Biogeochemistry (matter cycles)

Tracked pools: **C, N, P, H₂O, O₂, plus abiotic organics and chemical reductants
(H₂, H₂S, Fe²⁺) for the early era.**

| Pool | Where it lives |
|---|---|
| Atmospheric CO₂, O₂, CH₄ | Global |
| Dissolved nutrients, organics, reductants | Ocean/lake cells |
| Soil mineral N, P | Per land cell |
| Detritus (fast and slow) | Per cell |
| Living biomass | Inside organisms, cohorts and strains, with known composition |
| Placed material | World material layer (§9) |

- **Abiotic organics** are produced slowly by lightning, UV and vents. They are
  the first food.
- **Oxygen** comes only from oxygenic photosynthesis. It is toxic to anaerobes
  and it oxidises reduced iron and methane. A Great Oxidation Event can happen,
  or never happen.

### 5.1 As built: carbon in the sea

`crates/chemistry/src/carbonate.rs`. The seas are one well-mixed pool of carbon
and of *alkalinity*, the charge of dissolved minerals that carbonate and borate
balance.

- **Chemistry.** How much CO₂ dissolves and how far it splits into bicarbonate and
  carbonate follow temperature and salt (Weiss 1974; Lueker et al. 2000; Dickson
  1990). The constants match the handbook at 25 °C.
- **Trading with the air.** Air and sea move toward balance over 300 years, on the
  geologic clock like other slow water. Ice shuts the sea in. A warmer sea gives
  off CO₂, about 4% more in the air per degree.
- **New worlds** start in balance with limestone, so seas under more CO₂ hold more
  carbon and are more acid: pH 8.2 today, 6.4–7.1 under a tenth of a bar. Where
  the player changes the air's CO₂, the sea level or the planet's size, the sea is
  set to match.
- **What it does.** Earth's sea comes out at 34,000 Gt C (38,000 in truth), with a
  Revelle factor of 10. When forests take 300 Gt C, the air settles near 260 ppm
  instead of 140. Volcanoes and weathering change the air as slowly as on Earth.
- **Known limits.** Limestone on the sea floor doesn't yet dissolve or settle to
  steady the sea's acidity over 10,000 years, except in jumps of geology. The
  whole sea has one temperature, that of its open surface.

---

## 6. Origin of life and the eras of life

The world starts **from scratch**: an empty planet seeded with base bacteria.
Each era has a **fast representation** (the default) and a **detailed
representation** (opt-in). Era changes are never scheduled; they happen when the
right traits evolve.

| Era | Fast representation (default) | Detailed option | Ends when |
|---|---|---|---|
| **0. Prebiotic chemistry** | Skipped; the world starts with base bacteria | Artificial chemistry in vent/pond cells: polymers, autocatalytic sets, compartments. Seeds the first strain when a self-replicator forms | A replicator exists |
| **1. Microbial** | **Strain fields** (§6.1) | **Microscope mode**: an individual-cell sample region you can open anywhere (§6.3) | A strain evolves stable adhesion and differentiation |
| **2. Multicellular** | Individual organisms and producer cohorts (§7) | — | (ongoing) |

### 6.1 Strain fields
Each grid cell holds up to K strains (default 8). A strain is a genotype with a
population (biomass and count). A strain genome has:
- **Metabolic modules.** It starts with one and can gain more by duplication and
  divergence. Each module is a real redox reaction with a real energy yield:

  | Module | Inputs → outputs | Notes |
  |---|---|---|
  | Fermentation | Organics → CO₂, acids | Low yield; base bacteria start here |
  | Chemosynthesis | H₂/H₂S/Fe²⁺ + CO₂ → biomass | Vent ecosystems |
  | Anoxygenic photosynthesis | Light + H₂S/Fe²⁺ + CO₂ → biomass | Needs reductants |
  | Oxygenic photosynthesis | Light + H₂O + CO₂ → biomass + **O₂** | Changes the planet |
  | Aerobic respiration | Organics + O₂ → CO₂ | About 15× the yield of fermentation; requires O₂ |
  | Methanogenesis | H₂ + CO₂ → CH₄ | Greenhouse warming |
  | Nitrogen fixation | N₂ → NH₃ | Costly; poisoned by O₂ unless protected |
  | Phagocytosis | Eats other strains | The first predators |

- **Traits:** cell size, temperature and pH optimum, O₂ tolerance, motility,
  dormancy (spores), adhesion, toxin production.
- **Endosymbiosis:** with low probability, a phagocyte keeps a prey strain's
  module. This gives complex cells: larger, with combined metabolisms.

Each step: growth from available energy and nutrients, then death, competition
for shared pools, diffusion and advection to neighbouring cells, and mutation
that spawns new strains. When there are more than K strains in a cell, the
smallest is merged into its nearest genetic relative.

This runs as cheap grid math at planet-day steps, so the microbial era can get
through thousands of microbial generations per wall-minute.

### 6.2 Multicellularity transition
A strain with high adhesion and a differentiation module (cells specialising
into types) that forms large colonies can **graduate**. Individual organisms are
then spawned from it, each with a minimal body genome derived from the strain:
photosynthetic tissue if it photosynthesises, a gut-like cavity if it eats,
plus a structural matrix. From then on the body genome evolves under the full
organism model (§7). Microbes don't go away: the strain layer stays as
decomposers, plankton, pathogens and gut symbionts.

### 6.3 Microscope mode (optional detail)
You can open a small region (e.g. 1 mm–1 cm across) at any time. Strains there
become individual cells with simple bodies (size, flagella, membrane), real
diffusion of chemicals, and simple chemotaxis rules encoded in their genes.
Results flow back into the strain field as rates. It is meant for watching and
experiments; it is not needed for the world to evolve.

### 6.4 Speed controls for early eras
- **Run until milestone:** fast-forward until something specific happens, for
  example the first oxygenic photosynthesis, O₂ above x%, the first predator
  strain, or the first multicellular organism.
- **Coarse step size** in eras with no individual organisms (planet-day steps,
  daily-mean climate).
- **Start-later presets** that begin from a saved microbial world, for players
  who want to skip straight to multicellular life.

### 6.5 As built in Phase 2

- **Pools per cell** (mol m⁻² of the 50 m mixed layer, or of soil on land):
  organics, H₂, reductants (Fe²⁺/H₂S, counted as the O₂ they would consume),
  dissolved O₂, fixed N and phosphate. CO₂, CH₄, O₂ and N₂ are the planet's
  atmosphere, converted between moles and bar with one mean molar mass so
  that moles are conserved exactly.
- **Strain fields:** 8 slots per cell holding (strain, biomass); every strain
  lives once in a registry with its genome, serial number, parent and birth
  time. When more strains arrive than fit, the rarest near twins merge and small
  newcomers die on arrival.
- Stage W2 (§4.10.2) gave marshes and lakes their own pools and strains, a
  salinity gene, and modern microbes for worlds whose air holds oxygen.
- **Metabolism:** each module is a reaction with a growth yield set by its
  energy (fermentation 0.1 mol C per mol organics, aerobic respiration 0.5,
  methanogenesis 0.015 per H₂, chemosynthesis 0.05–0.25 depending on O₂).
  Shared substrates are rationed when demand exceeds supply; phototrophs
  shade each other (Beer–Lambert, ~10 photons per CO₂ at best); growth is
  limited by N and P in the Redfield ratio, and N-fixers make their own N
  (poisoned by O₂). Carrying more pathways splits the cell's enzyme budget,
  so specialists beat generalists where one resource dominates.
- **Death:** a base rate, maintenance respiration, cold or heat outside the
  strain's comfort range, drought on land, O₂ poisoning (anaerobes), toxins
  from neighbours and predation. Dormancy (spores) slows a strain's
  pace of life in hard times, at a running cost. Dead cells become organics;
  their nutrients return to the water, with 15% sinking to the deep ocean.
- **Vents** add a hot gradient (up to 360 K) over half of a strong vent cell;
  base bacteria (fermenters, optimum 47 °C) live there and adapt outward.
- **Abiotic chemistry:** UV and lightning organics (shut off by an ozone
  layer once O₂ rises), vent H₂, reductants and nutrients, iron welling up
  from an anoxic deep ocean, weathering phosphate, lightning nitrogen;
  reductants burn O₂ within days; organics oxidise, decay and are buried; the
  deep ocean trades nutrients with the surface over a 300-year overturn; the
  sea surface trades O₂ with the air; CH₄ lives ~12 years in today's air and
  up to 5,000 without O₂; reducing volcanic gases consume O₂.
- **Dispersal:** ocean mixing (5×10⁴ m² s⁻¹) and slower spread over wet land,
  faster for motile strains, slower for sticky ones; dissolved pools mix in
  the ocean; rivers carry land nutrients and organics to the coast.
- **Evolution:** each strain-cell spawns point mutants (2×10⁻³ per geologic
  year) and structural mutants (5×10⁻⁵) scaled by the player's multipliers
  and by population size; phagocytes occasionally keep a module from their
  prey (endosymbiosis). Oxygenic photosynthesis can only arise in a strain
  that already has anoxygenic photosynthesis; engulfing needs a big cell.
- **Milestones:** a pathway counts as established once strains running it
  well (≥ 20% efficiency) hold ≥ 10⁹ mol C and 0.5% of all life; plus oxygen
  at 0.1% and 10% of today's level, complex cells, land colonised (10¹³ mol C)
  and extinction.
- **A typical Early Earth run** (2,562 cells, default rates): base bacteria
  spread from the vents within a few years, anoxygenic photosynthesis takes
  over the sunlit ocean around year 15, oxygenic photosynthesis follows
  around year 20, then aerobic respiration, nitrogen fixation, crusts on land
  and oxygen in the air in the 40s. None of it is scripted; other planets
  (and other seeds) take other paths, and some never oxygenate.
- **Speed:** the life step costs ~1–3 ms per planet day on 2,562 cells and a
  few ms on 10,242 (4 cores). Fast forward samples the climate one day in
  ten (decision 12), giving ~0.1–0.2 planet years per second on 10,242 cells
  in the viewer.

---

## 7. Organisms: the building blocks

### 7.1 One kind of life
There is a single organism model. "Plant", "animal" and "fungus" are just names
for combinations of parts.

**Representation:**
- **Motile organisms** are individual agents with brains (§8).
- **Sessile producers** are **cohorts**: a genotype × size class × count within
  one cell patch, following the approach of forest "gap models". That lets a
  meadow contain millions of plants at the cost of a few dozen records. A grazer
  eats from a cohort and lowers its count or biomass.
- Microbes stay as strain fields (§6.1).

### 7.2 Part catalog
Every part has a **mass**, a **material composition** (carbs, protein, fat,
fibre/cellulose, lignin, mineral, water), a **build cost**, a **maintenance
cost** and a **function**.

| Part | Function | Main trade-off |
|---|---|---|
| **Photosynthetic tissue** | Light → sugar | Loses water; edible |
| **Root** | Takes up water, N and P | Competes with neighbours |
| **Structural tissue** (wood, bone, chitin) | Supports mass and height; levers for muscles | Required mass scales with g |
| **Storage** (starch, fat) | Energy reserve | Carrying it costs locomotion energy |
| **Muscle** | Force and power | Expensive to maintain |
| **Locomotor appendage** (limb, fin, wing, cilia) | Moves the body through land, water or air | Efficiency differs by medium |
| **Digging appendage** (claw, snout, mandible) | Moves soil (§9) | Mass; a poor limb for running |
| **Grabber** (jaw grip, hand, tentacle) | Picks up and carries objects (§9) | Mass, neural inputs |
| **Secretion gland** (silk, wax, mucus, cement) | Turns body matter into a building material | Matter and energy cost |
| **Mouth / jaw** | Ingests food; gape limits prey size | — |
| **Gut** | Digests food; enzyme set and length set efficiency per food type | Mass |
| **Eye** | Vision | Needs light; adds neural inputs |
| **Chemoreceptor** | Smell and taste | Slow information |
| **Ear** | Sound | Only useful if things make noise |
| **Touch / pain receptors** | Contact and damage signals | Cheap; key to learning |
| **Thermoreceptor** | Ambient and body temperature | Cheap |
| **Neural tissue** | Hosts brain neurons | Very expensive per gram |
| **Integument** | Insulation, colour, pattern | Helps in the cold, hurts in the heat |
| **Armour / shell / bark** | Reduces damage | Heavy |
| **Spikes / thorns** | Damages attackers | Build cost |
| **Toxin gland** | Toxic tissue or venom | Ongoing cost; eaters can evolve detox (arms race) |
| **Signal emitter** | Sound, light or scent | Predators can sense it too |
| **Reproductive organ** | Gametes, eggs, seeds, spores, live young | Investment against numbers |
| **Fruit** | Sugar reward around seeds | Can buy animal dispersal |

Parts can be **duplicated** by mutation and then diverge. That is the main route
to new complexity.

### 7.3 Genome and development
- **Body genome:** a graph of part genes (type, parameters, attachment, symmetry,
  repeat count), in the spirit of Karl Sims' creatures and Framsticks.
- **Life-history genes:** adult size, growth rate, maturity threshold, offspring
  investment and count, reproduction mode, dormancy triggers, body temperature
  setpoint, DNA repair investment (sets mutation rate and ageing).
- **Development:** organisms are born small, and growth costs real energy and
  matter.
- **Ageing:** damage builds up and repair costs energy, so senescence can evolve.

### 7.4 Body physics
- Mass, volume and surface area (≈ k·M^(2/3)) are derived from the parts.
- **Heat:** `P_loss = h·A·(T_body − T_env)/insulation`, plus evaporative cooling.
  `T_env` includes shelter (§9).
- **Locomotion cost per metre** comes from mass, g, slope, medium and drag.
- **Flight** works only when lift can carry M·g within the available power.
- **Size limits:** the structural mass needed grows faster than body mass, and
  scales with g.

### 7.5 Metabolism and energy
Internal pools: gut contents (by component), blood sugar/ATP, glycogen, fat,
structural protein, water, body temperature, damage, toxin load.

**Food is the tissue of what was eaten.** Energy gained per gram depends on the
food's composition (carbs ≈17 kJ/g, protein ≈17, fat ≈37, fibre ≈0 without
cellulase) and the eater's digestion efficiency for each component.

```
E = Σ(part basal rate × mass) × Q10^((T_body − T_ref)/10)   // maintenance
  + locomotion work / muscle efficiency
  + work on the world (digging, carrying, secreting)         // §9
  + brain cost (§8.4)
  + thermoregulation + growth + repair + reproduction + active part costs
```
Aerobic power is capped by O₂. Above the cap, metabolism goes anaerobic and
fatigue builds. Sleep or torpor is an actuator. (The cap, fermentation and
shutting down in drought are built, §4.10.4.)

### 7.6 Producer cohorts
Light per canopy layer gives photosynthesis, limited by water, CO₂, temperature
and N. Allocation genes split new growth between leaves, wood, roots, storage,
defence and reproduction. Seeds disperse by wind, gravity, animals or water.

### 7.6.1 As built in Phase 3

- **Graduation.** Microbes gained a *specialised cells* gene. Sticky cells
  form mats that hold their place in the light; specialised cells shield
  nitrogen fixation from oxygen (heterocysts). A colony-forming oxygenic
  phototroph (stickiness and specialisation ≥ 0.4, oxygenic photosynthesis
  ≥ 0.2) at colony density becomes a multicellular producer: a mat or
  seaweed in the water, a crust on land. Its carbon leaves the strain field.
- **Cohorts.** Up to 10 per cell: one lineage at one size, with individuals
  per m², height, and carbon in leaves, wood, roots and storage. Lineages
  live in the same registry type as strains.
- **A plant year**, driven by the cell's monthly climate over the last planet
  year:
  - *Light:* foliage sits in crowns (crown area 1.5·h^1.5 m² per plant);
    each layer intercepts cover·(1 − e^(−k·LAI in crown)), tallest first.
    Leaves saturate at their own light, not the canopy top's.
  - *Photosynthesis:* light-use efficiency × temperature fit × soil water ×
    CO₂ (half speed at 300 µbar). On land it is co-limited by water: carbon
    gained per kg transpired is A/E = c_a(1 − c_i/c_a)/(1.6·D), so dry air
    and low CO₂ make water expensive. Transpiration is the climate's own
    evapotranspiration under the canopy.
  - *Respiration* acclimates: it is set relative to the plant's optimal
    temperature, and leaves respire in proportion to the light they get
    (shade leaves are cheap), as real canopies do.
  - *Allocation:* leaves first, down to the depth where the lowest leaf just
    pays for its upkeep and replacement (ln(gain/cost)/k below the crown
    base); roots keep the genome's root:leaf balance; the rest builds wood.
    Height follows wood per plant (4·g·h^3.5 mol C; ×0.1 in water), so tall
    plants cost more on heavy worlds. Full-grown plants fill gaps clonally.
  - *Nutrients:* new tissue needs N and P (C:N 25 leaves, 40 roots, 250 wood);
    roots share the soil pools; nitrogen-fixing partners cost 6 mol C per
    mol N; roots weather phosphorus out of rock.
  - *Losses:* turnover to litter (leaves resorb half their N), self-thinning
    when crowns overlap, starvation, frost (woody tissue below its hardiness),
    drought dieback of leaves kept through dry months, and UV on land before
    an ozone layer (exposure e^(−O₂/0.3% of today)).
  - *Seeds:* breeding starts at 30% of full height; seeds land in the cell or
    (a few kilometres' worth of a several-hundred-kilometre cell) next door,
    and establish by the light at the ground, big seeds tolerating shade.
    Newcomers need a free cohort slot.
  - *Mutation:* now and then a tenth of a breeding cohort becomes a new
    lineage, protected from merging for 40 plant years so selection, not
    bookkeeping, decides its fate.
  - *Litter* rots on the same clock, returning CO₂ and nutrients.
- **Coupling.** Plants draw CO₂ from the air and their leaf area darkens the
  land (albedo 0.14 under a closed canopy, snow masked) and lets roots
  transpire from deeper soil. On Earth, seeded forests pulled CO₂ from 280
  to ~258 ppm within decades.
- **Results.** Seeded on modern Earth, forests fill the humid zones (LAI
  3–5), grass and shrubs the margins, deserts and ice stay bare. From 0.3 m
  herbs, height ceilings evolved to ~11 m where canopies are dense and ~2.5 m
  where they are sparse (the Phase 3 exit test).
- **Changed by stage W3** (§4.10.3): places within a cell, roots by layer, pores,
  leaf life, crowns that fill gaps, and how cohorts merge. Forests now stand
  20–35 m tall, and a cell holds up to 10 cohorts on open ground and 6 in each
  other place.
- **Not yet:** on an Early Earth run of 200 planet years the microbes never
  evolved colonies on their own: the sunlit ocean is nutrient-limited, so a
  mat's light advantage buys little, and no predators evolved to make size
  or colonies pay. The god tool ("Plant on all land") and seeding a colony
  strain both work. Predation pressure is the next thing to model.

### 7.7 Reproduction and inheritance
- Asexual, sexual or hermaphrodite, set by genes.
- NEAT-style aligned crossover.
- Mutation rate is set by the DNA repair gene.
- Parental care is a brain decision.

### 7.8 As built in Phase 4

Animals are individuals on the sim clock, at real body sizes, burning real
watts. Without a brain each one forages by a correlated random walk; Phase 5
added brains that steer (§8.5).

- **Body plan.** A genome is a list of part genes from 14 kinds: mouth, gut,
  muscle, fin, leg, cilia, skeleton, fat, integument, armour, eye,
  chemoreceptor, neural tissue and gonad. Each has a mass share and up to two
  parameters (gape, filtering, cellulase, pelt thickness and so on).
  Life-history genes cover adult and birth mass, maturity, growth rate,
  endothermy, the optimum temperature of a cold body, repair investment,
  activity and turning. Mutation changes a part's size or parameters or a
  life-history gene. Structural mutation duplicates, loses or adds a part.
  Three seed animals:
  - a 20 g cold-blooded crawler that grazes and eats litter (a snail: a
    muscular foot, no legs);
  - a 60 kg warm-blooded browser with fibre-digesting gut partners (a deer);
  - a 1 mg filter feeder for the sea.
- **Physiology from parts** (`Physiology::new`):
  - *Upkeep* is each part's basal rate × its mass. With typical shares this
    comes out near Kleiber's 3.4·M^0.75 W for a mammal, ×0.12 for a cold
    body.
  - *Temperature:* Q10 2.5 below a cold body's optimum, falling off above
    it.
  - *Heat:* conductance comes from body surface, pelt and blubber, and is
    about 25× higher in water. Endotherms pay heating watts when the heat
    they lose exceeds what upkeep and exercise make. A deer's lower critical
    temperature comes out below −3 °C. Cold bodies sit at the surroundings'
    temperature plus their own heat.
  - *Movement:* the cost of transport on land is 10.7·M^−0.32·g J kg⁻¹ m⁻¹
    (Taylor et al.), and 0.6·M^−0.3 in water. Legs, fins and cilia each
    work best in their own medium, so doubling gravity doubles the cost of
    walking, and a snail can't swim.
  - *Speed* is limited by muscle power. The genes set the share of the day
    spent moving: a snail covers a few metres a night, a deer a few km a
    day.
- **Eating.** Food on offer in the animal's cell:
  - leaves within reach (a fraction min(1, reach/height) of each cohort's
    foliage);
  - litter, on land;
  - microbes: scraped from mats on land, filtered from the mixed water at
    sea.

  Biting animals find food in the strip they sweep while searching and
  handle it at the mouth's pace (Holling type II). Filter feeders clear
  water at a rate set by their mouth. The gut takes only what it has room
  for, and feeding stops once it is full.
- **Food is tissue.** Each meal is split into sugar, protein, fat, fibre and
  lignin. Protein follows the food's real C:N, so nitrogen is exact. Fibre
  is fermented in proportion to how long food stays in the gut compared
  with the time fermentation needs. Big guts are slow and digest fibre, and
  small bodies can't live on grass. This is the Jarman–Bell principle, and
  it was not put in by hand. Absorbed nutrients fill these stores, used in
  this order:
  1. glycogen;
  2. fat (made from sugar at 80% efficiency);
  3. a small amino-acid pool;
  4. lean tissue (consumed only when starving).

  Excess protein is deaminated and its nitrogen excreted. Dung returns to
  the litter, and urine returns N and P to the soil.
- **Growth and breeding.**
  - *Growth:* building lean tissue costs its energy content plus 2 MJ/kg
    (the cost of synthesis). The growth rate follows the metabolic growth
    law, slowing as lean mass nears the adult's.
  - *Gonads* fill with clutches. The number of young is set by gonad mass
    over birth mass.
  - *Embryos* grow at their own size's metabolic pace, then are provisioned
    and born.
  - *Results:* a fed deer bears a fawn or two in 2.5 years and reaches 85%
    of adult size.
- **Death.**
  - *Starvation:* when lean mass falls below 60% of its peak. A starving
    deer lasts about three weeks, and a tropical snail two to five months.
  - *Ageing:* damage builds with lifetime energy turnover per kg, scaled
    down by repair. The hazard is Gompertz, exp(4(D−1)). Each animal draws
    its fate at birth. The deer's median lifespan is 8–30 years, and more
    repair buys a longer life at an upkeep cost.
- **Super-individuals.** Animals live on the scaled living surface (§12.4),
  so each one stands for 1/s² real animals.
  - *Grazing:* their grazing removes intake × (food-clock rate / s²) per
    cell area: plants and litter run on the plant time-lapse clock and
    microbes on the planet clock.
  - *Matter:* the represented animals' extra intake goes straight back to
    the world as CO₂, soil N and P, and litter, so matter stays exact
    (decision 16).
- **Stepping.** Each animal steps at the coarsest level (0.25–16 s) that
  still notices it leaving its cell and resolves its digestion
  (gut transit / 10). The animal system runs at the population's finest
  level.
- **Bookkeeping.** Every animal carries an energy ledger (inherited +
  absorbed = body + spent + passed to young) and a carbon ledger (born +
  eaten = body + respired + egested + passed on). Body carbon and nitrogen
  at release come from the air. Tests check both ledgers, and carbon across
  air, microbes, plants and animals stays exact to rounding.
- **Exit tests** (`crates/sim/tests/phase4_exit.rs`):
  - 60 snails on grass for 150 days: 44 births, young that grew more than
    5× their birth mass, five lineages, ledgers balanced, carbon drift of
    384 mol in 5·10¹⁶.
  - Starving snails and deer die on the time their reserves allow, cell by
    cell: snails at 58–140 days against an estimate of 54–150, deer at
    21.5 days against 21.5.
  - Runs replay bit for bit.
- **Changed by stage W4** (§4.10.4): bodies hold water and salt, sweat, breathe
  through lungs, gills or skin, and can shut down in drought. There are 17 kinds of
  parts and a fourth seed animal, a desert hare. Appetite, the cost of growing
  fast, and upkeep were corrected, so a snail of the exit test now breeds every
  four to eight weeks.
- **Not yet:**
  - lactation and flight;
  - oxygen drawn from the air by animals and plants (they exchange CO₂ but not O₂);
  - choosing what to eat, which came with brains (§8.5). A body without one
    eats whatever it comes upon.

---

## 8. Brains (neural networks)

### 8.1 Architecture
- **Continuous-time recurrent neural networks (CTRNN)** whose topology evolves
  NEAT-style. Each neuron has a time constant τ.
  - Continuous time also suits the variable step size (§12.3): the network is
    integrated over whatever dt the organism is taking, with sub-steps when
    dt > τ/2.
- **Neuromodulated Hebbian plasticity** gives learning within a lifetime.
  Learning is gated by internal signals such as pain and satiety. Danger
  awareness is learned or evolved; it is never coded.

### 8.2 Inputs (only from evolved sensors)
- **Eyes:** rays returning distance, colour, size and motion, including of
  **placed material and carried objects**.
- **Chemical gradients**, **sound direction**, **touch/pain**, **temperature**.
- **Internal states:** energy, hydration, gut fullness, fatigue, health,
  reproductive readiness, carried mass.
- **Ambient light.**
- A bias and a noise input.

### 8.3 Outputs (only from evolved actuators)
Thrust, turn, eat, attack, mate, signal, sleep, defensive posture, scent mark,
offspring care, **dig, grab/drop, place, push, secrete** (§9).

### 8.4 What thinking costs
`E_brain = n_neurons·c_neuron + n_synapses·c_synapse + Σ|activity|·c_activity`,
plus a build cost. Brain update rate is an evolvable trait. Calibration target:
a large-brained endotherm spends roughly 10–25% of its basal budget on its
brain. (*As built, the cost is that of the neural tissue; see §8.5.*)

### 8.5 As built in Phase 5

The code is in `crates/organism/src/animal`: `brain.rs` (networks, learning and
their genes), `step/senses.rs` (what organs report) and `step/feeding.rs` (what the
mouth does with it). `crates/sim/src/nursery.rs` raises instincts.

**The network**
- Neurons follow their input with a lag of their own, from 1 s to a day, and each
  step solves that decay exactly, so no sub-steps are needed. The first five neurons
  of every brain are its motor commands: *thrust, turn, eat, drink* and *plunge* (go
  into the water, or out of it). Everything behind them evolves.
- Mutation shifts weights, lags and learning rates, and grows or loses synapses and
  neurons. Nerves grow in bundles, from all that one organ senses to one neuron, and
  mirrored on both sides of the body. Half of the new nerves of the mouth end at the
  jaws beside it, the rest anywhere. This is the one place where the anatomy favours a
  connection; its strength, its sign and whether it learns are left to evolution.
- **The price of thinking is its tissue.** A model neuron stands for a crowd of real
  ones. A large network in little neural tissue is noisy, and tissue is dear to keep,
  so no formula like that of §8.4 is needed.

**What goes in.** 27 senses, each from an organ that costs upkeep:

| Organ | Reports |
|---|---|
| Eyes (a deer sees 1.1 km) | light, and greenery and water to the left and right; a tenth as far by night |
| Nose (a deer smells 200 m, a snail 3 m) | greenery and damp to the left and right |
| Balance | how the ground rises ahead and to the right |
| Innards | room for sugar, fat, a full gut, thirst, breathlessness, sickness |
| Skin | warmth, a bank in its way, water around it |
| Mouth | water at hand, food at hand, and the taste of what it eats: juice, toughness, protein and two scents |

**Eating by taste.** The mouth comes upon each kind of plant, litter and crust in
proportion to how much lies there, and takes or leaves each by its taste. The brain
sets the mood in which it judges.

**Poison and learning**
- Leaves can hold poison, which costs the plant carbon, and have two scents that mean
  nothing by themselves. Poison passes into the blood and the liver takes it apart. A
  sick body is weak and digests badly, and four times the dose that makes it very sick
  kills. A stronger liver costs upkeep.
- A synapse keeps a trace of what it carried while the animal ate. Getting sicker, or
  better, or well fed, then changes it in proportion to that trace. This is
  conditioned taste aversion (Garcia & Koelling 1966): which scent means sickness is
  learned anew in every life.

**Where instincts come from.** A newborn deer can walk and graze, which took ages of
selection. Rather than wire that by hand, `dirtbox nursery` does the selecting: it
sets animals with many different brains loose in four small worlds, under the same
physics as everywhere else, and breeds from those that end up with the most energy.
- In every world two grasses look alike and one of them is poisonous, but which scent
  gives it away differs from world to world. No inherited taste gets that right
  everywhere, so only learning pays.
- In half of the worlds the animals start in land that is in its dry season, where it
  hardly rains and three quarters or more of the leaves have withered.
- Snails and deer come with the brains found this way, and hares with the deer's
  (`animal/instincts/*.brain`, which are short lists that people can read). After
  that, brains evolve in the world with everything else.
- A body without neural tissue, or whose brain gene is empty, wanders and eats what it
  finds, as in Phase 4.

**Flaws that brains brought to light, each traced to its cause:**
- *Deer lived off soil crusts.* A mouth can now shave no closer to the ground than its
  size allows: a snail rasps a film off a stone, of which a deer's lips feel nothing.
- *There was fifteen times more litter to eat than leaves.* The litter pool also holds
  dead roots, wood and humus. Only 6% of it lies on top and can be eaten.
- *Good and bad plants could not be told apart by place.* Every mouthful was the mean
  of the cell. Sparse plants now stand together with bare ground between them, and each
  kind has stands of its own, so where an animal goes decides what it eats.
- *Grass was as juicy in drought as after rain*, so nothing ever had to drink. Plants
  already dropped their leaves in months that weren't worth it; animals now find those
  leaves withered, as dry and poor as litter.
- *Learning by how sick it is* blamed the good food eaten while an old meal wore off.
  What teaches is the change.
- *Learning hardly evolved in short trials.* It costs mistakes first and pays later:
  nothing in four days, 1–3 days' worth of upkeep in ten. Trials now last eight days.

**Exit checks** (`crates/sim/tests/phase5_exit.rs`), in worlds that no brain was
raised in:
- *Agents beat random at finding food.* Energy won in three days, in days of upkeep:

| | Raised | No brain | Best of 12 random brains | Middle one |
|---|---|---|---|---|
| Deer | +1.6 | +0.3 | −19 | −34 |
| Snail | +8.7 | +5.0 | +6.7 | −1.3 |

- *Learned avoidance of toxic food.* Two grasses differ only in scent and one is
  poisonous. Share of the bad one in what deer eat, on the first and the sixth day, and
  how it is for the same deer when they can't learn:

| Poisonous | First day | Sixth day | Sixth day, not learning |
|---|---|---|---|
| Plant 0 | 46% | 18% | 84% |
| Plant 1 | 6% | 4% | 7% |

  These deer are born with a liking for the scent of plant 0, which came about by chance.
  Learning overrules it when that plant is the bad one.
- *They leave a drought.* Four days after deer are set down in withered grassland, all
  have left for greener land and they hold 98% of their water. Of the bodies without a
  brain 2% have left, and they are down to 71%. Deer set down on green land stay there.
- Books balance and runs replay exactly.

**Known limits**
- Drought does not gather animals at water holes, as stage W5 expected. Deer in it live
  on what is still green, which holds water enough, as kudu do. And they walk away: on
  the scaled-down living surface a cell 600 km wide is only 3.5 km across, so
  greener land is an hour or two off. Water holes should matter to grazers that live on
  straw, and where there is nowhere greener to go.
- Eyes see how much greenery there is, not what kind. Animals don't see each other yet;
  that comes with Phase 6 and its predators.
- There is no sound, no memory of places and no social life.
- Attack, mate, signal, sleep and care are not commands yet, and neither is anything
  of §9.
- Withered leaves lose their poison at once.
- Savanna grass keeps a fifth of its blades green through any drought, where the real
  thing dies back to the ground. Letting it do so cost it too much land to the trees,
  which are too leafy in dry country (§4.10.3): trees and grass then shared 3 cells
  instead of 5. That has to wait for better trees.

---

## 9. Interacting with the environment (unscripted construction)

Creatures can change the world, but only through **generic physical actions**
whose effects come out of the same physics as everything else. There is no
"build nest" action, no nest object, and no code that knows what a dam is.

### 9.1 World material layer
- A **sparse fine-resolution layer** (default 0.25 m voxels on the living
  surface) is stored only where something has been changed. Elsewhere the coarse
  cell's terrain is implied.
- **Materials** each have real properties: density, hardness (dig cost),
  cohesion (stability, so piles slump), thermal conductivity (insulation),
  permeability (water flow), opacity, and edibility/decay.
  - Examples: soil, sand, clay, rock, mud, water, plant litter, wood,
    silk/wax/cement (secreted), dung, and organic remains.
- **Loose objects** are discrete items such as stones, sticks, seeds, fruit,
  carcass parts and eggs. Each has a mass, a material and a position.

### 9.2 Generic actions
| Action | Physical effect | Cost and limits |
|---|---|---|
| **Dig** | Removes material in front of or below the organism and carries it or drops it nearby | Work ∝ hardness × volume; limited by digging appendage and muscle power |
| **Grab / drop** | Picks up an object or a chunk of loose material; drops it | Mass ≤ grip strength; carrying raises locomotion cost |
| **Place** | Puts the carried item at a specific spot | Stays put only if cohesion allows |
| **Push** | Applies force to an object or material | Muscle power, friction |
| **Secrete** | Converts body matter into a material (silk, wax, cement) | Real matter and energy cost |
| **Excrete / mark** | Leaves dung and scent | Fertilises soil; leaves a smell trail |
| **Strike while holding** | Hit with momentum = held mass × speed | Tool use is possible but not designed in |

### 9.3 Why structures work (the physics, not labels)
- **Thermal:** a creature's `T_env` comes from the conductivity and thickness of
  material around it. In a burrow 1 m down, the daily and seasonal temperature
  swing is damped, as in real soil. Piled litter insulates, so nests can emerge
  for cold or for eggs.
- **Visibility:** opaque material blocks eye rays. Hiding emerges.
- **Movement:** solid material blocks movement, and narrow gaps admit only small
  bodies. Defensible burrows emerge.
- **Water:** placed material feeds into hydrology as a reduction in channel
  conductance. Enough blockage across a channel ponds water upstream, so beaver
  dams are possible.
- **Food storage:** buried seeds decay more slowly when cool and dry. Caching can
  emerge.
- **Weather:** wind and rain exposure are reduced by overhead and windward
  material.
- **Persistence:** structures erode, slump and decay over time unless
  maintained.

---

## 10. Evolution and ecology tracking

- **Species** are discovered by clustering genomes on genetic distance, never
  declared. The same applies to microbial strains.
- **Phylogeny:** a lineage tree recording speciation, extinction and traits.
- **Ecology metrics:** populations, biomass by trophic level, the food web,
  energy flow, diversity, ranges, and the amount of world material modified.

---

## 11. Player tools (the "god" layer)

### 11.1 World creation
- Star, orbit, rotation, size and density, atmosphere, oceans, terrain.
- Presets: Earth-like, Mars-ish, tidally locked red-dwarf world, super-Earth,
  ocean world, snowball.
- **Life start:** from scratch with base bacteria (default), full prebiotic
  chemistry (detailed), or a saved microbial or multicellular world.

### 11.2 Live edits
- Any planet parameter, while the sim is running.
- Terraform brush, climate overrides.
- Place or remove organisms, design organisms, and selective pressures.
- **Evolution speed** *(settings built in Phase 0; they take effect once life
  exists)*. Every lineage evolves its own mutation rate through its DNA repair
  genes. The player can multiply that rate:
  - **Mutation rate** (0–100×) scales point mutations: small changes to existing
    genes. 0 freezes evolution.
  - **Structural** (0–100×) scales new, lost or duplicated parts, neurons,
    synapses and metabolic modules, the main source of new complexity.
  - **Environmental** boost (default) acts like a mutagenic environment, before
    DNA repair. Lineages can evolve more repair to resist it, paying the energy
    cost, as in nature.
  - **Fixed** boost applies after repair, so it can't be evolved away.

### 11.3 Disasters
These run through the same systems as everything else: asteroid impacts,
volcanoes and supervolcanoes, earthquakes and tsunamis, droughts and floods,
ice ages and heat waves, plagues, solar flares, wildfires.

### 11.4 Time
Pause, step, a speed slider, "run until milestone" (§6.4), fast-forward.

### 11.5 Observation (3D globe)
- A **3D globe** with smooth zoom from orbit down to the living surface (plan:
  §11.6).
- Overlays: climate, biomes, nutrients, strains, species ranges.
- An organism inspector showing body, genome, live brain activity, and an energy
  Sankey diagram.
- Species and strain panels, global charts, a phylogenetic tree, and an event log
  ("first oxygenic photosynthesis", "first burrow", and so on).

### 11.6 Zooming in: from orbit to the ground (plan)

Today the closest view is the cell grid (cells ~240 km across). The goal is
one continuous zoom from orbit to standing among the plants and creatures.

**The rule: simulate at the cell, generate below it, never contradict.**
Below cell scale, detail is *generated* deterministically from the world
seed, the cell and the tile, and constrained by the simulated state, so it
shows what the simulation says and nothing it doesn't. A forest cell with LAI
4 and trees 20 m tall is drawn with that many trees per hectare (from cohort
density), that tall (cohort heights), with crowns from the allometry and
leaves in their pigment's colour, bare in winter if deciduous. Generated
detail may decorate (a rock, a bend in a stream) but never decides anything:
whatever could change an outcome must be simulated. Where the simulation does
resolve finer detail (creatures, Phase 4+; the material layer of burrows,
nests and dams, Phase 7), that simulated state is drawn instead.

**Levels of detail**

| Level | Scale | What you see | Source |
|---|---|---|---|
| Orbit | whole planet | The globe and overlays (today) | Cells |
| Region | ~1,000–50 km | Terrain refined below cells (mean height per cell kept), rivers along the drainage network, coastlines, snow, cloud layer, biome textures | Cells + generated relief |
| Landscape | ~50 km–500 m | Height tiles at 10–30 m, vegetation as instanced impostors (counts, heights, colours from cohorts), lakes and rivers, two suns lighting in their colours | Cells + cohorts + generated |
| Ground | ~500 m–1 m | Individual plants as procedural models grown from their genome (height, wood and leaf shares, deciduousness, pigment); microbial mats and crusts as textures; creatures as their actual simulated bodies | Cohorts + organisms (simulated) |

**Creatures and the living surface.** Organisms live on the scaled-down living
surface (§12.4). The close view maps each creature's position into the
generated landscape of the cell it is in, at its true size; following a
creature moves the camera with it. Where a material layer exists (Phase 7),
it is the authoritative ground there.

**How it is built**
- Tiles in a quadtree on each face of the geodesic grid, streamed and cached;
  generation is a pure function of (seed, tile, the state it depends on), so
  it is reproducible and regenerates smoothly when the state changes (forest
  grows, snow falls).
- Relief below cell scale: fractal noise shaped by the cell's slope and, once
  §4.9 exists, by its geology (folded ranges, volcanic cones, river valleys
  carved along the drainage).
- Water: lakes, wetlands, river channels and ice drawn from each cell's
  water shares and sub-cell relief (§4.10), so the view never shows more or
  less water than the cell holds.
- Vegetation: GPU instancing with impostors at distance and meshes up close,
  a budget of ~200k instances; cohort data per tile decides species mix,
  counts and sizes.
- Camera: the orbit camera hands over to a terrain-following camera below a
  few hundred kilometres, then to walk and fly modes; time keeps running.
- Stays on OpenGL 3.3 (instancing and texture arrays suffice); moving to wgpu
  is reconsidered if compute shaders become necessary (Phase 10).

**Milestones** (a track alongside the phases): Z1 region detail; Z2 landscape
with instanced vegetation; Z3 the ground with individual plants and
creatures (with Phases 4–5); Z4 the material layer (with Phase 7).

**Exit checks:** zooming never shows something the cell state contradicts
(tree counts, heights and colours match cohorts; bare cells stay bare); the
same place looks the same every visit; the frame rate holds at every level.

---

## 12. Engine architecture

### 12.1 Stack
- **Rust** simulation core with zero rendering dependencies, multithreaded.
- **Viewer:** eframe/egui for the UI. The globe is drawn with OpenGL 3.3
  (glow) through an egui paint callback.
  - OpenGL runs on Windows, Linux and macOS, and it can be tested headless with
    Mesa's software renderer.
  - A later move to wgpu would touch only the viewer crate. GPU compute for the
    simulation (Phase 10) would be a separate headless wgpu device in the sim
    crates.
- Config and presets in TOML or RON. Saves are versioned binary.

### 12.2 Workspace layout
```
crates/
  core/        units, constants, clocks & time model, deterministic RNG, sphere math   [Phase 0 ✓]
  grid/        geodesic hex grid, neighbours, cell areas, point → cell lookup          [Phase 0 ✓]
  sim/         world state, multi-rate scheduler, invariants, state hashing            [Phase 0 ✓]
  hw/          hardware detection, calibration benchmark, population recommendation    [Phase 0 ✓]
  cli/         `dirtbox` headless binary                                               [Phase 0 ✓]
  planet/      astronomy, orbit, insolation, geology, terrain
  climate/     energy balance, wind, hydrology, ice, fire
  chemistry/   element pools, cycles, strain fields, microscope mode
  material/    sparse world material layer, loose objects (§9)
  organism/    genome, development, parts, body physics, metabolism, brains, producer cohorts
  evolution/   reproduction, recombination, mutation, speciation, phylogeny
  viewer/      3D globe (OpenGL), overlays, time controls, settings, calibration UI  [Phase 0 ✓]
```

### 12.3 Time model (decided)
Evolution needs thousands of generations. Creatures need fine-grained moments
(a chase lasts seconds). Seasons need to matter within a creature's lifetime.
Running everything at once in real time can't do all three, so time is split:

**1. One sim clock, real physiology.**
- All organism physics, metabolism, movement and brains run on the **sim clock**
  in real seconds.
- A creature burns real watts, runs at real speeds and starves in real time.
- This is never compressed, so energy budgets stay honest.

**2. Planet clock with a "season speed" knob (k).**
- Astronomy, day/night, seasons, climate, hydrology and soil processes run on
  the **planet clock**, `τ = k · t`. Climate equations are integrated in planet
  time, so thermal inertia and seasonal amplitude stay correct *relative to the
  planet's own day and year*.
- Only how fast the sky turns changes, compared with how fast creatures live.
- **Default k = 72:** an Earth day lasts 20 sim-minutes and an Earth year about
  5 sim-days. Small creatures with real physiology therefore live through real
  seasons. k = 1 is fully realistic, for purists.
- Averaged over time, light per sim-second is unchanged by k, so primary
  production per sim-second is still realistic.

**3. Geological clock.** Slow geology (tectonics, the carbon–silicate cycle,
erosion) runs at a further acceleration (default 1,000 geological years per
planet year), so the long-term thermostat still operates.

**4. Per-organism adaptive steps (block time-stepping).**
- Each motile organism steps at dt ∈ {0.25, 0.5, 1, 2, 4, 8, 16} s, chosen each
  step from:
  - time-to-contact with the nearest relevant thing (distance ÷ closing speed),
  - its fastest neuron's τ,
  - its state (asleep or idle means coarse steps).
- Organisms are bucketed by step level, as in N-body codes. Fine buckets
  synchronise with coarse ones at shared boundaries, so a chase gets 0.25 s
  resolution while a sleeping animal next to it costs 64× less.
- *As built (Phase 4):* without brains there is nothing to make contact
  with yet, so an animal's level comes from the time to reach its cell's edge
  and from gut transit / 10. Each animal steps when its level's next boundary
  arrives, and the animal system runs at the population's finest level.

**5. Rate-matched layers.**
| Layer | Step |
|---|---|
| Motile organisms | 0.25–16 s sim (adaptive) |
| Producer cohorts, strain fields | 1 planet-hour (50 s sim at k = 72); 1 planet-day in fast eras |
| Climate, hydrology | 1 planet-hour; daily mean in fast mode |
| Soil, chemistry | 1 planet-day |
| Geology | 1 planet-year |

**Consequences we accept:**
- Large, slow-breeding lineages evolve slowly in wall-clock time, as in reality.
- With k > 1, creatures experience shorter days and years than their
  physiology "expects". Evolution adapts to that (for example sleeping through
  20-minute nights), and the effect is consistent.

### 12.4 Space scale and population budget
- A real-sized planet surface would leave 50,000 creatures absurdly far apart.
  So the **living surface** is a uniformly scaled-down copy of the planet (scale
  factor s).
- Climate and physics still use the real radius. Organisms live at real body
  sizes and speeds on the scaled surface.
- s is chosen **automatically from the population budget** (§12.5) so that
  densities are sensible (overridable). Travel distances shrink with s, so a
  continent-crossing migration still has to fit inside a season.
- **The population itself is never capped by code.** Ecology decides how many
  organisms exist. The budget sets the size of the world (and therefore its
  carrying capacity).
- If life outgrows the hardware anyway, the sim slows down and the viewer warns.
  An optional, clearly labelled "hard cap" applies extra mortality; it is off by
  default because it is a non-physical rule.
- *As built (Phase 4):* s is set when animals first arrive, so that half the
  budget fills the habitable area at the Damuth density of the seed animal
  (50 per km² for a 1 kg mammal burning 3.4 W, inversely with each animal's
  upkeep). A budget of 20,000 snails gives a living radius of about 600 m.
  Each animal stands for 1/s² real ones in what it eats (decision 16).
  Animals live in real time, so a snail generation takes months of sim time.
  To watch generations, run at high speed; k only changes how fast the
  seasons pass.

### 12.5 Hardware calibration and recommendation *(Phase 0 ✓)*
`dirtbox calibrate` (and the first-run screen in the viewer):
1. **Detects hardware:** CPU model, core count, total and available RAM. GPU
   information comes from the viewer's wgpu adapter once the viewer exists.
2. **Benchmarks the agent step.** It runs the real per-organism step on synthetic
   organisms for a few seconds across all cores and measures agent-steps per
   second.
   - Until the organism and brain crates exist, a clearly labelled proxy workload
     stands in for it: CTRNN evaluation at a typical size, plus neighbour lookup
     and metabolism update.
3. **Recommends a population budget** for three target speeds and prints the
   expected wall-clock time per planet-year for each:
   ```
   N = throughput × mean_dt × headroom / target_speed
   ```
   - headroom ≈ 0.6 leaves time for climate, fields and the viewer.
   - The result is capped by RAM (bytes per organism × N ≤ 50% of available
     RAM).
4. You pick a tier or type any number. Re-run calibration whenever you like; the
   recommendation is also re-estimated as brains grow during evolution.

First measurement (proxy workload, 4-vCPU cloud VM): 0.66M steps/s on one thread
and 1.9M on 4 threads. That gives budgets of 230k (Watch), 23k (Balanced) and
2.3k (Evolve). The proxy calls trigonometry once per neighbour, and real
steppers will optimise that. Desktop CPUs with 8–16 cores should land several
times higher.

### 12.6 Data layout and determinism
- Environment fields are stored as structure-of-arrays over grid cells.
- Organisms live in an arena with generational IDs; brains are flattened sparse
  arrays.
- Deterministic RNG streams come from (seed, domain, entity, tick). Parallel
  stages write to per-thread buffers that are merged in sorted order.
- A **state hash** lets you verify replays bit for bit.

### 12.7 Testing
Unit tests for every equation, invariant checks (conservation, no NaNs, no
negative pools), headless scenario tests, and benchmarks.

---

## 13. Roadmap

| Phase | Scope | Exit check |
|---|---|---|
| **0. Foundations** | Workspace, core (units, clocks, RNG), geodesic grid, scheduler, state hash, hardware calibration, headless CLI. *Then:* minimal 3D globe viewer | Deterministic replay; grid areas sum to 4πR²; calibration produces a recommendation; globe renders cells |
| **1. Planet & climate** ✓ | Orbit, insolation, energy balance, albedo, greenhouse, wind, hydrology, ice, vents, **terraforming brushes and sea level**, planet editor | Seasons flip by hemisphere; deserts and rain shadows; snowball can be triggered (all tested, plus climate sensitivity) |
| **2. Chemistry & microbial era** ✓ | Element pools, abiotic organics, strain fields, metabolic modules, endosymbiosis, run-until-milestone | Base bacteria spread; at least one new metabolism evolves; O₂ rises if oxygenic photosynthesis appears (all tested, plus methanogens making CH₄, exact carbon conservation and replay) |
| **3. Multicellularity & producers** ✓ | Graduation from strains, producer cohorts, canopy light, seeds | Vegetation follows climate; taller producers evolve under shading (both tested, plus graduation, UV before ozone, carbon conservation and replay) |
| **4. Motile bodies & metabolism** ✓ | Part catalog, development, body physics, digestion, adaptive block stepping | Energy budgets balance; starvation and growth work (all tested, plus exact carbon, breeding and replay) |
| **G. Geology & plate tectonics** ✓ | Lithosphere state, plates with force-balance motion, boundaries, isostasy, arcs and hotspots, erosion and sediment, soils, spatial weathering and outgassing, sea level, tectonic world generation, deep-time mode (§4.9) | Ocean-floor age and depth; mountains rise and erode; hotspot chains; supercontinent assembly and rifting; uplift draws down CO₂; stagnant lid on small worlds (all tested, plus exact rock and carbon and replay) |
| **W. Water** (after G, before 5) ✓ | Sub-cell lakes, rivers and wetlands; groundwater, springs, glaciers, permafrost and salt; lake and wetland chemistry; plants' rooting depth, hydraulics, waterlogging and salt; animals' body water, kidneys, gills and osmoregulation; rivers on the living surface (§4.10) | Water and salt conserved; salt lakes in dry closed basins and fresh ones in wet; glaciers and permafrost follow climate; savanna, reed and mangrove forms evolve; desert and freshwater bodies pay their water costs |
| **5. Brains** ✓ | CTRNN, sensors, actuators, plasticity, brain costs, plant poisons, a nursery for instincts (§8.5) | Agents beat random at finding food; learned avoidance of toxic food (both tested, plus exact energy and carbon and replay) |
| **6. Evolution & ecology** | Reproduction, recombination, speciation, phylogeny, pathogens | Stable predator–prey over 100+ generations; a speciation event |
| **7. Environment interaction** | Material layer, loose objects, dig/grab/place/secrete, shelter physics, dam hydrology | A dug burrow measurably damps temperature; any lineage that evolves to use it |
| **8. God tools & disasters** | Disasters, organism editing, selective pressures (live planet edits and terraforming arrived in Phase 1) | An impact winter gives an extinction and a recovery |
| **9. Observation & polish** | Inspector, charts, tree, event log, save/load UX | A new player can follow one lineage through a disaster |
| **10. Detail modes & scale** | Prebiotic chemistry, microscope mode, GPU climate, batched brains | The detailed eras run; budget targets are met |
| **Z. Close-up view** (track) | Z1 region detail, Z2 landscape and instanced vegetation, Z3 ground with plants and creatures, Z4 material layer (§11.6) | Zoomed views never contradict the cell state; stable revisits; frame rate holds |

---

## 14. Main risks

| Risk | Mitigation |
|---|---|
| Nothing interesting emerges | Viable base bacteria, per-phase emergence checks, CLI parameter sweeps |
| Microbial era stalls (no innovation) | Tunable innovation rates, run-until-milestone, saved-world starts |
| Performance | Headless core, SoA, block time-stepping, cohorts and fields, calibration |
| Too many parameters | Physically grounded units, presets, sensitivity sweeps |
| Construction never emerges | Make shelter physics strong and legible; report material-use statistics so we can tell |
| Scope creep | Phase gates and a backlog |

---

## 15. Glossary of clocks and scales

| Symbol | Name | Default |
|---|---|---|
| t | Sim clock (real seconds for organisms) | — |
| k | Season speed (planet clock = k·t) | 72 |
| g_geo | Geological acceleration | 1,000 |
| s | Living-surface scale | Auto from budget |
| dt | Organism step | 0.25–16 s, adaptive |

---

## 16. Decisions log

| # | Question | Decision |
|---|---|---|
| 1 | Stack | Rust core, wgpu/Bevy viewer, desktop first |
| 2 | Presentation | 3D globe |
| 3 | Scale | Player chooses. `calibrate` recommends a number from measured hardware performance |
| 4 | How life starts | From scratch with base bacteria. Early eras use fast representations by default, with detailed modes available |
| 5 | Construction | Yes, through generic physical actions and material physics only (§9) |
| 6 | Microbes as fields | Yes (strain fields), with an optional microscope mode |
| 7 | Time model | §12.3: real physiology on the sim clock, a season-speed knob for the planet, adaptive block time-stepping |
| 8 | Player control of evolution speed | Mutation and structural multipliers (0–100×), with environmental or fixed boost (§11.2) |
| 9 | Viewer tech | eframe/egui + OpenGL 3.3 (§12.1) |
| 10 | Terraforming | Moved forward into Phase 1: raise, lower, smooth and flatten brushes plus sea level, with the climate responding live (§4.8) |
| 11 | Pace of the microbial era | Microbial ecology (growth, death, chemistry) runs in real planet time; microbial *mutation* runs on the geologic clock (1,000× by default). Each planet year stands for ~1,000 years of evolution, so innovations arrive in tens of planet years rather than millions (§6.5) |
| 12 | Fast forward | Multi-day climate steps were unstable, so at high speed the climate integrates one day in every N (seasons are damped, annual means kept) while life still steps daily. The viewer says so when it is on. *Replaced by decision 31* |
| 13 | Plant time-lapse | Plants live for decades, so producer demography runs on its own clock: each planet year stands for `time_lapse` plant years (default 20, player-adjustable), driven by the monthly climate of the last planet year. Litter rots on the same clock so the carbon cycle stays balanced |
| 14 | Fix causes, not symptoms | Principle 9. Unrealistic results are traced to the missing mechanism (water cost of carbon, shade-leaf respiration, crown clumping, economic allocation) rather than capped |
| 15 | Star systems and spectra | One primary plus an optional close or distant companion, stability by Holman & Wiegert. Light is a banded spectrum, and life's pigments are genes that evolve to it (§3.1) |
| 16 | Animals as super-individuals | Each animal on the scaled living surface stands for 1/s² real ones in its effect on food: it removes intake × (food-clock rate / s²) per cell area, and the extra intake goes back to the world (CO₂, soil N and P, litter) so matter stays exact. Its own body, energy and life history are those of one real animal (§7.8) |
| 17 | Animal time | Animals run in real sim time and never on the plant or geologic clocks, so their energy budgets stay honest. Generations of large animals take long in wall-clock time, as decision 7 accepted |
| 18 | Tectonic history as the default landscape | New worlds grow by plate tectonics; random noise stays as a quick option. Tests calibrated on noise terrain keep using it |
| 19 | Moving crust | Rock lives on parcels fixed to each plate's own frame, so drift never blurs or loses it, instead of advecting fields across the grid |
| 20 | Plates keep moving because slabs last | Correct heat accounting stalled the plates. The missing mechanism was the flow driven by slabs sinking through the lower mantle, so that was added rather than a minimum speed |
| 21 | Evaporation solved with temperature | Evaporation used the temperature at the start of each step, so hot wet land overshot and could hold a planet in a false 120 °C state. The two are now solved together. Condensation heat got its own store aloft for the same reason |
| 22 | Slow water on the geologic clock | Ice sheets and salt take 10³–10⁸ years to respond. They advance on the geologic clock, using the mean flows of the last year, while the weather runs in planet time. What the extra years take comes out of the sea or the rock, so the ledgers stay exact |
| 23 | New worlds start in balance | Lakes start at the level where inflow meets evaporation, holding the salt of 50,000 years; rivers start flowing; ice sheets grow at 10,000 × while the climate settles |
| 24 | Lost moons stay in the editor | A moon outside the stable range raises no tides and the editor says why, instead of refusing the planet. Dragging the orbit slider would otherwise be blocked by a moon |
| 25 | Habitats inside cells | Lakes and marshes are layers of their own cell, with their own pools and strains, instead of whole cells or averages. A bog's mud can then be airless beside dry soil on the same grid |
| 26 | Life starts by the air | Oxygen kills base bacteria, so worlds with oxygen in the air start with modern microbes. A world meant to start from scratch needs air without oxygen, like the Early Earth preset |
| 27 | Drift decides mergers | Cells hold eight strains per habitat. When near twins have to merge, a draw by their numbers decides which genome stays, which keeps every gene's share right on average and lets rare mutants win |
| 28 | One tension for drought, salt and height | Each could have had its own tolerance gene and penalty. One pull with one breaking point needs fewer numbers, and trade-offs such as tough mangroves and short desert trees follow from it |
| 29 | Places inside cells for plants too | Marsh, shore and shallows hold their own cohorts, as they hold their own microbes. A mangrove fringe can then stand beside dry woodland in one cell 300 km wide |
| 30 | Crowns fill the sky first | Seedlings live where they find light, so the mean light under a canopy is the wrong measure for them. The perfect-plasticity rule gets gaps and savannas right without tracking single trees |
| 31 | Every day has its weather | Sampling one day in N was thought to keep yearly means, but it lost the monsoons, and the same world got other rains on a slower computer. With life running it saved only a quarter of the time, so it is gone |
| 32 | The sea buffers CO₂ | Greening a bare Earth took CO₂ to 130 ppm. Rather than start with grown forests or hold CO₂ still, the sea got its real carbon chemistry |
| 33 | Bodies hold water and salt, not a hydration score | Drying out, drinking the sea, wet-bulb heat and the price of moving between river and sea all follow from two pools and a gradient. A thirst bar would have needed a rule for each |
| 34 | Animals meet water by chance until W5 | The living surface has no rivers yet, and animals have no brains to walk to them. How far they wander and how much water lies about set the odds, so deserts are dry and marshes are not |
| 35 | Lack of oxygen is paid in sugar | A body short of oxygen ferments and dies when its sugar runs out. That needs no timer, and small, cold bodies last longer, as they do in nature |
| 36 | Fast growth costs upkeep | The gene for growth was free, so evolution would have driven it to its bound. Measurements on fast-growing salmon set the price |
| 37 | Mud is a habitat of its own | Methane faded because marsh water and mud were one layer, and a rule that kept hunters from their prey there hid only part of it. The mud is now a dark layer under airy water with real diffusion between them, and that rule is gone. Dormancy now slows a strain's whole pace of life, so spores neither grow nor die to speak of; before, it only softened some deaths |
| 38 | Rivers are lines with a real width | Shrunk with the rest of the living surface, a river 100 m wide would be a puddle and stop dividing species. An animal that enters one leaves the map until it has swum the real distance, at the real cost and risk |
| 39 | Thinking is paid for in tissue | A cost per neuron and synapse would have needed three made-up numbers. Neural tissue already has a measured upkeep, and the fewer real cells stand behind a model neuron, the noisier it is, so small brains stay simple for a reason |
| 40 | Instincts are raised, not written | Hand-wired deer would be scripted behaviour. Random brains starve before selection can work in the open world. A nursery does the ages of selection that came before, in the real physics, and only its result is shipped |
| 41 | Poison is a chemical, danger is learned | Plants carry a poison and a scent as separate genes, and neither the animal nor the code knows which scent goes with which poison. The link is learned from sickness |
| 42 | Food lies where it grows | Mouthfuls that were the mean of a cell gave an animal nothing to choose or look for. Plants now stand in clumps and stands, with the means of each cell unchanged |
