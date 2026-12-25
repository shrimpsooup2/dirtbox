# Dirtbox

A planet-scale life simulator. You set up the world (star, orbit, size, atmosphere,
terrain, disasters). Life starts as simple bacteria, builds bodies from physical
building blocks, thinks with neural networks, and evolves to survive in the world
you made. Behaviours are never scripted: they emerge from physics, chemistry and
energy costs.

See [docs/DESIGN.md](docs/DESIGN.md) for the full design and roadmap.

## Status

Phases 0 (foundations), 1 (planet and climate), 2 (chemistry and the microbial era), 3
(multicellularity and producers), 4 (motile bodies and metabolism), G (geology and plate
tectonics) and W (water, from the landscape to the bodies of animals) are done.

| Crate | What it does |
|---|---|
| `crates/core` | SI constants, clocks (sim / planet / geologic, with a season-speed knob), step levels, deterministic RNG streams, sphere math |
| `crates/grid` | Geodesic hex grid (10n²+2 cells), neighbours, Voronoi areas and corners, edge geometry, point → cell lookup |
| `crates/planet` | Star, orbit, tilt, rotation and tidal locking, size, atmosphere; seasons and sunlight; moons and tides; seven presets; noise terrain, vents and terraforming brushes |
| `crates/geology` | Plates that move by a balance of forces, crust and mantle, volcanoes, mountains, erosion and sediment, sea level, and growing worlds with a tectonic history |
| `crates/climate` | Energy balance with a gray greenhouse, circulation-cell winds, clouds, rain and snow, sea ice, soils, groundwater, wetlands, rivers, lakes with layers and ice, glaciers, permafrost, salt, coastal tides, climate zones, optional carbon cycle with weathering per cell |
| `crates/chemistry` | Dissolved pools in seas, soils, marshes and lakes; microbial genomes with eight metabolic pathways and salt tolerance; strain fields, metabolism, dispersal by water, mutation, milestones; carbon dissolved in the sea |
| `crates/organism` | Multicellular producers (plant genomes, vegetation cohorts with canopy light, water and nutrient costs, wood, seeds, poisons and evolution), litter and peat, and animals (part-based bodies, physiology, digestion, growth, breeding, ageing, brains that evolve and learn, a population on the living surface) |
| `crates/sim` | The world (planet, geology, climate, life, plants, animals), multi-rate scheduler, spin-up, live edits, fast-forward, state hashing, and the nursery that raises instincts |
| `crates/hw` | Hardware detection, calibration benchmark, population-budget recommendation |
| `crates/cli` | The `dirtbox` command-line tool |
| `crates/viewer` | The 3D globe: satellite view, climate, life and geology overlays, Life and Geology tabs, planet editor, terraforming, new-world dialog, cell inspector, calibration |

Calibrated against Earth: mean ~287 K, ~11% ice, ~64% cloud, ~2.4 mm/day of rain, and
+3.9 K for doubled CO₂. The tests check that seasons flip between hemispheres, deserts
form in the subtropics, mountains cast rain shadows, a dimmer sun freezes the planet,
a snowball stays frozen, and terraformed mountains turn cold.

New worlds have a past. Continents drift, collide and split; ocean floor is born at ridges
and sinks at trenches; mountains rise where plates meet and rivers wear them down; hotspots
leave chains of islands. No speed or path is set: plates move by slab pull, ridge push, drag
and friction, and a small or dry world locks into a single shell. Volcanoes breathe out CO₂
and fresh rock takes it up, so raising a mountain range cools the planet. The tests check
ocean-floor ages, mountains, hotspot chains, continents gathering and breaking up, locked
worlds, exact rock and carbon budgets, and replay.

Water goes where the climate and the ground send it. Rain soaks through soils to a water
table that keeps rivers running between storms. Hollows fill into lakes: fresh where they
overflow, salty where the air drinks them dry. Low wet ground turns to bog, and so does
tundra over permafrost. Snow that outlasts its summers becomes glaciers, which flow, calve
and lower the sea. Seas have their own salt, and moons raise tides that run high on wide
shelves and in bays. The tests check that water and salt are conserved exactly, and that
Earth's sea, ice, groundwater, soil, air and rivers come out in the right proportions.

Water has its own chemistry. Lakes part into layers in warm seasons and turn over when they
cool. Fertile ones use up the oxygen in their depths, as Lake Victoria did. Rivers carry
nutrients and microbes to the sea. The airless mud of bogs gives off methane, and dead plants
turn to peat there. Salt lakes belong to the strains that evolve to stand brine. The tests check
all of these, and that carbon, nitrogen and phosphorus are conserved.

Life starts as base bacteria (warm-water fermenters) at hydrothermal vents, or with today's
kinds of microbes if the air already holds oxygen. From base bacteria, every other metabolism
has to evolve: methanogenesis, chemosynthesis, anoxygenic and oxygenic
photosynthesis, aerobic respiration, nitrogen fixation and engulfing other cells. Each is a
real reaction with a real energy yield, so what spreads depends on the planet: light,
vents, temperature, nutrients and oxygen. Oxygen comes only from life, poisons the
anaerobes, and may or may not fill the air. The tests check that bacteria spread, new
metabolisms evolve, oxygenic photosynthesis raises O₂, methanogens make methane, carbon
is conserved exactly and runs replay bit for bit.

Colonies of sticky, specialised photosynthetic cells can become multicellular producers.
Plants are cohorts in every cell: light filters down through crowns, carbon costs water
(more in dry air, less with more CO₂), shade leaves are cheap, wood costs more on heavy
worlds, and seeds spread to the next cell. Seeded on modern Earth, forests fill the humid
zones, grass the margins, and deserts and ice stay bare; forests darken the land and draw
down CO₂. From short herbs, tall plants evolve where canopies are dense. Land plants need an
ozone layer first.

Plants live by their water. Dry soil, salt and height all pull on the same thread of water
inside them, and each plant can bear only so much. Roots grow into the topsoil, the subsoil
or down to the water table and share what flows there. Leaves can save water by closing
their pores, concentrating CO₂ (C4) or breathing at night (CAM), and fleshy ones store it.
Air channels let roots live in marshes, salt-proof roots on shores, and floating seeds
travel by river and coast. The tests check that trees root deeper than grass where the two
share dry country, the tallest forests stand where it is wet and mild, cacti keep to dry
country, and saltworts ring salt lakes. Sown with plants of dry land only, a world evolves
its own marsh and shore plants.

The sea holds some sixty times the carbon of the air and makes up for most of what forests
take or volcanoes add, as Earth's does.

Stars are adjustable: type (M to A), mass, brightness and flares, plus an optional second
star, either a close pair the planet circles (two suns that can eclipse) or a distant
companion that lights the night. Light is tracked as a spectrum: microbes and plants carry
pigment genes that evolve to their star's colour, so red-dwarf worlds grow differently
coloured plants and favour infrared-using bacteria; hot or flaring stars need more ozone.

Animals are individuals with real bodies, built from parts: mouth, gut, muscle, legs, fins,
cilia, skeleton, fat, skin, armour, senses and gonads. Their upkeep, heat loss, speed and cost
of walking or swimming come from those parts and the planet's gravity. They eat leaves within
reach, litter, or microbes. Food is real tissue: protein follows its nitrogen, and fibre feeds
only guts slow enough to ferment it, so small bodies can't live on grass. Animals store
glycogen and fat, grow, fill clutches and bear young. They starve when their reserves run
out and age by the energy they turn over. Each carries an exact energy and carbon ledger.
They live on a scaled-down copy of the planet sized to the hardware, each standing for many
real animals in what it eats. The tests check that ledgers balance, fed animals grow up and breed, hungry
ones starve in the time their reserves allow, and runs replay bit for bit.

Their bodies hold water and salt. They lose it through skin, breath, sweat, urine and dung,
and get it by drinking, from food, from burning that food, and as snow. Snails seal their
shells and wait for rain, desert hares never need to drink, river animals dry out in the sea
unless they can pump salt, and nothing mammal-like survives heat in air that is full of
vapour. Lungs, gills and skin set how much power oxygen allows, so animals suffocate on
worlds without it.

The surface they walk on has hollows with lakes and marshes in them, shores, and rivers as
wide, deep and fast as the real ones. An otter swims across at two metres a second while the
current carries it off, a snail stays on its bank, and ice is a bridge for whatever it bears.
Warm bodies shiver and cool down slowly in cold water.

Animals have brains: small networks of neurons that evolve and learn. A brain knows only what
the body's organs tell it (sight and smell to the left and right, thirst, a full gut, the
taste of a mouthful, feeling sick) and can only walk, turn, eat, drink and take to the water.
Neural tissue is costly to keep, and too little of it makes a brain erratic. Leaves can be
poisonous and carry scents that mean nothing by themselves, so every deer has to learn from
falling sick which plants to leave alone. Nothing is scripted: the instincts of the first
snails and deer were raised by selection in a nursery that uses the same physics as the world
(hares borrow the deer's), and from there they evolve. When grassland withers in its dry season, deer walk off to
land that is still green, which nobody told them to do. The tests check that they find food
better than chance, learn to avoid the poisonous one of two plants that differ only in scent,
leave a drought and keep exact books.

Next: evolution and ecology (Phase 6, design §10): predators, mates and new species.

## Build and run

Requires Rust 1.88 or newer.

```sh
cargo test --release --workspace                   # run the test suite
cargo run --release --bin dirtbox -- calibrate     # benchmark this machine, get a recommended population
cargo run --release --bin dirtbox -- calibrate --population 50000
cargo run --release --bin dirtbox -- grid --cells 160000   # geodesic grid statistics
cargo run --release --bin dirtbox -- hwinfo
cargo run --release --bin dirtbox -- climate --preset earth --years 8   # run a climate headless, print zonal means
cargo run --release --bin dirtbox -- life --years 60       # run the microbial era headless (Early Earth)
cargo run --release --bin dirtbox -- life --until oxygenic --structural 5   # fast-forward to a milestone
cargo run --release --bin dirtbox -- life --preset earth --plants mix --years 15   # plant modern Earth and watch
cargo run --release --bin dirtbox -- life --preset earth --plants grass --animals grazer --years 10   # then release snails
cargo run --release --bin dirtbox -- nursery --animals browser --rounds 40 --out deer.brain   # raise a deer's instincts
cargo run --release --bin dirtbox -- geology --preset earth --myr 100 --step 20   # grow a world, then watch its plates
cargo run --release -p dirtbox-viewer               # the 3D globe
```

### Viewer controls

- Drag to rotate, scroll or pinch to zoom, click a cell to select it.
- **View** tab: overlays (satellite, elevation, temperature, rain, wind, clouds, snow and
  ice, rivers, lakes and wetlands, groundwater depth, salinity, glaciers and permafrost,
  tides, climate zones, sunlight, biomass, main metabolism, diversity, methane, dissolved
  oxygen, oxygen deep in lakes, organic food, nutrients, plant leaf cover, canopy height, growth form, leaf colour,
  peat, animal density, and geology: plates and their edges, crust age and thickness, rock, heat
  flow, volcanoes, erosion), wind arrows, relief exaggeration. The satellite view greens with
  vegetation.
- **Life** tab: the biosphere's numbers, which metabolisms exist and when they appeared,
  the most common strains, an event log, a button to seed microbes, and
  **fast forward** to a milestone (e.g. oxygenic photosynthesis or oxygen in the air).
  Selecting a cell lists the strains living in its sea or soil, marshes and lakes; hover one
  for its genome.
  A **Plants** section shows plant carbon, cover, forests, growth forms and the most common
  lineages, a plant time-lapse slider, and a god tool to plant moss, grass or trees on all
  land. Selecting a cell lists its plant cohorts.
  An **Animals** section (once there are plants) shows the population, lineages, mean mass,
  births, causes of death, how many have shut down, generations, diet and the size of the
  living surface, and releases snails, deer, desert hares or filter feeders into the selected
  cell or where food is richest. Selecting a cell lists its animals (mass, age, fat, water,
  body temperature); hover one for how its body handles water.
- **Planet** tab: edit the star (type, mass, brightness, flares), add a second star (close
  pair or distant companion), add moons, and edit the orbit, tilt, rotation, size, the
  sea's salt and the atmosphere live.
  The globe is lit by each star in its own colour. Presets include *Twin suns* and *Second
  sun far away*.
- **Geology** tab: what the plates are doing, a jump of up to hundreds of millions of years,
  plate speed, the carbon–silicate cycle, inner heat, and tools that act on the selected
  cell: nudge or split its plate, place a hotspot, pour out a flood basalt or set off a
  supervolcano. The event log lists rifts, eruptions and earthquakes; click one to see where.
- **Terraform** tab: turn the brush on, then left-drag to raise, lower, smooth or
  flatten (right-drag rotates). The sea-level slider floods or drains the planet.
- **New world…**: pick a preset, seed and grid size, whether to start with life, and whether
  the land has a tectonic history (up to about a minute to grow) or is random (quick).
  New worlds default to Early Earth with base bacteria.
- Space pauses and resumes. The speed buttons set sim seconds per real second. At
  high speeds the climate takes day-long steps, without day and night (the date's tooltip
  says so).
- **Settings** tab: mutation and structural-mutation multipliers (0–100×) to speed up
  or freeze evolution.
- On first launch the Performance window opens. Run calibration and pick a
  population budget. The choice is remembered.

The viewer needs OpenGL 3.3. On Linux it also needs the standard desktop
libraries `libxkbcommon-x11` and `libGL`, which almost every desktop install
already has.
