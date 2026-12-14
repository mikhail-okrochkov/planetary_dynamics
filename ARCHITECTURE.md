# planetary_dynamics: architecture

Physically checked simulations of planetary and star systems, each validated
against real data (ephemerides, astrometry, transit times), plus one
interactive 3D web viewer for all of them. This is the top-level document:
every other document is linked from here.

## Documents

| Document | What it covers |
|---|---|
| [CLAUDE.md](CLAUDE.md) | Goals, tooling, physics and numerical conventions, figure and writing rules |
| [IDEAS.md](IDEAS.md) | Backlog of candidate simulations |
| [web/README.md](web/README.md) | The web viewer: running it, the system data format, generic behaviour, controls |
| [Solar system](simulations/solar_system/README.md) | Sun-only vs N-body vs general relativity against JPL; the full 44-body model; interstellar objects; viewer notes |
| [Alpha Centauri](simulations/alpha_centauri/README.md) | α Cen A, B, Proxima and Proxima's planets from published orbits; Proxima's orbit Monte Carlo; viewer notes |
| [Sirius](simulations/sirius/README.md) | Sirius A and the white dwarf B against 20 years of Hubble astrometry; viewer notes |
| [TRAPPIST-1](simulations/trappist1/README.md) | Seven planets from transit timing against 447 transit times; the resonant chain; viewer notes |
| [TRAPPIST-1 data](simulations/trappist1/data/README.md) | Provenance and format of Agol et al. 2021's files |
| [Texture credits](web/public/textures/CREDITS.md) | Sources and licences of the planet textures |

## Systems

| System (`id`) | Bodies | Initial conditions | Checked against | Frame |
|---|---|---|---|---|
| Solar system (`solar_system`) | Sun, planets, 17 moons, dwarf planets, asteroids, comets, interstellar objects (44) | JPL Horizons (DE441) | JPL ephemeris | ecliptic J2000, heliocentric output |
| Alpha Centauri (`alpha_centauri`) | A, B, Proxima, Proxima b and d | published visual orbit (Akeson et al. 2021), Proxima's position and velocity (Kervella et al. 2017), planet orbits (Faria et al. 2022) | ALMA and historical astrometry | sky frame |
| Sirius (`sirius`) | A, B | published visual orbit (Bond et al. 2017) | Hubble astrometry 1997–2016 | sky frame |
| TRAPPIST-1 (`trappist1`) | star + 7 planets | transit-timing model (Agol et al. 2021) | 447 transit times 2015–2019 | sky frame, edge-on |

Sky frame: x = west, y = north, z = toward the Sun; origin at the system's
barycenter. Units in the simulations: AU and days, GM in AU³/day²
(`physics.systems`).

## How the pieces fit

```
simulations/<id>/catalog.py     bodies (physics.systems.Body) + cited published values
        │
simulations/<id>/system.py      frame and initial states; wraps physics.systems.simulate
        │
        ├── run.py              validation checks → outputs/results.md + figures (PNG + SVG)
        │
        └── export_web.py       physics.web_export.write_system / write_fixture
                │
                ├── web/public/data/systems/<id>.json      system data for the viewer
                ├── web/public/data/systems.json           index for the system picker
                └── web/src/physics/__fixtures__/<id>_reference.json
                                                           Python trajectory for the TS tests
web/ (Vite + TypeScript + Three.js)
        loads ?system=<id>, integrates live with a TS port of src/physics,
        tested against every fixture (npm test)
```

The viewer contains no system-specific code: everything (origin, views,
time steps, descriptions, reference orbits) comes from the data file. Its
format is documented in `src/physics/web_export.py`.

## Shared physics library (`src/physics`, package `physics`)

| Module | Contents |
|---|---|
| `gravity.py` | Newtonian gravity by direct summation (accelerations, field, potential), J2 oblateness, 1PN general relativity from one host |
| `integrators.py` | Fixed-step symplectic integrators: leapfrog, Yoshida 4th order (optional velocity-dependent kick, for GR), multirate (multiple time steps for moon systems) |
| `kepler.py` | Orbital elements ↔ state vectors, exact two-body propagation |
| `systems.py` | `Body` record; hierarchical systems (fast groups from each body's `parent`); `simulate`, `total_energy` |
| `visual_binary.py` | Published visual-binary orbits (Thiele–Innes) → 3D states in the sky frame; separation and position angle |
| `web_export.py` | Writes a system for the viewer, and the TypeScript test fixture |
| `units.py` | Unit systems (SI, solar, galactic) |

Rules (from CLAUDE.md): gravity only computes forces, and integration lives
in its own module. Code moves into `src/` once a second simulation needs it.
The browser physics (`web/src/physics`) must stay a faithful port, tested
against Python.

## Tests

- `uv run pytest`: `tests/` covers the physics library (gravity, integrators,
  J2 and multirate, GR, Kepler, systems, visual binaries, units).
- `npm test` in `web/`: the TypeScript integrator matches each system's Python
  fixture (positions within the exporter's tolerance, the same energy error),
  is time-reversible, and reproduces each system's periods.
- Each simulation's `run.py` holds its validation against real data. The
  results are recorded in that system's README.

## Adding a system

1. Create `simulations/<id>/` with `catalog.py` (cited values), `system.py`
   (initial states), `run.py` (at least one check against data, or a
   conservation law), `export_web.py` and `README.md` (question, model,
   assumptions, validation, results, and a "Web viewer" section).
2. Run `export_web.py`. The system joins the viewer's picker and the web tests
   automatically.
3. Add the system to the tables in this document.

## Repository layout

```
ARCHITECTURE.md      this document
CLAUDE.md            conventions for working in the repo
IDEAS.md             backlog of candidate simulations
src/physics/         shared physics library (see above)
tests/               pytest tests for src/ and physics sanity checks
simulations/<id>/    one directory per system:
  catalog.py         bodies + cited values
  system.py          frame, initial states, simulate wrapper
  run.py             validation checks and figures
  export_web.py      data + test fixture for the web viewer
  README.md          question, assumptions, how to run, validation, results, viewer notes
  data/              committed input data (where needed)
  outputs/           generated figures and results.md (gitignored unless published)
  solar_system/      the first system, laid out differently: full_system.py
                     (multirate + J2 + GR model) instead of system.py, plus
                     missing_physics.py, interstellar.py, horizons.py (cached JPL
                     client), reference_data.py (info-card orbits), descriptions.py
  alpha_centauri/    also: Proxima Monte Carlo in run.py
  trappist1/data/    Agol et al. 2021 model, transit times (see its README)
web/                 Vite + TypeScript + Three.js viewer (see web/README.md)
posts/<slug>/        (planned) drafts of write-ups, linking to simulation outputs
```
