# Solar system: Sun-only vs N-body vs general relativity

**Question:** how well does gravity reproduce the real motion of the planets?
How much do the planets pull on each other, and what does Einstein add to
Newton? Three models start from the same real JPL positions and are compared
with the JPL ephemeris:

- **Sun-only:** each planet feels only the Sun, so every orbit is a fixed
  Kepler ellipse.
- **N-body:** the Sun, the eight planets and the Moon all attract each other
  (Newtonian gravity).
- **N-body + GR:** as N-body, plus general relativity.

## Run

```bash
uv run simulations/solar_system/run.py                          # J2000, 25 years (~3 min)
uv run simulations/solar_system/run.py --epoch 2026-10-31 --years 50
uv run simulations/solar_system/run.py --animate                # + inner_planets.gif
uv run simulations/solar_system/missing_physics.py              # one effect at a time (~7 min)
```

Initial states and reference positions come from the
[JPL Horizons API](https://ssd-api.jpl.nasa.gov/doc/horizons.html) (DE441
ephemeris) and are cached in `data/` (committed, so default runs work
offline). A new epoch or duration fetches and caches new data.

Outputs (`outputs/`, gitignored): `orbits.png/svg`, `orbits_3d.png/svg`,
`error_vs_jpl.png/svg`, `results.md` (error tables for all three models),
optionally `inner_planets.gif`, and from `missing_physics.py`:
`missing_physics.png/svg`, `missing_physics.md`.

## Model

- Ecliptic and equinox of J2000; AU and days (TDB). Results are reported
  heliocentric (relative to the Sun), like the JPL reference.
- **Sun-only:** heliocentric; planet *i* feels **a** = −μᵢ **r** / r³ with
  μᵢ = GM☉ + GMᵢ, the exact motion of an isolated Sun–planet pair.
- **N-body:** Newtonian gravity between all pairs
  (`physics.gravity.accelerations`), integrated in the barycentric frame.
  Heliocentric states from Horizons are shifted so total momentum is zero.
  Planets other than Earth are planetary-system **barycenters** (planet +
  moons). Earth and Moon are separate bodies, because the Earth–Moon
  barycenter does not move like a point mass (see
  [Missing physics](#missing-physics-relativity-and-the-moon)); "Earth" in the
  results is their barycenter, like JPL's body 3.
- **GR:** the Sun's first post-Newtonian correction on every body
  (`physics.gravity.gr_accelerations`), details below.
- GM values from DE440 (Park et al. 2021).
- Integrator: 4th-order symplectic (Yoshida 1990), fixed step dt = 0.03125 d.

**Neglected:** asteroids (tested in `missing_physics.py`: ~1 km over 25
years), relativistic planet–planet terms, the Sun's oblateness, solar mass
loss, the rest of the asteroid belt and the Kuiper belt.

## Validation

1. **Orbit geometry.** Osculating elements at J2000 match Standish's J2000
   mean elements: inclinations to ≤ 0.002°, inner-planet a and e to ~1e-4.
2. **Integrator error.** Estimated by rerunning at 2·dt: for a 4th-order
   method, error(dt) ≈ |x(dt) − x(2dt)| / 15. In the Sun-only model this
   estimate matches the *exact* Kepler solution (430 / 3.8 / 0.46 km vs exact
   427 / 3.85 / 0.458 km for Mercury / Venus / Earth at dt = 0.125 d).
   For N-body + GR at dt = 0.03125 d it is 1.7 km for Mercury after 25 years
   and ≤ 0.015 km for the others. (At 0.0625 d Mercury's would be ~27 km,
   larger than its physics error, hence the smaller default step.)
3. **Conservation.** Total energy is conserved to ~1e-13 over 25 years
   (N-body) and ~7e-12 with GR, where the conserved quantity includes the
   1PN energy term.
4. **General relativity** (`tests/test_gr.py`). Around a point mass the
   correction makes the perihelion advance by 6πGM/(c²a(1−e²)) per orbit
   (43″/century for Mercury); the simulated advance matches this to < 1%.
   The integrator stays 4th order with the velocity-dependent force (tested
   on a problem with an exact solution), and the 1PN energy is conserved.
5. **Against JPL.** See below.

## Results (J2000 + 25 years)

Position error vs JPL after 25 years (`outputs/results.md`, figure
`outputs/error_vs_jpl.png`):

| Planet | Sun-only | N-body | N-body + GR |
|---|---|---|---|
| Mercury | 59,000 km | 2,215 km | 0.2 km |
| Venus | 294,000 km | 2,308 km | 0.6 km |
| Earth | 138,000 km | 1,526 km | 2.5 km |
| Mars | 209,000 km | 895 km | 4.4 km |
| Jupiter | 4.7 million km | 131 km | 5.5 km |
| Saturn | 57 million km | 65 km | 3.4 km |
| Uranus | 7.6 million km | 25 km | 18 km |
| Neptune | 11.8 million km | 27 km | 24 km |

The same as direction errors, seen from the Sun:

| Planet | Sun-only | N-body | N-body + GR |
|---|---|---|---|
| Mercury | 3.1′ | 6.5″ | 0.0004″ |
| Venus | 9.4′ | 4.4″ | 0.001″ |
| Earth | 3.2′ | 2.1″ | 0.004″ |
| Mars | 3.0′ | 0.8″ | 0.003″ |
| Jupiter | 21′ | 0.04″ | 0.002″ |
| Saturn | 2.3° | 0.009″ | 0.0005″ |
| Uranus | 8.9′ | 0.0008″ | 0.0003″ |
| Neptune | 6.4′ | 0.0005″ | 0.0004″ |

## Findings worth writing about

- **Newton gets close; Einstein closes the gap.** Newtonian N-body gravity
  reproduces JPL to tens of km for the outer planets over 25 years and to
  about 1,000–2,000 km (a few arcseconds) for the inner planets. Adding
  general relativity brings every planet from Mercury to Saturn within 6 km
  of JPL: a few thousandths of an arcsecond.
- **The planets' pull on each other matters a lot:** removing it raises the
  error 25–230× for the inner planets and 10⁴–10⁶× for the outer ones.
- **The Sun-only model's outer-planet error is mostly a frame effect.**
  Jupiter swings the Sun around by about a solar radius, so heliocentric
  velocities include that wobble. That makes Saturn's starting orbit look
  0.5% too big (a = 9.582 vs 9.537 AU) and its period 0.7% too long. A test
  with Kepler orbits in Jacobi coordinates (each planet orbits the
  barycenter of the Sun plus all planets interior to it) cut Saturn's
  25-year error from 57 to 12 million km.
- **GR is not only Mercury's perihelion.** It slightly changes every
  planet's orbital rate; for Venus and Mars that is almost all of their
  Newtonian error. See [Missing physics](#missing-physics-relativity-and-the-moon).
- **Stability:** the integrator is symplectic, so energy error stays bounded
  however long it runs. On timescales beyond ~5–10 million years the real
  solar system is chaotic, so exact positions can't be predicted by *any*
  model. That's physics, not a numerical artefact.

---

# Missing physics: relativity and the Moon

`missing_physics.py` starts from the plain Newtonian model (Sun + 8
planet-system barycenters, Earth–Moon as one point), switches on each
candidate missing effect, and compares every variant with JPL (J2000 + 25
years, dt = 0.03125 d). This is how the effects now included in `run.py`
were found:

- **General relativity:** the first post-Newtonian correction from the Sun,
  treating each other body as a test particle in its field
  (`physics.gravity.gr_accelerations`; Anderson et al. 1975, ApJ 200, 221).
  It depends on velocity, so the integrator's kicks solve for it implicitly
  (`integrate(..., accel_v=...)`), which keeps the method time-symmetric and
  4th order. Relativistic terms between planets are left out.
- **Separate Moon:** Earth and Moon as two bodies (body-center states from
  Horizons) instead of one point at their barycenter. Errors are still
  measured for the barycenter.
- **Asteroids:** Ceres, Vesta, Pallas and Hygiea as massive bodies (GMs in
  `catalog.py`). JPL's DE441 includes 343 asteroids plus a Kuiper belt ring.

| Planet | Newton | + asteroids | + GR | + GR + Moon | + GR + Moon + asteroids |
|---|---|---|---|---|---|
| Mercury | 2,215 km | 2,215 | 0.2 | 0.2 | 0.3 |
| Venus | 2,308 | 2,308 | 0.7 | 0.6 | 0.7 |
| Earth | 1,399 | 1,401 | **2,922** | 2.5 | 0.4 |
| Mars | 896 | 897 | 5.2 | 4.4 | 4.7 |
| Jupiter | 131 | 126 | 5.5 | 5.5 | 11 |
| Saturn | 65 | 58 | 3.4 | 3.4 | 4.2 |
| Uranus | 25 | 23 | 18 | 18 | 14 |
| Neptune | 27 | 32 | 24 | 24 | 30 |

Errors after 25 years. Mercury's integrator error (estimated from a rerun at
2·dt) is about 2 km, so its sub-km residual is at the numerical limit; for the
other planets the integrator error is < 0.02 km. Output:
`outputs/missing_physics.png`.

**Findings worth writing about:**

- **Mars's error was relativity, not asteroids.** The four largest asteroids
  move Mars by about 1 km over 25 years; GR takes it from 896 km to 5 km.
  The 1PN correction does more than turn Mercury's perihelion: it changes
  every planet's orbital rate slightly (for Mars by about 5 parts in 10⁸,
  a few times GM☉/(c²a)), and over 13 Mars orbits that adds up to ~900 km
  along the orbit.
- **Venus is the cleanest case:** 2,308 km → 0.7 km with one physical effect.
  Its orbit is nearly circular, so this is almost all the period change, not
  perihelion precession.
- **Adding GR alone makes Earth worse** (1,399 → 2,922 km). The
  Earth–Moon barycenter is not a point mass: the Sun pulls a little harder on
  whichever of the two is nearer, a tidal effect that on average shifts the
  barycenter's orbital rate. In the Newtonian model that error happened to
  partly cancel the missing GR. With both effects included, Earth is at
  2.5 km, and the asteroids take it to 0.4 km.
- **What is left** is a few km for Mars (oscillating with its 1.9-year
  orbital period) and 5–30 km for the giant planets, where adding
  only four asteroids slightly worsens Jupiter and Neptune. Likely candidates
  are the rest of the asteroid belt, the Kuiper belt, and Pluto. Not tested.

---

# Full system: moons, dwarf planets, asteroids, comets

`full_system.py` extends the N-body model to 44 bodies (`catalog.py`, with
sources for every mass and parameter):

- Sun and 8 planets (body centers, not system barycenters)
- Moons: the Moon; Phobos, Deimos; Io, Europa, Ganymede, Callisto; Titan,
  Rhea, Iapetus, Dione; Titania, Oberon, Umbriel, Ariel; Triton, Proteus, Nereid
- Dwarf planets / TNOs: Pluto (Pluto–Charon barycenter), Ceres, Eris, Haumea,
  Makemake, Gonggong, Sedna
- Asteroids: Vesta, Pallas, Hygiea, Eros, Bennu, Apophis; comet 1P/Halley
- Interstellar objects: 1I/ʻOumuamua, 2I/Borisov, 3I/ATLAS (hyperbolic)

```bash
uv run simulations/solar_system/full_system.py                  # 1 year (~4 min)
uv run simulations/solar_system/full_system.py --compare-no-j2  # also point-mass planets
uv run simulations/solar_system/full_system.py --no-gr          # Newtonian gravity only
uv run simulations/solar_system/interstellar.py                 # interstellar objects vs JPL (~10 s)
uv run simulations/solar_system/export_web.py                   # data for the web viewer
```

## Model

- **Masses:** every body with a measured GM attracts every other body. Bodies
  without one (Eris, Haumea, Makemake, Gonggong, Sedna, Apophis, Halley,
  Nereid, the interstellar objects) are massless test particles.
- **Multiple time steps (r-RESPA):** Phobos orbits in 7.7 h, much shorter
  than the 1.5 h outer step can handle. Each planet and its moons form a
  "fast group" that takes its own small steps (320 per orbit of its fastest
  moon) for the forces *inside* the group; everything else gets the outer
  step. The scheme is symplectic, time-reversible and 4th order
  (`physics.integrators.integrate_multirate`, tested for order and
  energy conservation).
- **Planetary oblateness (J2):** planets are flattened by their spin, and
  their moons feel it (`physics.gravity.j2_accelerations`, with the reaction on
  the planet so momentum is conserved). Spin axes are the IAU poles.
- **General relativity** (on by default): the Sun's 1PN correction on every
  body, as in `missing_physics.py`, applied in the outer (slow) kicks
  (`integrate_multirate(..., slow_accel_v=...)`). For moons it is sampled at
  the outer step; its effect on their orbits around their planets is far
  below the J2 errors.

## Results vs JPL after 1 year

| | With J2 | Point-mass planets |
|---|---|---|
| Planets | ≤ 1 km (Mercury–Jupiter), 15–500 km (Saturn–Neptune) | same, Jupiter 30 km |
| Moon | 4 km | 27 km |
| Io / Europa / Ganymede / Callisto | 0.19° / 0.02° / 6 km / 1 km | 92° / 23° / 3.7° / 0.5° |
| Titan / Rhea / Dione / Iapetus | 0.05° / 0.03° / 0.15° / 42 km | 0.9° / 19° / 60° / 0.02° |
| Uranus's moons | ≤ 0.09° | up to 10° |
| Triton / Proteus | 85 km / 0.28° | 0.8° / 55° |
| Phobos / Deimos | **12° / 4.7°** | 40° / 8° |
| Dwarf planets, asteroids, Halley | ≤ 6 km | same |

Both columns include general relativity. Angles are the direction error
seen from the planet. Energy (including the 1PN term) is conserved to 1.3e-12.
Before GR was added, the planets were at 1–500 km and the minor bodies at
≤ 125 km; the moons' errors are set by J2 and the planets' gravity fields and
did not change. Saturn's and Uranus's larger errors are for the planet
center; a likely cause (not tested) is moons the model leaves out (Saturn's
Tethys, Enceladus and Mimas; Uranus's Miranda), so the planet's wobble around
its system barycenter is incomplete.

**Finding worth writing about:** without J2, the inner moons of the giant
planets drift tens of degrees per year (Io 92°). A planet's flattening is
one number, and it is the difference between a toy and a match to JPL.

## Interstellar objects

`interstellar.py` starts from the JPL states at J2000 (as the web viewer
does), integrates the Sun, the 8 planet-system barycenters and the three
objects with gravity only (Yoshida 4, dt = 0.0625 d), both Newtonian and
with general relativity, and compares with JPL every 10 days until 2026-09-21
(with GR):

| Object | Distance at end | Error at end | Max direction error (from the Sun) |
|---|---|---|---|
| 1I/ʻOumuamua | 54.5 AU | 14.0 million km (0.17%) | 0.28° |
| 2I/Borisov | 48.4 AU | 1.3 million km (0.018%) | 0.026° |
| 3I/ATLAS | 11.5 AU | 67,000 km (0.004%) | 0.008° |

Halving the step changes these by < 0.001%, so the differences are not
numerical. GR changes them by at most 0.02% (ʻOumuamua: 2,500 km of 14
million): an object that passes the Sun once feels GR only briefly near
perihelion, whereas the planets accumulate it orbit after orbit. They are the non-gravitational accelerations in JPL's orbit
solutions, which our model leaves out: comet outgassing for Borisov and
ATLAS, and for ʻOumuamua the small outward push measured after its perihelion
(Micheli et al. 2018, Nature 559, 223) that made it famous, since no coma was
seen. The J2000 starting states are JPL's own backward extrapolations (the
objects were found in 2017, 2019 and 2025), so this measures the effect of
the missing forces, not where the objects really were in 2000. Output:
`outputs/interstellar_errors.png`.

## Open question: Mars's moons

Phobos and Deimos drift several degrees per year even with J2, and the error
does not converge with smaller steps (it is physical, not numerical). Checks
so far: Mars's pole matches the precession axis of Phobos's orbit in the
JPL data to 0.01°; scaling Mars's J2 brings Phobos into line near ×1.04 but
makes Deimos worse, so a wrong J2 value is not the explanation. Phobos's
along-track error grows linearly (an orbital-rate mismatch of 3e-5). The
JPL Mars satellite ephemeris uses Mars's full gravity field and pole motion;
the missing piece is likely there. Not yet resolved.

## Known limitations

- Fixed outer step: close planetary encounters are not resolved. Apophis's
  2029 Earth flyby (38,000 km) would need adaptive steps to follow correctly.
- No comet outgassing or other non-gravitational forces (see Interstellar
  objects above), no relativistic terms beyond the Sun's 1PN correction, no Charon (Pluto is the
  system barycenter), no J4 or higher harmonics.

## Web viewer

The default system in the viewer. For the viewer in general (controls, time,
info cards), see [web/README.md](../../web/README.md).

Sun, planets, 17 major moons, dwarf planets, notable asteroids, Halley's
comet and the three known interstellar objects (44 bodies), integrated live with the same multiple-time-step + J2
scheme as `full_system.py` (`web/src/physics/multirate.ts`;
matches Python to < 10 m for every body after 20 days), including general
relativity: the Sun's first post-Newtonian correction on every body, solved in
the outer kicks like the Python version. It is what brings Mercury, Venus and
Mars to within a few km of JPL over decades (see `missing_physics.py`). The
speed of light comes from the exported data (`cLight`, from astropy).

- Initial conditions: `web/public/data/systems/solar_system.json`, exported from the JPL
  Horizons cache by `uv run simulations/solar_system/export_web.py`. That
  script also writes `web/src/physics/__fixtures__/solar_system_reference.json`, the Python
  trajectory the TypeScript integrator is tested against.
- Time step: 0.0625 d outer, 320 inner steps per orbit of each planet's
  fastest moon. Physics gets an 8 ms budget per frame: at high playback speed
  the outer step grows (up to 0.125 d), then moon accuracy drops (down to 64
  steps/orbit), and only then is the speed capped ("max speed"). The Physics
  panel shows the current values. Roughly 1 simulated year per second at full
  accuracy on a laptop CPU.
- Moons are drawn relative to their planet (vertical exaggeration does not
  distort their orbits). **Spread moons** (on by default): when zoomed out,
  true moon distances would put every moon inside its planet's enlarged disk,
  so distances are log-compressed (innermost moon just outside the disk, a
  fixed number of pixels per doubling of distance). Directions stay true, and
  true distances take over as you zoom in. Moon labels appear once the true
  orbits are clearly visible. Toggle moons / dwarf planets / asteroids /
  comets / interstellar objects / spreading in the panel.
- Interstellar objects (1I/ʻOumuamua, 2I/Borisov, 3I/ATLAS) are massless test
  particles on hyperbolic orbits, drawn as open paths out to 100 AU (or 1.25×
  their current distance). Gravity only: JPL's solutions include
  non-gravitational forces, which shift ʻOumuamua by 0.28° (as seen from the
  Sun) by 2026 when integrated from the J2000 snapshot; the others by < 0.03°
  (`simulations/solar_system/interstellar.py`).
- Positions are heliocentric (Sun at origin), ecliptic J2000, 1 scene unit = 1 AU,
  +z = ecliptic north.
- Bodies are textured spheres lit by the Sun, with spin axes from the IAU pole
  directions (correct axial tilts, Saturn's ring plane, Uranus on its side).
  Each body keeps a minimum on-screen size and reaches its true size when you
  follow it and zoom in. The "Planet size" slider scales that minimum.
- Only the Sun glows (selective bloom); stars, planets, and orbits render crisp.
- Textures (Sun, planets, Moon): [Solar System Scope](https://www.solarsystemscope.com/textures/),
  CC BY 4.0. Other moons and minor bodies are plain coloured spheres. See [CREDITS.md](../../web/public/textures/CREDITS.md); credited in the page footer.

**Info-card sources** (`reference_data.py`): Standish J2000 mean elements +
JPL Horizons (planets); JPL satellite mean elements with periods measured as
mean sidereal periods from the JPL ephemeris (moons); JPL Small-Body Database
heliocentric elements (asteroids); JPL Horizons *barycentric* elements for
objects beyond Neptune and Halley (heliocentric elements of slow, distant
bodies are distorted by the Sun's wobble: Sedna's period is 11,400 yr
barycentric vs 12,900 yr heliocentric). Physical data come from the JPL masses
and radii. Interstellar objects show perihelion, perihelion date, eccentricity
and the hyperbolic excess speed (speed far from the Sun) instead of aphelion
and period.
