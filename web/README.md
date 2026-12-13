# Web viewer

Interactive 3D front end for the simulations, built with Vite + TypeScript +
Three.js. The physics runs live in the browser: a TypeScript port of
`src/physics` (N-body gravity + Yoshida 4th-order integrator), tested against
the Python implementation.

## Run

```bash
cd web
npm install        # first time only
npm run dev        # http://localhost:5173
npm test           # physics tests (vitest), incl. comparison with Python
npm run build      # static site in web/dist/ (relative paths; works on GitHub Pages)
```

Node.js is installed with nvm (`nvm use 22`).

## Solar system viewer

Sun, planets, 17 major moons, dwarf planets, notable asteroids, Halley's
comet and the three known interstellar objects (44 bodies), integrated live with the same multiple-time-step + J2
scheme as `simulations/solar_system/full_system.py` (`src/physics/multirate.ts`;
matches Python to < 10 m for every body after 20 days), including general
relativity: the Sun's first post-Newtonian correction on every body, solved in
the outer kicks like the Python version. It is what brings Mercury, Venus and
Mars to within a few km of JPL over decades (see `missing_physics.py`). The
speed of light comes from the exported data (`cLight`, from astropy).


- Initial conditions: `public/data/solar_system.json`, exported from the JPL
  Horizons cache by `uv run simulations/solar_system/export_web.py`. That
  script also writes `src/physics/__fixtures__/nbody_reference.json`, the Python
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
  CC BY 4.0. Other moons and minor bodies are plain coloured spheres. See `public/textures/CREDITS.md`; credited in the page footer.

**Time:** the HUD shows the simulated UTC date and time and how far that is
from now. Speeds run from **Real time** (1 s = 1 s) to 100 years per second;
each frame integrates exactly the elapsed simulated time, so motion is smooth
even at real time. **Today** (T) jumps to the current UTC time and enters
**live** mode, which tracks the wall clock every frame (also after the tab was
asleep); any manual speed, direction, pause or reset leaves live mode. To
start near today without integrating decades, the data file holds a second
JPL snapshot (`RECENT_EPOCH` in `export_web.py`, currently 2026-10-01): Today
resets to the latest snapshot before now and integrates the remainder.
UTC uses TDB − UTC = 69.184 s (exact since the 2017 leap second).

Controls: Space play/pause, R reverse time, T today (live), `[` / `]`
halve/double speed, Home back to J2000, Esc closes the info card. Drag to pan, right-drag (or
Shift/Ctrl + drag) to rotate, scroll or pinch to zoom; on touch, one finger pans and two
fingers zoom and rotate. Double-click a body to center the camera on it and follow it
(panning away keeps the view moving with it; double-click again to re-center).

**Info cards:** click any body (or its label) for a card with a short
description, physical data from the JPL mass and radius (mass, density,
surface gravity, escape velocity, axial tilt), and **published reference
orbital data** (semi-major axis, eccentricity, inclination with its reference
plane, perihelion/aphelion, sidereal period) with the source and epoch on the
card. A separate **Now** section shows the current distance and speed from the
simulation (the only live values; useful for eccentric orbits, where a mean
speed says little). Sources (`simulations/solar_system/reference_data.py`):
Standish J2000 mean elements + JPL Horizons (planets); JPL satellite mean
elements with periods measured as mean sidereal periods from the JPL ephemeris
(moons); JPL Small-Body Database heliocentric elements (asteroids); JPL Horizons
*barycentric* elements for objects beyond Neptune and Halley (heliocentric
elements of slow, distant bodies are distorted by the Sun's wobble: Sedna's
period is 11,400 yr barycentric vs 12,900 yr heliocentric). Interstellar
objects show perihelion, perihelion date, eccentricity and the hyperbolic
excess speed (speed far from the Sun) instead of aphelion and period. Picking is done in screen space
with a generous hit radius, so small moons are easy to click.

## Layout

```
src/physics/   multirate.ts (hierarchical N-body + J2, used by the viewer), nbody.ts
               (plain N-body + Yoshida), kepler.ts (orbit ellipses and hyperbolas), tests
src/sim/       solarSystem.ts: loads data, playback clock, step-size control
src/render/    scene.ts (camera, selective bloom, stars, orbit lines),
               bodies.ts (textured planets, spin axes, Saturn's rings)
src/main.ts    UI wiring and main loop
```
