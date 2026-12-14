# Web viewer

Part of [planetary_dynamics](../ARCHITECTURE.md).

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

## Star systems

Every system is a data file, and the viewer contains no system-specific
code. Pick a system from the menu next to the title, or link to one directly
with `?system=<id>` (e.g. `?system=alpha_centauri`). Switching reloads the
page.

- `public/data/systems.json`: the index (id, name, menu order).
- `public/data/systems/<id>.json`: one system. It holds the bodies (kind, parent, what
  their orbit is drawn around, GM, radius, colour, spin axis, description,
  notes, published orbit) and starting snapshots. It also holds the fast groups for the
  multiple-time-step integrator, plus viewer settings: display origin, camera
  "up", size, view presets, starting playback speed, time steps, and the speed of
  light (0 = Newtonian).
  The format is documented in `src/physics/web_export.py`.
- Each `simulations/<id>/export_web.py` writes its file through
  `physics.web_export.write_system`, which also updates the index. It writes a
  Python reference trajectory to `src/physics/__fixtures__/<id>_reference.json`
  too. `npm test` runs the TypeScript integrator against every system in the
  index, to the tolerance the exporter sets (10 m for the solar system; 0.5 km
  for α Cen, where Proxima's planets are 5,000 AU from the origin and float64
  round-off is ~10⁻¹⁰). The energy error must also match Python's.

To add a system: give it a directory under `simulations/` with an
`export_web.py`, then run it.

Generic behaviour, driven by the data:
- **Several stars:** each star has its own light (optionally with a range, so it
  lights only its neighbourhood), colour, glow and size. Untextured stars glow
  like the Sun (bloom luminance ~1) scaled by sqrt(R / R☉): A ×1.1, B ×0.93,
  Proxima ×0.39. On-screen minimum size follows the same factor. A display
  choice, not photometry.
- **Satellites** (any body with a `parent`: moons, and planets of a star that
  isn't at the display origin, like Proxima b and d) are drawn relative to their
  host and spread out when zoomed out, as described for moons below.
- **Binary stars** (two stars that orbit each other, like α Cen A and B) are
  pushed apart about their barycenter when zoomed out, to at least
  2 × (sum of the disc radii) + 10 px on screen, so both discs and labels stay
  visible instead of one merged glow. The spread scales with (r/a)^0.3, so
  periastron and apastron still differ; their orbit lines are spread by the
  same factor. The barycenter, and so everything else in the system, stays in
  its true place. True separations take over as you zoom in. Part of the
  "Spread" toggle.
- **Orbits around several bodies:** a body's orbit is drawn around the
  barycenter of its `around` list (Proxima around A+B). Stars in a multiple
  system are drawn on their paths around the shared barycenter, so A's and B's
  ellipses share a focus.
- **Display origin:** any body or barycenter (the Sun; the A+B barycenter).
  It appears in the Follow menu when it isn't a single body.
- Views, kind toggles (only kinds the system has), the vertical-exaggeration
  slider (only where z is "up", not a line of sight), title, credits and info
  card text all come from the data.

## Time, controls and info cards

**Time:** the HUD shows the simulated UTC date and time and how far that is
from now. Speeds run from **Real time** (1 s = 1 s) to 100 years per second
(each system sets its starting speed); each frame integrates exactly the
elapsed simulated time, so motion is smooth even at real time. Physics gets an
8 ms budget per frame: at high speed the outer step grows (up to the system's
`maxDt`), then moon accuracy drops, and only then is the speed capped ("max
speed"). The Physics panel shows the current values. **Today** (T) jumps to
the current UTC time and enters **live** mode, which tracks the wall clock
every frame (also after the tab was asleep); any manual speed, direction,
pause or reset leaves live mode. To start near today without integrating
decades, each data file holds a second snapshot (`RECENT_EPOCH` in each
`export_web.py`, currently 2026-10-01): Today resets to the latest snapshot
before now and integrates the remainder. UTC uses TDB − UTC = 69.184 s (exact
since the 2017 leap second).

**Controls:** Space play/pause, R reverse time, T today (live), `[` / `]`
halve/double speed, Home back to the start date (the first snapshot), Esc
closes the info card. Drag to pan, right-drag (or Shift/Ctrl + drag) to
rotate, scroll or pinch to zoom; on touch, one finger pans and two fingers
zoom and rotate. Double-click a body to center the camera on it and follow it
(panning away keeps the view moving with it; double-click again to
re-center).

**Info cards:** click any body (or its label) for a card with a short
description, physical data from the mass and radius (mass, density, surface
gravity, escape velocity, axial tilt where known), and **published reference
orbital data** (semi-major axis, eccentricity, inclination with its reference
plane, periapsis/apoapsis, period) with the source and epoch on the card. A
separate **Now** section shows the current distance and speed from the
simulation (the only live values). Each system's README lists its sources.
Picking is done in screen space with a generous hit radius, so small bodies
are easy to click.

## Systems

System-specific viewer notes (frames, views, time steps, sources) are in each
system's README, under "Web viewer":

- [Solar system](../simulations/solar_system/README.md#web-viewer)
- [Alpha Centauri](../simulations/alpha_centauri/README.md#web-viewer)
- [Sirius](../simulations/sirius/README.md#web-viewer)
- [TRAPPIST-1](../simulations/trappist1/README.md#web-viewer)

## Layout

```
src/physics/   multirate.ts (hierarchical N-body + J2 + GR, used by the viewer),
               nbody.ts (plain N-body + Yoshida), kepler.ts (orbit ellipses and
               hyperbolas), tests against Python (__fixtures__/<id>_reference.json)
src/sim/       system.ts: loads a system, playback clock, step-size control
src/render/    scene.ts (camera, lights, selective bloom, orbit lines, spreading),
               bodies.ts (textured spheres, spin axes, Saturn's rings), textures.ts
src/ui/        infoPanel.ts (info cards)
src/main.ts    system picker, UI wiring and main loop
public/data/   systems.json (index) + systems/<id>.json; textures/ (see public/textures/CREDITS.md)
```
