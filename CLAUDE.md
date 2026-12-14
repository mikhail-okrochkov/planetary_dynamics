# CLAUDE.md

This repo (planetary_dynamics) holds simulations of planetary and star
systems: small, self-contained experiments that are physically sound and look
good enough to write about (blog posts, articles, explainers). Start from
[ARCHITECTURE.md](ARCHITECTURE.md): the layout, how the pieces fit, and links
to every other document.

## Goals

- **Correct physics first, pretty pictures second.** Each simulation should be
  checkable: conserved quantities, known analytic cases, or real data.
- **Explainable.** Every simulation should support a write-up: what question it
  answers, which assumptions it makes, and what the results show.
- **Reproducible.** Anyone with the repo should be able to rerun a simulation
  and get the same figures (fixed random seeds, pinned dependencies, no
  hand-edited outputs).

## Tooling

- Python 3.12+ managed with **uv** (`uv add <pkg>`, `uv run <script>`).
  Don't use bare `pip install`.
- Core stack: `numpy`, `scipy`, `matplotlib`, `astropy` (units, constants,
  coordinates, ephemerides). Add `numba` or `jax` only when performance
  actually needs it, and `rebound` for serious N-body work rather than
  writing a new integrator.
- Web: Node 22 via nvm, Vite + TypeScript + Three.js in `web/`
  (`npm run dev`, `npm test`, `npm run build`). Physics in the browser must stay
  a faithful port of `src/physics` and be tested against Python output.
- Tests: `pytest` (`uv run pytest`). Lint/format: `ruff`
  (`uv run ruff check . && uv run ruff format .`).

## Layout and documentation

The repository layout, the shared physics library and the list of systems
live in [ARCHITECTURE.md](ARCHITECTURE.md). Keep it up to date as the repo
grows. Documentation is split by system: each `simulations/<id>/README.md`
covers that system (question, model, assumptions, validation, results, and a
"Web viewer" section); `web/README.md` covers only the generic viewer. Every
document must be reachable from ARCHITECTURE.md.

Gravity only computes forces; time integration belongs in a separate module.
Move simulation code into `src/` once a second simulation needs it, not before.

## Physics & numerical conventions

- **Units:** use `astropy.units` at the boundaries (inputs, outputs, plot
  labels). In hot loops, convert to plain floats in a documented unit system
  (e.g. AU / yr / M☉ with G = 4π², or SI) and say which in a comment.
- **Constants:** get them from `astropy.constants`. Don't hardcode values.
- **Integrators:** use symplectic integrators (leapfrog/Verlet, WHFast, IAS15
  via rebound) for orbital dynamics. Avoid plain Euler, and don't use RK4 for
  long-term orbits unless you discuss the drift.
- **Validation:** every simulation needs at least one sanity check: energy /
  angular momentum conservation, comparison to an analytic solution
  (Kepler orbit, virial theorem, etc.), or comparison to observed data.
  Record the check and its result in the simulation's README.
- **Randomness:** use `numpy.random.default_rng(seed)` with an explicit seed.
- Note approximations explicitly (softening length, neglected relativity,
  point masses, etc.). The write-up needs them.

## Figures & animations

- Produce figures from code only. Never edit outputs by hand.
- Label axes with units. Use colorblind-safe colormaps (`viridis`, `magma`,
  `cividis`) and a dark background where it suits the subject.
- Save publication figures as both PNG (≥150 dpi) and SVG/PDF. Animations go to
  MP4 (via ffmpeg) or GIF for short loops.
- Large outputs (videos, big data files) stay out of git. Commit only the
  final figures used in posts.

## Writing

- Drafts live in `posts/` as Markdown.
- Keep claims tied to what the simulation actually shows. Flag speculation and
  cite sources (papers, NASA/JPL data) for any real-world numbers.
- Explain for a curious non-specialist; put the math in an optional section.

## Workflow notes

- Remote: `origin` = github.com/mikhail-okrochkov/planetary_dynamics (`main` tracks
  `origin/main`). Renamed from `astronomy` on 2026-12-13; GitHub redirects the old URL.
- Prefer small, runnable simulations over a large framework.
