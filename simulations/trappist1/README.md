# TRAPPIST-1

**Question.** Seven Earth-sized planets orbit a star barely heavier than the
limit for being a star. Their masses were measured only from how their
gravity shifts each other's transits by minutes. Starting from the published
best-fit model, does our own N-body code reproduce the 447 measured transit
times? Is the system's famous resonant chain really locked?

TRAPPIST-1 is an ultracool red dwarf about 40 light-years away: 9% of the
Sun's mass, slightly larger than Jupiter, and 1/1800 as luminous. All seven
planets orbit closer to it than Mercury is to the Sun, in 1.5 to 18.8 days.
Their periods form a chain of near-ratios: 8:5, 5:3, 3:2, 3:2, 4:3, 3:2.

## How to run

```bash
uv run simulations/trappist1/run.py          # checks + figures, about 4 minutes
uv run simulations/trappist1/export_web.py   # data for the web viewer, about 1 minute
```

Outputs go to `outputs/`: `results.md`, `trappist1_ttv.png/svg` and
`trappist1_laplace.png/svg`. In the web viewer, pick "TRAPPIST-1" from the
menu next to the title (or open `?system=trappist1`).

## Model

- **Data:** Agol et al. 2021, PSJ 2, 1 (arXiv:2010.01074), and the paper's
  public data repository (MIT License). `data/` holds unchanged copies of:
  - the maximum-likelihood transit-timing model: planet-to-star mass ratio,
    period, transit time and eccentricity vector for each planet;
  - the 447 measured transit times (Spitzer, K2, Hubble and ground-based
    telescopes, 2015–2019), with their telescopes;
  - the times predicted by the paper's posterior sample.

  The star's mass (0.0898 M☉, Mann et al. 2019), the radii and the reference
  values come from the paper's tables. `catalog.py` cites each value.
- **Initial states:** a port of the paper's own setup (`init_nbody.jl`,
  `kepler_init.jl` in their NbodyGradient code). Each planet starts on a
  Keplerian orbit in Jacobi coordinates, relative to the barycenter of the
  star and the planets inside it. The start time is the one in their fitting
  script: BJD 2457257.93 (2015 August 23).
- **Integration:** the shared `physics.systems` Yoshida 4th-order integrator,
  with Newtonian point masses. Steps are 0.0025 days for transit timing and
  0.01 days for the 100-year run.
- **Frame:** the sky frame used for α Cen and Sirius (x = west, y = north,
  z = toward the Sun).

### Assumptions and approximations

- **Coplanar and edge-on.** The published dynamical model puts all seven
  orbits in one plane, seen exactly edge-on. Transit timing can't measure the
  small tilts between them: the real inclinations are 89.7–89.9°.
- **Orientation on the sky is unknown.** Which way the orbits run across the
  star isn't measured. We use the paper's convention.
- **Masses scale with the star.** Transit timing measures planet-to-star mass
  ratios, which fix the transit times exactly. Absolute masses and orbit sizes
  follow from the star's mass, which has a 2.6% uncertainty.
- **Newtonian gravity**, as in the published fit. General relativity would
  turn planet b's orbit by about 2° per century. Tides, the star's oblateness
  and light-travel time across the orbits (at most 31 s) are neglected.
- **Times:** BJD_TDB is used directly as the simulation's time (TDB Julian
  dates).
- **Step size:** with 0.0025-day steps, transit times change by less than a
  second when the step is halved. With the 0.02-day steps that are fine for
  showing the motion, b's transits drift by 18 minutes in 400 days: timing
  work needs fine steps.

## Validation (outputs/results.md)

1. **Transit times.** Nothing is fitted here: the run starts from the
   published model and is compared with all 447 measured transits.
   - The median residual is 0.62σ (a Gaussian gives 0.67σ).
   - χ² = 679 for 447 times. Five outliers beyond 4σ contribute 116 of it,
     which is why Agol et al. fit a heavy-tailed (Student's t) likelihood.
     Without the outliers, χ² = 563 for 442.
   - Our transit times differ from the paper's own predictions by a median of
     about 1 second (up to 1.3 minutes for planet h), well within the
     paper's posterior spread (median 0.16σ).
2. **Kepler's third law.** The star's mass and each period give orbit sizes.
   Divided by the star's radius, these match a/R★ measured independently from
   the transit shapes to within 0.2% for all seven planets.
3. **Resonant chain.** The five three-body ("Laplace") angles
   φ = pλᵢ − (p+q)λᵢ₊₁ + qλᵢ₊₂ of adjacent triplets stay within ±5° to ±29°
   of fixed values for 100 years: none circulates. The chain is locked.
4. **Energy.** It is conserved to 1.6×10⁻⁸ over 100 years (24,000 orbits of b).

The web viewer's TypeScript integrator matches the Python one to within 10 m
and has the same energy error (web tests).

## Results

![Transit-timing variations of the seven planets, model and measurements](outputs/trappist1_ttv.png)

- Each panel shows when a planet transits compared with a strictly periodic
  schedule. The planets run up to an hour early or late, in patterns set by
  their neighbours' pulls. Our N-body run from the published model passes
  through the measurements for all seven planets.
- This is how the masses were measured. The patterns depend on the masses,
  and so far radial velocities can't weigh planets this small around such a faint star.

![Laplace angles of the five adjacent triplets over 100 years](outputs/trappist1_laplace.png)

- Every three neighbours are locked together: each combination of their
  positions swings back and forth around a fixed value. The chain probably
  formed as the planets migrated inward through the disk they were born in,
  catching each other in resonance one by one. That is the standard
  explanation, not something this simulation tests.

## Web viewer

In the viewer: pick "TRAPPIST-1" from the menu next to the title. For the viewer
in general, see [web/README.md](../../web/README.md).

The star and seven planets (`simulations/trappist1/`) from Agol et al. 2021's
transit-timing model: coplanar and edge-on, in the sky frame, with the
orbital plane horizontal (up = north). Views: oblique, top-down, and from
Earth (the planets transit along a line). Starts at 1 day per second
(`defaultSpeed`), since planet b orbits in 1.5 days. Outer step 0.01 day, up
to 0.04.
