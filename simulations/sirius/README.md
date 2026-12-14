# Sirius

**Question.** Starting from the published orbit, does an N-body model of
Sirius A and its white-dwarf companion reproduce two decades of Hubble
measurements? Do the masses it implies hang together?

Sirius A is the brightest star in our night sky, 8.6 light-years away. Its
companion, Sirius B, is a white dwarf: about the Sun's mass in a ball slightly
smaller than the Earth. Friedrich Bessel inferred B in 1844 from the wobble it
causes in A's motion across the sky. Alvan Graham Clark first saw it in 1862.
They orbit each other every 50.1 years, between 8 and 31 AU apart.

## How to run

```bash
uv run simulations/sirius/run.py          # checks + figure, a few seconds
uv run simulations/sirius/export_web.py   # data for the web viewer
```

Outputs go to `outputs/`: `results.md` and `sirius_orbit.png/svg`. In the web
viewer, pick "Sirius" from the menu next to the title (or open `?system=sirius`).

## Model

- **Data:** Bond et al. 2017, ApJ 840, 70 (Hubble and ground-based
  astrometry). The catalog cites the source of every value.
  - Table 4: orbit of B relative to A.
  - Table 5: parallax 0.3789″ (8.61 light-years), and A's own orbit around
    the barycenter.
  - Dynamical masses 2.063 and 1.018 M☉.
  - Radii: 1.7144 R☉ for A and 0.008098 R☉ (5,630 km) for B.
  - Table 2: Hubble positions, 1997–2016.
- **Code:** the published orbit becomes a 3D state with the shared
  `physics.visual_binary` (Thiele–Innes constants), in the sky frame used for
  α Cen: x = west, y = north, z = toward the Sun. Integration uses the shared
  `physics.systems` with the Yoshida 4th-order integrator, 1-day steps, and
  Newtonian point masses.

### Assumptions and approximations

- **Masses are rescaled by 0.003%.** The model uses the published mass ratio,
  with the total set by Kepler's third law from the published size, period
  and parallax: 3.0811 M☉, against the published 3.081 ± 0.034. With the
  rounded masses, the run drifts off the published orbit by 0.6 mas over 20
  years. With Kepler's total, it stays on it.
- **B's distance along the line of sight** follows the usual convention
  (ascending node = where B recedes from us). Sky positions, which are what
  the data test, don't depend on it.
- **T₀'s year convention isn't stated** in the paper. We read it as Besselian,
  like the dates of the measurements. The Julian reading changes predictions
  by under 0.5 mas.
- **Newtonian gravity only.** General relativity would turn the orbit by
  about 0.01″ per 50-year orbit. Light-travel time across the orbit (up to
  about 3 hours) is neglected; it would shift positions by ~0.0003 mas.
- **No other bodies.** Bond et al. find no sign of a third body down to about
  15–25 Jupiter masses.

## Validation (outputs/results.md)

1. **Hubble positions.** The run starts at J2000 from the published orbit and
   is integrated backward to 1997 and forward to 2016. It matches all 17
   Hubble epochs with an RMS of 4.9 mas per coordinate, against measurement
   errors of 3–5 mas: χ² = 49 for 34 numbers, with nothing fitted here. The
   largest residual is 2007.0, at 15 mas (3.4σ) along the orbit. The N-body
   run and the published two-body orbit differ by under 0.0001 mas.
2. **Kepler's third law.** a = 7.4957″ / 0.3789″ = 19.78 AU and P = 50.1284 yr
   give 3.0811 M☉, matching the published dynamical total of 3.081 ± 0.034 M☉.
3. **A's wobble: an independent check.** The mass ratio puts A on a 2.4767″
   orbit around the barycenter. Bond et al. measured 2.4761 ± 0.0045″ from A's
   motion against background stars (+0.1σ).
4. **One full orbit.** After exactly one period (50.1284 yr), B is back
   within 12 m of where it started, on an orbit 2.96 billion km in size.
   The energy changes by 3e-14.

The web viewer's TypeScript integrator matches the Python one to within 10 m
(web tests).

## Results

![Sirius B around A, both stars around the barycenter, and residuals](outputs/sirius_orbit.png)

- A two-body model from the published orbit reproduces 20 years of Hubble
  astrometry at the level of the measurement errors (about 5 mas, or about
  2 million km at Sirius's distance).
- The masses check out two independent ways: through the orbit's size and
  period (Kepler's law), and through how far A wobbles compared with B.
- Sirius B is a solar mass at roughly Earth's size. From the mass and radius,
  its surface gravity is about 430,000 times Earth's, and a teaspoon of its
  material would weigh about 13 tonnes.

## Web viewer

In the viewer: pick "Sirius" from the menu next to the title. For the viewer
in general, see [web/README.md](../../web/README.md).

Sirius A and the white dwarf Sirius B (`simulations/sirius/`), in the same sky
frame as α Cen. Views: from Earth, face-on, and a close-up of Sirius B at its
true size (about Earth's). Newtonian; outer step 1 day, up to 8 days.
