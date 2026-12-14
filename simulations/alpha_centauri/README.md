# Alpha Centauri

**Question.** Can our nearest stars be built from published measurements into
a working N-body model? Does that model reproduce what telescopes see, and is
Proxima Centauri really in orbit around α Cen A and B?

The system: α Cen A (a Sun-like star) and B (a smaller orange star) orbit each
other every 79.8 years. Proxima Centauri, a red dwarf about 13,000 AU away,
orbits the pair. Two planets are confirmed around Proxima: b (11.2 days) and
d (5.1 days).

## How to run

```bash
uv run simulations/alpha_centauri/run.py          # checks + figures, ~30 s
uv run simulations/alpha_centauri/export_web.py   # data for the web viewer, ~1 min
```

Outputs go to `outputs/`: `results.md`, `ab_orbit.png/svg` and
`proxima_orbit.png/svg`. In the web viewer, pick "Alpha Centauri" in the menu
next to the title (or open `?system=alpha_centauri`).

## Model

- **Code:** shared `src/physics` (`systems.py`: hierarchical multirate setup),
  Newtonian point masses, Yoshida 4th-order integrator. Proxima's planets are
  a fast group with their own small steps, as moons are in the solar system.
- **Frame** (`system.py`): x = west, y = north, z = toward the Sun, with the
  origin at the barycenter. A camera on +z sees the sky as we do.
- **A and B:** visual orbit, masses, radii and parallax from Akeson et al. 2021
  (AJ 162, 14; Table 8), converted to a 3D state with the Thiele–Innes
  constants. The parallax sets the scale: a = 17.493″ / 0.75081″ = 23.30 AU.
  Kepler's third law with their masses (1.0788 + 0.9092 M☉) then gives
  P = 79.764 yr, against the published 79.762 yr.
- **Proxima:** its position and velocity relative to α Cen come from Kervella,
  Thévenin & Lovis 2017 (A&A 598, L7; Table B.1, Galactic frame), rotated into
  the sky frame. Mass and radius are from Mann et al. 2015 (via Kervella
  Table 1).
- **Planets:** semi-major axes and minimum masses from Faria et al. 2022
  (A&A 658, A115).

### Assumptions and approximations

- **Planet orbits are not measured, only their periods and minimum masses.**
  Radial velocities give m sin i and no orientation. The model uses the
  minimum masses and makes the orbits circular (both eccentricities are
  consistent with zero), edge-on to us and coplanar. The phases along the
  orbits are arbitrary. Radii are estimates from the Chen & Kipping 2017
  mass–radius relation; neither planet transits.
- **Proxima's orbit is uncertain:** ±180 AU in position and ±0.02–0.04 km/s
  in velocity. Check 2 propagates this.
- **B's position along the line of sight** follows the usual convention
  (ascending node = where B recedes from us). The astrometry checks only sky
  positions and doesn't depend on it.
- **The two papers use slightly different parallaxes.** Akeson's 750.81 mas
  (A–B orbit) and Kervella's 747.17 mas (Proxima) differ by 0.5%. This is far
  inside Proxima's own uncertainties.
- **Newtonian gravity only.** General relativity would turn Proxima b's orbit
  by ~3″ per year and A–B's periastron by 0.005″ per orbit. Tides, stellar
  spin and Galactic tides are ignored.
- **Proxima c** (a candidate at ~5 yr, not confirmed by Faria et al. 2022) is
  left out.

## Validation (outputs/results.md)

1. **A–B against the sky.** The N-body run starts at J2000 from the published
   orbit, with Proxima included, and is compared with measured positions of B
   relative to A. The three ALMA points (2018.8–2019.7, uncertainties
   0.3–0.6 mas) agree within 1.3 mas. The published ephemeris for 2010
   agrees within 0.5 mas. Older, less precise points agree within 1.4σ. The
   N-body run differs from the pure two-body orbit by less than 0.1 mas: Proxima's
   pull on A–B is negligible. Energy drift is 1.6e-13.
2. **Proxima is bound, in all 20,000 draws** from the measurement uncertainties
   (masses fixed). The best estimate is a = 8,729 AU, e = 0.48, P = 561,000 yr;
   the 16–84% ranges are a 8,300–9,400 AU, e 0.39–0.57, P 520–630 kyr. This
   agrees with Kervella et al. 2017 (8,700 AU, 0.50, 547 kyr) and Akeson et
   al. 2021 (8,200 AU, 0.50, 511 kyr). Proxima is near its farthest point
   today and will be closest to A+B (~4,500 AU) in about 280,000 years.
3. **A+B act on Proxima as one point mass.** Over 20,000 years, Proxima in the
   full three-star N-body problem stays within 4×10⁻⁵ AU of a Kepler orbit
   around A+B (3×10⁻⁹ of its distance). This is why `run.py` draws the full
   orbit with exact two-body propagation instead of a 560,000-year N-body run.
   The energy error of that run is a bounded oscillation (3e-6) from resolving
   A–B's periastron with fixed steps; it falls as (steps per orbit)⁻⁴.
4. **The planets keep their periods.** Measured in the simulation, they are
   11.1855 d (b) and 5.1223 d (d), against radial-velocity periods of 11.1868 d
   and 5.122 d. The small offset for b comes from the rounded published semi-major
   axis. Energy drift over a year with all five bodies is 8.5e-13.

Web viewer: the TypeScript integrator matches the Python one at 10 and 20 days
to within 0.5 km for every body (web tests). For the planets, that limit is
float64 round-off. They are integrated ~5,000 AU from the barycenter, so the
result shifts by ~30 m in 20 days even in Python, if the frame is only rotated.
The stars agree to under a metre.

## Results

![A–B orbit and residuals](outputs/ab_orbit.png)

![Proxima's orbit](outputs/proxima_orbit.png)

- Published measurements are enough to build a model that tracks α Cen B to
  about 1 mas over a decade. At α Cen's distance, 1 mas is ~200,000 km,
  about half the Earth–Moon distance.
- Proxima is bound to α Cen A+B, on a very elongated orbit (e ≈ 0.5) that
  takes about half a million years. The binary's internal structure doesn't
  matter at Proxima's distance.
- What isn't known matters more than the numerics: the planets' tilts (and so
  their true masses) and their positions along their orbits.

## Web viewer

In the viewer: pick "Alpha Centauri" from the menu next to the title. For the viewer
in general, see [web/README.md](../../web/README.md).

α Cen A and B, Proxima Centauri and planets b and d
(`simulations/alpha_centauri/`). The scene frame is the sky as seen from Earth:
+x west, +y north (camera "up"), +z toward us. The default view looks at
A and B from Earth's direction. "Proxima's planets" flies 13,000 AU to
Proxima. Planet orbits are assumptions (edge-on, circular, arbitrary phases),
which the info cards point out. Newtonian; outer step 1 day, up to 4 days at high speed.
