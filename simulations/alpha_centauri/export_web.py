"""Export Alpha Centauri (and a test reference) for the web viewer.

Writes (via physics.web_export):
- web/public/data/systems/alpha_centauri.json: the five bodies with states at
  J2000 and at a recent date (integrated from J2000 so the two agree), the
  planets' fast group, and viewer metadata.
- web/src/physics/__fixtures__/alpha_centauri_reference.json: positions from
  the Python integrator, which the TypeScript port is tested against.

Usage:
    uv run simulations/alpha_centauri/export_web.py      # ~1 min
"""

from __future__ import annotations

import math

import numpy as np
import system as s
from astropy import units as u
from astropy.time import Time
from catalog import AB_ORBIT, BODIES, PARALLAX_ARCSEC, PLANETS

from physics import systems
from physics.kepler import state_to_elements
from physics.web_export import write_fixture, write_system

AU_KM = (1 * u.AU).to_value(u.km)
EPOCH = "2000-01-01 12:00"
RECENT_EPOCH = "2026-10-01 00:00"  # same as the solar system's recent snapshot
REF_CHECKPOINTS = (10, 20)  # days
EXPORT_DT = 1.0  # days, for the recent snapshot
# TypeScript vs Python agreement required by the web tests. Proxima's planets are
# integrated ~5,000 AU from the barycenter, where float64 round-off is ~1e-10
# relative: rotating the frame alone moves them by ~30 m in 20 days (in Python
# itself). The solar system, all within ~50 AU, is held to 0.01 km.
TOLERANCE_KM = 0.5

META = {
    "id": "alpha_centauri",
    "name": "Alpha Centauri",
    "order": 1,
    "subtitle": "Our nearest stars: α Cen A and B, Proxima Centauri and its two planets",
    "credits": "Orbits: Akeson et al. 2021 · Kervella et al. 2017 · Faria et al. 2022. "
    "Planet sizes, orientations and phases are assumptions.",
    "physicalSource": "Akeson et al. 2021 (A, B), Mann et al. 2015 via Kervella et al. 2017 "
    "(Proxima), Faria et al. 2022 (planets)",
    "frame": "sky frame: x = west, y = north, z = toward the Sun; origin at the barycenter",
    "extentAu": 15000,
    "origin": ["α Cen A", "α Cen B"],
    "defaultFocus": None,  # the display origin (A+B barycenter)
    "originLabel": "α Cen A+B (barycenter)",
    "up": [0, 1, 0],
    "zExaggeration": False,
    "views": [
        {"label": "A & B from Earth", "direction": [0, 0, 1], "distance": 95, "target": None},
        {
            "label": "Proxima's planets",
            "direction": [0.25, 0.85, 0.46],
            "distance": 0.32,
            "target": "Proxima Centauri",
        },
        {
            "label": "Whole system",
            "direction": [0.2, 0.25, 0.95],
            "distance": 42000,
            "target": None,
        },
        # direction filled in by main(): the normal of the A-B orbit
        {"label": "A & B face-on", "direction": None, "distance": 95, "target": None},
    ],  # fmt: skip
    "cLight": 0.0,  # Newtonian: GR precession of Proxima b is ~3″/yr
    "integrator": {"dt": s.DEFAULT_DT, "maxDt": 4.0, "stepsPerInnerOrbit": s.STEPS_PER_INNER_ORBIT},
}

DESCRIPTIONS = {
    "α Cen A": "A Sun-like star (spectral type G2 V), about 8% more massive and half again as "
    "luminous as the Sun. With B it makes the third-brightest point of light in our night sky.",
    "α Cen B": "An orange K1 V star, a little smaller and cooler than the Sun. A and B orbit "
    "each other every 79.8 years, between 11 and 35 AU apart.",
    "Proxima Centauri": "A small red dwarf (M5.5 V) and flare star: the closest star to the "
    "Sun, 4.25 light-years away. It is too faint to see without a telescope. It orbits A and B "
    "about 13,000 AU out, once every half a million years or so.",
    "Proxima b": "Found in 2016 from the wobble it causes in Proxima's motion (radial "
    "velocities). It orbits in the zone where a planet with a suitable atmosphere could have "
    "liquid water on its surface.",
    "Proxima d": "Confirmed in 2022 with the ESPRESSO spectrograph: at least a quarter of "
    "Earth's mass, among the lightest planets found from radial velocities.",
}
PLANET_NOTE = (
    "Mass shown is the minimum mass (m sin i): radial velocities don't give the orbit's tilt. "
    "In the simulation the orbit is circular, edge-on to us and in the same plane as the other "
    "planet, and its position along the orbit is arbitrary. The radius is an estimate from a "
    "mass-radius relation (Chen & Kipping 2017); the planet does not transit."
)
STATUS = {"Proxima b": "Exoplanet", "Proxima d": "Exoplanet"}


def references(r0, v0, gm) -> list[dict]:
    """Published (A-B, planets) or model (Proxima) orbits for the info cards."""
    ab = {
        "a_km": AB_ORBIT["a_arcsec"] / PARALLAX_ARCSEC * AU_KM,
        "e": AB_ORBIT["e"],
        "i_deg": AB_ORBIT["i_deg"],
        "i_ref": "sky",
        "period_d": AB_ORBIT["P_yr"] * 365.25,
        "epoch": "2019.5",
        "source": "Akeson et al. 2021 (AJ 162, 14), Table 8",
    }
    ab_center = (gm[s.A] * r0[s.A] + gm[s.B] * r0[s.B]) / (gm[s.A] + gm[s.B])
    ab_v = (gm[s.A] * v0[s.A] + gm[s.B] * v0[s.B]) / (gm[s.A] + gm[s.B])
    mu = gm[: s.PROXIMA + 1].sum()
    el = state_to_elements((r0[s.PROXIMA] - ab_center)[None], (v0[s.PROXIMA] - ab_v)[None], mu)
    proxima = {
        "a_km": float(el.a[0]) * AU_KM,
        "e": float(el.e[0]),
        "i_deg": math.degrees(float(el.inc[0])),
        "i_ref": "sky",
        "period_d": float(el.period(mu)[0]),
        "epoch": "present",
        "source": "this model: osculating orbit from the position and velocity in Kervella "
        "et al. 2017 (A&A 598, L7), Table B.1. Uncertain: a 8,300–9,400 AU, P 520–630 kyr "
        "(see run.py)",
    }
    planets = [
        {
            "a_km": PLANETS[name]["a_au"] * AU_KM,
            "e": None,
            "i_deg": None,
            "i_ref": "sky",
            "period_d": PLANETS[name]["P_d"],
            "epoch": "2019",
            "source": "Faria et al. 2022 (A&A 658, A115)",
        }
        for name in PLANETS
    ]
    return [ab, ab, proxima, *planets]


def main() -> None:
    gm = systems.gm_array(BODIES)
    epoch = Time(EPOCH, scale="tdb")
    recent = Time(RECENT_EPOCH, scale="tdb")
    r0, v0 = s.initial_states(float(epoch.jd))
    normal = np.cross(r0[s.B] - r0[s.A], v0[s.B] - v0[s.A])
    META["views"][3]["direction"] = (normal / np.linalg.norm(normal)).round(4).tolist()

    print(f"Integrating to {RECENT_EPOCH} for the recent snapshot ...")
    n = round((recent.jd - epoch.jd) / EXPORT_DT)
    run = s.simulate(BODIES, r0, v0, dt=(recent.jd - epoch.jd) / n, n_steps=n, save_every=n)
    r1, v1 = run.pos[-1], run.vel[-1]

    poles = [None] * len(BODIES)  # stellar spin axes: not used (plain spheres)
    refs = references(r0, v0, gm)
    extra = [
        {
            "description": DESCRIPTIONS.get(b.name),
            "status": STATUS.get(b.name),
            "notes": PLANET_NOTE if b.kind == "planet" else None,
            "reference": refs[i],
            "lightRange": 3000 if b.kind == "star" else None,
        }
        for i, b in enumerate(BODIES)
    ]
    snapshots = [
        (float(epoch.jd), epoch.isot, r0 - r0[0], v0 - v0[0]),
        (float(recent.jd), recent.isot, r1 - r1[0], v1 - v1[0]),
    ]
    specs = systems.group_specs(BODIES, r0, v0, gm)
    out = write_system(META, BODIES, gm, poles, snapshots, specs, extra)
    print(f"wrote {out} ({len(BODIES)} bodies, {len(specs)} fast groups)")

    dt = s.DEFAULT_DT
    stride = round(REF_CHECKPOINTS[0] / dt)
    run = s.simulate(BODIES, r0, v0, dt=dt, n_steps=round(REF_CHECKPOINTS[-1] / dt),
                     save_every=stride)  # fmt: skip
    checkpoints = [
        {"t": float(t), "pos": (run.pos[k] - run.pos[k, 0]).tolist()}
        for k, t in enumerate(run.t)
        if round(t) in REF_CHECKPOINTS
    ]
    energy = [s.total_energy(BODIES, x, v) for x, v in zip(run.pos, run.vel, strict=True)]
    out = write_fixture(META["id"], {"dt": dt, "method": "multirate yoshida4 (Newtonian)",
                                     "toleranceKm": TOLERANCE_KM, "energy": energy,
                                     "checkpoints": checkpoints})  # fmt: skip
    print(f"wrote {out} ({len(checkpoints)} checkpoints)")
    drift = np.abs(np.array(energy) / energy[0] - 1).max()
    print(f"energy drift over {REF_CHECKPOINTS[-1]} days: {drift:.1e}")


if __name__ == "__main__":
    main()
