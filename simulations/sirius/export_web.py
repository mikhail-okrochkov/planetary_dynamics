"""Export Sirius A and B (and a test reference) for the web viewer.

Writes (via physics.web_export):
- web/public/data/systems/sirius.json: both stars at J2000 and at a recent
  date (integrated from J2000), plus viewer metadata.
- web/src/physics/__fixtures__/sirius_reference.json: Python positions the
  TypeScript integrator is tested against.

Usage:
    uv run simulations/sirius/export_web.py
"""

from __future__ import annotations

import numpy as np
import system as s
from astropy import units as u
from astropy.time import Time
from catalog import BODIES, ORBIT, ORBIT_PUBLISHED, PARALLAX_ARCSEC, A, B

from physics import systems
from physics.web_export import write_fixture, write_system

AU_KM = (1 * u.AU).to_value(u.km)
EPOCH = "2000-01-01 12:00"
RECENT_EPOCH = "2026-10-01 00:00"  # same as the other systems' recent snapshot
REF_CHECKPOINTS = (10, 20)  # days
TOLERANCE_KM = 0.01

META = {
    "id": "sirius",
    "name": "Sirius",
    "order": 2,
    "subtitle": "The brightest star in the night sky and its white-dwarf companion",
    "credits": "Orbit, masses and radii: Bond et al. 2017 (ApJ 840, 70), from Hubble "
    "and ground-based astrometry.",
    "physicalSource": "Bond et al. 2017 (dynamical masses; radius of A from Davis et al. 2011)",
    "frame": "sky frame: x = west, y = north, z = toward the Sun; origin at the barycenter",
    "extentAu": 100,
    "origin": ["Sirius A", "Sirius B"],
    "defaultFocus": None,
    "originLabel": "Sirius A+B (barycenter)",
    "up": [0, 1, 0],
    "zExaggeration": False,
    "views": [
        {"label": "From Earth", "direction": [0, 0, 1], "distance": 75, "target": None},
        # direction filled in by main(): the normal of the orbit
        {"label": "Face-on", "direction": None, "distance": 75, "target": None},
        {
            "label": "Sirius B close up",
            "direction": [0.3, 0.35, 0.89],
            "distance": 0.0004,
            "target": "Sirius B",
        },
    ],  # fmt: skip
    "cLight": 0.0,  # Newtonian: GR turns the orbit by ~0.01″ per 50-year orbit
    "integrator": {"dt": s.DEFAULT_DT, "maxDt": 8.0, "stepsPerInnerOrbit": 320},
}

DESCRIPTIONS = {
    "Sirius A": "The brightest star in our night sky, 8.6 light-years away: a hot, white "
    "main-sequence star (spectral type A1 V) about twice the Sun's mass and some 25 times "
    "as luminous.",
    "Sirius B": "A white dwarf: the exposed core of a star that has finished burning "
    "its fuel, with about the Sun's mass packed into a ball slightly smaller than the "
    "Earth. Friedrich Bessel deduced it in 1844 from the wobble of Sirius A; Alvan Graham "
    "Clark first saw it in 1862.",
}
NOTES = {
    "Sirius B": "Its radius (0.008098 R☉, 5,630 km) comes from Hubble spectra. With its "
    "mass, that makes a teaspoon of it weigh about 13 tonnes, and gravity at its surface "
    "about 430,000 times Earth's (values below).",
}


def main() -> None:
    gm = systems.gm_array(BODIES)
    epoch = Time(EPOCH, scale="tdb")
    recent = Time(RECENT_EPOCH, scale="tdb")
    r0, v0 = s.initial_states(float(epoch.jd))
    normal = np.cross(r0[B] - r0[A], v0[B] - v0[A])
    META["views"][1]["direction"] = (normal / np.linalg.norm(normal)).round(4).tolist()

    n = round((recent.jd - epoch.jd) / s.DEFAULT_DT)
    run = s.simulate(r0, v0, dt=(recent.jd - epoch.jd) / n, n_steps=n, save_every=n)
    r1, v1 = run.pos[-1], run.vel[-1]

    reference = {
        "a_km": ORBIT.a_au(PARALLAX_ARCSEC) * AU_KM,
        "e": ORBIT.e,
        "i_deg": ORBIT.i_deg,
        "i_ref": "sky",
        "period_d": ORBIT.period_days,
        "epoch": "J2000",
        "source": "Bond et al. 2017 (ApJ 840, 70), Table 4",
    }
    extra = [
        {"description": DESCRIPTIONS[b.name], "notes": NOTES.get(b.name), "reference": reference}
        for b in BODIES
    ]
    snapshots = [
        (float(epoch.jd), epoch.isot, r0 - r0[0], v0 - v0[0]),
        (float(recent.jd), recent.isot, r1 - r1[0], v1 - v1[0]),
    ]
    out = write_system(META, BODIES, gm, [None, None], snapshots, [], extra)
    print(f"wrote {out} (period {ORBIT_PUBLISHED['P_yr']} yr)")

    dt = s.DEFAULT_DT
    stride = round(REF_CHECKPOINTS[0] / dt)
    run = s.simulate(r0, v0, dt=dt, n_steps=round(REF_CHECKPOINTS[-1] / dt), save_every=stride)
    checkpoints = [
        {"t": float(t), "pos": (run.pos[k] - run.pos[k, 0]).tolist()}
        for k, t in enumerate(run.t)
        if round(t) in REF_CHECKPOINTS
    ]
    energy = [s.total_energy(x, v) for x, v in zip(run.pos, run.vel, strict=True)]
    out = write_fixture(META["id"], {"dt": dt, "method": "yoshida4 (Newtonian)",
                                     "toleranceKm": TOLERANCE_KM, "energy": energy,
                                     "checkpoints": checkpoints})  # fmt: skip
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
