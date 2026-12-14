"""Export TRAPPIST-1 (and a test reference) for the web viewer.

Writes (via physics.web_export):
- web/public/data/systems/trappist1.json: the star and seven planets at the
  start of Agol et al.'s model (2015) and at a recent date (integrated), plus
  viewer metadata.
- web/src/physics/__fixtures__/trappist1_reference.json: Python positions the
  TypeScript integrator is tested against.

Usage:
    uv run simulations/trappist1/export_web.py      # about a minute
"""

from __future__ import annotations

import numpy as np
import system as s
from astropy import units as u
from astropy.time import Time
from catalog import (
    BJD_OFFSET,
    BODIES,
    ELEMENTS,
    INCLINATION,
    NAMES,
    T_START,
)

from physics import systems
from physics.web_export import write_fixture, write_system

AU_KM = (1 * u.AU).to_value(u.km)
RECENT_EPOCH = "2026-10-01 00:00"  # same as the other systems' recent snapshot
RECENT_DT = 0.005  # days, for integrating to the recent snapshot
REF_DT = 0.01  # days; must equal META["integrator"]["dt"] (the TS test uses it)
REF_CHECKPOINTS = (2, 4)  # days
TOLERANCE_KM = 0.01

META = {
    "id": "trappist1",
    "name": "TRAPPIST-1",
    "order": 3,
    "subtitle": "Seven Earth-sized planets in a resonant chain around an ultracool dwarf",
    "credits": "Masses, orbits and radii: Agol et al. 2021 (PSJ 2, 1), from 447 transit "
    "times measured by Spitzer, K2, Hubble and ground-based telescopes.",
    "physicalSource": "Agol et al. 2021 (planet masses from transit-timing variations)",
    "frame": "sky frame: x = west, y = north, z = toward the Sun; orbits edge-on, "
    "orientation on the sky unknown",
    "extentAu": 0.3,
    "origin": ["TRAPPIST-1"],
    "defaultFocus": "TRAPPIST-1",
    "originLabel": "TRAPPIST-1",
    "up": [0, 1, 0],
    "zExaggeration": False,
    "defaultSpeed": 1.0,  # days per second: planet b orbits in 1.5 days
    "views": [
        {"label": "Oblique", "direction": [0.35, 0.55, 0.76], "distance": 0.14, "target": None},
        {"label": "Top-down", "direction": [0, 0.995, 0.1], "distance": 0.17, "target": None},
        {"label": "From Earth", "direction": [0, 0, 1], "distance": 0.15, "target": None},
    ],
    "cLight": 0.0,  # Newtonian, as in the published fit (GR turns b's orbit by ~2 deg per century)
    "integrator": {"dt": REF_DT, "maxDt": 0.04, "stepsPerInnerOrbit": 320},
}

DESCRIPTIONS = {
    "TRAPPIST-1": "An ultracool red dwarf about 40 light-years away, in Aquarius: 9% of "
    "the Sun's mass, slightly larger than Jupiter, and 1/1800 as luminous. The TRAPPIST "
    "telescope found its first planets in 2016; Spitzer revealed seven in 2017.",
    "TRAPPIST-1 b": "The innermost planet: a year of 1.5 days and 4 times the sunlight "
    "Earth receives. Webb's measurements of its dayside heat (2023) suggest bare rock "
    "with little or no atmosphere, though that is still debated.",
    "TRAPPIST-1 c": "A 2.4-day orbit and twice Earth's sunlight. Webb rules out a thick, "
    "Venus-like carbon dioxide atmosphere (Zieba et al. 2023).",
    "TRAPPIST-1 d": "About 40% of Earth's mass. It receives about as much sunlight as "
    "Earth, at the inner edge of the zone where liquid water could exist on the surface.",
    "TRAPPIST-1 e": "Two-thirds of Earth's sunlight, in the zone where liquid water could "
    "exist on the surface: often called the most Earth-like of the seven in temperature.",
    "TRAPPIST-1 f": "In the zone where liquid water could exist on the surface, with 37% of "
    "Earth's sunlight.",
    "TRAPPIST-1 g": "The largest of the seven (13% wider than Earth), with a quarter of "
    "Earth's sunlight, near the outer edge of the zone where liquid water could exist.",
    "TRAPPIST-1 h": "The outermost known planet: an 18.8-day orbit, 14% of Earth's "
    "sunlight. Its period was predicted from the resonant chain before the K2 mission "
    "confirmed it (Luger et al. 2017).",
}
PLANET_NOTE = (
    "Masses come from transit-timing variations: each planet's pull makes its neighbours' "
    "transits come minutes early or late. Adjacent planets have period ratios close to 8:5, "
    "5:3, 3:2, 3:2, 4:3 and 3:2, and every three neighbours are locked in a three-body "
    "resonance. All seven orbits are edge-on and in one plane, as in the published model."
)


def main() -> None:
    gm = systems.gm_array(BODIES)
    start = Time(T_START + BJD_OFFSET, format="jd", scale="tdb")
    recent = Time(RECENT_EPOCH, scale="tdb")
    r0, v0 = s.initial_states()

    n = round((recent.jd - start.jd) / RECENT_DT)
    run = s.simulate(r0, v0, dt=(recent.jd - start.jd) / n, n_steps=n, save_every=n)
    r1, v1 = run.pos[-1], run.vel[-1]

    refs = [None] + [
        {
            "a_km": float(np.cbrt((gm[0] + gm[k + 1]) * ELEMENTS[k, 1] ** 2 / (4 * np.pi**2)))
            * AU_KM,
            "e": float(np.hypot(ELEMENTS[k, 3], ELEMENTS[k, 4])),
            "i_deg": INCLINATION[name],
            "i_ref": "sky",
            "period_d": float(ELEMENTS[k, 1]),
            "epoch": "2015",
            "source": "Agol et al. 2021 (PSJ 2, 1): best-fit transit-timing model; "
            "inclination from the photodynamic fit",
        }
        for k, name in enumerate(NAMES)
    ]
    extra = [
        {
            "description": DESCRIPTIONS[b.name],
            "status": "Exoplanet" if b.kind == "planet" else None,
            "notes": PLANET_NOTE if b.kind == "planet" else None,
            "reference": refs[i],
        }
        for i, b in enumerate(BODIES)
    ]
    snapshots = [
        (float(start.jd), start.isot, r0 - r0[0], v0 - v0[0]),
        (float(recent.jd), recent.isot, r1 - r1[0], v1 - v1[0]),
    ]
    out = write_system(META, BODIES, gm, [None] * len(BODIES), snapshots, [], extra)
    print(f"wrote {out}")

    stride = round(REF_CHECKPOINTS[0] / REF_DT)
    run = s.simulate(r0, v0, dt=REF_DT, n_steps=round(REF_CHECKPOINTS[-1] / REF_DT),
                     save_every=stride)  # fmt: skip
    checkpoints = [
        {"t": float(t), "pos": (run.pos[k] - run.pos[k, 0]).tolist()}
        for k, t in enumerate(run.t)
        if round(t) in REF_CHECKPOINTS
    ]
    energy = [s.total_energy(x, v) for x, v in zip(run.pos, run.vel, strict=True)]
    out = write_fixture(META["id"], {"dt": REF_DT, "method": "yoshida4 (Newtonian)",
                                     "toleranceKm": TOLERANCE_KM, "energy": energy,
                                     "checkpoints": checkpoints})  # fmt: skip
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
