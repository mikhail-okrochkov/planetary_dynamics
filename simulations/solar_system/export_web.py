"""Export the full solar-system model (and a test reference) for the web viewer.

Writes (via physics.web_export):
- web/public/data/systems/solar_system.json: every body (kind, parent, GM,
  size, colour, spin axis, description, published reference orbit) with
  heliocentric initial states from JPL Horizons, the moon groups that set up
  the multiple-time-step integrator exactly as full_system.py uses them, the
  speed of light for the general-relativity correction, and viewer metadata.
- web/src/physics/__fixtures__/solar_system_reference.json: positions from the
  Python integrator at a few checkpoints, so the TypeScript port can be tested
  against it.

Usage:
    uv run simulations/solar_system/export_web.py [--epoch "2000-01-01 12:00"]
"""

from __future__ import annotations

import argparse
import math

import full_system as fs
import reference_data
from astropy.time import Time
from catalog import BODIES, pole_of
from descriptions import DESCRIPTIONS, STATUS

from physics.systems import C_LIGHT
from physics.web_export import write_fixture, write_system

REF_CHECKPOINTS = (10, 20)  # days
# A recent JPL snapshot, so the viewer's "Today" button starts close to now
# instead of integrating decades from J2000. Bump it occasionally.
RECENT_EPOCH = "2026-10-01 00:00"


def view(label: str, elevation: float, azimuth: float, distance: float | None = None) -> dict:
    """Camera preset: direction from the target at the given ecliptic elevation/azimuth [deg]."""
    el, az = math.radians(elevation), math.radians(azimuth)
    direction = [math.cos(el) * math.cos(az), math.cos(el) * math.sin(az), math.sin(el)]
    return {"label": label, "direction": direction, "distance": distance, "target": None}


META = {
    "id": "solar_system",
    "name": "Solar System",
    "order": 0,
    "subtitle": "Live N-body gravity · planets, major moons, dwarf planets, asteroids · "
    "JPL initial conditions",
    "credits": 'Textures: <a href="https://www.solarsystemscope.com/textures/" target="_blank" '
    'rel="noopener">Solar System Scope</a> (<a href="https://creativecommons.org/licenses/by/4.0/" '
    'target="_blank" rel="noopener">CC BY 4.0</a>) · Ephemeris: '
    '<a href="https://ssd.jpl.nasa.gov/horizons/" target="_blank" rel="noopener">JPL Horizons</a>',
    "physicalSource": "JPL",
    "frame": "ecliptic and equinox of J2000, heliocentric (+z = ecliptic north)",
    "extentAu": 1000,
    "origin": ["Sun"],
    "zExaggeration": True,
    "defaultFocus": "Sun",
    "originLabel": "Sun",
    "up": [0, 0, 1],
    "views": [
        view("Inner", 34, -105, 4.2),
        view("Outer", 38, -105, 78),
        view("Kuiper belt", 32, -105, 230),
        view("Top-down", 89.5, -90),  # distance None: keep the current zoom
        view("Edge-on", 1.5, -90),
    ],
    "cLight": C_LIGHT,
    "integrator": {
        "dt": fs.DEFAULT_DT,
        "maxDt": 2 * fs.DEFAULT_DT,
        "stepsPerInnerOrbit": fs.STEPS_PER_MOON_ORBIT,
    },
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--epoch", default="2000-01-01 12:00", help="start time, TDB")
    parser.add_argument("--recent", default=RECENT_EPOCH, help="recent snapshot time, TDB")
    args = parser.parse_args()

    epoch = Time(args.epoch, scale="tdb")
    r0, v0 = fs.initial_states(float(epoch.jd))
    gm = fs.gm_array()
    specs = fs.group_specs(r0, v0, gm)
    reference = reference_data.load()
    recent = Time(args.recent, scale="tdb")
    r_recent, v_recent = fs.initial_states(float(recent.jd))

    poles = [fs.pole_vector(*pole_of(b)) if pole_of(b) else None for b in BODIES]
    extra = [
        {
            "description": DESCRIPTIONS.get(b.name),
            "status": STATUS.get(b.name),
            "reference": reference.get(b.name),
        }
        for b in BODIES
    ]
    # Extra starting points: the viewer resets to the latest one before a
    # requested time and integrates from there (heliocentric, same order).
    snapshots = [
        (float(epoch.jd), epoch.isot, r0, v0),
        (float(recent.jd), recent.isot, r_recent, v_recent),
    ]
    out = write_system(META, BODIES, gm, poles, snapshots, specs, extra)
    print(f"wrote {out} ({len(BODIES)} bodies, {len(specs)} moon groups)")

    dt = fs.DEFAULT_DT
    stride = round(REF_CHECKPOINTS[0] / dt)
    run = fs.simulate(r0, v0, dt=dt, n_steps=round(REF_CHECKPOINTS[-1] / dt), save_every=stride)
    checkpoints = [
        {"t": float(t), "pos": run.pos[k].tolist()}
        for k, t in enumerate(run.t)
        if round(t) in REF_CHECKPOINTS
    ]
    energy = [
        fs.total_energy(*fs.to_barycentric(x, v, gm)) for x, v in zip(run.pos, run.vel, strict=True)
    ]
    out = write_fixture(
        META["id"],
        {
            "dt": dt,
            "method": "multirate yoshida4 + J2 + GR (1PN, Sun)",
            "toleranceKm": 0.01,
            "energy": energy,
            "checkpoints": checkpoints,
        },  # fmt: skip
    )
    print(f"wrote {out} ({len(checkpoints)} checkpoints)")


if __name__ == "__main__":
    main()
