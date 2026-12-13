"""Export the full solar-system model (and a test reference) for the web viewer.

Writes:
- web/public/data/solar_system.json: epoch, every body (kind, parent, GM,
  size, colour, spin pole, heliocentric initial state from JPL Horizons,
  published reference orbital data for the info cards) and
  the moon groups (J2, pole, fastest moon period) that set up the
  multiple-time-step integrator, exactly as full_system.py uses them, and
  the speed of light for the general-relativity correction.
- web/src/physics/__fixtures__/nbody_reference.json: heliocentric positions
  from the Python integrator at a few checkpoints, so the TypeScript port can
  be tested against it.

Usage:
    uv run simulations/solar_system/export_web.py [--epoch "2000-01-01 12:00"]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import full_system as fs
import reference_data
from astropy.time import Time
from catalog import BODIES, pole_of

WEB = Path(__file__).resolve().parents[2] / "web"
DATA_OUT = WEB / "public" / "data" / "solar_system.json"
FIXTURE_OUT = WEB / "src" / "physics" / "__fixtures__" / "nbody_reference.json"

REF_CHECKPOINTS = (10, 20)  # days
# A recent JPL snapshot, so the viewer's "Today" button starts close to now
# instead of integrating decades from J2000. Bump it occasionally.
RECENT_EPOCH = "2026-10-01 00:00"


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

    data = {
        "description": "Heliocentric initial states, JPL Horizons (DE441 + satellite ephemerides)",
        "frame": "ecliptic and equinox of J2000, heliocentric",
        "units": {"length": "AU", "time": "day (TDB)", "gm": "AU^3/day^2"},
        # Speed of light [AU/day] for the general-relativity correction.
        "cLight": fs.C_LIGHT,
        "epoch_jd_tdb": float(epoch.jd),
        "epoch_iso": epoch.isot,
        "integrator": {"dt": fs.DEFAULT_DT, "stepsPerMoonOrbit": fs.STEPS_PER_MOON_ORBIT},
        "bodies": [
            {
                "name": b.name,
                "kind": b.kind,
                "parent": b.parent,
                "gm": float(gm[i]),
                "radiusKm": b.radius_km,
                "color": b.color,
                "pole": list(pole_of(b)) if pole_of(b) else None,
                "r0": r0[i].tolist(),
                "v0": v0[i].tolist(),
                "reference": reference.get(b.name),
            }
            for i, b in enumerate(BODIES)
        ],
        # Extra starting points: the viewer resets to the latest one before a
        # requested time and integrates from there (heliocentric, same order).
        "snapshots": [
            {
                "epoch_jd_tdb": float(epoch.jd),
                "epoch_iso": epoch.isot,
                "r": r0.tolist(),
                "v": v0.tolist(),
            },
            {
                "epoch_jd_tdb": float(recent.jd),
                "epoch_iso": recent.isot,
                "r": r_recent.tolist(),
                "v": v_recent.tolist(),
            },
        ],
        "groups": [
            {
                "host": s.host,
                "members": s.indices.tolist(),
                "j2": s.j2,
                "radius": s.radius,
                "pole": s.pole.tolist(),
                "minPeriod": s.min_period,
            }
            for s in specs
        ],
    }
    DATA_OUT.parent.mkdir(parents=True, exist_ok=True)
    DATA_OUT.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {DATA_OUT} ({len(BODIES)} bodies, {len(specs)} moon groups)")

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
    fixture = {
        "dt": dt,
        "method": "multirate yoshida4 + J2 + GR (1PN, Sun)",
        "energy": energy,
        "checkpoints": checkpoints,
    }
    FIXTURE_OUT.parent.mkdir(parents=True, exist_ok=True)
    FIXTURE_OUT.write_text(json.dumps(fixture) + "\n")
    print(f"wrote {FIXTURE_OUT} ({len(checkpoints)} checkpoints)")


if __name__ == "__main__":
    main()
