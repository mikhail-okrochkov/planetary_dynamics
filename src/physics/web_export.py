"""Write a system in the web viewer's format (web/public/data/systems/<id>.json).

Every system directory under ``simulations/`` has an ``export_web.py`` that
builds its bodies, initial states and metadata and calls :func:`write_system`.
This module keeps the file format in one place and maintains
``systems.json``, the index the viewer's system picker reads.

Format (all states in the system's own Cartesian frame; AU, days, GM in AU^3/day^2):

- ``id``, ``name``, ``subtitle``, ``credits`` (HTML), ``frame`` (text)
- ``extentAu``: rough size of the system, sets camera range and star field
- ``origin``: names of the bodies whose barycenter is the display origin
- ``zExaggeration``: whether the vertical-exaggeration slider makes sense
  (true when z is "up" out of a reference plane, false when it is a line of sight)
- ``views``: camera presets (label, direction from the target, distance [AU] or
  null, target body name or null = the origin)
- ``defaultSpeed`` (optional): starting playback speed [simulated days per second]
- ``cLight``: speed of light [AU/day] for GR from body 0; 0 = Newtonian only
- ``integrator``: base and maximum outer step [days], inner steps per orbit
- ``bodies``: name, kind, parent, around (names of the bodies whose barycenter
  the orbit is drawn around), gm, radiusKm, color, poleVector, and optional
  description, status, notes, lightRange (stars), reference (published orbit)
- ``snapshots``: starting states (r, v per body, relative to body 0); first = default
- ``groups``: fast groups for the multiple-time-step integrator
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np

from physics.systems import GroupSpec

__all__ = ["DATA_DIR", "FIXTURE_DIR", "WEB_DIR", "write_fixture", "write_system"]

WEB_DIR = Path(__file__).resolve().parents[2] / "web"
DATA_DIR = WEB_DIR / "public" / "data" / "systems"
FIXTURE_DIR = WEB_DIR / "src" / "physics" / "__fixtures__"
INDEX = WEB_DIR / "public" / "data" / "systems.json"


def default_around(bodies: Sequence[Any], i: int) -> list[str]:
    """What body ``i`` is drawn orbiting: its parent, else body 0 (none for body 0 itself)."""
    b = bodies[i]
    if getattr(b, "around", None):
        return list(b.around)
    if b.parent:
        return [b.parent]
    return [] if i == 0 else [bodies[0].name]


def write_system(
    meta: dict[str, Any],
    bodies: Sequence[Any],
    gm: np.ndarray,
    pole_vectors: Sequence[np.ndarray | None],
    snapshots: Sequence[tuple[float, str, np.ndarray, np.ndarray]],
    groups: Sequence[GroupSpec],
    extra: Sequence[dict[str, Any]] | None = None,
) -> Path:
    """Write ``<meta['id']>.json`` and register it in the index.

    ``snapshots``: (jd_tdb, iso, r, v) with r, v of shape (N, 3) relative to body 0.
    ``extra``: per-body optional fields (description, status, notes, reference, ...).
    """
    extra = extra or [{} for _ in bodies]
    records = []
    for i, b in enumerate(bodies):
        rec = {
            "name": b.name,
            "kind": b.kind,
            "parent": b.parent,
            "around": default_around(bodies, i),
            "gm": float(gm[i]),
            "radiusKm": b.radius_km,
            "color": b.color,
            "poleVector": None if pole_vectors[i] is None else [float(x) for x in pole_vectors[i]],
        }
        rec.update({k: v for k, v in extra[i].items() if v is not None})
        records.append(rec)
    data = {
        **meta,
        "units": {"length": "AU", "time": "day (TDB)", "gm": "AU^3/day^2"},
        "epoch_jd_tdb": float(snapshots[0][0]),
        "bodies": records,
        "snapshots": [
            {"epoch_jd_tdb": float(jd), "epoch_iso": iso, "r": r.tolist(), "v": v.tolist()}
            for jd, iso, r, v in snapshots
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
            for s in groups
        ],
    }
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    out = DATA_DIR / f"{meta['id']}.json"
    out.write_text(json.dumps(data, indent=1) + "\n")

    index = json.loads(INDEX.read_text()) if INDEX.exists() else []
    index = [s for s in index if s["id"] != meta["id"]]
    index.append({"id": meta["id"], "name": meta["name"], "order": meta.get("order", 99)})
    index.sort(key=lambda s: (s["order"], s["name"]))
    INDEX.write_text(json.dumps(index, indent=1) + "\n")
    return out


def write_fixture(system_id: str, fixture: dict[str, Any]) -> Path:
    """Python reference trajectory the TypeScript integrator is tested against."""
    FIXTURE_DIR.mkdir(parents=True, exist_ok=True)
    out = FIXTURE_DIR / f"{system_id}_reference.json"
    out.write_text(json.dumps(fixture) + "\n")
    return out
