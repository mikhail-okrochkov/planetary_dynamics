"""Interstellar objects: how well does a gravity-only model follow them?

The three known interstellar objects (1I/ʻOumuamua, 2I/Borisov, 3I/ATLAS) are
in the viewer as massless test particles on hyperbolic orbits. JPL's orbit
solutions for all three include non-gravitational accelerations (outgassing
for the two comets; a small, still-debated push on ʻOumuamua), which our
model leaves out.

This script starts from the JPL states at J2000 (as the viewer does) and
integrates the Sun, the eight planet-system barycenters and the three objects
with gravity only, Newtonian and with general relativity (the Sun's 1PN
correction, as in the viewer), then compares the objects' heliocentric
positions with JPL every 10 days up to the viewer's recent snapshot.

The J2000 starting states are themselves JPL's extrapolation of each
solution backwards (the objects were discovered in 2017, 2019 and 2025), so
this measures how much the omitted forces matter, not how well we know where
the objects really were in 2000.

Usage:
    uv run simulations/solar_system/interstellar.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.time import Time
from catalog import BODIES as CATALOG
from horizons import fetch_vectors
from run import BODIES as PLANETS
from run import C_LIGHT, GM_SUN

from physics.gravity import accelerations, gr_accelerations
from physics.integrators import integrate

HERE = Path(__file__).parent
DATA_DIR = HERE / "data"
OUT_DIR = HERE / "outputs"
AU_KM = (1 * u.AU).to_value(u.km)

START = "2000-01-01 12:00"
STOP = "2026-10-01 00:00"  # the viewer's recent snapshot (export_web.RECENT_EPOCH)
DT = 0.0625  # days, the viewer's base step
SAMPLE_DAYS = 10

OBJECTS = [b for b in CATALOG if b.kind == "interstellar"]


def states(command: str, start_jd: float, days: int) -> tuple[np.ndarray, np.ndarray]:
    return fetch_vectors(
        command,
        DATA_DIR,
        start=f"JD {start_jd:.6f}",
        stop=f"JD {start_jd + days:.6f}",
        step=f"{SAMPLE_DAYS} d",
    )


def main() -> None:
    start_jd = float(Time(START, scale="tdb").jd)
    days = int((Time(STOP, scale="tdb").jd - start_jd) // SAMPLE_DAYS) * SAMPLE_DAYS

    perturbers = [fetch_vectors(p.horizons_id, DATA_DIR, tlist=[start_jd])[1][0] for p in PLANETS]
    refs = [states(o.horizons, start_jd, days) for o in OBJECTS]
    ref_jd = refs[0][0]
    ref_pos = np.stack([s[:, :3] for _, s in refs], axis=1)  # (n_t, n_obj, 3)

    gm = np.concatenate([[GM_SUN], [p.gm for p in PLANETS], np.zeros(len(OBJECTS))])
    s0 = np.vstack([np.zeros(6), perturbers, [s[0] for _, s in refs]])
    pos, vel = s0[:, :3].copy(), s0[:, 3:].copy()
    pos -= gm @ pos / gm.sum()  # barycentric frame
    vel -= gm @ vel / gm.sum()

    dist_au = np.linalg.norm(ref_pos, axis=-1)
    err_km, ang_deg = {}, {}
    for gr in (False, True):
        label = "with GR" if gr else "Newtonian"
        print(f"Integrating {days / 365.25:.1f} years from {START}, dt = {DT} d ({label}) ...")
        traj = integrate(
            pos,
            vel,
            lambda x: accelerations(x, gm, G=1.0),
            dt=DT,
            n_steps=round(days / DT),
            save_every=round(SAMPLE_DAYS / DT),
            accel_v=(lambda x, v: gr_accelerations(x, v, gm, 0, c=C_LIGHT)) if gr else None,
        )
        if not np.allclose(traj.t, ref_jd - start_jd):
            raise RuntimeError("simulation and reference times do not line up")
        sim_pos = traj.pos[:, -len(OBJECTS) :] - traj.pos[:, :1]  # heliocentric
        err_km[gr] = np.linalg.norm(sim_pos - ref_pos, axis=-1) * AU_KM
        # Direction seen from the Sun (atan2: accurate for tiny angles).
        cross = np.linalg.norm(np.cross(sim_pos, ref_pos), axis=-1)
        dot = np.einsum("tbi,tbi->tb", sim_pos, ref_pos)
        ang_deg[gr] = np.degrees(np.arctan2(cross, dot))

    lines = [
        f"# Interstellar objects: gravity-only model vs JPL, {START} to {STOP} (TDB)",
        "",
        f"Sun + 8 planet-system barycenters, Yoshida 4th order, dt = {DT} d. "
        "Heliocentric position error at the end, and the largest error in the "
        "direction seen from the Sun over the whole run, without and with GR.",
        "",
        "| Object | Distance at end [AU] | Error at end, Newtonian [km] | "
        "Error at end, with GR [km] | Error, with GR [% of distance] | "
        "Max direction error, Newtonian [deg] | Max direction error, with GR [deg] |",
        "|---|---|---|---|---|---|---|",
    ]
    for k, o in enumerate(OBJECTS):
        lines.append(
            f"| {o.name} | {dist_au[-1, k]:.2f} | {err_km[False][-1, k]:,.0f} | "
            f"{err_km[True][-1, k]:,.0f} | "
            f"{100 * err_km[True][-1, k] / (dist_au[-1, k] * AU_KM):.4f} | "
            f"{ang_deg[False][:, k].max():.4f} | {ang_deg[True][:, k].max():.4f} |"
        )
    text = "\n".join(lines) + "\n"
    print(text)
    OUT_DIR.mkdir(exist_ok=True)
    (OUT_DIR / "interstellar_results.md").write_text(text)

    plt.style.use("dark_background")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    years = 2000 + (ref_jd - start_jd) / 365.25
    for k, o in enumerate(OBJECTS):
        ax.semilogy(years[1:], np.maximum(err_km[True][1:, k], 1e-3), color=o.color, label=o.name)
        ax.semilogy(years[1:], np.maximum(err_km[False][1:, k], 1e-3), color=o.color, ls="--",
                    lw=0.9, alpha=0.6)  # fmt: skip
    ax.set(
        xlabel="year",
        ylabel="position error vs JPL [km]",
        title="Interstellar objects, gravity-only model from JPL states at J2000\n"
        "(solid: with GR, dashed: Newtonian)",
    )
    ax.grid(alpha=0.15, which="both")
    ax.legend(frameon=False)
    for ext in ("png", "svg"):
        fig.savefig(OUT_DIR / f"interstellar_errors.{ext}", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT_DIR / 'interstellar_errors.png'}")


if __name__ == "__main__":
    main()
