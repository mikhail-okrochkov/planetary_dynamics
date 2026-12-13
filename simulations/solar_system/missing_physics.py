"""What's left after Newton? Add physics to the N-body model one piece at a time.

The plain N-body model (Sun + 8 planet-system barycenters, Newtonian gravity)
misses JPL by 1,000-2,000 km for the inner planets after 25 years. This script
reruns it with each candidate missing effect switched on and compares every
variant with JPL:

- general relativity (1PN correction from the Sun),
- the Moon as a separate body (the Earth-Moon barycenter is not a point mass),
- the four largest asteroids (Ceres, Vesta, Pallas, Hygiea).

Usage:
    uv run simulations/solar_system/missing_physics.py            # J2000, 25 years (~7 min)

Outputs (``outputs/``): ``missing_physics.png/svg`` and ``missing_physics.md``.
Same units, data and integrator as ``run.py``.
"""

from __future__ import annotations

import argparse

import matplotlib.pyplot as plt
import numpy as np
from astropy.time import Time
from run import (
    AU_KM,
    BODIES,
    DATA_DIR,
    INNER,
    OUT_DIR,
    RICHARDSON_FACTOR,
    initial_state,
    nbody_label,
    nbody_setup,
    reference_positions,
    save,
    simulate,
)

# (physics switched on, line style in the figure)
VARIANTS = [
    ((), "-"),
    (("asteroids",), ":"),
    (("gr",), "--"),
    (("gr", "moon"), "-"),
    (("gr", "moon", "asteroids"), "-."),
]
COLORS = ["#9a9a9a", "#e0603a", "#4f9df7", "#ffd75e", "#c48ff0"]
FULL = ("gr", "moon", "asteroids")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--epoch", default="2000-01-01 12:00", help="start time, TDB")
    parser.add_argument("--years", type=float, default=25.0)
    # Half run.py's step: at 0.0625 d, Mercury's integrator error (~25 km) would
    # hide everything after GR.
    parser.add_argument("--dt", type=float, default=0.03125, help="time step [days]")
    parser.add_argument("--sample-days", type=int, default=10)
    args = parser.parse_args()
    OUT_DIR.mkdir(exist_ok=True)

    epoch_jd = float(Time(args.epoch, scale="tdb").jd)
    days = int(args.years * 365.25 // args.sample_days) * args.sample_days
    n_steps, save_every = round(days / args.dt), round(args.sample_days / args.dt)

    print(f"Loading JPL states (cached in {DATA_DIR}) ...")
    r0, v0 = initial_state(epoch_jd)
    ref_jd, ref_pos = reference_positions(epoch_jd, days, args.sample_days)

    err, drift = {}, {}
    for physics, _ in VARIANTS:
        label = nbody_label(physics)
        print(f"Integrating {label} ...")
        setup = nbody_setup(r0, v0, epoch_jd, physics)
        run = simulate(
            "nbody", r0, v0, dt=args.dt, n_steps=n_steps, save_every=save_every, setup=setup
        )
        if not np.allclose(run.t, ref_jd - epoch_jd):
            raise RuntimeError("simulation and reference times do not line up")
        err[physics] = np.linalg.norm(run.pos - ref_pos, axis=-1) * AU_KM
        drift[physics] = run.energy_drift
        if physics == FULL:
            full = run

    print("Estimating integrator error of the full model (rerun at 2*dt) ...")
    coarse = simulate(
        "nbody",
        r0,
        v0,
        dt=2 * args.dt,
        n_steps=n_steps // 2,
        save_every=save_every // 2,
        setup=nbody_setup(r0, v0, epoch_jd, FULL),
    )
    int_err = np.linalg.norm(full.pos - coarse.pos, axis=-1) / RICHARDSON_FACTOR * AU_KM

    years = (ref_jd - epoch_jd) / 365.25
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True, sharey=True)
    for ax, i in zip(axes.flat, range(INNER), strict=True):
        for (physics, ls), color in zip(VARIANTS, COLORS, strict=True):
            ax.semilogy(years[1:], err[physics][1:, i], color=color, ls=ls, lw=1.4,
                        label=nbody_label(physics))  # fmt: skip
        ax.semilogy(years[1:], np.maximum(int_err[1:, i], 1e-3), color="w", lw=0.7, alpha=0.6,
                    ls=(0, (1, 2)), label="integrator error, full model (estimate)")  # fmt: skip
        ax.set(title=BODIES[i].name, ylim=(0.1, 2e4))
        ax.grid(alpha=0.12, which="both")
    for ax in axes[1]:
        ax.set_xlabel("years since epoch")
    for ax in axes[:, 0]:
        ax.set_ylabel("position error vs JPL [km]")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=9, frameon=False)
    fig.subplots_adjust(bottom=0.15)
    fig.suptitle(
        "Inner planets: what the Newtonian N-body model is missing (reference: JPL DE441)", y=0.95
    )
    save(fig, "missing_physics")

    lines = [
        f"# Missing physics: error vs JPL after {days / 365.25:.1f} years from {args.epoch}",
        "",
        f"Integrator: yoshida4, dt = {args.dt} d. Final position error [km]; "
        "last row: max relative energy drift (1PN energy when GR is on).",
        "",
        "| Planet | " + " | ".join(nbody_label(p) for p, _ in VARIANTS)
        + " | integrator error (full) |",
        "|---" * (len(VARIANTS) + 2) + "|",
    ]  # fmt: skip
    for i, b in enumerate(BODIES):
        cells = [f"{err[p][-1, i]:,.{0 if err[p][-1, i] >= 10 else 1}f}" for p, _ in VARIANTS]
        lines.append(f"| {b.name} | " + " | ".join(cells) + f" | {int_err[-1, i]:.2g} |")
    lines.append("| energy drift | " + " | ".join(f"{drift[p]:.0e}" for p, _ in VARIANTS) + " | |")
    (OUT_DIR / "missing_physics.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
