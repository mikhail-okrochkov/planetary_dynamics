"""Full solar system: Sun, planets, major moons, dwarf planets, asteroids, a comet.

All bodies with known mass attract each other (Newtonian N-body); bodies
without a measured mass are test particles. Moons are integrated with their
planet in a "fast group" with smaller steps (multiple-time-step symplectic
integrator), including the planet's oblateness (J2), which strongly affects
moon orbits, and general relativity (first post-Newtonian correction from the
Sun, on every body; ``--no-gr`` to switch it off).

Validates every body against JPL Horizons: planets and minor bodies by
heliocentric position, moons by position relative to their planet.

Usage:
    uv run simulations/solar_system/full_system.py                 # 1 year from J2000 (~4 min)
    uv run simulations/solar_system/full_system.py --compare-no-j2 # also run without J2
    uv run simulations/solar_system/full_system.py --no-gr         # Newtonian gravity only
"""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy import constants as const
from astropy import units as u
from astropy.time import Time
from catalog import BODIES, BY_NAME
from horizons import fetch_vectors

from physics.gravity import (
    accelerations,
    gr_accelerations,
    gr_energy,
    j2_accelerations,
    j2_potential_energy,
    potential_energy,
)
from physics.integrators import FastGroup, Trajectory, integrate_multirate
from physics.kepler import state_to_elements

HERE = Path(__file__).parent
DATA_DIR = HERE / "data"
OUT_DIR = HERE / "outputs"

GM_TO_SIM = (1 * u.km**3 / u.s**2).to_value(u.AU**3 / u.day**2)
KM_TO_AU = (1 * u.km).to_value(u.AU)
AU_KM = 1 / KM_TO_AU
C_LIGHT = const.c.to_value(u.AU / u.day)
OBLIQUITY_J2000 = math.radians(84381.448 / 3600)  # IAU 1976, as used by Horizons

DEFAULT_DT = 0.0625  # days
STEPS_PER_MOON_ORBIT = 320  # inner steps per orbit of the fastest moon in a group


def pole_vector(ra_deg: float, dec_deg: float) -> np.ndarray:
    """Equatorial (ICRF) pole direction expressed in ecliptic J2000 coordinates."""
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    x, y, z = math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)
    c, s = math.cos(OBLIQUITY_J2000), math.sin(OBLIQUITY_J2000)
    return np.array([x, y * c + z * s, -y * s + z * c])


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------


def initial_states(epoch_jd: float) -> tuple[np.ndarray, np.ndarray]:
    """Heliocentric states for all bodies (Sun first, at the origin)."""
    r0 = np.zeros((len(BODIES), 3))
    v0 = np.zeros((len(BODIES), 3))
    for i, b in enumerate(BODIES[1:], start=1):
        state = fetch_vectors(b.horizons, DATA_DIR, tlist=[epoch_jd])[1][0]
        r0[i], v0[i] = state[:3], state[3:]
    return r0, v0


def reference_positions(epoch_jd: float, days: float, step_days: int):
    """Heliocentric JPL positions: (jd, pos[n_t, n_bodies, 3]); the Sun stays at 0."""
    jds, out = None, []
    for b in BODIES[1:]:
        jd, state = fetch_vectors(
            b.horizons,
            DATA_DIR,
            start=f"JD {epoch_jd:.6f}",
            stop=f"JD {epoch_jd + days:.6f}",
            step=f"{step_days} d",
        )
        jds = jd if jds is None else jds
        if not np.array_equal(jd, jds):
            raise RuntimeError(f"Horizons returned mismatched times for {b.name}")
        out.append(state[:, :3])
    pos = np.stack(out, axis=1)
    return jds, np.concatenate([np.zeros((len(jds), 1, 3)), pos], axis=1)


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------


@dataclass
class GroupSpec:
    """A planet and its moons: indices into BODIES (host first) plus J2 data."""

    host: int
    indices: np.ndarray
    j2: float
    radius: float  # AU
    pole: np.ndarray
    min_period: float  # days, fastest moon


def group_specs(r0: np.ndarray, v0: np.ndarray, gm: np.ndarray) -> list[GroupSpec]:
    specs = []
    for h, body in enumerate(BODIES):
        moons = [i for i, b in enumerate(BODIES) if b.parent == body.name]
        if not moons:
            continue
        mu = gm[h] + gm[moons]
        el = state_to_elements(r0[moons] - r0[h], v0[moons] - v0[h], mu)
        j2, radius_km = body.j2 or (0.0, body.radius_km)
        specs.append(
            GroupSpec(
                host=h,
                indices=np.array([h, *moons]),
                j2=j2,
                radius=radius_km * KM_TO_AU,
                pole=pole_vector(*body.pole),
                min_period=float(el.period(mu).min()),
            )
        )
    return specs


def substeps_for(spec: GroupSpec, dt: float) -> int:
    return max(1, math.ceil(abs(dt) / (spec.min_period / STEPS_PER_MOON_ORBIT)))


def gm_array() -> np.ndarray:
    return np.array([b.gm for b in BODIES]) * GM_TO_SIM


def to_barycentric(r0, v0, gm):
    pos = r0 - gm @ r0 / gm.sum()
    vel = v0 - gm @ v0 / gm.sum()
    return pos, vel


def simulate(
    r0, v0, *, dt: float, n_steps: int, save_every: int, j2: bool = True, gr: bool = True
) -> Trajectory:
    """Integrate from heliocentric states; returns *heliocentric* positions/velocities.

    GR is the Sun's 1PN correction on every body, applied in the slow (outer)
    kicks. For moons it is sampled at the outer step, which is fine: its
    effect on a moon's orbit around its planet is far below the J2 errors.
    """
    gm = gm_array()
    specs = group_specs(r0, v0, gm)
    pos, vel = to_barycentric(r0, v0, gm)

    def make_fast(spec: GroupSpec):
        gm_g = gm[spec.indices]
        sats = np.arange(1, len(spec.indices))

        def fast(xg):
            a = accelerations(xg, gm_g, G=1.0)
            if j2 and spec.j2:
                a += j2_accelerations(
                    xg, gm_g, 0, sats, j2=spec.j2, radius=spec.radius, pole=spec.pole
                )
            return a

        return fast

    def slow(x):
        a = accelerations(x, gm, G=1.0)
        for spec in specs:  # remove the in-group pairs; the fast step handles those
            a[spec.indices] -= accelerations(x[spec.indices], gm[spec.indices], G=1.0)
        return a

    groups = [FastGroup(s.indices, make_fast(s), substeps_for(s, dt)) for s in specs]

    def slow_gr(x, v):
        return gr_accelerations(x, v, gm, 0, c=C_LIGHT)  # the Sun is body 0

    traj = integrate_multirate(
        pos,
        vel,
        slow,
        groups,
        dt=dt,
        n_steps=n_steps,
        save_every=save_every,
        slow_accel_v=slow_gr if gr else None,
    )
    return Trajectory(traj.t, traj.pos - traj.pos[:, :1], traj.vel - traj.vel[:, :1])


def total_energy(pos, vel, j2: bool = True, gr: bool = True) -> float:
    gm = gm_array()
    e = 0.5 * np.einsum("b,bi,bi->", gm, vel, vel) + potential_energy(pos, gm, G=1.0)
    if gr:
        e += gr_energy(pos, vel, gm, 0, c=C_LIGHT)
    if j2:
        for s in group_specs(pos, vel, gm):
            if s.j2:
                e += j2_potential_energy(
                    pos, gm, s.host, s.indices[1:], j2=s.j2, radius=s.radius, pole=s.pole
                )
    return e


# ---------------------------------------------------------------------------
# Comparison with JPL
# ---------------------------------------------------------------------------


def relative_errors(sim_pos: np.ndarray, ref_pos: np.ndarray):
    """Position error [km] and direction error [deg] for every body vs JPL.

    Moons are measured relative to their planet, everything else relative to
    the Sun (both arrays are heliocentric).
    """
    n_t, n = sim_pos.shape[:2]
    err_km = np.zeros((n_t, n))
    ang_deg = np.zeros((n_t, n))
    for i, b in enumerate(BODIES[1:], start=1):
        origin = BODIES.index(BY_NAME[b.parent]) if b.parent else 0
        s = sim_pos[:, i] - sim_pos[:, origin]
        r = ref_pos[:, i] - ref_pos[:, origin]
        err_km[:, i] = np.linalg.norm(s - r, axis=1) * AU_KM
        cos = np.einsum("ti,ti->t", s, r) / (np.linalg.norm(s, axis=1) * np.linalg.norm(r, axis=1))
        ang_deg[:, i] = np.degrees(np.arccos(np.clip(cos, -1, 1)))
    return err_km, ang_deg


def plot_errors(years, errors: dict[str, np.ndarray], kinds: list[str], path: Path) -> None:
    plt.style.use("dark_background")
    fig, axes = plt.subplots(1, len(kinds), figsize=(6 * len(kinds), 5), sharey=True)
    styles = {"with J2": "-", "without J2": "--"}
    for ax, kind in zip(np.atleast_1d(axes), kinds, strict=True):
        for label, err in errors.items():
            for i, b in enumerate(BODIES):
                if b.kind != kind:
                    continue
                ax.semilogy(
                    years[1:],
                    np.maximum(err[1:, i], 1e-3),
                    color=b.color,
                    ls=styles.get(label, "-"),
                    lw=1.2,
                    label=b.name if label == next(iter(errors)) else None,
                )
        ax.set(title=f"{kind}s", xlabel="years since epoch")
        ax.grid(alpha=0.15, which="both")
        ax.legend(fontsize=7, ncol=2, frameon=False)
    np.atleast_1d(axes)[0].set_ylabel("position error vs JPL [km]")
    if len(errors) > 1:
        fig.suptitle("solid: with planetary oblateness (J2); dashed: point-mass planets")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--epoch", default="2000-01-01 12:00", help="start time, TDB")
    parser.add_argument("--years", type=float, default=1.0)
    parser.add_argument("--dt", type=float, default=DEFAULT_DT, help="outer step [days]")
    parser.add_argument("--sample-days", type=int, default=5)
    parser.add_argument("--compare-no-j2", action="store_true")
    parser.add_argument("--no-gr", action="store_true", help="switch off general relativity")
    args = parser.parse_args()

    save_every = round(args.sample_days / args.dt)
    epoch_jd = float(Time(args.epoch, scale="tdb").jd)
    days = int(args.years * 365.25 // args.sample_days) * args.sample_days
    n_steps = round(days / args.dt)
    OUT_DIR.mkdir(exist_ok=True)

    print(f"Fetching JPL Horizons data for {len(BODIES)} bodies (cached in {DATA_DIR}) ...")
    r0, v0 = initial_states(epoch_jd)
    ref_jd, ref_pos = reference_positions(epoch_jd, days, args.sample_days)

    gm = gm_array()
    for s in group_specs(r0, v0, gm):
        print(
            f"  {BODIES[s.host].name:8} group: {len(s.indices) - 1} moons, fastest period "
            f"{s.min_period:.3f} d -> {substeps_for(s, args.dt)} substeps per step"
        )

    runs = {"with J2": True} | ({"without J2": False} if args.compare_no_j2 else {})
    errors, angles = {}, {}
    for label, use_j2 in runs.items():
        print(f"Integrating {days / 365.25:.1f} years ({label}) ...")
        traj = simulate(
            r0,
            v0,
            dt=args.dt,
            n_steps=n_steps,
            save_every=save_every,
            j2=use_j2,
            gr=not args.no_gr,
        )
        if not np.allclose(traj.t, ref_jd - epoch_jd):
            raise RuntimeError("simulation and reference times do not line up")
        errors[label], angles[label] = relative_errors(traj.pos, ref_pos)
        if use_j2:
            bary_gm = gm_array()
            # Energy is frame-independent up to a constant: use barycentric states.
            e = [
                total_energy(*to_barycentric(x, v, bary_gm), gr=not args.no_gr)
                for x, v in zip(
                    traj.pos[:: max(1, len(traj.t) // 20)],
                    traj.vel[:: max(1, len(traj.t) // 20)],
                    strict=True,
                )
            ]
            drift = max(abs(x / e[0] - 1) for x in e)

    years = (ref_jd - epoch_jd) / 365.25
    plot_errors(years, errors, ["moon", "dwarf", "asteroid"], OUT_DIR / "full_errors.png")

    lines = [
        f"# Full solar system vs JPL, {days / 365.25:.1f} years from {args.epoch}",
        "",
        f"Outer step {args.dt} d, {STEPS_PER_MOON_ORBIT} inner steps per fastest-moon orbit, "
        f"general relativity {'off' if args.no_gr else 'on'}. "
        f"Max relative energy drift (with J2): {drift:.1e}.",
        "Moons: error relative to their planet; others: heliocentric.",
        "",
        "| Body | Kind | Error [km] | Direction error [deg] |"
        + (
            ""
            if not args.compare_no_j2
            else " Error without J2 [km] | Direction without J2 [deg] |"
        ),
        "|---|---|---|---|" + ("" if not args.compare_no_j2 else "---|---|"),
    ]
    for i, b in enumerate(BODIES[1:], start=1):
        row = (
            f"| {b.name} | {b.kind} | {errors['with J2'][-1, i]:,.0f} "
            f"| {angles['with J2'][-1, i]:.4f} |"
        )
        if args.compare_no_j2:
            row += f" {errors['without J2'][-1, i]:,.0f} | {angles['without J2'][-1, i]:.2f} |"
        lines.append(row)
    text = "\n".join(lines) + "\n"
    (OUT_DIR / "full_results.md").write_text(text)
    print(text)
    print(f"Outputs written to {OUT_DIR}")


if __name__ == "__main__":
    main()
