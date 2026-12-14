"""Alpha Centauri: three stars and two planets, checked against observations.

Checks (results go to outputs/results.md, figures to outputs/):
1. α Cen A-B: the N-body integration (started from the published orbit at J2000)
   against measured positions of B relative to A, 2010-2019.
2. Proxima: its orbit around A+B from the measured relative position and
   velocity, with a Monte Carlo over the measurement uncertainties (is it bound?
   how well is the orbit known?), compared with the published orbits.
3. Proxima in the full three-star N-body problem vs a two-body (Kepler) orbit
   around A+B as a point mass: does the binary's structure matter?
4. Proxima b and d: periods from the simulation vs the radial-velocity periods,
   and energy conservation with all five bodies.

Usage:
    uv run simulations/alpha_centauri/run.py            # ~1 min
"""

from __future__ import annotations

import argparse
import dataclasses
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import system as s
from catalog import (
    AB_ORBIT,
    ASTROMETRY,
    BODIES,
    GM_SUN,
    PARALLAX_ARCSEC,
    PLANETS,
    PROXIMA_ORBIT_AKESON21,
    PROXIMA_ORBIT_KERVELLA17,
    PROXIMA_REL_UVW_KMS,
    PROXIMA_REL_XYZ_PC,
)

from physics import systems
from physics.kepler import propagate, state_to_elements

HERE = Path(__file__).parent
OUT_DIR = HERE / "outputs"
EPOCH_YEAR = 2000.0  # J2000; the simulation's start
DAYS_PER_YEAR = 365.25
SEED = 2017
# Kervella et al. 2017, Table B.1 uncertainties (1 sigma)
XYZ_SIGMA_PC = (0.00089, 0.00089, 0.00002)
UVW_SIGMA_KMS = (0.038, 0.027, 0.016)

STARS = BODIES[:3]
# For long runs: B in a fast group around A (multiple time steps), no planets.
STARS_GROUPED = [STARS[0], dataclasses.replace(STARS[1], parent=STARS[0].name), STARS[2]]


def save(fig, name: str) -> None:
    for ext in ("png", "svg"):
        fig.savefig(OUT_DIR / f"{name}.{ext}", dpi=150, bbox_inches="tight")
    plt.close(fig)


def sky_xy_arcsec(sep, pa):
    """Separation/PA -> plot coordinates (x = west, y = north) [arcsec]."""
    pa = np.radians(pa)
    return -sep * np.sin(pa), sep * np.cos(pa)


# --------------------------------------------------------------------- 1. A-B
def check_ab(dt: float):
    """N-body A-B (plus Proxima) from J2000 vs the astrometry."""
    jd0 = s.jyear_to_jd(EPOCH_YEAR)
    t_end = max(t for t, *_ in ASTROMETRY) + 0.1
    n_steps = round((s.jyear_to_jd(t_end) - jd0) / dt)
    r0, v0 = s.initial_states(jd0, STARS)
    traj = s.simulate(STARS, r0, v0, dt=dt, n_steps=n_steps, save_every=1)
    rel = traj.pos[:, s.B] - traj.pos[:, s.A]
    energy = [s.total_energy(STARS, x, v) for x, v in zip(traj.pos, traj.vel, strict=True)]
    drift = np.max(np.abs(np.array(energy) / energy[0] - 1))

    rows = []
    for t, pa, sep, sigma, ref in ASTROMETRY:
        jd = s.jyear_to_jd(t)
        r = np.array([np.interp(jd - jd0, traj.t, rel[:, k]) for k in range(3)])
        sep_sim, pa_sim = s.separation_pa(r)
        sep_orbit, pa_orbit = s.separation_pa(s.ab_relative_state(jd)[0])
        rows.append({
            "t": t, "ref": ref, "sigma": sigma, "sep": sep, "pa": pa,
            "dsep_mas": 1000 * (sep_sim - sep),
            "dtan_mas": 1000 * sep * np.radians((pa_sim - pa + 180) % 360 - 180),
            "dpa_deg": (pa_sim - pa + 180) % 360 - 180,
            "vs_orbit_mas": 1000 * np.hypot(sep_sim - sep_orbit,
                                            sep * np.radians(pa_sim - pa_orbit)),
        })  # fmt: skip
    return rows, drift


def plot_ab(rows) -> None:
    plt.style.use("dark_background")
    fig, (ax, ax_r) = plt.subplots(1, 2, figsize=(12, 5.4), width_ratios=(1.1, 1))
    o = AB_ORBIT
    jd0 = s.jyear_to_jd(o["T0_yr"])
    ts = jd0 + np.linspace(0, o["P_yr"] * DAYS_PER_YEAR, 800)
    orbit = np.array([s.separation_pa(s.ab_relative_state(t)[0]) for t in ts])
    x, y = sky_xy_arcsec(orbit[:, 0], orbit[:, 1])
    ax.plot(x, y, color="#ffcf96", lw=1.2, label="orbit of B (Akeson et al. 2021)")
    for year in range(1960, 2040, 10):
        sep, pa = s.separation_pa(s.ab_relative_state(s.jyear_to_jd(year))[0])
        px, py = sky_xy_arcsec(sep, pa)
        ax.plot(px, py, "o", ms=3, color="#ffcf96")
        ax.annotate(str(year), (px, py), textcoords="offset points", xytext=(5, 3),
                    fontsize=7, color="0.75")  # fmt: skip
    obs = np.array([(r["sep"], r["pa"]) for r in rows])
    ox, oy = sky_xy_arcsec(obs[:, 0], obs[:, 1])
    ax.plot(ox, oy, "x", color="#4f9df7", ms=7, mew=1.5, label="measured, 2010–2019")
    ax.plot(0, 0, "*", color="#fff1dc", ms=14, label="α Cen A")
    ax.set(xlabel="west of A [arcsec]", ylabel="north of A [arcsec]", aspect="equal",
           title="α Cen B around A, as seen from Earth")  # fmt: skip
    ax.legend(fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.1))
    ax.grid(alpha=0.15)

    measured = [r for r in rows if r["sigma"] is not None]
    t = np.array([r["t"] for r in measured])
    sig = 1000 * np.array([r["sigma"] for r in measured])
    ax_r.errorbar(t - 0.03, [r["dsep_mas"] for r in measured], yerr=sig, fmt="o", ms=4,
                  color="#4f9df7", label="separation")  # fmt: skip
    ax_r.errorbar(t + 0.03, [r["dtan_mas"] for r in measured], yerr=sig, fmt="s", ms=4,
                  color="#e0603a", label="along the orbit (PA × sep)")  # fmt: skip
    ax_r.axhline(0, color="0.6", lw=0.8)
    ax_r.set(xlabel="year", ylabel="simulation − measured [mas]",
             title="Residuals (N-body from J2000)")  # fmt: skip
    ax_r.legend(fontsize=8, frameon=False)
    ax_r.grid(alpha=0.15)
    fig.tight_layout()
    save(fig, "ab_orbit")


# ----------------------------------------------------------------- 2. Proxima
def proxima_monte_carlo(n: int):
    """Orbital elements of Proxima around A+B for states drawn from the uncertainties."""
    rng = np.random.default_rng(SEED)
    xyz = rng.normal(PROXIMA_REL_XYZ_PC, XYZ_SIGMA_PC, size=(n, 3))
    uvw = rng.normal(PROXIMA_REL_UVW_KMS, UVW_SIGMA_KMS, size=(n, 3))
    r, v = s.galactic_to_sim(xyz * 206264.806, uvw * s.KM_S_TO_AU_DAY)
    mu = systems.gm_array(STARS).sum()
    return r, v, state_to_elements(r, v, mu), mu


def summarize(x):
    lo, mid, hi = np.percentile(x, [16, 50, 84])
    return mid, mid - lo, hi - mid


def kepler_track(r, v, mu, times):
    out = np.empty((len(times), *np.shape(r)))
    for k, t in enumerate(times):
        out[k] = propagate(r, v, mu, t)[0] if t else r
    return out


def plot_proxima(r_mc, v_mc, el_mc, mu, n_show: int = 60) -> None:
    r0, v0 = s.proxima_relative_state()
    el0 = state_to_elements(r0[None], v0[None], mu)
    period = float(el0.period(mu)[0])
    times = np.linspace(0, period, 500)
    nominal = kepler_track(r0[None], v0[None], mu, times)[:, 0]
    bound = np.flatnonzero(el_mc.e < 1)[:n_show]
    span = 1.1 * period
    t_mc = np.linspace(0, span, 500)
    sample = kepler_track(r_mc[bound], v_mc[bound], mu, t_mc)

    plt.style.use("dark_background")
    fig, (ax, ax_d) = plt.subplots(1, 2, figsize=(12, 5.4), width_ratios=(1, 1.15))
    for k in range(len(bound)):
        ax.plot(sample[:, k, 0] / 1e3, sample[:, k, 1] / 1e3, color="#ff8f5e", lw=0.4, alpha=0.25)
        ax_d.plot(t_mc / DAYS_PER_YEAR / 1e3, np.linalg.norm(sample[:, k], axis=1) / 1e3,
                  color="#ff8f5e", lw=0.4, alpha=0.25)  # fmt: skip
    ax.plot(nominal[:, 0] / 1e3, nominal[:, 1] / 1e3, color="#ff8f5e", lw=2,
            label="best estimate")  # fmt: skip
    ax.plot([], [], color="#ff8f5e", lw=0.6, alpha=0.6, label="within the uncertainties")
    ax.plot(r0[0] / 1e3, r0[1] / 1e3, "o", color="#ff8f5e", ms=6)
    ax.annotate("Proxima today", (r0[0] / 1e3, r0[1] / 1e3), textcoords="offset points",
                xytext=(8, -4), fontsize=8)  # fmt: skip
    ax.plot(0, 0, "*", color="#fff1dc", ms=12, label="α Cen A+B")
    ax.set(xlabel="west [thousand AU]", ylabel="north [thousand AU]", aspect="equal",
           title="Proxima's orbit, as seen from Earth")  # fmt: skip
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    ax.grid(alpha=0.15)

    d = np.linalg.norm(nominal, axis=1) / 1e3
    ax_d.plot(times / DAYS_PER_YEAR / 1e3, d, color="#ff8f5e", lw=2)
    for key, ls in (("peri_au", ":"), ("apo_au", "--")):
        ax_d.axhline(PROXIMA_ORBIT_KERVELLA17[key] / 1e3, color="0.7", lw=0.8, ls=ls)
    ax_d.text(0.99, PROXIMA_ORBIT_KERVELLA17["apo_au"] / 1e3, "apastron, Kervella+17 ",
              ha="right", va="bottom", fontsize=7, color="0.75",
              transform=ax_d.get_yaxis_transform())  # fmt: skip
    ax_d.text(0.99, PROXIMA_ORBIT_KERVELLA17["peri_au"] / 1e3, "periastron, Kervella+17 ",
              ha="right", va="top", fontsize=7, color="0.75",
              transform=ax_d.get_yaxis_transform())  # fmt: skip
    ax_d.set(xlabel="thousand years from now", ylabel="distance from α Cen A+B [thousand AU]",
             title="Distance over one orbit")  # fmt: skip
    ax_d.set_ylim(bottom=0)
    ax_d.grid(alpha=0.15)
    fig.tight_layout()
    save(fig, "proxima_orbit")


# ---------------------------------------------------- 3. three-star dynamics
def check_three_star(years: float, dt_years: float, steps_per_orbit: int):
    """Proxima relative to the A-B barycenter: full N-body vs Kepler around a point mass."""
    gm = systems.gm_array(STARS_GROUPED)
    r0, v0 = s.initial_states(s.jyear_to_jd(EPOCH_YEAR), STARS_GROUPED)
    dt = dt_years * DAYS_PER_YEAR
    n_steps = round(years / dt_years)
    traj = systems.simulate(STARS_GROUPED, r0, v0, dt=dt, n_steps=n_steps,
                            save_every=max(1, n_steps // 50), steps_per_orbit=steps_per_orbit,
                            j2=False)  # fmt: skip

    def proxima_rel(pos):
        ab = (gm[0] * pos[..., 0, :] + gm[1] * pos[..., 1, :]) / (gm[0] + gm[1])
        return pos[..., 2, :] - ab

    rel_r, rel_v = proxima_rel(traj.pos), proxima_rel(traj.vel)
    kep = kepler_track(rel_r[0][None], rel_v[0][None], gm.sum(), traj.t)[:, 0]
    diff = np.linalg.norm(rel_r - kep, axis=1)
    energy = [s.total_energy(STARS_GROUPED, x, v) for x, v in zip(traj.pos, traj.vel, strict=True)]
    return float(diff.max()), float(np.max(np.abs(np.array(energy) / energy[0] - 1)))


# ------------------------------------------------------------------ 4. planets
def check_planets(days: float, dt: float):
    r0, v0 = s.initial_states(s.jyear_to_jd(EPOCH_YEAR))
    n_steps = round(days / dt)
    traj = s.simulate(BODIES, r0, v0, dt=dt, n_steps=n_steps, save_every=1)
    energy = [s.total_energy(BODIES, x, v) for x, v in zip(traj.pos, traj.vel, strict=True)]
    out = {}
    for k, name in enumerate(PLANETS, start=3):
        rel = traj.pos[:, k] - traj.pos[:, s.PROXIMA]
        angle = np.unwrap(np.arctan2(rel[:, 2], rel[:, 0]))  # orbit in the x-z plane
        rate = np.polyfit(traj.t, angle, 1)[0]
        out[name] = 2 * np.pi / rate
    return out, float(np.max(np.abs(np.array(energy) / energy[0] - 1)))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--samples", type=int, default=20000, help="Monte Carlo draws")
    parser.add_argument("--three-star-kyr", type=float, default=20.0)
    args = parser.parse_args()
    OUT_DIR.mkdir(exist_ok=True)
    md = ["# Alpha Centauri: checks against observations", ""]

    print("1. A-B orbit vs astrometry ...")
    rows, drift = check_ab(dt=1.0)
    plot_ab(rows)
    md += ["## 1. α Cen B relative to A (N-body from J2000, dt = 1 day)", "",
           "| epoch | source | sep [″] | PA [°] | Δsep [mas] | Δ along orbit [mas] | "
           "uncertainty [mas] | N-body − published orbit [mas] |",
           "|---|---|---|---|---|---|---|---|"]  # fmt: skip
    for r in rows:
        sig = "–" if r["sigma"] is None else f"{1000 * r['sigma']:.1f}"
        md.append(f"| {r['t']:.4f} | {r['ref']} | {r['sep']:.4f} | {r['pa']:.3f} | "
                  f"{r['dsep_mas']:+.1f} | {r['dtan_mas']:+.1f} | {sig} | "
                  f"{r['vs_orbit_mas']:.3f} |")  # fmt: skip
    md += ["", f"Relative energy drift: {drift:.1e}", ""]

    print("2. Proxima's orbit (Monte Carlo) ...")
    r_mc, v_mc, el, mu = proxima_monte_carlo(args.samples)
    r0, v0 = s.proxima_relative_state()
    el0 = state_to_elements(r0[None], v0[None], mu)
    bound = el.e < 1
    stats = {
        "a [AU]": summarize(el.a[bound]),
        "e": summarize(el.e[bound]),
        "P [kyr]": summarize(el.period(mu)[bound] / DAYS_PER_YEAR / 1e3),
        "periastron [AU]": summarize((el.a * (1 - el.e))[bound]),
        "apastron [AU]": summarize((el.a * (1 + el.e))[bound]),
    }
    nominal = {
        "a [AU]": el0.a[0], "e": el0.e[0],
        "P [kyr]": el0.period(mu)[0] / DAYS_PER_YEAR / 1e3,
        "periastron [AU]": el0.a[0] * (1 - el0.e[0]),
        "apastron [AU]": el0.a[0] * (1 + el0.e[0]),
    }  # fmt: skip
    keys = {"a [AU]": "a_au", "e": "e", "P [kyr]": "P_kyr", "periastron [AU]": "peri_au",
            "apastron [AU]": "apo_au"}  # fmt: skip
    plot_proxima(r_mc, v_mc, el, mu)
    sep, pa = s.separation_pa(r0)
    md += ["## 2. Proxima's orbit around α Cen A+B", "",
           f"Measured relative state (Kervella et al. 2017, Table B.1) in the sky frame: "
           f"distance {np.linalg.norm(r0):,.0f} AU, {r0[2]:,.0f} AU closer to us than A+B, "
           f"projected {sep / PARALLAX_ARCSEC:,.0f} AU at position angle {pa:.1f}°; "
           f"relative speed {np.linalg.norm(v0) / s.KM_S_TO_AU_DAY * 1000:.0f} m/s.", "",
           f"Bound in {bound.mean():.2%} of {args.samples:,} draws from the measurement "
           f"uncertainties (seed {SEED}; masses held fixed: A+B+Proxima = "
           f"{mu / systems.GM_TO_SIM / GM_SUN:.4f} M☉).", "",
           "| element | this model | 16–84% range | Kervella+17 | Akeson+21 |",
           "|---|---|---|---|---|"]  # fmt: skip
    for k, (mid, lo, hi) in stats.items():
        fmt = (lambda x: f"{x:.3f}") if k == "e" else (lambda x: f"{x:,.0f}")
        md.append(f"| {k} | {fmt(nominal[k])} | {fmt(mid - lo)} – {fmt(mid + hi)} | "
                  f"{fmt(PROXIMA_ORBIT_KERVELLA17[keys[k]])} | "
                  f"{fmt(PROXIMA_ORBIT_AKESON21[keys[k]])} |")  # fmt: skip
    md.append("")

    print(f"3. Three-star N-body vs Kepler, {args.three_star_kyr:g} kyr ...")
    diff, drift3 = check_three_star(args.three_star_kyr * 1e3, dt_years=20, steps_per_orbit=1000)
    md += ["## 3. Does the binary's structure matter for Proxima?", "",
           f"Full three-star N-body over {args.three_star_kyr:g} kyr (outer step 20 yr, "
           f"A–B with 1000 steps per orbit) vs Proxima on a Kepler orbit around A+B as one "
           f"point mass: largest difference {diff:.2g} AU "
           f"({diff / np.linalg.norm(r0):.1e} of the distance). "
           f"Energy error (bounded oscillation, from the A–B periastron passages): "
           f"{drift3:.1e}.", ""]  # fmt: skip

    print("4. Planets ...")
    periods, drift4 = check_planets(days=365.25, dt=s.DEFAULT_DT)
    md += ["## 4. Proxima's planets (all five bodies, 1 year, dt = 1 day + inner steps)", "",
           "| planet | period in simulation [d] | radial-velocity period [d] (Faria+22) |",
           "|---|---|---|"]  # fmt: skip
    for name, p in periods.items():
        md.append(f"| {name} | {p:.4f} | {PLANETS[name]['P_d']} |")
    md += ["", f"Relative energy drift: {drift4:.1e}", ""]

    (OUT_DIR / "results.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
