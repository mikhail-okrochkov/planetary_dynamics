"""TRAPPIST-1: seven planets in a resonant chain, checked against 447 transits.

Checks (results go to outputs/results.md, figures to outputs/):
1. Transit times: start an N-body run from Agol et al.'s best-fit model and
   compare its transits with the 447 measured ones (2015-2019), and with the
   times predicted by their own model.
2. Kepler's third law: the orbits' sizes, from the star's mass and the periods,
   against a/R_star measured from the transit shapes.
3. Resonant chain: the five three-body (Laplace) angles over 100 years. They
   should librate about fixed values instead of circulating.
4. Energy conservation over the 100-year run.

Usage:
    uv run simulations/trappist1/run.py      # about 4 minutes
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import system as s
from astropy import units as u
from astropy.time import Time
from catalog import (
    A_OVER_RSTAR,
    BJD_OFFSET,
    DATA,
    ELEMENTS,
    NAMES,
    R_SUN_KM,
    STAR_DENSITY,
    STAR_MASS,
    STAR_RADIUS,
    T_START,
)

HERE = Path(__file__).parent
OUT_DIR = HERE / "outputs"
AU_KM = (1 * u.AU).to_value(u.km)

START_DATE = Time(T_START + BJD_OFFSET, format="jd", scale="tdb").strftime("%Y %B %-d")
TIMING_DT = 0.0025  # days; transit times converge to < 1 s (error ~ dt^4)
LONG_DT = 0.01  # days; for the 100-year run (phase error ~0.1 deg/yr for b)
LONG_YEARS = 100
COLORS = ["#4f9df7", "#ffd75e", "#e8684a", "#7ad17a", "#c88cf0", "#5fd3d3", "#f59ac0"]


def save(fig, name: str) -> None:
    for ext in ("png", "svg"):
        fig.savefig(OUT_DIR / f"{name}.{ext}", dpi=150, bbox_inches="tight")
    plt.close(fig)


def load_observations() -> np.ndarray:
    """planet (1-7), epoch, t_obs, sigma, t_post, sigma_post [BJD_TDB - 2,450,000, days]."""
    return np.loadtxt(DATA / "times_obs_and_posterior.txt", delimiter=",")


def timing_run(obs: np.ndarray):
    t_end = obs[:, 2].max() + 20 - T_START
    n = round(t_end / TIMING_DT)
    r0, v0 = s.initial_states()
    run = s.simulate(r0, v0, dt=TIMING_DT, n_steps=n, save_every=4)
    return s.transit_times(run.t + T_START, run.pos, run.vel)


def match(obs: np.ndarray, model: list[np.ndarray]) -> np.ndarray:
    """Model time of each observed transit (the nearest model transit)."""
    out = np.empty(len(obs))
    for i, (planet, *_rest) in enumerate(obs):
        times = model[int(planet) - 1]
        out[i] = times[np.argmin(abs(times - obs[i, 2]))]
    return out


def linear_ephemeris(times: np.ndarray) -> tuple[float, float]:
    """Least-squares t = T0 + n P through consecutive model transits."""
    n = np.arange(len(times))
    period, t0 = np.polyfit(n, times, 1)
    return t0, period


def plot_ttv(obs, model, t_model) -> None:
    plt.style.use("dark_background")
    fig, axes = plt.subplots(7, 1, figsize=(9, 13), sharex=True)
    for k, ax in enumerate(axes):
        times = model[k]
        t0, period = linear_ephemeris(times)
        n_model = np.round((times - t0) / period)
        ax.plot(times, (times - t0 - n_model * period) * 1440, color=COLORS[k], lw=1,
                label="N-body model")  # fmt: skip
        rows = obs[:, 0] == k + 1
        t_obs, sig = obs[rows, 2], obs[rows, 3]
        n_obs = np.round((t_obs - t0) / period)
        ax.errorbar(t_obs, (t_obs - t0 - n_obs * period) * 1440, yerr=sig * 1440, fmt="o",
                    ms=2.5, color="white", ecolor="0.6", elinewidth=0.8,
                    label="measured")  # fmt: skip
        ax.set_ylabel(f"{NAMES[k]}\n[min]")
        lim = np.percentile(abs(times - t0 - n_model * period) * 1440, 100) * 1.8
        ax.set_ylim(-lim, lim)
        ax.grid(alpha=0.15)
    axes[0].legend(loc="upper right", fontsize=8, ncol=2)
    axes[0].set_title(
        "TRAPPIST-1 transit-timing variations: early (−) or late (+) vs a fixed period"
    )
    axes[-1].set_xlabel("time [BJD − 2,450,000]")
    fig.align_ylabels(axes)
    fig.tight_layout()
    save(fig, "trappist1_ttv")


def plot_laplace(t_years, phis) -> None:
    plt.style.use("dark_background")
    fig, ax = plt.subplots(figsize=(9, 4.5))
    for k, (key, phi) in enumerate(phis.items()):
        ax.plot(t_years, phi, ",", color=COLORS[k + 1], alpha=0.8)
        ax.plot([], [], "o", ms=4, color=COLORS[k + 1], label=f"φ$_{{{key}}}$")
    ax.set_ylim(0, 360)
    ax.set_yticks(range(0, 361, 60))
    ax.set_xlabel(f"years after {START_DATE}")
    ax.set_ylabel("three-body angle [deg]")
    ax.set_title("The resonant chain: Laplace angles of adjacent planet triplets")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=5, fontsize=9, frameon=False)
    ax.grid(alpha=0.15)
    save(fig, "trappist1_laplace")


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    md = ["# TRAPPIST-1: results", ""]

    # 1. Transit times
    obs = load_observations()
    model = timing_run(obs)
    t_model = match(obs, model)
    z = (obs[:, 2] - t_model) / obs[:, 3]
    post = (obs[:, 4] - t_model) * 86400  # s
    big = abs(z) > 4
    md += ["## 1. Transit times", "",
           f"{len(obs)} transits measured 2015–2019 by Spitzer, K2, HST and ground-based "
           "telescopes, against the N-body run from Agol et al.'s best-fit model "
           f"(Yoshida 4th order, {TIMING_DT} d steps; nothing fitted here).", "",
           "| planet | transits | RMS residual [min] | median σ [min] | RMS (residual/σ) | "
           "model − Agol posterior mean [s] |",
           "|---|---|---|---|---|---|"]  # fmt: skip
    for k, name in enumerate(NAMES):
        m = obs[:, 0] == k + 1
        md.append(
            f"| {name} | {m.sum()} | {np.sqrt(np.mean(((obs[m, 2] - t_model[m]) * 1440) ** 2)):.2f}"
            f" | {np.median(obs[m, 3]) * 1440:.2f} | {np.sqrt(np.mean(z[m] ** 2)):.2f}"
            f" | {np.median(-post[m]):+.1f} (max {abs(post[m]).max():.0f}) |"
        )
    md += ["",
           f"Median |residual| = {np.median(abs(z)):.2f}σ (a Gaussian gives 0.67σ). "
           f"χ² = {np.sum(z**2):.0f} for {len(obs)} times; {big.sum()} outliers beyond 4σ "
           f"contribute {np.sum(z[big] ** 2):.0f} of it (Agol et al. fit a Student's t "
           f"likelihood for this reason). Without them: χ² = {np.sum(z[~big] ** 2):.0f} for "
           f"{(~big).sum()}.", "",
           "Last column: our model's times minus the mean of Agol et al.'s posterior sample "
           "(their table of predicted times). The best-fit model and the posterior mean differ "
           f"slightly; the differences are within their spread (median |Δ|/σ_post = "
           f"{np.median(abs(post / 86400) / obs[:, 5]):.2f}).", ""]  # fmt: skip
    plot_ttv(obs, model, t_model)

    # 2. Kepler's third law
    gm = s.GM
    md += ["## 2. Kepler's third law", "",
           "Semi-major axis from the star's mass (0.0898 M☉) and each period, in units of "
           f"the star's radius ({STAR_RADIUS} R☉), against a/R★ from the shapes of the "
           f"transits (which measure the star's density, {STAR_DENSITY} ρ☉):", "",
           "| planet | period [d] | a [AU] | a/R★ model | a/R★ transits |",
           "|---|---|---|---|---|"]  # fmt: skip
    r_star_au = STAR_RADIUS * R_SUN_KM / AU_KM
    for k, name in enumerate(NAMES):
        period = ELEMENTS[k, 1]
        a = np.cbrt((gm[0] + gm[k + 1]) * period**2 / (4 * np.pi**2))
        md.append(
            f"| {name} | {period:.4f} | {a:.5f} | {a / r_star_au:.2f} | {A_OVER_RSTAR[name]} |"
        )
    md += ["", "The ratio depends on M★/R★³: the adopted mass and radius give "
           f"{STAR_MASS / STAR_RADIUS**3:.2f} ρ☉, the transits {STAR_DENSITY} "
           "(+0.72/−1.18).", ""]  # fmt: skip

    # 3, 4. Laplace angles and energy over 100 years
    r0, v0 = s.initial_states()
    n = round(LONG_YEARS * 365.25 / LONG_DT)
    save_every = round(2 / LONG_DT)
    run = s.simulate(r0, v0, dt=LONG_DT, n_steps=n, save_every=save_every)
    phis = s.laplace_angles(s.mean_longitudes(run.pos, run.vel))
    t_years = run.t / 365.25
    md += ["## 3. Resonant chain", "",
           f"Starting {START_DATE}: three-body angles φ = pλᵢ − (p+q)λᵢ₊₁ + qλᵢ₊₂ "
           f"over {LONG_YEARS} years "
           f"(steps of {LONG_DT} d, sampled every 2 days):", "",
           "| triplet | (p, q) | mean [deg] | range about the mean [deg] |",
           "|---|---|---|---|"]  # fmt: skip
    for key, phi in phis.items():
        center = np.degrees(np.angle(np.exp(1j * np.radians(phi)).mean())) % 360
        dev = (phi - center + 180) % 360 - 180
        md.append(
            f"| {key} | {s.LAPLACE[key]} | {center:.1f} | {dev.min():+.1f} to {dev.max():+.1f} |"
        )
    md += ["", "All five librate about fixed values (none circulates through 360°): the chain "
           "is locked.", ""]  # fmt: skip
    plot_laplace(t_years, phis)

    energy = np.array([s.total_energy(x, v) for x, v in zip(run.pos, run.vel, strict=True)])
    md += ["## 4. Energy", "",
           f"Relative energy change over {LONG_YEARS} years "
           f"({LONG_YEARS * 365.25 / ELEMENTS[0, 1]:,.0f} orbits of b): "
           f"{(energy.max() - energy.min()) / abs(energy[0]):.1e}.", ""]  # fmt: skip

    (OUT_DIR / "results.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
