"""Sirius A and B: the published orbit as an N-body system, checked against Hubble.

Checks (results go to outputs/results.md, figures to outputs/):
1. Hubble positions of B relative to A, 1997-2016, against the N-body run
   started at J2000 from the published orbit.
2. Kepler's third law: the orbit's size (with the parallax) and period imply a
   total mass; compare with the published dynamical masses.
3. A's own orbit around the barycenter (measured separately from A's wobble
   against background stars) against the simulation's, which follows from the
   masses alone.
4. One full 50-year orbit: does B come back to where it started, and is the
   energy conserved?

Usage:
    uv run simulations/sirius/run.py      # a few seconds
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import system as s
from astropy import units as u
from catalog import (
    A_ORBIT_ARCSEC,
    A_ORBIT_SIGMA_ARCSEC,
    BODIES,
    GM_SUN,
    HST_ASTROMETRY,
    MASS_TOTAL,
    MASS_TOTAL_SIGMA,
    ORBIT,
    ORBIT_PUBLISHED,
    PARALLAX_ARCSEC,
    A,
    B,
)

from physics import systems
from physics.kepler import state_to_elements
from physics.visual_binary import year_to_jd

HERE = Path(__file__).parent
OUT_DIR = HERE / "outputs"
EPOCH_JD = year_to_jd(2000.0)  # J2000
AU_KM = (1 * u.AU).to_value(u.km)


def save(fig, name: str) -> None:
    for ext in ("png", "svg"):
        fig.savefig(OUT_DIR / f"{name}.{ext}", dpi=150, bbox_inches="tight")
    plt.close(fig)


def sky_xy(sep, pa):
    """Separation/PA -> plot coordinates (x = west, y = north) [arcsec]."""
    pa = np.radians(pa)
    return -sep * np.sin(pa), sep * np.cos(pa)


def wrap(deg):
    return (np.asarray(deg) + 180) % 360 - 180


def run_orbit(days_before: float, days_after: float, dt: float = s.DEFAULT_DT):
    """N-body run from J2000, backward and forward; returns (t, pos, vel) on one time axis."""
    r0, v0 = s.initial_states(EPOCH_JD)
    back = s.simulate(r0, v0, dt=-dt, n_steps=round(days_before / dt), save_every=1)
    fwd = s.simulate(r0, v0, dt=dt, n_steps=round(days_after / dt), save_every=1)
    t = np.concatenate([back.t[:0:-1], fwd.t])
    pos = np.concatenate([back.pos[:0:-1], fwd.pos])
    vel = np.concatenate([back.vel[:0:-1], fwd.vel])
    return t, pos, vel


def check_astrometry(t_days, pos):
    rel = pos[:, B] - pos[:, A]
    rows = []
    for t, sep, sig_sep, pa, sig_pa, inst in HST_ASTROMETRY:
        jd = year_to_jd(t, "besselian")
        r = np.array([np.interp(jd - EPOCH_JD, t_days, rel[:, k]) for k in range(3)])
        sep_sim, pa_sim = s.separation_pa(r)
        sep_orb, pa_orb = ORBIT.sky_position(jd, PARALLAX_ARCSEC)
        rows.append({
            "t": t, "inst": inst, "sep": sep, "pa": pa,
            "dsep": 1000 * (sep_sim - sep), "sig_sep": 1000 * sig_sep,
            "dtan": 1000 * sep * np.radians(wrap(pa_sim - pa)),
            "sig_tan": 1000 * sep * np.radians(sig_pa),
            "vs_orbit": 1000 * np.hypot(sep_sim - sep_orb, sep * np.radians(wrap(pa_sim - pa_orb))),
        })  # fmt: skip
    return rows


def plot(t_days, pos, rows) -> None:
    plt.style.use("dark_background")
    fig, (ax, ax_b, ax_r) = plt.subplots(1, 3, figsize=(16, 5.4), width_ratios=(1, 1, 1.2))

    # Relative orbit on the sky, from the published orbit.
    ts = ORBIT.t_peri_jd + np.linspace(0, ORBIT.period_days, 800)
    orbit = np.array([ORBIT.sky_position(t, PARALLAX_ARCSEC) for t in ts])
    ax.plot(*sky_xy(orbit[:, 0], orbit[:, 1]), color="#4f9df7", lw=1.2,
            label="orbit of B (Bond et al. 2017)")  # fmt: skip
    for year in range(1990, 2040, 10):
        px, py = sky_xy(*ORBIT.sky_position(year_to_jd(year), PARALLAX_ARCSEC))
        ax.plot(px, py, "o", ms=3, color="#4f9df7")
        ax.annotate(str(year), (px, py), textcoords="offset points", xytext=(5, 3), fontsize=7,
                    color="0.75")  # fmt: skip
    obs = np.array([(r["sep"], r["pa"]) for r in rows])
    ax.plot(*sky_xy(obs[:, 0], obs[:, 1]), "x", color="white", ms=6, mew=1.3,
            label="Hubble, 1997–2016")  # fmt: skip
    ax.plot(0, 0, "*", color="#ffd75e", ms=14, label="Sirius A")
    ax.set(xlabel="west of A [arcsec]", ylabel="north of A [arcsec]", aspect="equal",
           title="Sirius B around A, as seen from Earth")  # fmt: skip
    ax.legend(fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    ax.grid(alpha=0.15)

    # Both stars around the barycenter over one orbit (the wobble Bessel saw).
    one = (t_days >= 0) & (t_days <= ORBIT.period_days)
    # Plot colours (both stars are blue-white; these just tell them apart).
    for k, color, label in ((A, "#ffd75e", "Sirius A"), (B, "#4f9df7", "Sirius B")):
        x, y = pos[one, k, 0], pos[one, k, 1]
        ax_b.plot(x * PARALLAX_ARCSEC, y * PARALLAX_ARCSEC, color=color, lw=1.2, label=label)
        ax_b.plot(x[0] * PARALLAX_ARCSEC, y[0] * PARALLAX_ARCSEC, "o", color=color, ms=4)
    ax_b.plot(0, 0, "+", color="0.7", ms=10, label="barycenter")
    ax_b.set(xlabel="west [arcsec]", ylabel="north [arcsec]", aspect="equal",
             title="Both stars around the barycenter\n(one orbit from J2000, dots)")  # fmt: skip
    ax_b.legend(fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    ax_b.grid(alpha=0.15)

    t = np.array([r["t"] for r in rows])
    ax_r.errorbar(t - 0.08, [r["dsep"] for r in rows], yerr=[r["sig_sep"] for r in rows],
                  fmt="o", ms=4, color="#9a9a9a", label="separation")  # fmt: skip
    ax_r.errorbar(t + 0.08, [r["dtan"] for r in rows], yerr=[r["sig_tan"] for r in rows],
                  fmt="s", ms=4, color="#e0603a", label="along the orbit (PA × sep)")  # fmt: skip
    ax_r.axhline(0, color="0.6", lw=0.8)
    ax_r.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax_r.set(xlabel="year", ylabel="simulation − Hubble [mas]",
             title="Residuals (N-body from J2000)")  # fmt: skip
    ax_r.legend(fontsize=8, frameon=False)
    ax_r.grid(alpha=0.15)
    fig.tight_layout()
    save(fig, "sirius_orbit")


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    gm = systems.gm_array(BODIES)
    first = min(year_to_jd(r[0], "besselian") for r in HST_ASTROMETRY) - EPOCH_JD
    print("Integrating from J2000 back to 1997 and forward one orbit (50 years) ...")
    t_days, pos, vel = run_orbit(-first + 10, ORBIT.period_days + 10)
    rows = check_astrometry(t_days, pos)
    plot(t_days, pos, rows)

    md = ["# Sirius: checks against observations", ""]
    md += ["## 1. Hubble positions of B relative to A (N-body from J2000, dt = 1 day)", "",
           "| epoch | instrument | sep [″] | PA [°] | Δsep [mas] | Δ along orbit [mas] | "
           "σ sep / along [mas] | N-body − published orbit [mas] |",
           "|---|---|---|---|---|---|---|---|"]  # fmt: skip
    for r in rows:
        md.append(f"| {r['t']:.4f} | {r['inst']} | {r['sep']:.4f} | {r['pa']:.3f} | "
                  f"{r['dsep']:+.1f} | {r['dtan']:+.1f} | {r['sig_sep']:.1f} / "
                  f"{r['sig_tan']:.1f} | {r['vs_orbit']:.4f} |")  # fmt: skip
    chi2 = sum((r["dsep"] / r["sig_sep"]) ** 2 + (r["dtan"] / r["sig_tan"]) ** 2 for r in rows)
    rms = np.sqrt(np.mean([r["dsep"] ** 2 + r["dtan"] ** 2 for r in rows]) / 2)
    md += ["", f"RMS residual {rms:.1f} mas per coordinate; χ² = {chi2:.1f} for "
           f"{2 * len(rows)} measurements (no parameters fitted here).", "",
           "The last column is the N-body run minus the published orbit (Kepler "
           "propagation with the published period). It grows slowly because the "
           "N-body period follows the masses, which are published to 3-4 digits.",
           ""]  # fmt: skip

    a_au = ORBIT.a_au(PARALLAX_ARCSEC)
    mass_kepler = ORBIT.total_gm(PARALLAX_ARCSEC) / systems.GM_TO_SIM / GM_SUN  # M_sun
    md += ["## 2. Kepler's third law", "",
           f"a = {ORBIT_PUBLISHED['a_arcsec']}″ / {PARALLAX_ARCSEC}″ = {a_au:.3f} AU; "
           f"P = {ORBIT_PUBLISHED['P_yr']} yr → M_A + M_B = 4π²a³/(GP²) = {mass_kepler:.4f} M☉ "
           f"(published dynamical total {MASS_TOTAL} ± {MASS_TOTAL_SIGMA} M☉; "
           f"used in the simulation: {gm.sum() / systems.GM_TO_SIM / GM_SUN:.4f} M☉, split "
           f"in the published ratio).",
           ""]  # fmt: skip

    one = (t_days >= 0) & (t_days <= ORBIT.period_days)
    dist_a = np.linalg.norm(pos[one, A], axis=1)
    a_a_sim = 0.5 * (dist_a.max() + dist_a.min()) * PARALLAX_ARCSEC
    md += ["## 3. Sirius A's own orbit around the barycenter", "",
           f"Semi-major axis in the simulation (set by the mass ratio): {a_a_sim:.4f}″; "
           f"measured from A's wobble against background stars (Table 5): "
           f"{A_ORBIT_ARCSEC} ± {A_ORBIT_SIGMA_ARCSEC}″ "
           f"({(a_a_sim - A_ORBIT_ARCSEC) / A_ORBIT_SIGMA_ARCSEC:+.1f}σ).", ""]  # fmt: skip

    # One full orbit of the model (its period follows from the masses), with a step
    # that divides it exactly: B should come back to its start (integrator check).
    r0, v0 = s.initial_states(EPOCH_JD)
    osc = state_to_elements((r0[B] - r0[A])[None], (v0[B] - v0[A])[None], gm.sum())
    period_model = float(osc.period(gm.sum())[0])  # days
    n = round(period_model / s.DEFAULT_DT)
    loop = s.simulate(r0, v0, dt=period_model / n, n_steps=n, save_every=n)
    rel0, rel1 = r0[B] - r0[A], loop.pos[-1, B] - loop.pos[-1, A]
    energy = [s.total_energy(x, v) for x, v in zip(loop.pos, loop.vel, strict=True)]
    drift = abs(energy[-1] / energy[0] - 1)
    md += ["## 4. One full orbit", "",
           f"The model's orbit takes {period_model / 365.25:.6f} yr (published period "
           f"{ORBIT_PUBLISHED['P_yr']} ± 0.0043 yr). After exactly that time, B is back "
           f"within {np.linalg.norm(rel1 - rel0) * AU_KM * 1000:,.1f} m of its starting point "
           f"(the orbit's semi-major axis is {a_au * AU_KM / 1e9:.2f} billion km). "
           f"Relative energy change over the orbit: {drift:.1e}.", ""]  # fmt: skip

    (OUT_DIR / "results.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
