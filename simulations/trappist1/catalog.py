"""TRAPPIST-1 and its seven planets: masses, radii and orbits from transit timing.

Source: Agol et al. 2021, PSJ 2, 1 ("Refining the Transit-timing and
Photometric Analysis of TRAPPIST-1"), arXiv:2010.01074, and the public data of
that paper (data/, see data/README.md).

- Orbits and planet-to-star mass ratios: the maximum-likelihood transit-timing
  model (data/elements_noprior_students.txt). It is coplanar and edge-on
  (inclination 90 deg, node 180 deg for every planet): transit timing does not
  constrain the small tilts between the orbits.
- Star: the stellar-parameters table (mass from Mann et al. 2019; radius and
  Teff from the combined analysis; luminosity from Ducrot et al. 2020).
- Planet radii, masses, instellation: the planetary-parameters table (combined
  transit-timing + photodynamic analysis).
- Inclinations, a/R_star, stellar density: the photodynamic-model table;
  inclinations are quoted for reference only, the dynamical model is edge-on.

The tables were read from the paper's LaTeX source in the same repository.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy import constants as const
from astropy import units as u

from physics.systems import Body

DATA = Path(__file__).parent / "data"
BJD_OFFSET = 2_450_000.0  # the data give BJD_TDB - 2,450,000

GM_SUN = const.GM_sun.to_value(u.km**3 / u.s**2)
R_SUN_KM = const.R_sun.to_value(u.km)
R_EARTH_KM = const.R_earth.to_value(u.km)

# Stellar parameters
STAR_MASS = 0.0898  # +- 0.0023 M_sun (Mann et al. 2019)
STAR_RADIUS = 0.1192  # +- 0.0013 R_sun
STAR_TEFF = 2566  # +- 26 K
STAR_LUMINOSITY = 0.000553  # +- 0.000019 L_sun (Ducrot et al. 2020)
STAR_DENSITY = 53.17  # +0.72 -1.18 rho_sun, photodynamic model (transit shapes)

NAMES = ["b", "c", "d", "e", "f", "g", "h"]

# Planetary parameters: radii [R_earth]
RADIUS = {"b": 1.116, "c": 1.097, "d": 0.788, "e": 0.920, "f": 1.045, "g": 1.129, "h": 0.755}
# Photodynamic model: inclination [deg] and a/R_star (reference)
INCLINATION = {"b": 89.728, "c": 89.778, "d": 89.896, "e": 89.793, "f": 89.740,
               "g": 89.742, "h": 89.805}  # fmt: skip
A_OVER_RSTAR = {"b": 20.843, "c": 28.549, "d": 40.216, "e": 52.855, "f": 69.543,
                "g": 84.591, "h": 111.817}  # fmt: skip
# Planetary parameters: masses [M_earth], posterior median (the model uses the
# maximum-likelihood ratios below, which agree to within 1 sigma)
MASS_TABLE = {"b": 1.374, "c": 1.308, "d": 0.388, "e": 0.692, "f": 1.039, "g": 1.321,
              "h": 0.326}  # fmt: skip
# Planetary parameters: instellation [S_earth]
INSTELLATION = {"b": 4.153, "c": 2.214, "d": 1.115, "e": 0.646, "f": 0.373, "g": 0.252,
                "h": 0.144}  # fmt: skip


def _read_elements() -> np.ndarray:
    rows = np.loadtxt(DATA / "elements_noprior_students.txt", delimiter=",")
    assert rows.shape == (8, 7) and rows[0, 0] == 1.0
    return rows[1:]


# One row per planet: mu = m/M_star, P [d], t0 [BJD_TDB - 2,450,000], e cos w,
# e sin w, inclination [rad], node [rad]
ELEMENTS = _read_elements()
MASS_RATIO = dict(zip(NAMES, ELEMENTS[:, 0], strict=True))

# Start of the published model's integration (Agol et al.'s fitting script,
# src/compare_grimm/run_hmc_background_student_rescale.jl): BJD_TDB - 2,450,000.
T_START = 7257.93115525

STAR_COLOR = "#ff9a5a"  # ~2,570 K
PLANET_COLORS = {"b": "#c98f6b", "c": "#b8a088", "d": "#9fa7a3", "e": "#7fa0b8",
                 "f": "#8fb0c8", "g": "#a0b6c9", "h": "#b9c2cc"}  # fmt: skip

GM_STAR = STAR_MASS * GM_SUN
BODIES = [Body("TRAPPIST-1", "star", GM_STAR, STAR_RADIUS * R_SUN_KM, STAR_COLOR)] + [
    Body(f"TRAPPIST-1 {p}", "planet", MASS_RATIO[p] * GM_STAR, RADIUS[p] * R_EARTH_KM,
         PLANET_COLORS[p])
    for p in NAMES
]  # fmt: skip
STAR = 0
