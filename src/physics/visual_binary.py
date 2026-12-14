"""Visual binaries: published orbits on the sky -> 3D states, and back to sky positions.

A visual orbit gives the companion's motion relative to the primary *as seen on
the sky*: semi-major axis in arcsec, eccentricity, inclination, argument of
periastron, position angle of the ascending node, period and time of
periastron. The parallax turns arcsec into AU.

Sky frame (right-handed, used by every simulation built on this module):
    x = west, y = north, z = toward the observer (the Sun).
A camera on +z with +y up sees the system as it appears in our sky (north up,
east to the left). Position angles are measured from north through east.

Conventions: the Thiele-Innes constants give north = A X + F Y and
east = B X + G Y for the orbit-plane coordinates X = a (cos E - e),
Y = a sqrt(1 - e^2) sin E. The third coordinate, away from us = C X + H Y
with C = a sin(omega) sin(i), H = a cos(omega) sin(i), assumes the usual
convention that the ascending node is where the companion recedes from us;
sky positions do not depend on that choice.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from astropy.time import Time

__all__ = [
    "DAYS_PER_JULIAN_YEAR",
    "VisualOrbit",
    "from_sky",
    "separation_pa",
    "to_sky",
    "year_to_jd",
]

DAYS_PER_JULIAN_YEAR = 365.25


def year_to_jd(year: float, convention: str = "julian") -> float:
    """Decimal year to JD (TDB). ``convention``: "julian" (J2000-based) or "besselian"."""
    fmt = {"julian": "jyear", "besselian": "byear"}[convention]
    return float(Time(year, format=fmt, scale="tdb").jd)


def from_sky(north, east, away) -> np.ndarray:
    """(north, east, away-from-observer) components -> sky frame (west, north, toward)."""
    return np.stack([-np.asarray(east), np.asarray(north), -np.asarray(away)], axis=-1)


def to_sky(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sky frame -> (north, east, away) components."""
    x = np.asarray(x)
    return x[..., 1], -x[..., 0], -x[..., 2]


def separation_pa(rel_au: np.ndarray, parallax_arcsec: float) -> tuple[np.ndarray, np.ndarray]:
    """Sky separation [arcsec] and position angle [deg, north through east] of a relative vector."""
    north, east, _ = to_sky(rel_au)
    sep = np.hypot(north, east) * parallax_arcsec  # AU at the system's distance -> arcsec
    pa = np.degrees(np.arctan2(east, north)) % 360
    return sep, pa


@dataclass(frozen=True)
class VisualOrbit:
    """Relative orbit of a companion around its primary, as published."""

    a_arcsec: float
    e: float
    i_deg: float
    omega_deg: float  # argument of periastron (of the companion)
    node_deg: float  # position angle of the ascending node (Omega)
    period_days: float
    t_peri_jd: float  # time of periastron (TDB)

    def a_au(self, parallax_arcsec: float) -> float:
        return self.a_arcsec / parallax_arcsec

    def total_gm(self, parallax_arcsec: float) -> float:
        """GM of the pair implied by Kepler's third law [AU^3/day^2]."""
        n = 2 * math.pi / self.period_days
        return n**2 * self.a_au(parallax_arcsec) ** 3

    def relative_state(self, jd: float, parallax_arcsec: float) -> tuple[np.ndarray, np.ndarray]:
        """Companion relative to the primary in the sky frame: position [AU], velocity [AU/day]."""
        a = self.a_au(parallax_arcsec)
        e = self.e
        i, w, node = (math.radians(x) for x in (self.i_deg, self.omega_deg, self.node_deg))
        n = 2 * math.pi / self.period_days
        mean = math.remainder(n * (jd - self.t_peri_jd), 2 * math.pi)
        ecc = mean if e < 0.8 else math.pi * np.sign(mean)
        for _ in range(100):  # Kepler's equation, Newton's method
            step = (ecc - e * math.sin(ecc) - mean) / (1 - e * math.cos(ecc))
            ecc -= step
            if abs(step) < 1e-15:
                break
        root = math.sqrt(1 - e * e)
        x, y = a * (math.cos(ecc) - e), a * root * math.sin(ecc)
        edot = n / (1 - e * math.cos(ecc))
        vx, vy = -a * math.sin(ecc) * edot, a * root * math.cos(ecc) * edot

        cw, sw, cn, sn = math.cos(w), math.sin(w), math.cos(node), math.sin(node)
        ci, si = math.cos(i), math.sin(i)
        ti_a, ti_b = cw * cn - sw * sn * ci, cw * sn + sw * cn * ci
        ti_f, ti_g = -sw * cn - cw * sn * ci, -sw * sn + cw * cn * ci
        ti_c, ti_h = sw * si, cw * si

        def rotate(px, py):
            return from_sky(ti_a * px + ti_f * py, ti_b * px + ti_g * py, ti_c * px + ti_h * py)

        return rotate(x, y), rotate(vx, vy)

    def sky_position(self, jd: float, parallax_arcsec: float) -> tuple[float, float]:
        """Predicted separation [arcsec] and position angle [deg] at ``jd``."""
        sep, pa = separation_pa(self.relative_state(jd, parallax_arcsec)[0], parallax_arcsec)
        return float(sep), float(pa)
