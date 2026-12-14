"""Initial states for Alpha Centauri, in a frame tied to the sky as seen from Earth.

Frame (right-handed, AU and days, origin at the system's barycenter):
    x = west, y = north, z = toward the Sun (the observer).
A camera on the +z axis with +y up sees the system as it appears in our sky
(north up, east to the left).

- α Cen A and B: the published visual orbit (Akeson et al. 2021) turned into a
  3D state with the Thiele-Innes constants. Sky positions are measured, the
  third coordinate follows from the orbit (convention: ascending node = where
  B recedes from us).
- Proxima: position and velocity relative to α Cen from Kervella et al. 2017
  (Table B.1, Galactic frame) rotated into the sky frame. The ~0.0009 pc
  (~180 AU) and ~0.03 km/s uncertainties make Proxima's orbit uncertain;
  run.py samples them.
- Proxima b and d: circular orbits from Faria et al. 2022 with assumed
  orientation (edge-on to us, coplanar) and arbitrary phases.
"""

from __future__ import annotations

import math

import numpy as np
from astropy import units as u
from astropy.coordinates import ICRS, CartesianRepresentation, Galactic, SkyCoord
from catalog import (
    AB_DEC,
    AB_ORBIT,
    AB_RA,
    BODIES,
    PARALLAX_ARCSEC,
    PLANETS,
    PROXIMA_REL_UVW_KMS,
    PROXIMA_REL_XYZ_PC,
)

from physics import systems
from physics import visual_binary as vb
from physics.integrators import Trajectory
from physics.visual_binary import DAYS_PER_JULIAN_YEAR, VisualOrbit, from_sky, year_to_jd

STEPS_PER_INNER_ORBIT = 320  # inner steps per orbit of the fastest planet
DEFAULT_DT = 1.0  # days; outer step (stars). The A-B periastron lasts years.
KM_S_TO_AU_DAY = (1 * u.km / u.s).to_value(u.AU / u.day)

A, B, PROXIMA = 0, 1, 2
# Assumed planet phases (mean longitude at the epoch, degrees): unknown, arbitrary.
PLANET_PHASE_DEG = {"Proxima b": 0.0, "Proxima d": 135.0}


# Akeson et al. 2021 give epochs as decimal (Julian) years.
AB = VisualOrbit(
    a_arcsec=AB_ORBIT["a_arcsec"],
    e=AB_ORBIT["e"],
    i_deg=AB_ORBIT["i_deg"],
    omega_deg=AB_ORBIT["omega_deg"],
    node_deg=AB_ORBIT["Omega_deg"],
    period_days=AB_ORBIT["P_yr"] * DAYS_PER_JULIAN_YEAR,
    t_peri_jd=year_to_jd(AB_ORBIT["T0_yr"]),
)


def jyear_to_jd(year: float) -> float:
    """Decimal (Julian) year, as the astrometry papers give epochs, to JD (TDB)."""
    return year_to_jd(year)


def sky_axes() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """ICRS unit vectors (north, east, away) at the direction of α Cen AB."""
    ab = SkyCoord(AB_RA, AB_DEC)
    ra, dec = ab.ra.rad, ab.dec.rad
    away = np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])
    east = np.array([-math.sin(ra), math.cos(ra), 0.0])
    north = np.cross(away, east)
    return north, east, away


def separation_pa(rel_au: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Sky separation [arcsec] and position angle [deg, north through east] at α Cen's distance."""
    return vb.separation_pa(rel_au, PARALLAX_ARCSEC)


def ab_relative_state(jd: float) -> tuple[np.ndarray, np.ndarray]:
    """Position [AU] and velocity [AU/day] of B relative to A from the visual orbit."""
    return AB.relative_state(jd, PARALLAX_ARCSEC)


def proxima_relative_state() -> tuple[np.ndarray, np.ndarray]:
    """Proxima relative to the α Cen AB barycenter [AU, AU/day] (Kervella et al. 2017)."""
    return galactic_to_sim(
        np.array(PROXIMA_REL_XYZ_PC) * u.pc.to(u.AU),
        np.array(PROXIMA_REL_UVW_KMS) * KM_S_TO_AU_DAY,
    )


def galactic_to_sim(*vectors: np.ndarray) -> tuple[np.ndarray, ...]:
    """Rotate vectors (last axis = Galactic X, Y, Z) into the simulation frame."""
    north, east, away = sky_axes()
    basis = Galactic(CartesianRepresentation(np.eye(3).T)).transform_to(ICRS())
    gal_to_icrs = np.asarray(basis.cartesian.xyz)  # columns: Galactic X, Y, Z in ICRS
    out = []
    for vec in vectors:
        icrs = np.asarray(vec) @ gal_to_icrs.T
        out.append(from_sky(icrs @ north, icrs @ east, icrs @ away))
    return tuple(out)


def planet_states(gm: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Planets relative to Proxima: circular, edge-on to us, coplanar (assumptions)."""
    # Orbit plane spanned by the line of sight (z) and west (x): edge-on, and the
    # planets move toward us at phase 90 deg. The orientation on the sky is unknown.
    names = [b.name for b in BODIES]
    rows_r, rows_v = [], []
    for name in PLANETS:
        k = names.index(name)
        a = PLANETS[name]["a_au"]
        mu = gm[PROXIMA] + gm[k]
        speed = math.sqrt(mu / a)
        lam = math.radians(PLANET_PHASE_DEG[name])
        rows_r.append([a * math.cos(lam), 0.0, a * math.sin(lam)])
        rows_v.append([-speed * math.sin(lam), 0.0, speed * math.cos(lam)])
    return np.array(rows_r), np.array(rows_v)


def initial_states(jd: float, bodies=BODIES) -> tuple[np.ndarray, np.ndarray]:
    """Barycentric states of ``bodies`` (a prefix-compatible subset of BODIES) at ``jd``."""
    gm = systems.gm_array(BODIES)
    r_ab, v_ab = ab_relative_state(jd)
    r_p, v_p = proxima_relative_state()
    m_ab = gm[A] + gm[B]
    r = np.zeros((len(BODIES), 3))
    v = np.zeros_like(r)
    r[A], v[A] = -gm[B] / m_ab * r_ab, -gm[B] / m_ab * v_ab
    r[B], v[B] = gm[A] / m_ab * r_ab, gm[A] / m_ab * v_ab
    r[PROXIMA], v[PROXIMA] = r_p, v_p
    r_pl, v_pl = planet_states(gm)
    r[3:], v[3:] = r[PROXIMA] + r_pl, v[PROXIMA] + v_pl
    keep = [b.name for b in BODIES]
    idx = [keep.index(b.name) for b in bodies]
    return systems.to_barycentric(r[idx], v[idx], systems.gm_array(bodies))


def simulate(
    bodies, r0, v0, *, dt: float = DEFAULT_DT, n_steps: int, save_every: int
) -> Trajectory:
    """Newtonian multirate integration (groups from each body's ``parent``)."""
    return systems.simulate(
        bodies, r0, v0, dt=dt, n_steps=n_steps, save_every=save_every,
        steps_per_orbit=STEPS_PER_INNER_ORBIT, j2=False,
    )  # fmt: skip


def total_energy(bodies, pos, vel) -> float:
    return systems.total_energy(bodies, pos, vel, j2=False)
