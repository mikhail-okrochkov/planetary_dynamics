"""Alpha Centauri: bodies, published orbits and the measurements used to check them.

Sources
-------
- Akeson et al. 2021, AJ 162, 14 ("Precision Millimeter Astrometry of the
  α Cen AB System"), Table 8: orbit of B around A, masses, radii, parallax
  (epoch 2019.5); Table 6: relative astrometry of B with respect to A;
  Table 12: ephemeris; Table 10: orbit of Proxima.
- Kervella, Thévenin & Lovis 2017, A&A 598, L7 ("Proxima's orbit around
  α Centauri"): Table B.1, position and velocity of Proxima relative to
  α Cen in Galactic coordinates; Table 3, Proxima's orbit; Table 1, Proxima's
  mass and radius (from Mann et al. 2015).
- Faria et al. 2022, A&A 658, A115: Proxima b and d (Table C.1, adopted
  "TM" solution): semi-major axes and minimum masses. Table 1: stellar mass.
- Chen & Kipping 2017, ApJ 834, 17: mass-radius relation for small planets
  (R ∝ M^0.279), used to *estimate* the planets' radii (they don't transit).

What is not known (assumptions, also shown in the viewer):
- Proxima b and d are found by radial velocities, which give only the
  minimum mass (m sin i) and no orbital orientation. We use the minimum
  masses, circular orbits (both eccentricities are consistent with zero),
  and put both orbits edge-on to us in the same plane. Their phases are
  arbitrary.
- The orientation of the A-B orbit along the line of sight follows the usual
  convention (ascending node = where B moves away from us); sky positions,
  which is what the astrometry checks, don't depend on it.
"""

from __future__ import annotations

from astropy import constants as const
from astropy import units as u

from physics.systems import Body

GM_SUN = const.GM_sun.to_value(u.km**3 / u.s**2)
GM_EARTH = const.GM_earth.to_value(u.km**3 / u.s**2)
R_SUN_KM = const.R_sun.to_value(u.km)
R_EARTH_KM = const.R_earth.to_value(u.km)


# --- Published values --------------------------------------------------------

# Akeson et al. 2021, Table 8 ("Present work"): B relative to A.
AB_ORBIT = {
    "a_arcsec": 17.4930,
    "e": 0.51947,
    "i_deg": 79.2430,
    "omega_deg": 231.519,  # argument of periastron
    "Omega_deg": 205.073,  # position angle of the ascending node
    "P_yr": 79.762,
    "T0_yr": 1955.564,  # epoch of periastron (decimal year)
}
PARALLAX_ARCSEC = 0.75081  # Akeson et al. 2021, Table 8 (orbital parallax)
MASS_A, MASS_B = 1.0788, 0.9092  # M_sun, Akeson et al. 2021, Table 8
RADIUS_A, RADIUS_B = 1.2175, 0.8591  # R_sun, Akeson et al. 2021, Table 8
MASS_PROXIMA, RADIUS_PROXIMA = 0.1221, 0.1542  # Kervella et al. 2017 Table 1 (Mann et al. 2015)

# Kervella et al. 2017, Table B.1: Proxima minus alpha Cen, heliocentric Galactic
# frame (X toward the Galactic center, Y toward Galactic rotation, Z toward the
# North Galactic Pole).
PROXIMA_REL_XYZ_PC = (-0.05622, -0.00198, -0.02785)
PROXIMA_REL_UVW_KMS = (-0.099, 0.173, 0.187)

# Published orbits of Proxima around alpha Cen AB, for comparison.
PROXIMA_ORBIT_KERVELLA17 = {"a_au": 8700, "e": 0.50, "P_kyr": 547, "peri_au": 4300,
                            "apo_au": 13000}  # fmt: skip
PROXIMA_ORBIT_AKESON21 = {"a_au": 8200, "e": 0.497, "P_kyr": 511, "peri_au": 4100,
                          "apo_au": 12300}  # fmt: skip

# Faria et al. 2022, Table C.1 (adopted TM solution).
PLANETS = {
    "Proxima b": {"a_au": 0.04856, "P_d": 11.1868, "msini_earth": 1.07},
    "Proxima d": {"a_au": 0.02885, "P_d": 5.122, "msini_earth": 0.26},
}

# Direction to the alpha Cen AB barycenter (Akeson et al. 2021, Table 12, 2010.0),
# used to set up the sky frame.
AB_RA, AB_DEC = "14h39m30.9533s", "-60d50m00.386s"

# Akeson et al. 2021: relative astrometry of B with respect to A (Table 6,
# rows shown in the paper) and their ephemeris (Table 12). Position angle
# from north through east. (epoch [decimal yr], PA [deg], sep [arcsec],
# sep uncertainty [arcsec] or None for ephemeris rows, reference)
ASTROMETRY = [
    (2010.00, 245.357, 6.751, None, "Akeson+21 ephemeris"),
    (2010.25, 246.598, 6.571, None, "Akeson+21 ephemeris"),
    (2010.50, 247.909, 6.394, None, "Akeson+21 ephemeris"),
    (2012.7100, 262.70, 5.050, 0.05, "Anton 2014"),
    (2014.2410, 279.20, 4.330, 0.05, "Anton 2015"),
    (2014.5426, 282.91, 4.208, 0.02, "Kervella+16 (ALMA)"),
    (2015.3326, 293.30, 4.020, 0.04, "Kervella+16 (ALMA)"),
    (2016.1893, 305.19, 4.013, 0.02, "Kervella+16"),
    (2018.7846, 336.2542, 4.80434, 0.00056, "Akeson+21 (ALMA)"),
    (2019.5361, 342.8581, 5.21172, 0.00032, "Akeson+21 (ALMA)"),
    (2019.6505, 343.7729, 5.27869, 0.00030, "Akeson+21 (ALMA)"),
]


def _planet_radius_km(msini_earth: float) -> float:
    """Chen & Kipping 2017 Terran relation, R/R_earth = (M/M_earth)^0.279 (estimate)."""
    return R_EARTH_KM * msini_earth**0.279


BODIES: list[Body] = [
    Body("α Cen A", "star", MASS_A * GM_SUN, RADIUS_A * R_SUN_KM, "#fff1dc",
         around=("α Cen B",)),
    Body("α Cen B", "star", MASS_B * GM_SUN, RADIUS_B * R_SUN_KM, "#ffcf96",
         around=("α Cen A",)),
    Body("Proxima Centauri", "star", MASS_PROXIMA * GM_SUN, RADIUS_PROXIMA * R_SUN_KM,
         "#ff8f5e", around=("α Cen A", "α Cen B")),
    Body("Proxima b", "planet", PLANETS["Proxima b"]["msini_earth"] * GM_EARTH,
         _planet_radius_km(PLANETS["Proxima b"]["msini_earth"]), "#c9a27a",
         parent="Proxima Centauri"),
    Body("Proxima d", "planet", PLANETS["Proxima d"]["msini_earth"] * GM_EARTH,
         _planet_radius_km(PLANETS["Proxima d"]["msini_earth"]), "#a3917f",
         parent="Proxima Centauri"),
]  # fmt: skip

BY_NAME = {b.name: b for b in BODIES}
