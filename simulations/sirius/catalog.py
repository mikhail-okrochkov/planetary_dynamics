"""Sirius A and B: published orbit, masses, radii and Hubble astrometry.

Source: Bond et al. 2017, ApJ 840, 70 ("The Sirius System and Its
Astrophysical Puzzles: Hubble Space Telescope and Ground-based Astrometry"),
arXiv:1703.10625.

- Table 4: orbit of B relative to A (J2000 position angles).
- Table 5: adopted parallax (weighted mean of Gatewood & Gatewood 1978 and the
  Hipparcos re-reduction, van Leeuwen 2007), and the semi-major axis of A's own
  (photocentric) orbit around the barycenter.
- Abstract / Section 6.2: dynamical masses.
- Section 8: radius of Sirius B (from Hubble STIS absolute fluxes).
- Section 9: radius of Sirius A (Davis et al. 2011 interferometry, rescaled to
  the adopted parallax).
- Table 2: Hubble relative astrometry (WFPC2 1997-2008, WFC3 2010-2016).

Tables 2, 4 and 5 were transcribed from a text extraction of the paper. They
were cross-checked by reproducing the Hubble positions with the orbit (a few
mas), the total mass with Kepler's third law, and A's orbit with the masses
(see run.py).

Conventions: Table 2 gives Besselian epochs. The paper does not say which year
convention T0 uses; we read it as Besselian too (the Julian reading moves
predicted positions by < 0.5 mas).
"""

from __future__ import annotations

from astropy import constants as const
from astropy import units as u

from physics.systems import Body
from physics.visual_binary import VisualOrbit, year_to_jd

GM_SUN = const.GM_sun.to_value(u.km**3 / u.s**2)
R_SUN_KM = const.R_sun.to_value(u.km)

# Table 4 (B relative to A)
ORBIT_PUBLISHED = {
    "P_yr": 50.1284,  # +- 0.0043
    "a_arcsec": 7.4957,  # +- 0.0025
    "i_deg": 136.336,  # +- 0.040
    "Omega_deg": 45.400,  # +- 0.071 (J2000)
    "T0_yr": 1994.5715,  # +- 0.0058, periastron
    "e": 0.59142,  # +- 0.00037
    "omega_deg": 149.161,  # +- 0.075
}
PARALLAX_ARCSEC = 0.3789  # +- 0.0014, Table 5
A_ORBIT_ARCSEC = 2.4761  # +- 0.0045, Table 5: A's photocentric orbit (B adds ~no light)
A_ORBIT_SIGMA_ARCSEC = 0.0045
MASS_A, MASS_B = 2.063, 1.018  # M_sun, +- 0.023 and 0.011
MASS_TOTAL, MASS_TOTAL_SIGMA = 3.081, 0.034  # Table 6
RADIUS_A, RADIUS_B = 1.7144, 0.008098  # R_sun, +- 0.0090 and 0.000046

ORBIT = VisualOrbit(
    a_arcsec=ORBIT_PUBLISHED["a_arcsec"],
    e=ORBIT_PUBLISHED["e"],
    i_deg=ORBIT_PUBLISHED["i_deg"],
    omega_deg=ORBIT_PUBLISHED["omega_deg"],
    node_deg=ORBIT_PUBLISHED["Omega_deg"],
    period_days=ORBIT_PUBLISHED["P_yr"] * 365.25,
    t_peri_jd=year_to_jd(ORBIT_PUBLISHED["T0_yr"], "besselian"),
)

# Table 2: Hubble astrometry of B relative to A. Besselian epoch, separation
# [arcsec] and its uncertainty, position angle [deg, J2000] and its
# uncertainty, instrument. WFC3 rows are the paper's averages of its two
# measurement methods (diffraction spike fitting and PSF fitting).
HST_ASTROMETRY = [
    (1997.2137, 3.6811, 0.0040, 191.864, 0.065, "WFPC2"),
    (1997.3782, 3.7229, 0.0047, 188.996, 0.076, "WFPC2"),
    (2001.8209, 5.1909, 0.0042, 132.600, 0.049, "WFPC2"),
    (2002.3562, 5.4271, 0.0042, 128.119, 0.047, "WFPC2"),
    (2002.8012, 5.6285, 0.0041, 124.654, 0.044, "WFPC2"),
    (2003.2942, 5.8598, 0.0043, 121.202, 0.044, "WFPC2"),
    (2003.7879, 6.0894, 0.0041, 117.913, 0.041, "WFPC2"),
    (2004.6224, 6.4675, 0.0040, 113.025, 0.038, "WFPC2"),
    (2005.3012, 6.7901, 0.0042, 109.353, 0.037, "WFPC2"),
    (2006.0415, 7.1261, 0.0041, 105.823, 0.034, "WFPC2"),
    (2006.9883, 7.5551, 0.0041, 101.725, 0.033, "WFPC2"),
    (2008.0072, 7.9858, 0.0041, 97.585, 0.031, "WFPC2"),
    (2010.6697, 9.0224, 0.0029, 88.952, 0.019, "WFC3"),
    (2011.7484, 9.3956, 0.0029, 85.938, 0.018, "WFC3"),
    (2012.7392, 9.7128, 0.0031, 83.387, 0.019, "WFC3"),
    (2014.2455, 10.1454, 0.0028, 79.850, 0.016, "WFC3"),
    (2016.6361, 10.6983, 0.0028, 74.645, 0.016, "WFC3"),
]

# Masses used in the simulation: the published ratio, with the total set by
# Kepler's third law from the published a, P and parallax (3.0811 M_sun; the
# published masses sum to 3.081 +- 0.034, so this rescales their rounded values
# by 0.003%). The starting velocity comes from the published orbit, so with the
# rounded masses the N-body orbit would drift off it (~0.6 mas over 1997-2016).
GM_TOTAL = ORBIT.total_gm(PARALLAX_ARCSEC) * (u.AU**3 / u.day**2).to(u.km**3 / u.s**2)
GM_A = GM_TOTAL * MASS_A / (MASS_A + MASS_B)
GM_B = GM_TOTAL * MASS_B / (MASS_A + MASS_B)

BODIES = [
    Body("Sirius A", "star", GM_A, RADIUS_A * R_SUN_KM, "#dfe8ff", around=("Sirius B",)),
    Body("Sirius B", "star", GM_B, RADIUS_B * R_SUN_KM, "#b4c8ff", around=("Sirius A",)),
]
A, B = 0, 1
