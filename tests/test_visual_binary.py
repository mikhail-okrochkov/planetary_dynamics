"""Visual-binary orbits (physics.visual_binary): sky conventions and 3D states."""

import math

import numpy as np
import pytest

from physics.kepler import state_to_elements
from physics.visual_binary import VisualOrbit, from_sky, separation_pa, to_sky, year_to_jd

PLX = 0.5  # arcsec: 1 arcsec on the sky = 2 AU
ORBIT = VisualOrbit(
    a_arcsec=5.0, e=0.6, i_deg=50.0, omega_deg=70.0, node_deg=120.0,
    period_days=40 * 365.25, t_peri_jd=year_to_jd(2000.0),
)  # fmt: skip


def test_sky_frame_round_trip_and_handedness():
    n, e, a = np.array([1.0, 2.0]), np.array([3.0, -1.0]), np.array([0.5, 4.0])
    back = to_sky(from_sky(n, e, a))
    for x, y in zip(back, (n, e, a), strict=True):
        np.testing.assert_array_equal(x, y)
    # x = west, y = north, z = toward us: west x north = toward us (right-handed).
    west, north = from_sky(0, -1, 0), from_sky(1, 0, 0)
    np.testing.assert_allclose(np.cross(west, north), from_sky(0, 0, -1))


def test_position_angle_is_measured_north_through_east():
    assert separation_pa(from_sky(1.0, 0.0, 7.0), 1.0)[1] == pytest.approx(0.0)
    assert separation_pa(from_sky(0.0, 1.0, 0.0), 1.0)[1] == pytest.approx(90.0)
    sep, pa = separation_pa(from_sky(-3.0, -4.0, 0.0), PLX)
    assert sep == pytest.approx(2.5)  # 5 AU at 2 AU per arcsec
    assert pa == pytest.approx(180 + math.degrees(math.atan2(4, 3)))


def test_state_reproduces_the_published_elements():
    """The 3D state is a Kepler orbit with the published a, e, period and inclination
    to the sky (whose normal is the line of sight, z)."""
    mu = ORBIT.total_gm(PLX)
    for jd in year_to_jd(2000.0) + np.array([0.0, 3000.0, 9000.0]):
        r, v = ORBIT.relative_state(jd, PLX)
        el = state_to_elements(r[None], v[None], mu)
        assert el.a[0] == pytest.approx(ORBIT.a_au(PLX), rel=1e-12)
        assert el.e[0] == pytest.approx(ORBIT.e, rel=1e-12)
        assert el.period(mu)[0] == pytest.approx(ORBIT.period_days, rel=1e-12)
        # i < 90 deg: position angle increases (north -> east), i.e. counter-clockwise
        # as we see it; in the (west, north, toward us) frame the angular momentum
        # then points toward us (+z), so the inclination from +z equals i.
        assert math.degrees(el.inc[0]) == pytest.approx(ORBIT.i_deg, abs=1e-9)


def test_periastron_direction_and_sense_of_motion():
    """At periastron the companion is at r = a(1 - e) at the angle given by the
    Thiele-Innes constants; with i < 90 deg the position angle increases."""
    r, _ = ORBIT.relative_state(ORBIT.t_peri_jd, PLX)
    assert np.linalg.norm(r) == pytest.approx(ORBIT.a_au(PLX) * (1 - ORBIT.e), rel=1e-12)
    _, pa0 = ORBIT.sky_position(ORBIT.t_peri_jd, PLX)
    _, pa1 = ORBIT.sky_position(ORBIT.t_peri_jd + 10.0, PLX)
    assert 0 < (pa1 - pa0) % 360 < 180


def test_julian_and_besselian_years():
    assert year_to_jd(2000.0) == pytest.approx(2451545.0)
    assert year_to_jd(1900.0, "besselian") == pytest.approx(2415020.3135, abs=1e-3)
