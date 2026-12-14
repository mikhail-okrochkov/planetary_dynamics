"""Hierarchical systems (physics.systems): groups from parents, multirate runs, energy."""

from dataclasses import dataclass

import numpy as np
import pytest

from physics import systems
from physics.gravity import accelerations
from physics.integrators import integrate


@dataclass(frozen=True)
class B:
    name: str
    gm: float  # km^3/s^2
    parent: str | None = None
    kind: str = "star"
    radius_km: float = 1e5
    j2: tuple[float, float] | None = None
    pole: tuple[float, float] | None = None


# A Sun-like binary at 20 AU with a close planet around the second star.
GM_SUN = 1.32712440018e11
BODIES = [
    B("A", GM_SUN),
    B("B", 0.8 * GM_SUN),
    B("b", 3e-6 * GM_SUN, parent="B", kind="planet"),
]


def states():
    gm = systems.gm_array(BODIES)
    r = np.array([[0.0, 0, 0], [20.0, 0, 0], [20.05, 0, 0]])
    v = np.zeros((3, 3))
    v[1, 1] = np.sqrt((gm[0] + gm[1]) / 20.0)
    v[2] = v[1] + [0, np.sqrt((gm[1] + gm[2]) / 0.05), 0]
    return r, v, gm


def test_groups_follow_parents():
    r, v, gm = states()
    (spec,) = systems.group_specs(BODIES, r, v, gm)
    assert spec.host == 1
    assert spec.indices.tolist() == [1, 2]
    period = 2 * np.pi * np.sqrt(0.05**3 / (gm[1] + gm[2]))
    assert spec.min_period == pytest.approx(period, rel=1e-9)
    assert systems.substeps_for(spec, dt=1.0, steps_per_orbit=100) == int(np.ceil(100 / period))


def test_unknown_parent_is_an_error():
    r, v, gm = states()
    bad = [*BODIES[:2], B("c", 1.0, parent="nobody")]
    with pytest.raises(ValueError, match="unknown parent"):
        systems.group_specs(bad, r, v, gm)


def test_j2_needs_a_pole():
    r, v, gm = states()
    bad = [BODIES[0], B("B", 0.8 * GM_SUN, j2=(1e-3, 1e5)), BODIES[2]]
    with pytest.raises(ValueError, match="no pole"):
        systems.group_specs(bad, r, v, gm)


def test_to_barycentric():
    r, v, gm = states()
    pos, vel = systems.to_barycentric(r, v, gm)
    np.testing.assert_allclose(gm @ pos, 0, atol=1e-18)
    np.testing.assert_allclose(gm @ vel, 0, atol=1e-18)


def test_multirate_matches_single_rate_and_conserves_energy():
    """The planet's 4-day orbit gets its own small steps; the result converges to a
    plain integration with a small step everywhere.

    The outer step must still sample the slow (tidal) force from A several times
    per planetary orbit: at dt = 2 days (half an orbit) the error is ~1e-4 of the
    orbit, at dt = 0.25 days it is set by the inner step (measured: 1e-9 AU
    with 4000 inner steps per orbit, 5e-8 AU with 1000).
    """
    r, v, gm = states()
    days, dt = 100.0, 0.25
    n = round(days / dt)
    run = systems.simulate(BODIES, r, v, dt=dt, n_steps=n, save_every=n, steps_per_orbit=4000)

    pos, vel = systems.to_barycentric(r, v, gm)
    h = 0.002
    m = round(days / h)
    ref = integrate(pos, vel, lambda x: accelerations(x, gm, G=1.0), dt=h, n_steps=m, save_every=m)
    planet = run.pos[-1, 2] - run.pos[-1, 1]
    planet_ref = ref.pos[-1, 2] - ref.pos[-1, 1]
    assert np.linalg.norm(planet - planet_ref) < 1e-8  # AU; the orbit is 0.05 AU

    e0 = systems.total_energy(BODIES, run.pos[0], run.vel[0], j2=False)
    e1 = systems.total_energy(BODIES, run.pos[-1], run.vel[-1], j2=False)
    assert abs(e1 / e0 - 1) < 1e-9
