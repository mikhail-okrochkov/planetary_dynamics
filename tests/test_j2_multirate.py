"""Tests for the J2 (oblateness) force and the multiple-time-step integrator."""

import numpy as np
import pytest

from physics.gravity import accelerations, j2_accelerations, j2_potential_energy, potential_energy
from physics.integrators import FastGroup, integrate, integrate_multirate

J2 = dict(j2=0.0147, radius=0.5, pole=[0.1, -0.2, 1.0])


def oblate_system(rng):
    pos = np.vstack([[0.0, 0.0, 0.0], rng.normal(size=(4, 3)) * 2 + [3, 0, 0]])
    gm = np.array([1.0, 1e-3, 2e-3, 0.0, 5e-4])
    return pos, gm


# --- J2 force -----------------------------------------------------------------


def test_j2_is_minus_gradient_of_potential():
    rng = np.random.default_rng(0)
    pos, gm = oblate_system(rng)
    sats = [1, 2, 4]
    acc = j2_accelerations(pos, gm, 0, sats, **J2)
    h = 1e-6
    for s in sats:
        for d in range(3):
            step = np.zeros_like(pos)
            step[s, d] = h
            du = j2_potential_energy(pos + step, gm, 0, sats, **J2) - j2_potential_energy(
                pos - step, gm, 0, sats, **J2
            )
            # Potential energy is GM-weighted: a = -grad(U) / gm.
            assert acc[s, d] == pytest.approx(-du / (2 * h) / gm[s], rel=1e-6, abs=1e-14)


def test_j2_conserves_momentum():
    rng = np.random.default_rng(1)
    pos, gm = oblate_system(rng)
    acc = j2_accelerations(pos, gm, 0, [1, 2, 3, 4], **J2)
    np.testing.assert_allclose((gm[:, None] * acc).sum(axis=0), 0.0, atol=1e-18)
    assert np.all(acc[3] != 0)  # massless satellites feel it too


@pytest.mark.parametrize(("where", "factor"), [("equator", -1.5), ("pole", 3.0)])
def test_j2_textbook_values(where, factor):
    # Equator: extra inward pull 1.5 GM J2 R^2 / r^4. Pole: outward 3 GM J2 R^2 / r^4.
    r = 4.0
    sat = [r, 0, 0] if where == "equator" else [0, 0, r]
    pos = np.array([[0.0, 0, 0], sat])
    acc = j2_accelerations(pos, [2.0, 0.0], 0, [1], j2=0.01, radius=1.0, pole=[0, 0, 1])
    expected = factor * 2.0 * 0.01 / r**4
    np.testing.assert_allclose(acc[1], np.array(sat) / r * expected, rtol=1e-12)


# --- Multirate integrator -----------------------------------------------------


def hierarchical():
    """Star + planet (P = 2 pi) + close moon (P ~ 0.2), plus a distant planet."""
    gm = np.array([1.0, 1e-3, 1e-8, 3e-4])
    pos = np.array([[0, 0, 0], [1, 0, 0], [1.01, 0, 0], [0, 3, 0.1]], dtype=float)
    v_moon = np.sqrt(gm[1] / 0.01)
    vel = np.array([[0, 0, 0], [0, 1, 0], [0, 1 + v_moon, 0.02], [-1 / np.sqrt(3), 0, 0]])
    return pos, vel, gm


def split(gm, group):
    def full(x):
        return accelerations(x, gm, G=1.0)

    def fast(xg):
        return accelerations(xg, gm[group], G=1.0)

    def slow(x):
        a = full(x)
        a[group] -= fast(x[group])
        return a

    return full, fast, slow


def test_without_groups_matches_yoshida4():
    pos, vel, gm = hierarchical()
    full, _, _ = split(gm, [1, 2])
    a = integrate(pos, vel, full, dt=0.001, n_steps=300, method="yoshida4")
    b = integrate_multirate(pos, vel, full, [], dt=0.001, n_steps=300)
    np.testing.assert_allclose(b.pos, a.pos, rtol=0, atol=1e-14)


def test_multirate_converges_at_fourth_order():
    pos, vel, gm = hierarchical()
    group = np.array([1, 2])
    full, fast, slow = split(gm, group)
    t_end = 2.0
    ref = integrate(pos, vel, full, dt=t_end / 40000, n_steps=40000, method="yoshida4").pos[-1]

    def error(n_outer, substeps):
        traj = integrate_multirate(
            pos, vel, slow, [FastGroup(group, fast, substeps)], dt=t_end / n_outer, n_steps=n_outer
        )
        return np.abs(traj.pos[-1] - ref).max()

    e1, e2 = error(100, 8), error(200, 8)
    assert np.log2(e1 / e2) == pytest.approx(4, abs=0.3)
    assert e2 < 2e-3 * 0.01  # under 0.2% of the moon's orbit radius


def test_multirate_energy_is_bounded():
    pos, vel, gm = hierarchical()
    group = np.array([1, 2])
    full, fast, slow = split(gm, group)

    def energy(x, v):
        return 0.5 * (gm[:, None] * v**2).sum() + potential_energy(x, gm, G=1.0)

    traj = integrate_multirate(
        pos,
        vel,
        slow,
        [FastGroup(group, fast, 10)],
        dt=2 * np.pi / 300,
        n_steps=3000,
        save_every=10,
    )
    e = np.array([energy(x, v) for x, v in zip(traj.pos, traj.vel, strict=True)])
    drift = np.abs(e / e[0] - 1)
    assert drift.max() < 1e-9
    assert drift[-30:].max() < 3 * drift[:30].max() + 1e-14  # no secular growth


def test_multirate_rejects_overlapping_groups():
    pos, vel, gm = hierarchical()
    full, fast, _ = split(gm, [1, 2])
    groups = [FastGroup([1, 2], fast, 2), FastGroup([2, 3], fast, 2)]
    with pytest.raises(ValueError, match="at most one group"):
        integrate_multirate(pos, vel, full, groups, dt=0.01, n_steps=1)
