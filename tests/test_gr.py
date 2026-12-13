"""General-relativity (1PN) correction and velocity-dependent integration."""

import numpy as np
import pytest

from physics.gravity import accelerations, gr_accelerations
from physics.integrators import integrate
from physics.kepler import OrbitalElements, elements_to_state

# --- Integrator with a velocity-dependent force --------------------------------

B = 0.7  # "magnetic" field strength in x'' = -x + B * (v_y, -v_x)


def harmonic(x):
    return -x


def magnetic(x, v):
    return B * np.stack([v[:, 1], -v[:, 0]], axis=1)


def magnetic_error(method, dt, t_end=10.0):
    n = round(t_end / dt)
    traj = integrate([[1.0, 0.0]], [[0.0, 0.5]], harmonic, dt=dt, n_steps=n, method=method,
                     accel_v=magnetic)  # fmt: skip

    # Exact: with z = x + i y, z'' = -z - i B z', so z = sum_k A_k exp(i w_k t)
    # with w = (-B +- sqrt(B^2 + 4)) / 2, fixed by z(0) = 1, z'(0) = 0.5 i.
    w = (-B + np.array([1, -1]) * np.sqrt(B**2 + 4)) / 2
    amp = np.linalg.solve([[1, 1], w], [1.0, 0.5])
    z = amp @ np.exp(1j * w * n * dt)
    return np.hypot(traj.pos[-1, 0, 0] - z.real, traj.pos[-1, 0, 1] - z.imag)


@pytest.mark.parametrize(("method", "order"), [("leapfrog", 2), ("yoshida4", 4)])
def test_velocity_dependent_convergence_order(method, order):
    measured = np.log2(magnetic_error(method, 0.02) / magnetic_error(method, 0.01))
    assert measured == pytest.approx(order, abs=0.15)


# --- 1PN correction around a point mass ----------------------------------------

GM, C = 1.0, 100.0  # G = M = a = 1; c small enough that GR is a 1e-4 effect
GMS = np.array([GM, 0.0])  # host + massless test particle


def eccentric_orbit(e=0.3):
    el = OrbitalElements(*(np.array([x]) for x in (1.0, e, 0.2, 0.4, 0.9, 0.0)))  # at periapsis
    r, v = elements_to_state(el, GM)
    return np.vstack([np.zeros(3), r]), np.vstack([np.zeros(3), v])


def run_gr(n_orbits, steps_per_orbit=2000):
    pos, vel = eccentric_orbit()
    dt = 2 * np.pi / steps_per_orbit
    return integrate(
        pos,
        vel,
        lambda x: accelerations(x, GMS, G=1.0),
        dt=dt,
        n_steps=n_orbits * steps_per_orbit,
        accel_v=lambda x, v: gr_accelerations(x, v, GMS, 0, c=C),
    )


def test_perihelion_precession_matches_formula():
    e, n_orbits = 0.3, 20
    traj = run_gr(n_orbits)
    r = traj.pos[:, 1] - traj.pos[:, 0]
    d = np.linalg.norm(r, axis=1)
    # Pericenter passages: local minima of distance, refined by a parabola fit.
    idx = np.flatnonzero((d[1:-1] < d[:-2]) & (d[1:-1] <= d[2:])) + 1
    peri = []
    for i in idx:
        frac = 0.5 * (d[i - 1] - d[i + 1]) / (d[i - 1] - 2 * d[i] + d[i + 1])
        j = i + int(np.sign(frac))
        rp = r[i] + abs(frac) * (r[j] - r[i])
        peri.append(rp / np.linalg.norm(rp))
    peri = np.array(peri)
    assert len(peri) >= n_orbits - 1
    # Angle between first and last pericenter direction, per orbit.
    shift = np.arccos(np.clip(peri[0] @ peri[-1], -1, 1)) / (len(peri) - 1)
    expected = 6 * np.pi * GM / (C**2 * 1.0 * (1 - e**2))
    assert shift == pytest.approx(expected, rel=0.01)


def test_1pn_energy_is_conserved():
    traj = run_gr(5)
    r = np.linalg.norm(traj.pos[:, 1] - traj.pos[:, 0], axis=1)
    v2 = ((traj.vel[:, 1] - traj.vel[:, 0]) ** 2).sum(axis=1)
    newton = 0.5 * v2 - GM / r
    # Conserved energy of the 1PN test-particle Lagrangian (harmonic coordinates).
    e1pn = newton + (0.375 * v2**2 + 1.5 * GM * v2 / r + 0.5 * (GM / r) ** 2) / C**2
    spread_newton = np.ptp(newton) / abs(newton[0])
    spread_1pn = np.ptp(e1pn) / abs(e1pn[0])
    assert spread_newton > 1e-5  # GR visibly changes the Newtonian energy ...
    assert spread_1pn < 1e-2 * spread_newton  # ... but the 1PN energy is conserved


def test_gr_conserves_momentum():
    rng = np.random.default_rng(1)
    pos, vel = rng.normal(size=(5, 3)), rng.normal(size=(5, 3))
    gm = np.array([1.0, 1e-3, 2e-4, 0.0, 5e-6])
    a = gr_accelerations(pos, vel, gm, 0, c=10.0)
    np.testing.assert_allclose(gm @ a, 0.0, atol=1e-15)


def test_multirate_gr_matches_plain_integrator():
    # With no fast groups, the multirate scheme is the plain Yoshida-4 method,
    # so with the same GR term the two must agree to round-off.
    from physics.integrators import integrate_multirate

    pos, vel = eccentric_orbit()

    def acc(x):
        return accelerations(x, GMS, G=1.0)

    def acc_gr(x, v):
        return gr_accelerations(x, v, GMS, 0, c=C)

    dt, n = 2 * np.pi / 500, 1000
    plain = integrate(pos, vel, acc, dt=dt, n_steps=n, accel_v=acc_gr)
    multi = integrate_multirate(pos, vel, acc, [], dt=dt, n_steps=n, slow_accel_v=acc_gr)
    np.testing.assert_allclose(multi.pos[-1], plain.pos[-1], atol=1e-12)
