"""TRAPPIST-1 initial states, transit times and resonance angles.

Frame: the sky frame used for α Cen and Sirius (x = west, y = north, z = toward
the Sun), origin at the barycenter; units AU and days. The orbits are edge-on
(in the x-z plane) as in the published model. Their orientation on the sky
(the node) is not measured; we take Agol et al.'s convention, which puts the
orbits along the x axis.

Initial states follow Agol et al.'s NbodyGradient code (init_nbody.jl,
kepler_init.jl): each planet is a Keplerian orbit in Jacobi coordinates
(relative to the barycenter of the star and all planets inside it), with
period P, transit time t0 and eccentricity vector (e cos w, e sin w), evaluated
at the start time T_START. Their code puts the observer on the -z side; we
mirror z (and x, to keep the frame right-handed) so the observer is at +z.
"""

from __future__ import annotations

import numpy as np
from catalog import BODIES, ELEMENTS, NAMES, STAR, T_START

from physics import systems
from physics.integrators import Trajectory
from physics.kepler import propagate

DEFAULT_DT = 0.02  # days; ~75 steps per orbit of planet b (1.51 d)
GM = systems.gm_array(BODIES)  # AU^3/day^2


def kepler_init(t: float, gm: float, period: float, t0: float, ecosw: float, esinw: float):
    """Position and velocity of one Keplerian at time ``t`` (Agol et al.'s kepler_init).

    Edge-on (inclination 90 deg), node 180 deg, in their frame: sky plane x-y,
    observer on the -z side, so transit (true anomaly f = 3pi/2 - w) has z = -r.
    """
    a = np.cbrt(gm * period**2 / (4 * np.pi**2))
    e = np.hypot(ecosw, esinw)
    w = np.arctan2(esinw, ecosw)
    f1 = 1.5 * np.pi - w  # true anomaly at transit
    s = np.sqrt(1 - e**2)
    tp = t0 + period * s / (2 * np.pi) * (
        e * np.sin(f1) / (1 + e * np.cos(f1)) - 2 / s * np.arctan2(s * np.tan(0.5 * f1), 1 + e)
    )
    n = 2 * np.pi / period
    mean = n * (t - tp)
    ecc_anom = mean
    for _ in range(50):  # Newton on Kepler's equation
        step = (ecc_anom - e * np.sin(ecc_anom) - mean) / (1 - e * np.cos(ecc_anom))
        ecc_anom -= step
        if abs(step) < 1e-15:
            break
    f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(ecc_anom / 2), np.sqrt(1 - e) * np.cos(ecc_anom / 2))
    r = a * (1 - e**2) / (1 + e * np.cos(f))
    rdot = a * n / s * e * np.sin(f)
    fdot = n * (1 + e * np.cos(f)) ** 2 / s**3
    # inclination pi/2, node pi: x = -r cos(w+f), y = 0, z = r sin(w+f)
    u = w + f
    pos = np.array([-r * np.cos(u), 0.0, r * np.sin(u)])
    vel = np.array([
        -rdot * np.cos(u) + r * fdot * np.sin(u),
        0.0,
        rdot * np.sin(u) + r * fdot * np.cos(u),
    ])  # fmt: skip
    return pos, vel


MIRROR = np.array([-1.0, 1.0, -1.0])  # their frame -> ours (observer at +z)


def initial_states(t: float = T_START) -> tuple[np.ndarray, np.ndarray]:
    """Barycentric states at ``t`` [BJD_TDB - 2,450,000] (default: T_START)."""
    n = len(BODIES)
    pos, vel = np.zeros((n, 3)), np.zeros((n, 3))
    for k, row in enumerate(ELEMENTS, start=1):
        _, period, t0, ecosw, esinw, inc, node = row
        assert np.isclose(inc, np.pi / 2) and np.isclose(node, np.pi)
        inner = slice(0, k)
        gm_in = GM[inner].sum()
        com_r = (GM[inner, None] * pos[inner]).sum(0) / gm_in
        com_v = (GM[inner, None] * vel[inner]).sum(0) / gm_in
        r, v = kepler_init(t, gm_in + GM[k], period, t0, ecosw, esinw)
        pos[k], vel[k] = com_r + r, com_v + v
    pos, vel = systems.to_barycentric(pos, vel, GM)
    return pos * MIRROR, vel * MIRROR


def simulate(r0, v0, *, dt: float = DEFAULT_DT, n_steps: int, save_every: int) -> Trajectory:
    """Newtonian N-body run of the star and seven planets."""
    return systems.simulate(
        BODIES, r0, v0, dt=dt, n_steps=n_steps, save_every=save_every,
        steps_per_orbit=320, j2=False,
    )  # fmt: skip


def total_energy(pos, vel) -> float:
    return systems.total_energy(BODIES, pos, vel, j2=False)


def transit_times(t: np.ndarray, pos: np.ndarray, vel: np.ndarray) -> list[np.ndarray]:
    """Mid-transit times of each planet from a densely saved run.

    Transit = the planet's sky-plane separation from the star is smallest
    (x·v = 0 in the x-y plane) while it is in front (z > 0). Each crossing
    between saved steps is refined by Newton's method on the star-planet
    two-body orbit from the nearest saved state: the other planets change the
    motion over < 1 step negligibly (the step is ~1/75 of the shortest orbit).
    """
    out = []
    for k in range(1, len(BODIES)):
        r = pos[:, k] - pos[:, STAR]
        v = vel[:, k] - vel[:, STAR]
        g = r[:, 0] * v[:, 0] + r[:, 1] * v[:, 1]
        idx = np.nonzero((g[:-1] < 0) & (g[1:] >= 0) & (r[:-1, 2] > 0))[0]
        mu = GM[STAR] + GM[k]
        times = []
        for i in idx:
            j = i if -g[i] < g[i + 1] else i + 1
            dt = 0.0
            for _ in range(8):
                rr, vv = r[j], v[j]
                if dt:
                    rr, vv = (x[0] for x in propagate(rr[None], vv[None], mu, dt))
                acc = -mu * rr / np.linalg.norm(rr) ** 3
                gg = rr[0] * vv[0] + rr[1] * vv[1]
                dg = vv[0] ** 2 + vv[1] ** 2 + rr[0] * acc[0] + rr[1] * acc[1]
                step = gg / dg
                dt -= step
                if abs(step) < 1e-12:
                    break
            times.append(t[j] + dt)
        out.append(np.array(times))
    return out


# Generalized Laplace relations (Agol et al. 2021, "Laplace angles"):
# phi = p*lambda_i - (p + q)*lambda_{i+1} + q*lambda_{i+2}
LAPLACE = {"bcd": (2, 3), "cde": (1, 2), "def": (2, 3), "efg": (1, 2), "fgh": (1, 1)}


def mean_longitudes(pos: np.ndarray, vel: np.ndarray) -> np.ndarray:
    """Mean longitudes [rad] of the planets, shape (n_times, 7), from Jacobi coordinates.

    Angles are measured in each orbit's plane from the direction toward the
    observer (+z), in the direction of motion. Mean longitude = true
    longitude - true anomaly + mean anomaly.
    """
    lam = np.zeros((pos.shape[0], len(NAMES)))
    for k in range(1, len(BODIES)):
        inner = slice(0, k)
        gm_in = GM[inner].sum()
        r = pos[:, k] - np.einsum("j,tjd->td", GM[inner], pos[:, inner]) / gm_in
        v = vel[:, k] - np.einsum("j,tjd->td", GM[inner], vel[:, inner]) / gm_in
        mu = gm_in + GM[k]
        h = np.cross(r, v)
        h /= np.linalg.norm(h, axis=1)[:, None]
        e2 = np.cross(h, [0.0, 0.0, 1.0])
        true_lon = np.arctan2((r * e2).sum(1), r[:, 2])
        rn = np.linalg.norm(r, axis=1)
        rv = (r * v).sum(1)
        ecc_vec = (((v**2).sum(1) - mu / rn)[:, None] * r - rv[:, None] * v) / mu
        e = np.linalg.norm(ecc_vec, axis=1)
        f = np.arctan2((np.cross(ecc_vec, r) * h).sum(1), (ecc_vec * r).sum(1))
        ecc_anom = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
        lam[:, k - 1] = true_lon - f + ecc_anom - e * np.sin(ecc_anom)
    return lam


def laplace_angles(lam: np.ndarray) -> dict[str, np.ndarray]:
    """The five three-body (generalized Laplace) angles [deg], in [0, 360)."""
    out = {}
    for i, (key, (p, q)) in enumerate(LAPLACE.items()):
        phi = p * lam[:, i] - (p + q) * lam[:, i + 1] + q * lam[:, i + 2]
        out[key] = np.degrees(np.mod(phi, 2 * np.pi))
    return out
