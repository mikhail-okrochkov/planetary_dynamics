"""Fixed-step symplectic integrators for ``x'' = a(x)``.

Symplectic methods don't let energy drift away over long runs; the energy
error stays bounded and oscillates. That makes them the right default for
orbits. They need a *fixed* step: use them when no close encounters happen
(planets around a star). For close encounters (three-body scattering) use an
adaptive integrator instead.

The acceleration function takes positions ``(N, D)`` and returns
accelerations ``(N, D)``; it must not depend on velocity. Typically it wraps
:func:`physics.gravity.accelerations` or :func:`physics.gravity.field_at`.

A small *velocity-dependent* extra acceleration (e.g. the general-relativity
correction, :func:`physics.gravity.gr_accelerations`) can be passed to
:func:`integrate` as ``accel_v(x, v)``. Each kick then solves
``v' = v + h * (a(x) + accel_v(x, (v + v') / 2))`` by fixed-point iteration
(implicit midpoint). That kick is time-symmetric, so the method stays
time-reversible and Yoshida's composition stays 4th order. It is no longer
exactly symplectic, but for a perturbation ~1e-8 of gravity (GR in the solar
system) no drift is visible.

Available methods
-----------------
- ``"leapfrog"``: kick-drift-kick, 2nd order, 1 force evaluation per step.
- ``"yoshida4"``: Yoshida (1990) 4th-order composition of three leapfrog
  steps, 3 force evaluations per step. Error per orbit drops as dt**4, so it
  is usually much cheaper for a given accuracy.

For systems with very different timescales (moons around planets around a
star) use :func:`integrate_multirate`, which gives fast subsystems their own
smaller steps.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import NamedTuple

import numpy as np
from numpy.typing import ArrayLike, NDArray

__all__ = ["METHODS", "FastGroup", "Trajectory", "integrate", "integrate_multirate"]

FloatArray = NDArray[np.float64]
AccelFn = Callable[[FloatArray], FloatArray]
VelAccelFn = Callable[[FloatArray, FloatArray], FloatArray]

# The implicit-midpoint kick is solved by fixed-point iteration until it stops
# changing at rounding level. Each iteration shrinks the error by ~h * |d accel_v / dv|
# (~1e-9 for GR, so 1-2 iterations); a fixed small count would cost accuracy
# order when the velocity term is large.
_KICK_MAX_ITERATIONS = 50


def _kick(
    v: FloatArray, a: FloatArray, x: FloatArray, h: float, accel_v: VelAccelFn | None
) -> FloatArray:
    """``v + h * a``, plus ``accel_v`` at the midpoint velocity (implicit, time-symmetric)."""
    if accel_v is None:
        return v + h * a
    w = v + h * (a + accel_v(x, v))
    for _ in range(_KICK_MAX_ITERATIONS):
        w_next = v + h * (a + accel_v(x, 0.5 * (v + w)))
        converged = np.max(np.abs(w_next - w)) <= 4e-16 * np.max(np.abs(w_next))
        w = w_next
        if converged:
            return w
    raise RuntimeError("implicit kick did not converge; is accel_v too strong for dt?")


class Trajectory(NamedTuple):
    """Saved snapshots. ``pos`` and ``vel`` have shape ``(n_saved, N, D)``."""

    t: FloatArray
    pos: FloatArray
    vel: FloatArray


# Yoshida (1990) 4th-order coefficients.
_CBRT2 = 2.0 ** (1.0 / 3.0)
_W1 = 1.0 / (2.0 - _CBRT2)
_W0 = -_CBRT2 * _W1

# Each method is a sequence of leapfrog sub-step fractions.
METHODS: dict[str, tuple[float, ...]] = {
    "leapfrog": (1.0,),
    "yoshida4": (_W1, _W0, _W1),
}


def integrate(
    pos: ArrayLike,
    vel: ArrayLike,
    accel: AccelFn,
    *,
    dt: float,
    n_steps: int,
    save_every: int = 1,
    t0: float = 0.0,
    method: str = "yoshida4",
    accel_v: VelAccelFn | None = None,
) -> Trajectory:
    """Integrate from ``(pos, vel)`` for ``n_steps`` steps of size ``dt``.

    Snapshots are saved at the start and every ``save_every`` steps
    (the final state is always saved). ``accel_v(x, v)``, if given, is a small
    velocity-dependent acceleration added in the kicks (see module docstring).
    """
    if method not in METHODS:
        raise ValueError(f"unknown method {method!r}; choose from {sorted(METHODS)}")
    if n_steps < 0 or save_every < 1:
        raise ValueError("n_steps must be >= 0 and save_every >= 1")

    x = np.array(pos, dtype=np.float64)
    v = np.array(vel, dtype=np.float64)
    if x.shape != v.shape:
        raise ValueError(f"pos and vel shapes differ: {x.shape} vs {v.shape}")

    substeps = tuple(w * dt for w in METHODS[method])
    a = accel(x)

    save_steps = list(range(0, n_steps + 1, save_every))
    if save_steps[-1] != n_steps:
        save_steps.append(n_steps)
    n_saved = len(save_steps)
    ts = np.empty(n_saved)
    xs = np.empty((n_saved, *x.shape))
    vs = np.empty((n_saved, *x.shape))
    ts[0], xs[0], vs[0] = t0, x, v

    k = 1
    for step in range(1, n_steps + 1):
        for h in substeps:
            # Kick-drift-kick; the trailing acceleration is reused next substep.
            v = _kick(v, a, x, 0.5 * h, accel_v)
            x += h * v
            a = accel(x)
            v = _kick(v, a, x, 0.5 * h, accel_v)
        if k < n_saved and step == save_steps[k]:
            ts[k], xs[k], vs[k] = t0 + step * dt, x, v
            k += 1

    return Trajectory(ts, xs, vs)


class FastGroup(NamedTuple):
    """A subsystem with fast internal dynamics, e.g. a planet and its moons.

    ``accel(x)`` takes the group's positions ``(len(indices), D)`` and returns
    the accelerations from forces *within* the group only (Newtonian pairs,
    plus e.g. the planet's oblateness). ``substeps`` is how many inner steps
    the group takes per outer step.
    """

    indices: NDArray[np.intp]
    accel: AccelFn
    substeps: int


def integrate_multirate(
    pos: ArrayLike,
    vel: ArrayLike,
    slow_accel: AccelFn,
    groups: list[FastGroup],
    *,
    dt: float,
    n_steps: int,
    save_every: int = 1,
    t0: float = 0.0,
    slow_accel_v: VelAccelFn | None = None,
) -> Trajectory:
    """Multiple-time-step symplectic integrator (r-RESPA), 4th order.

    Forces are split into *fast* ones inside each group and *slow* ones (all
    the rest, from ``slow_accel``). One step of size h is::

        kick(slow, h/2) -> flow(h) -> kick(slow, h/2)

    where ``flow`` drifts every body and integrates each group's internal
    forces with ``substeps`` Yoshida-4 inner steps. The outer step is itself
    composed with Yoshida weights, so the scheme is 4th order, symplectic and
    time-reversible (Tuckerman, Berne & Martyna 1992; Yoshida 1990).

    Each group's slow forces must vary slowly over one outer step; e.g. the
    Sun's pull on a moon is almost the same as on its planet.

    ``slow_accel_v(x, v)``, if given, is a small velocity-dependent force (e.g.
    general relativity) added to the slow kicks with the same implicit,
    time-symmetric kick as :func:`integrate`.
    """
    if n_steps < 0 or save_every < 1:
        raise ValueError("n_steps must be >= 0 and save_every >= 1")
    x = np.array(pos, dtype=np.float64)
    v = np.array(vel, dtype=np.float64)
    if x.shape != v.shape:
        raise ValueError(f"pos and vel shapes differ: {x.shape} vs {v.shape}")
    groups = [g._replace(indices=np.asarray(g.indices, dtype=np.intp)) for g in groups]
    grouped = np.concatenate([g.indices for g in groups]) if groups else np.array([], np.intp)
    if len(np.unique(grouped)) != len(grouped):
        raise ValueError("a body can belong to at most one group")
    free = np.setdiff1d(np.arange(len(x)), grouped)
    outer = METHODS["yoshida4"]

    def flow(h: float) -> None:
        x[free] += h * v[free]
        for g in groups:
            xg, vg = x[g.indices], v[g.indices]
            hs = h / g.substeps
            ag = g.accel(xg)
            for _ in range(g.substeps):
                for w in outer:
                    vg += 0.5 * w * hs * ag
                    xg += w * hs * vg
                    ag = g.accel(xg)
                    vg += 0.5 * w * hs * ag
            x[g.indices], v[g.indices] = xg, vg

    save_steps = list(range(0, n_steps + 1, save_every))
    if save_steps[-1] != n_steps:
        save_steps.append(n_steps)
    ts = np.empty(len(save_steps))
    xs = np.empty((len(save_steps), *x.shape))
    vs = np.empty((len(save_steps), *x.shape))
    ts[0], xs[0], vs[0] = t0, x, v

    a = slow_accel(x)
    k = 1
    for step in range(1, n_steps + 1):
        for w in outer:
            h = w * dt
            v[:] = _kick(v, a, x, 0.5 * h, slow_accel_v)
            flow(h)
            a = slow_accel(x)
            v[:] = _kick(v, a, x, 0.5 * h, slow_accel_v)
        if k < len(save_steps) and step == save_steps[k]:
            ts[k], xs[k], vs[k] = t0 + step * dt, x, v
            k += 1
    return Trajectory(ts, xs, vs)
