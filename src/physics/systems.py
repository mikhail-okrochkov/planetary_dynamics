"""Hierarchical N-body systems: stars, planets and moons with fast subsystems.

A *system* is a list of bodies. Each body may name a ``parent`` (its
gravitational host: a planet for a moon, a star for a planet in a multiple-star
system). A host and its children form a *fast group* that the multiple-time-step
integrator (:func:`physics.integrators.integrate_multirate`) advances with its
own small steps, so a 5-day planet or a 7-hour moon can live in the same
simulation as an 80-year binary or a 500,000-year outer orbit.

Bodies are anything with these attributes (a catalog dataclass, typically):

- ``name``, ``kind``
- ``gm``: GM in km^3/s^2 (0 = massless test particle)
- ``radius_km``
- ``parent``: name of the host, or None for top-level bodies
- ``j2``: (J2, reference radius km) for hosts whose oblateness their children
  feel, or None
- ``pole``: (RA, Dec) of the spin axis [deg], or None

Units inside: AU, days, GM in AU^3/day^2 (so G = 1). Positions/velocities
are plain ``(N, 3)`` arrays in whatever Cartesian frame the system uses; the
caller supplies ``pole_vector`` to turn (RA, Dec) into that frame.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Protocol

import numpy as np
from astropy import constants as const
from astropy import units as u

from physics.gravity import (
    accelerations,
    gr_accelerations,
    gr_energy,
    j2_accelerations,
    j2_potential_energy,
    potential_energy,
)
from physics.integrators import FastGroup, Trajectory, integrate_multirate
from physics.kepler import state_to_elements

__all__ = [
    "C_LIGHT",
    "GM_TO_SIM",
    "KM_TO_AU",
    "Body",
    "BodyLike",
    "GroupSpec",
    "gm_array",
    "group_specs",
    "simulate",
    "substeps_for",
    "to_barycentric",
    "total_energy",
]

GM_TO_SIM = (1 * u.km**3 / u.s**2).to_value(u.AU**3 / u.day**2)
KM_TO_AU = (1 * u.km).to_value(u.AU)
C_LIGHT = const.c.to_value(u.AU / u.day)

PoleFn = Callable[[float, float], np.ndarray]


class BodyLike(Protocol):
    name: str
    kind: str
    gm: float
    radius_km: float
    parent: str | None
    j2: tuple[float, float] | None
    pole: tuple[float, float] | None


@dataclass(frozen=True)
class Body:
    """A body for a hand-built system (stars and planets from published values)."""

    name: str
    kind: str  # star, planet, moon, ...
    gm: float  # km^3/s^2
    radius_km: float
    color: str  # display colour
    parent: str | None = None  # gravitational host: makes a fast group in the integrator
    around: tuple[str, ...] | None = None  # drawn orbiting the barycenter of these
    j2: tuple[float, float] | None = None  # (J2, reference radius km)
    pole: tuple[float, float] | None = None  # spin axis (RA, Dec) [deg]


@dataclass
class GroupSpec:
    """A host and its children: indices into the body list (host first) plus J2 data."""

    host: int
    indices: np.ndarray
    j2: float
    radius: float  # AU, J2 reference radius
    pole: np.ndarray  # spin axis in the system's frame (unit vector)
    min_period: float  # days, fastest child


def gm_array(bodies: Sequence[BodyLike]) -> np.ndarray:
    """GM of every body in AU^3/day^2."""
    return np.array([b.gm for b in bodies]) * GM_TO_SIM


def to_barycentric(r0, v0, gm):
    """Shift states so the center of mass is at rest at the origin."""
    pos = r0 - gm @ r0 / gm.sum()
    vel = v0 - gm @ v0 / gm.sum()
    return pos, vel


def group_specs(
    bodies: Sequence[BodyLike],
    r0: np.ndarray,
    v0: np.ndarray,
    gm: np.ndarray,
    pole_vector: PoleFn | None = None,
) -> list[GroupSpec]:
    """One fast group per body that has children (``parent`` pointing at it)."""
    names = {b.name for b in bodies}
    for b in bodies:
        if b.parent is not None and b.parent not in names:
            raise ValueError(f"{b.name}: unknown parent {b.parent!r}")
    specs = []
    for h, body in enumerate(bodies):
        kids = [i for i, b in enumerate(bodies) if b.parent == body.name]
        if not kids:
            continue
        mu = gm[h] + gm[kids]
        el = state_to_elements(r0[kids] - r0[h], v0[kids] - v0[h], mu)
        j2, radius_km = body.j2 or (0.0, body.radius_km)
        if body.pole is not None and pole_vector is not None:
            pole = np.asarray(pole_vector(*body.pole), dtype=float)
        else:
            if j2:
                raise ValueError(f"{body.name} has J2 but no pole direction")
            pole = np.array([0.0, 0.0, 1.0])
        specs.append(
            GroupSpec(
                host=h,
                indices=np.array([h, *kids]),
                j2=j2,
                radius=radius_km * KM_TO_AU,
                pole=pole / np.linalg.norm(pole),
                min_period=float(el.period(mu).min()),
            )
        )
    return specs


def substeps_for(spec: GroupSpec, dt: float, steps_per_orbit: int) -> int:
    """Inner steps per outer step so the fastest child gets ``steps_per_orbit`` per orbit."""
    return max(1, math.ceil(abs(dt) / (spec.min_period / steps_per_orbit)))


def simulate(
    bodies: Sequence[BodyLike],
    r0,
    v0,
    *,
    dt: float,
    n_steps: int,
    save_every: int,
    steps_per_orbit: int,
    pole_vector: PoleFn | None = None,
    j2: bool = True,
    gr_host: int | None = None,
) -> Trajectory:
    """Integrate the system from states ``r0``, ``v0`` (any origin); returns barycentric states.

    ``gr_host``: index of the body whose first post-Newtonian (general
    relativity) correction acts on every other body, applied in the slow
    kicks; None = Newtonian gravity only.
    """
    gm = gm_array(bodies)
    specs = group_specs(bodies, np.asarray(r0), np.asarray(v0), gm, pole_vector)
    pos, vel = to_barycentric(np.asarray(r0, float), np.asarray(v0, float), gm)

    def make_fast(spec: GroupSpec):
        gm_g = gm[spec.indices]
        sats = np.arange(1, len(spec.indices))

        def fast(xg):
            a = accelerations(xg, gm_g, G=1.0)
            if j2 and spec.j2:
                a += j2_accelerations(
                    xg, gm_g, 0, sats, j2=spec.j2, radius=spec.radius, pole=spec.pole
                )
            return a

        return fast

    def slow(x):
        a = accelerations(x, gm, G=1.0)
        for spec in specs:  # remove the in-group pairs; the fast step handles those
            a[spec.indices] -= accelerations(x[spec.indices], gm[spec.indices], G=1.0)
        return a

    def slow_gr(x, v):
        return gr_accelerations(x, v, gm, gr_host, c=C_LIGHT)

    groups = [
        FastGroup(s.indices, make_fast(s), substeps_for(s, dt, steps_per_orbit)) for s in specs
    ]
    return integrate_multirate(
        pos,
        vel,
        slow,
        groups,
        dt=dt,
        n_steps=n_steps,
        save_every=save_every,
        slow_accel_v=slow_gr if gr_host is not None else None,
    )


def total_energy(
    bodies: Sequence[BodyLike],
    pos,
    vel,
    *,
    pole_vector: PoleFn | None = None,
    j2: bool = True,
    gr_host: int | None = None,
) -> float:
    """Conserved energy (GM-weighted): kinetic + Newtonian + J2 (+ 1PN term with GR)."""
    gm = gm_array(bodies)
    e = 0.5 * np.einsum("b,bi,bi->", gm, vel, vel) + potential_energy(pos, gm, G=1.0)
    if gr_host is not None:
        e += gr_energy(pos, vel, gm, gr_host, c=C_LIGHT)
    if j2:
        for s in group_specs(bodies, pos, vel, gm, pole_vector):
            if s.j2:
                e += j2_potential_energy(
                    pos, gm, s.host, s.indices[1:], j2=s.j2, radius=s.radius, pole=s.pole
                )
    return e
