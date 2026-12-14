"""Initial states for Sirius in the sky frame (x = west, y = north, z = toward the Sun).

Origin at the barycenter; units AU and days. The published relative orbit
(catalog.ORBIT) gives B relative to A; the masses split it between the two.
"""

from __future__ import annotations

import numpy as np
from catalog import BODIES, ORBIT, PARALLAX_ARCSEC

from physics import systems
from physics.integrators import Trajectory
from physics.visual_binary import separation_pa as _separation_pa

DEFAULT_DT = 1.0  # days; periastron (8 AU) lasts years


def separation_pa(rel_au: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Sky separation [arcsec] and position angle [deg] at Sirius's distance."""
    return _separation_pa(rel_au, PARALLAX_ARCSEC)


def initial_states(jd: float) -> tuple[np.ndarray, np.ndarray]:
    """Barycentric states of A and B at ``jd`` from the published orbit."""
    gm = systems.gm_array(BODIES)
    r_rel, v_rel = ORBIT.relative_state(jd, PARALLAX_ARCSEC)
    frac_a, frac_b = gm[1] / gm.sum(), gm[0] / gm.sum()
    r = np.array([-frac_a * r_rel, frac_b * r_rel])
    v = np.array([-frac_a * v_rel, frac_b * v_rel])
    return r, v


def simulate(r0, v0, *, dt: float = DEFAULT_DT, n_steps: int, save_every: int) -> Trajectory:
    """Newtonian two-body N-body run (the shared multirate code with no fast groups)."""
    return systems.simulate(
        BODIES, r0, v0, dt=dt, n_steps=n_steps, save_every=save_every,
        steps_per_orbit=320, j2=False,
    )  # fmt: skip


def total_energy(pos, vel) -> float:
    return systems.total_energy(BODIES, pos, vel, j2=False)
