/**
 * Hierarchical N-body: planets with moon systems, integrated with a
 * multiple-time-step symplectic scheme (r-RESPA), planetary oblateness (J2) and
 * general relativity (first post-Newtonian correction from the Sun, body 0).
 *
 * TypeScript port of physics.integrators.integrate_multirate,
 * physics.gravity.j2_accelerations and physics.gravity.gr_accelerations, set up
 * exactly like
 * simulations/solar_system/full_system.py; tested against it in
 * multirate.test.ts.
 *
 * Units: AU, days, "masses" are GM values in AU^3/day^2 (G = 1).
 * State is flat: pos[3*i + k], vel[3*i + k].
 */

import { YOSHIDA4 } from "./nbody";

export interface MoonGroup {
  /** Index of the planet. */
  host: number;
  /** Planet first, then its moons. */
  members: number[];
  /** Oblateness of the planet, quoted at reference ``radius`` [AU]. */
  j2: number;
  radius: number;
  /** Planet spin axis (unit vector, ecliptic J2000). */
  pole: [number, number, number];
  /** Orbital period of the group's fastest moon [days]; sets the inner step. */
  minPeriod: number;
}

export class MultirateNBody {
  readonly n: number;
  readonly gm: Float64Array;
  readonly pos: Float64Array;
  readonly vel: Float64Array;
  t = 0;
  /** Inner steps per orbit of each group's fastest moon. */
  stepsPerMoonOrbit: number;
  /** Disable to compare against point-mass planets. */
  useJ2 = true;
  /** Speed of light [AU/day]; 0 = Newtonian gravity only. */
  cLight: number;

  private readonly groups: MoonGroup[];
  /** Group members as typed arrays (hot loops). */
  private readonly memberIdx: Int32Array[];
  /** groupOf[i] = index of body i's group, or -1. */
  private readonly groupOf: Int32Array;
  private readonly free: number[];
  private readonly slowAcc: Float64Array;
  private readonly fastAcc: Float64Array;
  /** Scratch buffers for the implicit (velocity-dependent) GR kick. */
  private readonly grAcc: Float64Array;
  private readonly kickV0: Float64Array;
  private readonly kickMid: Float64Array;

  constructor(
    gm: ArrayLike<number>,
    pos: ArrayLike<number>,
    vel: ArrayLike<number>,
    groups: MoonGroup[],
    stepsPerMoonOrbit: number,
    cLight = 0,
  ) {
    this.n = gm.length;
    if (pos.length !== 3 * this.n || vel.length !== 3 * this.n) {
      throw new Error("pos and vel must have length 3 * n");
    }
    this.gm = Float64Array.from(gm);
    this.pos = Float64Array.from(pos);
    this.vel = Float64Array.from(vel);
    this.groups = groups;
    this.stepsPerMoonOrbit = stepsPerMoonOrbit;
    this.cLight = cLight;
    this.groupOf = new Int32Array(this.n).fill(-1);
    groups.forEach((g, gi) =>
      g.members.forEach((i) => {
        if (this.groupOf[i] >= 0) throw new Error("a body can belong to at most one group");
        this.groupOf[i] = gi;
      }),
    );
    this.free = [...Array(this.n).keys()].filter((i) => this.groupOf[i] < 0);
    this.memberIdx = groups.map((g) => Int32Array.from(g.members));
    this.slowAcc = new Float64Array(3 * this.n);
    this.fastAcc = new Float64Array(3 * this.n);
    this.grAcc = new Float64Array(3 * this.n);
    this.kickV0 = new Float64Array(3 * this.n);
    this.kickMid = new Float64Array(3 * this.n);
    this.computeSlow();
  }

  /** Shift to the barycentric frame (zero total momentum). */
  toBarycentric(): void {
    const total = this.gm.reduce((a, b) => a + b, 0);
    for (let k = 0; k < 3; k++) {
      let p = 0, v = 0;
      for (let i = 0; i < this.n; i++) {
        p += this.gm[i] * this.pos[3 * i + k];
        v += this.gm[i] * this.vel[3 * i + k];
      }
      for (let i = 0; i < this.n; i++) {
        this.pos[3 * i + k] -= p / total;
        this.vel[3 * i + k] -= v / total;
      }
    }
    this.computeSlow();
  }

  /** Inner substeps per outer step of size |dt| (same rule as full_system.substeps_for). */
  substeps(group: MoonGroup, dt: number): number {
    return Math.max(1, Math.ceil(Math.abs(dt) / (group.minPeriod / this.stepsPerMoonOrbit)));
  }

  /** One 4th-order multiple-time-step step (negative dt runs backwards). */
  step(dt: number): void {
    const subs = this.groups.map((g) => this.substeps(g, dt));
    for (const w of YOSHIDA4) {
      const h = w * dt;
      this.slowKick(0.5 * h);
      this.flow(h, subs);
      this.computeSlow();
      this.slowKick(0.5 * h);
    }
    this.t += dt;
  }

  /**
   * vel += h * (slow + GR), with GR evaluated at the midpoint velocity
   * (v + v') / 2 and solved by fixed-point iteration: the same implicit,
   * time-symmetric kick as physics.integrators._kick.
   */
  private slowKick(h: number): void {
    const { vel, slowAcc, grAcc, kickV0: v0, kickMid: mid } = this;
    const m = vel.length;
    if (!this.cLight) {
      for (let k = 0; k < m; k++) vel[k] += h * slowAcc[k];
      return;
    }
    v0.set(vel);
    grAccelerations(grAcc, this.pos, v0, this.gm, this.cLight);
    for (let k = 0; k < m; k++) vel[k] = v0[k] + h * (slowAcc[k] + grAcc[k]);
    for (let it = 0; it < KICK_MAX_ITERATIONS; it++) {
      for (let k = 0; k < m; k++) mid[k] = 0.5 * (v0[k] + vel[k]);
      grAccelerations(grAcc, this.pos, mid, this.gm, this.cLight);
      let diff = 0, size = 0;
      for (let k = 0; k < m; k++) {
        const next = v0[k] + h * (slowAcc[k] + grAcc[k]);
        diff = Math.max(diff, Math.abs(next - vel[k]));
        size = Math.max(size, Math.abs(next));
        vel[k] = next;
      }
      if (diff <= 4e-16 * size) return;
    }
    throw new Error("implicit GR kick did not converge");
  }

  /** Drift everything for h; integrate each group's internal forces with substeps. */
  private flow(h: number, subs: number[]): void {
    const { pos, vel, fastAcc } = this;
    for (const i of this.free) {
      pos[3 * i] += h * vel[3 * i];
      pos[3 * i + 1] += h * vel[3 * i + 1];
      pos[3 * i + 2] += h * vel[3 * i + 2];
    }
    for (let gi = 0; gi < this.groups.length; gi++) {
      const g = this.groups[gi];
      const mem = this.memberIdx[gi];
      const nm = mem.length;
      const nsub = subs[gi];
      const hs = h / nsub;
      this.computeFast(g, mem);
      for (let s = 0; s < nsub; s++) {
        for (let wi = 0; wi < 3; wi++) {
          const hw = YOSHIDA4[wi] * hs;
          const half = 0.5 * hw;
          for (let a = 0; a < nm; a++) {
            const k = 3 * mem[a];
            vel[k] += half * fastAcc[k];
            vel[k + 1] += half * fastAcc[k + 1];
            vel[k + 2] += half * fastAcc[k + 2];
            pos[k] += hw * vel[k];
            pos[k + 1] += hw * vel[k + 1];
            pos[k + 2] += hw * vel[k + 2];
          }
          this.computeFast(g, mem);
          for (let a = 0; a < nm; a++) {
            const k = 3 * mem[a];
            vel[k] += half * fastAcc[k];
            vel[k + 1] += half * fastAcc[k + 1];
            vel[k + 2] += half * fastAcc[k + 2];
          }
        }
      }
    }
  }

  /** Newtonian forces between all pairs that are *not* in the same group. */
  private computeSlow(): void {
    const { pos, gm, n, groupOf } = this;
    const out = this.slowAcc;
    out.fill(0);
    for (let i = 0; i < n; i++) {
      const xi = pos[3 * i], yi = pos[3 * i + 1], zi = pos[3 * i + 2];
      const gi = groupOf[i];
      for (let j = i + 1; j < n; j++) {
        if (gi >= 0 && groupOf[j] === gi) continue;
        pairForce(out, i, j, pos[3 * j] - xi, pos[3 * j + 1] - yi, pos[3 * j + 2] - zi, gm);
      }
    }
  }

  /** Forces inside one group: Newtonian pairs plus the planet's J2 on its moons. */
  private computeFast(g: MoonGroup, mem: Int32Array): void {
    const { pos, gm } = this;
    const out = this.fastAcc;
    for (let a = 0; a < mem.length; a++) {
      const k = 3 * mem[a];
      out[k] = out[k + 1] = out[k + 2] = 0;
    }
    for (let a = 0; a < mem.length; a++) {
      const i = mem[a];
      for (let b = a + 1; b < mem.length; b++) {
        const j = mem[b];
        pairForce(out, i, j, pos[3 * j] - pos[3 * i], pos[3 * j + 1] - pos[3 * i + 1],
          pos[3 * j + 2] - pos[3 * i + 2], gm);
      }
    }
    if (this.useJ2 && g.j2) addJ2(out, pos, gm, g, mem);
  }

  /** Total energy including the J2 potential and the 1PN term (GM-weighted units). */
  energy(): number {
    const { pos, vel, gm, n } = this;
    let e = 0;
    for (let i = 0; i < n; i++) {
      const vx = vel[3 * i], vy = vel[3 * i + 1], vz = vel[3 * i + 2];
      e += 0.5 * gm[i] * (vx * vx + vy * vy + vz * vz);
      for (let j = i + 1; j < n; j++) {
        const dx = pos[3 * j] - pos[3 * i], dy = pos[3 * j + 1] - pos[3 * i + 1];
        const dz = pos[3 * j + 2] - pos[3 * i + 2];
        e -= (gm[i] * gm[j]) / Math.sqrt(dx * dx + dy * dy + dz * dz);
      }
    }
    if (this.useJ2) {
      for (const g of this.groups) {
        if (!g.j2) continue;
        const h = g.host;
        const [kx, ky, kz] = g.pole;
        for (const s of g.members) {
          if (s === h) continue;
          const rx = pos[3 * s] - pos[3 * h], ry = pos[3 * s + 1] - pos[3 * h + 1];
          const rz = pos[3 * s + 2] - pos[3 * h + 2];
          const r = Math.hypot(rx, ry, rz);
          const sinLat = (rx * kx + ry * ky + rz * kz) / r;
          const p2 = 0.5 * (3 * sinLat * sinLat - 1);
          e += ((gm[s] * gm[h]) / r) * g.j2 * (g.radius / r) ** 2 * p2;
        }
      }
    }
    if (this.cLight) e += grEnergy(pos, vel, gm, this.cLight);
    return e;
  }

  relativePosition(i: number, origin: number, out: Float64Array | number[] = [0, 0, 0]) {
    for (let k = 0; k < 3; k++) out[k] = this.pos[3 * i + k] - this.pos[3 * origin + k];
    return out;
  }

  relativeVelocity(i: number, origin: number, out: Float64Array | number[] = [0, 0, 0]) {
    for (let k = 0; k < 3; k++) out[k] = this.vel[3 * i + k] - this.vel[3 * origin + k];
    return out;
  }
}

/** Newtonian pull between bodies i and j with separation (dx, dy, dz) = x_j - x_i. */
function pairForce(
  out: Float64Array, i: number, j: number, dx: number, dy: number, dz: number, gm: Float64Array,
): void {
  const r2 = dx * dx + dy * dy + dz * dz;
  const invR3 = 1 / (r2 * Math.sqrt(r2));
  const fi = gm[j] * invR3;
  const fj = gm[i] * invR3;
  out[3 * i] += fi * dx;
  out[3 * i + 1] += fi * dy;
  out[3 * i + 2] += fi * dz;
  out[3 * j] -= fj * dx;
  out[3 * j + 1] -= fj * dy;
  out[3 * j + 2] -= fj * dz;
}

/** J2 acceleration of the group's host on its moons, plus the reaction on the host. */
function addJ2(
  out: Float64Array, pos: Float64Array, gm: Float64Array, g: MoonGroup, mem: Int32Array,
): void {
  const h = g.host;
  const kx = g.pole[0], ky = g.pole[1], kz = g.pole[2];
  const c0 = -1.5 * gm[h] * g.j2 * g.radius * g.radius;
  for (let a = 0; a < mem.length; a++) {
    const s = mem[a];
    if (s === h) continue;
    const rx = pos[3 * s] - pos[3 * h], ry = pos[3 * s + 1] - pos[3 * h + 1];
    const rz = pos[3 * s + 2] - pos[3 * h + 2];
    const r2 = rx * rx + ry * ry + rz * rz;
    const r = Math.sqrt(r2);
    const z = rx * kx + ry * ky + rz * kz;
    const coef = c0 / (r2 * r2 * r);
    const radial = 1 - (5 * z * z) / r2;
    const ax = coef * (radial * rx + 2 * z * kx);
    const ay = coef * (radial * ry + 2 * z * ky);
    const az = coef * (radial * rz + 2 * z * kz);
    out[3 * s] += ax;
    out[3 * s + 1] += ay;
    out[3 * s + 2] += az;
    const ratio = gm[s] / gm[h];
    out[3 * h] -= ratio * ax;
    out[3 * h + 1] -= ratio * ay;
    out[3 * h + 2] -= ratio * az;
  }
}

const KICK_MAX_ITERATIONS = 50;

/**
 * First post-Newtonian correction from body 0 (the Sun) on every other body,
 * plus the GM-weighted reaction on the Sun (port of physics.gravity.gr_accelerations):
 *   a = GM / (c^2 r^3) * [ (4 GM / r - v^2) r + 4 (r . v) v ],  r, v relative to the Sun.
 */
function grAccelerations(
  out: Float64Array, pos: Float64Array, vel: Float64Array, gm: Float64Array, c: number,
): void {
  const mu = gm[0];
  const c2 = c * c;
  let sx = 0, sy = 0, sz = 0;
  for (let i = 1; i < gm.length; i++) {
    const k = 3 * i;
    const rx = pos[k] - pos[0], ry = pos[k + 1] - pos[1], rz = pos[k + 2] - pos[2];
    const vx = vel[k] - vel[0], vy = vel[k + 1] - vel[1], vz = vel[k + 2] - vel[2];
    const r = Math.sqrt(rx * rx + ry * ry + rz * rz);
    const v2 = vx * vx + vy * vy + vz * vz;
    const rv = rx * vx + ry * vy + rz * vz;
    const coef = mu / (c2 * r * r * r);
    const radial = coef * ((4 * mu) / r - v2);
    const along = coef * 4 * rv;
    out[k] = radial * rx + along * vx;
    out[k + 1] = radial * ry + along * vy;
    out[k + 2] = radial * rz + along * vz;
    sx += gm[i] * out[k];
    sy += gm[i] * out[k + 1];
    sz += gm[i] * out[k + 2];
  }
  out[0] = -sx / mu;
  out[1] = -sy / mu;
  out[2] = -sz / mu;
}

/** 1PN energy term that goes with grAccelerations (port of physics.gravity.gr_energy). */
function grEnergy(pos: Float64Array, vel: Float64Array, gm: Float64Array, c: number): number {
  let e = 0;
  for (let i = 1; i < gm.length; i++) {
    const k = 3 * i;
    const r = Math.hypot(pos[k] - pos[0], pos[k + 1] - pos[1], pos[k + 2] - pos[2]);
    const vx = vel[k] - vel[0], vy = vel[k + 1] - vel[1], vz = vel[k + 2] - vel[2];
    const v2 = vx * vx + vy * vy + vz * vz;
    const u = gm[0] / r;
    e += gm[i] * (0.375 * v2 * v2 + 1.5 * u * v2 + 0.5 * u * u);
  }
  return e / (c * c);
}
