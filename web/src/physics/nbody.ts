/**
 * Newtonian N-body gravity with a 4th-order symplectic (Yoshida) integrator.
 *
 * TypeScript port of src/physics/gravity.py + src/physics/integrators.py,
 * checked against the Python implementation in nbody.test.ts.
 *
 * Units are whatever the caller uses consistently; "masses" are GM values,
 * so G = 1. For the solar system: AU, days, AU^3/day^2.
 * State is stored flat: pos[3*i + k], vel[3*i + k].
 */

// Yoshida (1990) 4th-order coefficients: three leapfrog substeps.
const CBRT2 = Math.cbrt(2);
const W1 = 1 / (2 - CBRT2);
const W0 = -CBRT2 * W1;
export const YOSHIDA4 = [W1, W0, W1] as const;
export const LEAPFROG = [1] as const;

/** Pairwise Newtonian accelerations: out_i = sum_j gm_j (x_j - x_i) / |x_j - x_i|^3. */
export function accelerations(
  pos: Float64Array,
  gm: Float64Array,
  out: Float64Array,
  softening = 0,
): void {
  const n = gm.length;
  const eps2 = softening * softening;
  out.fill(0);
  for (let i = 0; i < n; i++) {
    const xi = pos[3 * i], yi = pos[3 * i + 1], zi = pos[3 * i + 2];
    for (let j = i + 1; j < n; j++) {
      const dx = pos[3 * j] - xi;
      const dy = pos[3 * j + 1] - yi;
      const dz = pos[3 * j + 2] - zi;
      const r2 = dx * dx + dy * dy + dz * dz + eps2;
      const invR3 = 1 / (r2 * Math.sqrt(r2));
      const fi = gm[j] * invR3; // pull on i toward j
      const fj = gm[i] * invR3; // pull on j toward i
      out[3 * i] += fi * dx;
      out[3 * i + 1] += fi * dy;
      out[3 * i + 2] += fi * dz;
      out[3 * j] -= fj * dx;
      out[3 * j + 1] -= fj * dy;
      out[3 * j + 2] -= fj * dz;
    }
  }
}

export class NBody {
  readonly n: number;
  readonly gm: Float64Array;
  readonly pos: Float64Array;
  readonly vel: Float64Array;
  /** Simulation time since the start. */
  t = 0;
  private readonly acc: Float64Array;
  private readonly substeps: readonly number[];

  constructor(
    gm: ArrayLike<number>,
    pos: ArrayLike<number>,
    vel: ArrayLike<number>,
    substeps: readonly number[] = YOSHIDA4,
  ) {
    this.n = gm.length;
    if (pos.length !== 3 * this.n || vel.length !== 3 * this.n) {
      throw new Error("pos and vel must have length 3 * n");
    }
    this.gm = Float64Array.from(gm);
    this.pos = Float64Array.from(pos);
    this.vel = Float64Array.from(vel);
    this.acc = new Float64Array(3 * this.n);
    this.substeps = substeps;
    accelerations(this.pos, this.gm, this.acc);
  }

  /** Advance by dt (negative dt runs time backwards; the method is time-reversible). */
  step(dt: number): void {
    const { pos, vel, acc, gm } = this;
    const m = pos.length;
    for (const w of this.substeps) {
      const h = w * dt;
      const half = 0.5 * h;
      for (let k = 0; k < m; k++) {
        vel[k] += half * acc[k];
        pos[k] += h * vel[k];
      }
      accelerations(pos, gm, acc);
      for (let k = 0; k < m; k++) vel[k] += half * acc[k];
    }
    this.t += dt;
  }

  /** Total energy (kinetic + potential), in GM-weighted units. */
  energy(): number {
    const { pos, vel, gm, n } = this;
    let kinetic = 0;
    let potential = 0;
    for (let i = 0; i < n; i++) {
      const vx = vel[3 * i], vy = vel[3 * i + 1], vz = vel[3 * i + 2];
      kinetic += 0.5 * gm[i] * (vx * vx + vy * vy + vz * vz);
      for (let j = i + 1; j < n; j++) {
        const dx = pos[3 * j] - pos[3 * i];
        const dy = pos[3 * j + 1] - pos[3 * i + 1];
        const dz = pos[3 * j + 2] - pos[3 * i + 2];
        potential -= (gm[i] * gm[j]) / Math.sqrt(dx * dx + dy * dy + dz * dz);
      }
    }
    return kinetic + potential;
  }

  /** Shift positions and velocities so the center of mass is at rest at the origin. */
  toBarycentric(): void {
    const total = this.gm.reduce((a, b) => a + b, 0);
    for (let k = 0; k < 3; k++) {
      let p = 0;
      let v = 0;
      for (let i = 0; i < this.n; i++) {
        p += this.gm[i] * this.pos[3 * i + k];
        v += this.gm[i] * this.vel[3 * i + k];
      }
      for (let i = 0; i < this.n; i++) {
        this.pos[3 * i + k] -= p / total;
        this.vel[3 * i + k] -= v / total;
      }
    }
    accelerations(this.pos, this.gm, this.acc);
  }

  /** Position of body i relative to body `origin` (e.g. heliocentric with origin = 0). */
  relativePosition(i: number, origin: number, out: Float64Array | number[] = [0, 0, 0]) {
    for (let k = 0; k < 3; k++) out[k] = this.pos[3 * i + k] - this.pos[3 * origin + k];
    return out;
  }

  relativeVelocity(i: number, origin: number, out: Float64Array | number[] = [0, 0, 0]) {
    for (let k = 0; k < 3; k++) out[k] = this.vel[3 * i + k] - this.vel[3 * origin + k];
    return out;
  }
}
