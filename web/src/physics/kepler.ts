/**
 * Osculating two-body orbit geometry, for drawing orbit ellipses.
 * Mirrors the element definitions in src/physics/kepler.py.
 */

export interface Ellipse {
  a: number;
  e: number;
  /** Unit vector toward periapsis. */
  p: [number, number, number];
  /** Unit vector 90 degrees ahead of periapsis, in the orbit plane. */
  q: [number, number, number];
  period: number;
}

const cross = (a: number[], b: number[]): [number, number, number] => [
  a[1] * b[2] - a[2] * b[1],
  a[2] * b[0] - a[0] * b[2],
  a[0] * b[1] - a[1] * b[0],
];
const norm = (a: number[]) => Math.hypot(a[0], a[1], a[2]);
const scale = (a: number[], s: number): [number, number, number] => [a[0] * s, a[1] * s, a[2] * s];

/** Osculating ellipse from relative position/velocity and mu = GM_central + GM_body. */
export function osculatingEllipse(r: ArrayLike<number>, v: ArrayLike<number>, mu: number): Ellipse {
  const rv = [r[0], r[1], r[2]];
  const vv = [v[0], v[1], v[2]];
  const rn = norm(rv);
  const h = cross(rv, vv);
  const energy = 0.5 * (vv[0] ** 2 + vv[1] ** 2 + vv[2] ** 2) - mu / rn;
  const a = -mu / (2 * energy);
  const vxh = cross(vv, h);
  const eVec = [vxh[0] / mu - rv[0] / rn, vxh[1] / mu - rv[1] / rn, vxh[2] / mu - rv[2] / rn];
  const e = norm(eVec);
  const hHat = scale(h, 1 / norm(h));
  // For a near-circular orbit the periapsis direction is arbitrary; use r.
  const p = e > 1e-10 ? scale(eVec, 1 / e) : scale(rv, 1 / rn);
  const q = cross(hHat, p);
  return { a, e, p, q, period: 2 * Math.PI * Math.sqrt(a ** 3 / mu) };
}

/** Eccentric anomaly [rad] of position ``r`` (relative to the focus) on the ellipse. */
export function eccentricAnomaly(el: Ellipse, r: ArrayLike<number>): number {
  const x = r[0] * el.p[0] + r[1] * el.p[1] + r[2] * el.p[2];
  const y = r[0] * el.q[0] + r[1] * el.q[1] + r[2] * el.q[2];
  return Math.atan2(y / Math.sqrt(1 - el.e * el.e), x + el.a * el.e);
}

/**
 * Points along an ellipse (relative to the focus), flat xyz array of length 3 * n.
 *
 * Uniform in eccentric anomaly by default. With ``around`` (an eccentric
 * anomaly, e.g. the body's own), point n/2 lies exactly there and the spacing
 * grows away from it (E = around + π u³, u uniform in [-1, 1)): the drawn
 * line runs through the body with fine detail around it, where the camera
 * usually is. A 360-point loop around Proxima's 8,700 AU orbit would
 * otherwise have 150 AU chords that miss the star by up to 0.3 AU.
 */
export function ellipsePoints<T extends Float32Array | Float64Array = Float32Array>(
  el: Ellipse, n: number, out?: T, around: number | null = null,
): T {
  const pts = out ?? (new Float32Array(3 * n) as T);
  const b = el.a * Math.sqrt(1 - el.e * el.e);
  for (let k = 0; k < n; k++) {
    const u = (2 * k) / n - 1;
    const E = around === null ? (2 * Math.PI * k) / n : around + Math.PI * u ** 3;
    const x = el.a * (Math.cos(E) - el.e);
    const y = b * Math.sin(E);
    for (let c = 0; c < 3; c++) pts[3 * k + c] = x * el.p[c] + y * el.q[c];
  }
  return pts;
}

/**
 * Points along a hyperbolic orbit (e > 1, a < 0) relative to the focus, out to
 * distance ``rMax`` on both legs: flat xyz array of length 3 * n, ordered from
 * the incoming leg through perihelion to the outgoing leg. Sampled uniformly in
 * the hyperbolic anomaly F, so points cluster near perihelion where the path bends:
 * x = |a| (e - cosh F), y = |a| sqrt(e² - 1) sinh F, r = |a| (e cosh F - 1).
 */
export function hyperbolaPoints(el: Ellipse, n: number, rMax: number, out = new Float32Array(3 * n)) {
  const A = Math.abs(el.a);
  const b = A * Math.sqrt(el.e * el.e - 1);
  const fMax = Math.acosh(Math.max(1, (rMax / A + 1) / el.e));
  for (let k = 0; k < n; k++) {
    const F = -fMax + (2 * fMax * k) / (n - 1);
    const x = A * (el.e - Math.cosh(F));
    const y = b * Math.sinh(F);
    for (let c = 0; c < 3; c++) out[3 * k + c] = x * el.p[c] + y * el.q[c];
  }
  return out;
}
