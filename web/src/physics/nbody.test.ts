import { describe, expect, it } from "vitest";

import { LEAPFROG, NBody, YOSHIDA4, accelerations } from "./nbody";
import { ellipsePoints, hyperbolaPoints, osculatingEllipse } from "./kepler";

describe("accelerations", () => {
  it("matches Newton for two bodies", () => {
    const out = new Float64Array(6);
    accelerations(new Float64Array([0, 0, 0, 2, 0, 0]), new Float64Array([3, 5]), out);
    expect(Array.from(out)).toEqual([5 / 4, 0, 0, -3 / 4, 0, 0]);
  });

  it("conserves momentum (sum of m*a is zero)", () => {
    const n = 20;
    const gm = Float64Array.from({ length: n }, (_, i) => 1 + (i % 3));
    const pos = Float64Array.from({ length: 3 * n }, (_, k) => Math.sin(k * 12.9898) * 10);
    const acc = new Float64Array(3 * n);
    accelerations(pos, gm, acc);
    for (let c = 0; c < 3; c++) {
      let total = 0;
      for (let i = 0; i < n; i++) total += gm[i] * acc[3 * i + c];
      expect(Math.abs(total)).toBeLessThan(1e-12);
    }
  });
});

describe("integrator", () => {
  // Circular two-body orbit: m1 = m2 = 0.5, separation 1, period 2*pi.
  const circular = (substeps: readonly number[]) =>
    new NBody([0.5, 0.5], [-0.5, 0, 0, 0.5, 0, 0], [0, -0.5, 0, 0, 0.5, 0], substeps);

  it.each([
    ["leapfrog", LEAPFROG, 2],
    ["yoshida4", YOSHIDA4, 4],
  ] as const)("%s converges at the expected order", (_, substeps, order) => {
    const error = (nSteps: number) => {
      const sim = circular(substeps);
      for (let k = 0; k < nSteps; k++) sim.step((2 * Math.PI) / nSteps);
      return Math.hypot(sim.pos[3] - 0.5, sim.pos[4], sim.pos[5]);
    };
    expect(Math.log2(error(200) / error(400))).toBeCloseTo(order, 0);
  });

  it("is time-reversible", () => {
    const sim = circular(YOSHIDA4);
    const start = Array.from(sim.pos);
    for (let k = 0; k < 2000; k++) sim.step(0.05);
    for (let k = 0; k < 2000; k++) sim.step(-0.05);
    sim.pos.forEach((x, k) => expect(x).toBeCloseTo(start[k], 10));
  });
});

describe("osculating ellipse", () => {
  it("recovers a known eccentric orbit", () => {
    // Periapsis at r = a(1 - e) on +x with speed sqrt(mu (1 + e) / (a (1 - e))).
    const mu = 1, a = 2, e = 0.3;
    const el = osculatingEllipse([a * (1 - e), 0, 0], [0, Math.sqrt((mu * (1 + e)) / (a * (1 - e))), 0], mu);
    expect(el.a).toBeCloseTo(a, 12);
    expect(el.e).toBeCloseTo(e, 12);
    expect(el.period).toBeCloseTo(2 * Math.PI * Math.sqrt(8), 10);
    const pts = ellipsePoints(el, 4);
    expect(pts[0]).toBeCloseTo(a * (1 - e), 5); // E = 0 is periapsis
  });
});

describe("hyperbolic orbit", () => {
  it("recovers a known hyperbola and samples it out to rMax", () => {
    // Perihelion q on +x with speed sqrt(mu (1 + e) / q); a = q / (1 - e) < 0.
    const mu = 1, q = 0.5, e = 3;
    const el = osculatingEllipse([q, 0, 0], [0, Math.sqrt((mu * (1 + e)) / q), 0], mu);
    expect(el.e).toBeCloseTo(e, 12);
    expect(el.a).toBeCloseTo(q / (1 - e), 12);
    const n = 41, rMax = 50;
    const pts = hyperbolaPoints(el, n, rMax);
    const p = q * (1 + e); // semi-latus rectum: r = p / (1 + e cos nu)
    for (let k = 0; k < n; k++) {
      const [x, y, z] = [pts[3 * k], pts[3 * k + 1], pts[3 * k + 2]];
      const r = Math.hypot(x, y, z);
      expect(r * (1 + e * (x / r))).toBeCloseTo(p, 4);
    }
    const r = (k: number) => Math.hypot(pts[3 * k], pts[3 * k + 1], pts[3 * k + 2]);
    expect(r(0)).toBeCloseTo(rMax, 3);
    expect(r(n - 1)).toBeCloseTo(rMax, 3);
    expect(r((n - 1) / 2)).toBeCloseTo(q, 6); // middle point is perihelion
    expect(pts[1]).toBeLessThan(0); // incoming leg first (y < 0 before perihelion)
  });
});
