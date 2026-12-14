import { readFileSync } from "node:fs";
import { describe, expect, it } from "vitest";

import { MultirateNBody, type MoonGroup } from "./multirate";

const here = new URL(".", import.meta.url);
const readJson = (rel: string) => JSON.parse(readFileSync(new URL(rel, here), "utf8"));

interface Data {
  name: string;
  cLight: number;
  integrator: { dt: number; stepsPerInnerOrbit: number };
  bodies: { name: string; gm: number }[];
  groups: MoonGroup[];
  snapshots: { r: number[][]; v: number[][] }[];
}

const SYSTEMS = (readJson("../../public/data/systems.json") as { id: string }[]).map((s) => s.id);

function load(id: string): { sim: MultirateNBody; data: Data } {
  const data: Data = readJson(`../../public/data/systems/${id}.json`);
  const sim = new MultirateNBody(
    data.bodies.map((b) => b.gm),
    data.snapshots[0].r.flat(),
    data.snapshots[0].v.flat(),
    data.groups,
    data.integrator.stepsPerInnerOrbit,
    data.cLight,
  );
  sim.toBarycentric();
  return { sim, data };
}

describe.each(SYSTEMS)("%s vs Python reference", (id) => {
  const ref = readJson(`./__fixtures__/${id}_reference.json`) as {
    dt: number;
    method: string;
    /** Allowed TS-Python difference (set by the exporter; round-off grows with distance). */
    toleranceKm: number;
    energy: number[];
    checkpoints: { t: number; pos: number[][] }[];
  };

  it("matches the Python integrator for every body", () => {
    const { sim, data } = load(id);
    let steps = 0;
    for (const cp of ref.checkpoints) {
      for (; steps < Math.round(cp.t / ref.dt); steps++) sim.step(ref.dt);
      cp.pos.forEach((expected, i) => {
        const got = sim.relativePosition(i, 0);
        const errKm = Math.hypot(got[0] - expected[0], got[1] - expected[1], got[2] - expected[2]) *
          149597870.7;
        expect(errKm, `${data.bodies[i].name} at t=${cp.t} d (${ref.method})`).toBeLessThan(ref.toleranceKm);
      });
    }
  });

  it("conserves energy like the Python run", () => {
    const { sim } = load(id);
    const e0 = sim.energy();
    expect(e0 / ref.energy[0] - 1).toBeCloseTo(0, 12);
    const last = ref.checkpoints[ref.checkpoints.length - 1].t;
    for (let k = 0; k < Math.round(last / ref.dt); k++) sim.step(ref.dt);
    // Same (bounded, step-size dependent) energy error as Python, not merely small.
    const pyDrift = ref.energy[ref.energy.length - 1] / ref.energy[0] - 1;
    const drift = sim.energy() / e0 - 1;
    expect(Math.abs(drift)).toBeLessThan(1e-8);
    expect(Math.abs(drift - pyDrift)).toBeLessThan(1e-12);
  });

  it("is time-reversible", () => {
    const { sim, data } = load(id);
    const start = Array.from(sim.pos);
    const h = data.integrator.dt;
    for (let k = 0; k < 40; k++) sim.step(h);
    for (let k = 0; k < 40; k++) sim.step(-h);
    // Round-off only (centimetres); an irreversible scheme would be off by km.
    const scale = Math.max(...start.map(Math.abs));
    sim.pos.forEach((x, k) => expect(Math.abs(x - start[k])).toBeLessThan(1e-14 * scale + 1e-11));
  });
});

describe("J2", () => {
  it("conserves momentum (planet gets the reaction)", () => {
    const group: MoonGroup = {
      host: 0, members: [0, 1, 2], j2: 0.0147, radius: 0.0005, pole: [0, 0.6, 0.8], minPeriod: 1,
    };
    const gm = [1e-3, 1e-8, 3e-8];
    const pos = [0, 0, 0, 0.003, 0.001, 0.0005, -0.002, 0.004, -0.001];
    const sim = new MultirateNBody(gm, pos, new Array(9).fill(0), [group], 50);
    const without = new MultirateNBody(gm, pos, new Array(9).fill(0), [group], 50);
    without.useJ2 = false;
    sim.step(0.001);
    without.step(0.001);
    // Momentum is conserved either way; J2 changes the moons' motion.
    for (const s of [sim, without]) {
      for (let c = 0; c < 3; c++) {
        const p = gm.reduce((acc, m, i) => acc + m * s.vel[3 * i + c], 0);
        expect(Math.abs(p)).toBeLessThan(1e-22);
      }
    }
    expect(sim.vel[3]).not.toBeCloseTo(without.vel[3], 12);
  });
});

describe("general relativity", () => {
  it("advances a Mercury-like perihelion by 6 pi GM / (c^2 a (1 - e^2)) per orbit", () => {
    // Sun (GM = 1) + massless particle at perihelion of a = 1, e = 0.3; c = 100
    // makes the shift large (2e-3 rad/orbit). Same check as tests/test_gr.py.
    const e = 0.3, c = 100;
    const rp = 1 - e, vp = Math.sqrt((1 + e) / (1 - e));
    const sim = new MultirateNBody([1, 0], [0, 0, 0, rp, 0, 0], [0, 0, 0, 0, vp, 0], [], 1, c);
    const steps = 2000, orbits = 10, dt = (2 * Math.PI) / steps;
    // Direction of the last perihelion: minimum of distance over three samples,
    // refined with a parabola through them (as in tests/test_gr.py).
    const hist: { d: number; th: number }[] = [];
    let angle = 0;
    for (let k = 0; k < steps * orbits + steps / 2; k++) {
      hist.push({ d: Math.hypot(sim.pos[3], sim.pos[4]), th: Math.atan2(sim.pos[4], sim.pos[3]) });
      if (hist.length > 3) hist.shift();
      if (hist.length === 3 && hist[1].d < hist[0].d && hist[1].d <= hist[2].d) {
        const [a, b, c2] = hist;
        const frac = (0.5 * (a.d - c2.d)) / (a.d - 2 * b.d + c2.d);
        const other = frac > 0 ? c2 : a;
        angle = b.th + Math.abs(frac) * (other.th - b.th);
      }
      sim.step(dt);
    }
    const expected = (6 * Math.PI) / (c * c * (1 - e * e));
    expect(Math.abs(angle / orbits / expected - 1)).toBeLessThan(0.01);
  });
});
