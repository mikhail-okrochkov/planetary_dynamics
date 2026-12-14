import { readFileSync } from "node:fs";
import { describe, expect, it } from "vitest";

import { eccentricAnomaly, ellipsePoints, osculatingEllipse } from "../physics/kepler";
import { SystemSim, type SystemData } from "./system";

const here = new URL(".", import.meta.url);
const readJson = (rel: string) => JSON.parse(readFileSync(new URL(rel, here), "utf8"));
const SYSTEMS = (readJson("../../public/data/systems.json") as { id: string }[]).map((s) => s.id);
const load = (id: string) => new SystemSim(readJson(`../../public/data/systems/${id}.json`) as SystemData);

describe.each(SYSTEMS)("%s viewer model", (id) => {
  it("puts the display origin at the barycenter of the origin bodies", () => {
    const model = load(id);
    const origin = model.data.origin.map((n) => model.bodies.findIndex((b) => b.name === n));
    const total = origin.reduce((s, i) => s + model.bodies[i].gm, 0);
    const c = [0, 0, 0];
    for (const i of origin) {
      const p = model.position(i, [0, 0, 0]);
      for (let k = 0; k < 3; k++) c[k] += (model.bodies[i].gm / total) * p[k];
    }
    expect(Math.hypot(...c)).toBeLessThan(1e-9);
  });

  it("gives every bound body an orbital period close to the published one", () => {
    // Osculating periods at the epoch wobble around the published mean values.
    for (const b of load(id).bodies) {
      const ref = b.reference?.period_d;
      if (!ref || !Number.isFinite(b.period)) continue;
      // Very distant Sun-orbiting objects (Sedna, P ~ 11,000 yr): their heliocentric
      // osculating period swings by >10% with the Sun's own wobble about the barycenter.
      if (b.aroundName === "Sun" && ref > 300 * 365.25) continue;
      expect(Math.abs(b.period / ref - 1), b.name).toBeLessThan(0.05);
    }
  });

  it("follows the same motion from either snapshot (integrated in Python)", () => {
    const model = load(id);
    if (model.data.snapshots.length < 2) return;
    const s0 = model.data.snapshots[0], s1 = model.data.snapshots[1];
    expect(s1.epoch_jd_tdb).toBeGreaterThan(s0.epoch_jd_tdb);
    model.reset(1);
    expect(model.jd).toBeCloseTo(s1.epoch_jd_tdb, 6);
  });
});

describe("alpha_centauri", () => {
  const model = load("alpha_centauri");
  const byName = (n: string) => model.bodies.find((b) => b.name === n)!;

  it("draws A and B on their paths around the shared barycenter", () => {
    const a = byName("α Cen A"), b = byName("α Cen B");
    expect(a.orbitCenter.sort()).toEqual([0, 1]);
    expect(a.orbitScale).toBeCloseTo(b.gm / (a.gm + b.gm), 12);
    expect(a.orbitScale + b.orbitScale).toBeCloseTo(1, 12);
    expect(a.period / 365.25).toBeCloseTo(79.76, 1);
  });

  it("puts Proxima on a bound ~560,000-year orbit around A+B", () => {
    const p = byName("Proxima Centauri");
    expect(p.around).toEqual([0, 1]);
    expect(p.aroundName).toBe("α Cen A + α Cen B");
    expect(p.period / 365.25 / 1e3).toBeGreaterThan(500);
    expect(p.period / 365.25 / 1e3).toBeLessThan(650);
  });

  it("keeps Proxima's planets on their radial-velocity periods while running", () => {
    model.reset();
    const b = byName("Proxima b");
    const r = [0, 0, 0], v = [0, 0, 0];
    model.relativeState(b.index, r, v);
    const start = Math.atan2(r[2], r[0]);
    const period = b.reference!.period_d!;
    for (let k = 0; k < 20; k++) model.sim.step(period / 20);
    model.relativeState(b.index, r, v);
    const turned = Math.atan2(r[2], r[0]) - start;
    // One full orbit later it is back where it started (to within 0.1 degree).
    expect(Math.abs(Math.atan2(Math.sin(turned), Math.cos(turned)))).toBeLessThan(0.1 * Math.PI / 180);
  });

  it("draws Proxima's orbit steadily: the planets' pull doesn't wobble it", () => {
    // The orbit is the Proxima system's (star + planets). From the star alone,
    // its ~1 m/s reflex motion turned the 8,700 AU ellipse by ~95 AU between redraws.
    model.reset();
    const p = byName("Proxima Centauri");
    expect(p.orbitMembers.map((i) => model.bodies[i].name)).toEqual(
      ["Proxima Centauri", "Proxima b", "Proxima d"]);
    const r = [0, 0, 0], v = [0, 0, 0];
    const periapsis = () => {
      model.orbitState(p.index, r, v);
      const el = osculatingEllipse(r, v, p.mu);
      return el.p.map((x) => x * el.a * (1 - el.e));
    };
    const first = periapsis();
    for (let k = 0; k < 40; k++) {
      model.sim.step(0.7); // samples every phase of the 5- and 11-day planets
      const now = periapsis();
      expect(Math.hypot(...now.map((x, c) => x - first[c]))).toBeLessThan(0.01); // AU
    }
  });

  it("samples the orbit line through the body itself", () => {
    const p = byName("Proxima Centauri");
    const r = [0, 0, 0], v = [0, 0, 0];
    model.orbitState(p.index, r, v);
    const el = osculatingEllipse(r, v, p.mu);
    const pts = ellipsePoints(el, 360, new Float64Array(3 * 360), eccentricAnomaly(el, r));
    const k = 180; // the middle vertex sits on the body
    expect(Math.hypot(pts[3 * k] - r[0], pts[3 * k + 1] - r[1], pts[3 * k + 2] - r[2]))
      .toBeLessThan(1e-9);
  });
});
