import { osculatingEllipse } from "../physics/kepler";
import { MultirateNBody, type MoonGroup } from "../physics/multirate";

export type Kind = "star" | "planet" | "moon" | "dwarf" | "asteroid" | "comet" | "interstellar";
export const KINDS: Kind[] = [
  "star", "planet", "dwarf", "moon", "asteroid", "comet", "interstellar",
];

/** Published orbital data for display (see simulations/solar_system/reference_data.py). */
export interface ReferenceOrbit {
  a_km: number;
  e: number;
  i_deg: number;
  /** Plane the inclination is measured from. */
  i_ref: "ecliptic" | "laplace" | "equator";
  /** Orbital period [days]; null for unbound (hyperbolic) orbits. */
  period_d: number | null;
  /** Hyperbolic orbits only: perihelion distance, excess speed, time of perihelion. */
  q_km?: number;
  v_inf_kms?: number;
  perihelion_jd_tdb?: number;
  /** Axial tilt to the orbit (planets only). */
  obliquity_deg?: number;
  epoch: string;
  source: string;
}

/** Shape of web/public/data/solar_system.json (written by export_web.py). */
export interface SolarData {
  epoch_jd_tdb: number;
  /** Speed of light [AU/day], for the general-relativity correction. */
  cLight: number;
  integrator: { dt: number; stepsPerMoonOrbit: number };
  bodies: {
    name: string;
    kind: Kind;
    parent: string | null;
    gm: number;
    radiusKm: number;
    color: string;
    pole: [number, number] | null;
    r0: number[];
    v0: number[];
    reference: ReferenceOrbit | null;
  }[];
  groups: MoonGroup[];
  /** Starting points (heliocentric states); the first is the default epoch. */
  snapshots: { epoch_jd_tdb: number; epoch_iso: string; r: number[][]; v: number[][] }[];
}

export interface Body {
  index: number; // index in the simulation (0 = Sun)
  name: string;
  kind: Kind;
  color: string;
  gm: number;
  radiusKm: number;
  /** North pole RA/Dec [deg], or null if unknown. */
  pole: [number, number] | null;
  /** Body it orbits: 0 (Sun) or the host planet for moons; -1 for the Sun itself. */
  focus: number;
  /** Two-body parameter with its focus, for orbit ellipses. */
  mu: number;
  /** Orbital period at the epoch [days] (0 for the Sun, Infinity if unbound). */
  period: number;
  /** Published reference orbit for display (null for the Sun). */
  reference: ReferenceOrbit | null;
}

/** Physics budget per animation frame; beyond it, accuracy and then speed are reduced. */
const FRAME_BUDGET_MS = 8;
/** Largest outer step at high playback speeds. Kept well below the fastest moon
 * periods' scale so the slow/fast force split stays accurate. */
export const MAX_DT = 0.125;
/** Outer steps per frame before the outer step starts to grow. */
const STEPS_BEFORE_GROWING_DT = 400;
/** Inner steps per fastest-moon orbit: validated accuracy first, cheaper fallbacks after. */
const QUALITY_LEVELS = [320, 160, 96, 64];

export interface AdvanceResult {
  steps: number;
  dt: number;
  /** Inner steps per orbit of the fastest moon in each group (accuracy level). */
  moonSteps: number;
  /** True when even the cheapest accuracy level could not keep up. */
  limited: boolean;
}

export class SolarSystemSim {
  readonly bodies: Body[];
  /** Epoch of the snapshot the current run started from (TDB). */
  epochJd: number;
  readonly baseDt: number;
  sim!: MultirateNBody;
  private e0 = 0;
  private pending = 0; // simulated days owed but not yet integrated
  private quality = 0; // index into QUALITY_LEVELS
  /** Result of the most recent integration call (for the stats panel). */
  lastResult: AdvanceResult = { steps: 0, dt: 0, moonSteps: 0, limited: false };

  constructor(private readonly data: SolarData) {
    this.epochJd = data.epoch_jd_tdb;
    this.baseDt = data.integrator.dt;
    const index = new Map(data.bodies.map((b, i) => [b.name, i]));
    this.bodies = data.bodies.map((b, i) => {
      const focus = i === 0 ? -1 : b.parent ? index.get(b.parent)! : 0;
      const f = data.bodies[Math.max(focus, 0)];
      const mu = f.gm + b.gm;
      const rel = (v: number[], w: number[]) => v.map((x, k) => x - w[k]);
      const el = i === 0 ? null : osculatingEllipse(rel(b.r0, f.r0), rel(b.v0, f.v0), mu);
      const period = !el ? 0 : el.e < 1 ? el.period : Infinity;
      return {
        index: i, name: b.name, kind: b.kind, color: b.color, gm: b.gm, radiusKm: b.radiusKm,
        pole: b.pole, focus, mu, period, reference: b.reference,
      };
    });
    this.reset();
  }

  /** Restart from a JPL snapshot (default: the first, J2000). */
  reset(snapshot = 0): void {
    const { bodies, groups, integrator, snapshots } = this.data;
    const snap = snapshots[snapshot];
    this.epochJd = snap.epoch_jd_tdb;
    this.sim = new MultirateNBody(
      bodies.map((b) => b.gm),
      snap.r.flat(), // heliocentric: the Sun is at the origin
      snap.v.flat(),
      groups,
      integrator.stepsPerMoonOrbit,
      this.data.cLight,
    );
    this.sim.toBarycentric();
    this.e0 = this.sim.energy();
    this.pending = 0;
    this.quality = 0;
  }

  get t(): number {
    return this.sim.t;
  }

  get jd(): number {
    return this.epochJd + this.sim.t;
  }

  /** Index of the latest snapshot at or before ``jd`` (TDB); the first if none. */
  snapshotBefore(jd: number): number {
    let best = 0;
    this.data.snapshots.forEach((s, i) => {
      if (s.epoch_jd_tdb <= jd && s.epoch_jd_tdb >= this.data.snapshots[best].epoch_jd_tdb) {
        best = i;
      }
    });
    return best;
  }

  /**
   * Advance by ``days`` of simulated time (negative = backwards) within the
   * frame's time budget. The whole amount is integrated each frame, in equal
   * steps no larger than the base step, so motion is smooth at any speed
   * (even real time). When the budget runs out, moon accuracy is lowered one
   * level for the next frame; once at the lowest level, the remaining time is
   * dropped (playback can't go faster) and ``limited`` is reported.
   */
  advance(days: number): AdvanceResult {
    this.pending += days;
    return this.integratePending(FRAME_BUDGET_MS, true);
  }

  /**
   * Integrate toward the absolute time ``jd`` (TDB) within ``budgetMs``.
   * Unlike advance(), unfinished time is kept for the next call.
   * Returns the days still to go.
   */
  advanceTo(jd: number, budgetMs: number): number {
    this.pending = jd - this.jd;
    this.integratePending(budgetMs, false);
    return this.pending;
  }

  private integratePending(budgetMs: number, dropIfLate: boolean): AdvanceResult {
    const want = Math.abs(this.pending);
    const dtMax = Math.min(MAX_DT, Math.max(this.baseDt, want / STEPS_BEFORE_GROWING_DT));
    const steps = want > 0 ? Math.ceil(want / dtMax) : 0;
    const h = steps ? this.pending / steps : 0;
    this.sim.stepsPerMoonOrbit = QUALITY_LEVELS[this.quality];

    const t0 = performance.now();
    let done = 0;
    let outOfTime = false;
    for (; done < steps; done++) {
      if ((done & 3) === 0 && performance.now() - t0 > budgetMs) {
        outOfTime = true;
        break;
      }
      this.sim.step(h);
    }
    const elapsed = performance.now() - t0;
    this.pending = outOfTime && dropIfLate ? 0 : this.pending - done * h;

    const lowest = QUALITY_LEVELS.length - 1;
    const limited = outOfTime && this.quality === lowest;
    if (outOfTime && this.quality < lowest) this.quality++;
    else if (!outOfTime && this.quality > 0 && steps > 0 && elapsed < 0.35 * budgetMs) {
      this.quality--;
    }
    this.lastResult = { steps: done, dt: Math.abs(h), moonSteps: this.sim.stepsPerMoonOrbit, limited };
    return this.lastResult;
  }

  /** Heliocentric position of body i, written into ``out``. */
  position(i: number, out: Float64Array | number[]): Float64Array | number[] {
    return this.sim.relativePosition(i, 0, out);
  }

  /** Position and velocity relative to the body's focus (Sun or host planet). */
  relativeState(i: number, r: Float64Array | number[], v: Float64Array | number[]): void {
    const f = Math.max(this.bodies[i].focus, 0);
    this.sim.relativePosition(i, f, r);
    this.sim.relativeVelocity(i, f, v);
  }

  energyDrift(): number {
    return Math.abs(this.sim.energy() / this.e0 - 1);
  }
}

/** TDB − UTC [days]: 32.184 s (TT − TAI) + 37 leap seconds (since 2017). */
const TDB_MINUS_UTC = 69.184 / 86400;

/** Current time as a Julian date in TDB. */
export function nowJdTdb(): number {
  return Date.now() / 86400000 + 2440587.5 + TDB_MINUS_UTC;
}

/**
 * Julian date (TDB) to UTC date and time strings. Uses today's TDB − UTC
 * offset; for dates before 2017 the clock is off by a few seconds.
 */
export function formatUtc(jdTdb: number): { date: string; time: string } {
  const d = new Date((jdTdb - TDB_MINUS_UTC - 2440587.5) * 86400000);
  const months = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
  const pad = (n: number) => String(n).padStart(2, "0");
  return {
    date: `${d.getUTCFullYear()} ${months[d.getUTCMonth()]} ${pad(d.getUTCDate())}`,
    time: `${pad(d.getUTCHours())}:${pad(d.getUTCMinutes())}:${pad(d.getUTCSeconds())} UTC`,
  };
}
