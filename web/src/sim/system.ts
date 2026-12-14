import { osculatingEllipse } from "../physics/kepler";
import { MultirateNBody, type MoonGroup } from "../physics/multirate";

export type Kind = "star" | "planet" | "moon" | "dwarf" | "asteroid" | "comet" | "interstellar";
export const KINDS: Kind[] = [
  "star", "planet", "dwarf", "moon", "asteroid", "comet", "interstellar",
];

/** Published (or, where stated, modelled) orbital data for display. */
export interface ReferenceOrbit {
  a_km: number;
  /** null: not usefully measured. */
  e: number | null;
  /** null: unknown (e.g. planets found by radial velocities). */
  i_deg: number | null;
  /** Plane the inclination is measured from. */
  i_ref: "ecliptic" | "laplace" | "equator" | "sky";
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

export interface ViewPreset {
  label: string;
  /** Camera direction from the target (scene frame); unit length not required. */
  direction: [number, number, number];
  /** Camera distance [AU]; null keeps the current zoom. */
  distance: number | null;
  /** Body to center on (name); null keeps the current target. */
  target: string | null;
}

/** One entry of web/public/data/systems.json. */
export interface SystemEntry {
  id: string;
  name: string;
  order: number;
}

/** Shape of web/public/data/systems/<id>.json (written by src/physics/web_export.py). */
export interface SystemData {
  id: string;
  name: string;
  subtitle: string;
  credits: string;
  physicalSource: string;
  frame: string;
  /** Rough size of the system [AU]: camera range and star-field distance. */
  extentAu: number;
  /** Bodies whose barycenter is the display origin. */
  origin: string[];
  /** Body followed at start (name); null = the display origin. */
  defaultFocus: string | null;
  /** Name shown for the display origin in the follow menu. */
  originLabel: string;
  /** Scene "up" direction for the camera. */
  up: [number, number, number];
  /** Whether a vertical exaggeration slider makes sense (z = out of a reference plane). */
  zExaggeration: boolean;
  /** Starting playback speed [simulated days per second]; default one month. */
  defaultSpeed?: number;
  views: ViewPreset[];
  epoch_jd_tdb: number;
  /** Speed of light [AU/day] for the general-relativity correction from body 0; 0 = off. */
  cLight: number;
  integrator: { dt: number; maxDt: number; stepsPerInnerOrbit: number };
  bodies: {
    name: string;
    kind: Kind;
    parent: string | null;
    /** The orbit is drawn around the barycenter of these bodies. */
    around: string[];
    gm: number;
    radiusKm: number;
    color: string;
    poleVector: [number, number, number] | null;
    description?: string;
    status?: string;
    notes?: string;
    /** Stars: reach of their light [AU] (0 or absent = everywhere). */
    lightRange?: number;
    reference?: ReferenceOrbit;
  }[];
  groups: MoonGroup[];
  /** Starting points (states relative to body 0); the first is the default epoch. */
  snapshots: { epoch_jd_tdb: number; epoch_iso: string; r: number[][]; v: number[][] }[];
}

export interface Body {
  index: number;
  name: string;
  kind: Kind;
  color: string;
  gm: number;
  radiusKm: number;
  /** Spin axis (unit vector, scene frame), or null if unknown. */
  poleVector: [number, number, number] | null;
  /** Indices of the bodies whose barycenter this one orbits (empty: none). */
  around: number[];
  /** Name for what it orbits: "Sun", "Jupiter", "α Cen A + α Cen B". */
  aroundName: string;
  /**
   * True for bodies with a ``parent`` (moons; planets of a star that isn't at
   * the display origin): drawn relative to their host, and spread out when
   * zoomed out (see "Spread moons" in render/scene.ts).
   */
  satellite: boolean;
  /** The single body it orbits (host planet of a moon, the Sun, ...), or -1. */
  focus: number;
  /**
   * The body plus its satellites (bodies whose parent it is): the orbit is
   * that subsystem's, e.g. the Earth-Moon barycenter's, or Proxima with its
   * planets. Using the body alone would make the drawn orbit wobble with its
   * reflex motion.
   */
  orbitMembers: number[];
  /** Two-body parameter of the orbit: GM of what it orbits + GM of the subsystem. */
  mu: number;
  /**
   * Orbit drawing: the relative ellipse is scaled by ``orbitScale`` about the
   * barycenter of ``orbitCenter``. Stars are drawn on their path around the
   * shared barycenter (scale = m_around / m_total); everything else on its
   * orbit relative to what it orbits (scale 1).
   */
  orbitCenter: number[];
  orbitScale: number;
  /** Orbital period at the epoch [days] (0 if it orbits nothing, Infinity if unbound). */
  period: number;
  description: string;
  status: string | null;
  notes: string | null;
  lightRange: number;
  reference: ReferenceOrbit | null;
}

/** Physics budget per animation frame; beyond it, accuracy and then speed are reduced. */
const FRAME_BUDGET_MS = 8;
/** Outer steps per frame before the outer step starts to grow. */
const STEPS_BEFORE_GROWING_DT = 400;
/** Inner steps per fastest inner orbit: validated accuracy first, cheaper fallbacks after. */
const QUALITY_LEVELS = [320, 160, 96, 64];

export interface AdvanceResult {
  steps: number;
  dt: number;
  /** Inner steps per orbit of the fastest member of each group (accuracy level). */
  innerSteps: number;
  /** True when even the cheapest accuracy level could not keep up. */
  limited: boolean;
}

export class SystemSim {
  readonly bodies: Body[];
  /** Epoch of the snapshot the current run started from (TDB). */
  epochJd: number;
  readonly baseDt: number;
  readonly maxDt: number;
  /** Indices and weights (gm fractions) of the display origin. */
  private readonly origin: { index: number[]; weight: number[] };
  sim!: MultirateNBody;
  private e0 = 0;
  private pending = 0; // simulated days owed but not yet integrated
  private quality = 0; // index into QUALITY_LEVELS
  /** Result of the most recent integration call (for the stats panel). */
  lastResult: AdvanceResult = { steps: 0, dt: 0, innerSteps: 0, limited: false };

  constructor(readonly data: SystemData) {
    this.epochJd = data.epoch_jd_tdb;
    this.baseDt = data.integrator.dt;
    this.maxDt = data.integrator.maxDt;
    const index = new Map(data.bodies.map((b, i) => [b.name, i]));
    const lookup = (name: string) => {
      const i = index.get(name);
      if (i === undefined) throw new Error(`unknown body ${name}`);
      return i;
    };
    this.origin = weights(data.origin.map(lookup), data.bodies.map((b) => b.gm));

    const { r: r0, v: v0 } = data.snapshots[0];
    this.bodies = data.bodies.map((b, i) => {
      const around = b.around.map(lookup);
      const gm = data.bodies.map((x) => x.gm);
      const gmAround = around.reduce((s, k) => s + gm[k], 0);
      const members = [i, ...data.bodies.flatMap((x, k) => (x.parent === b.name ? [k] : []))];
      const mu = gmAround + members.reduce((s, k) => s + gm[k], 0);
      let period = 0;
      if (around.length) {
        const w = weights(around, gm);
        const m = weights(members, gm);
        const center = (state: number[][], ww: typeof w, k: number) =>
          ww.index.reduce((s, j, n) => s + ww.weight[n] * state[j][k], 0);
        const rel = (state: number[][]) =>
          [0, 1, 2].map((k) => center(state, m, k) - center(state, w, k));
        const el = osculatingEllipse(rel(r0), rel(v0), mu);
        period = el.e < 1 ? el.period : Infinity;
      }
      const isStar = b.kind === "star";
      return {
        index: i, name: b.name, kind: b.kind, color: b.color, gm: b.gm, radiusKm: b.radiusKm,
        poleVector: b.poleVector, around,
        aroundName: b.around.join(" + "),
        satellite: b.parent !== null,
        focus: around.length === 1 ? around[0] : -1,
        orbitMembers: members,
        mu,
        orbitCenter: isStar && around.length ? [...around, ...members] : around,
        orbitScale: isStar && around.length ? gmAround / mu : 1,
        period,
        description: b.description ?? "",
        status: b.status ?? null,
        notes: b.notes ?? null,
        lightRange: b.lightRange ?? 0,
        reference: b.reference ?? null,
      };
    });
    this.reset();
  }

  /** Restart from a snapshot (default: the first). */
  reset(snapshot = 0): void {
    const { bodies, groups, integrator, snapshots } = this.data;
    const snap = snapshots[snapshot];
    this.epochJd = snap.epoch_jd_tdb;
    this.sim = new MultirateNBody(
      bodies.map((b) => b.gm),
      snap.r.flat(),
      snap.v.flat(),
      groups,
      integrator.stepsPerInnerOrbit,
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
   * (even real time). When the budget runs out, inner accuracy is lowered one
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
    const dtMax = Math.min(this.maxDt, Math.max(this.baseDt, want / STEPS_BEFORE_GROWING_DT));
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
    this.lastResult = {
      steps: done, dt: Math.abs(h), innerSteps: this.sim.stepsPerMoonOrbit, limited,
    };
    return this.lastResult;
  }

  /** Position of body i relative to the display origin, written into ``out``. */
  position(i: number, out: Float64Array | number[]): Float64Array | number[] {
    const { pos } = this.sim;
    const { index, weight } = this.origin;
    for (let k = 0; k < 3; k++) {
      let o = 0;
      for (let n = 0; n < index.length; n++) o += weight[n] * pos[3 * index[n] + k];
      out[k] = pos[3 * i + k] - o;
    }
    return out;
  }

  /** Position and velocity relative to the barycenter of what the body orbits. */
  relativeState(i: number, r: Float64Array | number[], v: Float64Array | number[]): void {
    const around = this.bodies[i].around;
    const { pos, vel, gm } = this.sim;
    let total = 0;
    for (const j of around) total += gm[j];
    for (let k = 0; k < 3; k++) {
      let p = 0, w = 0;
      for (const j of around) {
        p += gm[j] * pos[3 * j + k];
        w += gm[j] * vel[3 * j + k];
      }
      r[k] = pos[3 * i + k] - (total ? p / total : 0);
      v[k] = vel[3 * i + k] - (total ? w / total : 0);
    }
  }

  /** State of the body's subsystem (see Body.orbitMembers) relative to what it orbits. */
  orbitState(i: number, r: Float64Array | number[], v: Float64Array | number[]): void {
    const { around, orbitMembers } = this.bodies[i];
    const { pos, vel, gm } = this.sim;
    const mean = (set: number[], arr: Float64Array, k: number) => {
      let total = 0, s = 0;
      for (const j of set) {
        total += gm[j];
        s += gm[j] * arr[3 * j + k];
      }
      return total > 0 ? s / total : arr[3 * set[0] + k];
    };
    for (let k = 0; k < 3; k++) {
      r[k] = mean(orbitMembers, pos, k) - (around.length ? mean(around, pos, k) : 0);
      v[k] = mean(orbitMembers, vel, k) - (around.length ? mean(around, vel, k) : 0);
    }
  }

  energyDrift(): number {
    return Math.abs(this.sim.energy() / this.e0 - 1);
  }
}

/** Bodies ``index`` with GM-proportional weights (equal weights if all are massless). */
function weights(index: number[], gm: number[]): { index: number[]; weight: number[] } {
  const total = index.reduce((s, i) => s + gm[i], 0);
  const weight = index.map((i) => (total > 0 ? gm[i] / total : 1 / index.length));
  return { index, weight };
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
