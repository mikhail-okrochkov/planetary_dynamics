import { formatUtc, type Body, type Kind, type SystemSim } from "../sim/system";

/**
 * Info card for a selected body: description and notes, physical data (from
 * the masses and radii in the data file) and published reference orbital
 * elements (static). Only the "Now" section (current distance and speed)
 * comes from the live simulation.
 */

const KM_PER_AU = 149597870.7;
const SECONDS_PER_DAY = 86400;
const G_SI = 6.6743e-11; // m^3 kg^-1 s^-2 (CODATA 2018)
const EARTH_MASS_KG = 5.9722e24;
const SUN_MASS_KG = 1.98841e30;
const SUN_RADIUS_KM = 695700;
const AU_PER_LIGHT_YEAR = 63241.077;

const KIND_LABEL: Record<Kind, string> = {
  star: "Star", planet: "Planet", moon: "Moon", dwarf: "Dwarf planet", asteroid: "Asteroid",
  comet: "Comet", interstellar: "Interstellar object",
};

// ------------------------------------------------------------------ format

const fmt = (x: number, digits = 3) =>
  x.toLocaleString("en-US", { maximumSignificantDigits: digits });

function sci(x: number, digits = 3): string {
  if (x === 0) return "0";
  const exp = Math.floor(Math.log10(Math.abs(x)));
  if (exp >= -2 && exp < 5) return fmt(x, digits);
  const mant = x / 10 ** exp;
  const sup = String(exp).replace(/-/g, "⁻").replace(/\d/g, (d) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[Number(d)]);
  return `${mant.toFixed(digits - 1)} × 10${sup}`;
}

/** Distances: km for moons and small values, AU plus million km or light-years otherwise. */
function distance(au: number, kind: Kind): string {
  const km = au * KM_PER_AU;
  if (kind === "moon" || km < 2e6) return `${fmt(km, 4)} km`;
  if (au > 2000) {
    return `${fmt(au, 4)} AU <span class="dim">(${fmt(au / AU_PER_LIGHT_YEAR, 3)} light-years)</span>`;
  }
  return `${fmt(au, 4)} AU <span class="dim">(${fmt(km / 1e6, 4)} million km)</span>`;
}

function duration(days: number): string {
  if (days < 2) return `${fmt(days * 24, 3)} hours`;
  if (days < 400) return `${fmt(days, 4)} days`;
  return `${fmt(days / 365.25, 4)} years`;
}

// ------------------------------------------------------------------- panel

export class InfoPanel {
  private readonly root: HTMLElement;
  private readonly body: HTMLElement;
  private selected: Body | null = null;

  constructor(
    private readonly model: SystemSim,
    /** Where the masses and radii come from (shown under the card). */
    private readonly physicalSource: string,
    private readonly callbacks: { onFollow: (index: number) => void; onClose: () => void },
  ) {
    this.root = document.getElementById("info")!;
    this.body = this.root.querySelector(".info-body")!;
    this.root.querySelector<HTMLButtonElement>(".info-close")!.onclick = () => this.close();
  }

  get index(): number | null {
    return this.selected?.index ?? null;
  }

  show(index: number): void {
    this.selected = this.model.bodies[index];
    this.root.hidden = false;
    this.render();
  }

  close(): void {
    this.selected = null;
    this.root.hidden = true;
    this.callbacks.onClose();
  }

  /** Build the card for the selected body. */
  render(): void {
    const b = this.selected;
    if (!b) return;
    const bodies = this.model.bodies;
    const parent = b.kind === "moon" ? bodies[b.focus] : null;
    // What it orbits, in a sentence: "the Sun", "Jupiter", "α Cen A and α Cen B".
    const names = b.around.map((i) => bodies[i].name);
    const aroundText = names.length === 1 && names[0] === "Sun" ? "the Sun" : names.join(" and ");
    const fromText = names.length > 1 ? `the barycenter of ${aroundText}` : aroundText;
    const solar = aroundText === "the Sun";

    const gmKm3s2 = (b.gm * KM_PER_AU ** 3) / SECONDS_PER_DAY ** 2;
    const massKg = (gmKm3s2 * 1e9) / G_SI;
    const rM = b.radiusKm * 1e3;
    const hasMass = b.gm > 0;

    const star = b.kind === "star";
    const approx = b.kind === "comet" || b.kind === "interstellar" || b.radiusKm < 1;
    const physical: [string, string][] = [[
      "Mean radius",
      `${b.radiusKm < 1 ? `${fmt(b.radiusKm * 1000, 3)} m` : `${fmt(b.radiusKm, 4)} km`}` +
        (star ? ` <span class="dim">(${fmt(b.radiusKm / SUN_RADIUS_KM, 3)} Suns)</span>` : "") +
        (approx ? ' <span class="dim">(approx.)</span>' : ""),
    ]];
    if (hasMass) {
      const earths = massKg / EARTH_MASS_KG;
      const relative = star ? `${fmt(massKg / SUN_MASS_KG, 4)} Suns`
        : earths > 1e-6 ? `${sci(earths)} Earths` : "";
      physical.push(["Mass", `${sci(massKg)} kg` +
        (relative ? ` <span class="dim">(${relative})</span>` : "")]);
      if (b.radiusKm > 1) {
        const density = massKg / ((4 / 3) * Math.PI * rM ** 3) / 1000;
        const gravity = (gmKm3s2 * 1e9) / rM ** 2;
        const escape = Math.sqrt((2 * gmKm3s2 * 1e9) / rM) / 1000;
        physical.push(
          ["Density", `${fmt(density, 3)} g/cm³`],
          ["Surface gravity", `${fmt(gravity, 3)} m/s² <span class="dim">(${fmt(gravity / 9.80665, 3)} g)</span>`],
          ["Escape velocity", `${fmt(escape, 3)} km/s`],
        );
      }
    } else {
      physical.push(["Mass", `<span class="dim">no measurement; massless in the simulation</span>`]);
    }

    // Published reference values (not the simulation's live state, which
    // wobbles as the bodies perturb each other).
    const ref = b.reference;
    const rows: [string, string][] = [];
    const hyperbolic = ref !== null && ref.period_d === null;
    if (ref && hyperbolic) {
      const au = (km: number) => distance(km / KM_PER_AU, b.kind);
      // Hyperbolic orbits come from the small-body database, which always gives e and i.
      const e = ref.e!, inc = ref.i_deg!;
      const retro = inc > 90 ? ' <span class="dim">(retrograde)</span>' : "";
      rows.push(
        ["Orbit", 'Hyperbolic <span class="dim">(unbound: passes through once)</span>'],
        ["Perihelion", au(ref.q_km!)],
        ["Perihelion date", formatUtc(ref.perihelion_jd_tdb!).date],
        ["Eccentricity", fmt(e, 4)],
        ["Inclination to the ecliptic", `${fmt(inc, 3)}°${retro}`],
        ["Speed far from the Sun", `${fmt(ref.v_inf_kms!, 3)} km/s <span class="dim">(hyperbolic excess)</span>`],
      );
    } else if (ref) {
      const kind = b.kind;
      const au = (km: number) => distance(km / KM_PER_AU, kind);
      const plane = {
        ecliptic: "the ecliptic",
        equator: `${parent?.name ?? "planet"}'s equator`,
        laplace: "its Laplace plane",
        sky: "the plane of the sky",
      }[ref.i_ref];
      const peri = solar ? "Perihelion" : "Closest approach";
      const apo = solar ? "Aphelion" : "Farthest point";
      const inc = ref.i_deg === null ? '<span class="dim">unknown</span>'
        : `${fmt(ref.i_deg, 3)}°${ref.i_deg > 90 ? ' <span class="dim">(retrograde)</span>' : ""}`;
      rows.push(
        ["Semi-major axis", au(ref.a_km)],
        ["Eccentricity", ref.e === null ? '≈ 0 <span class="dim">(not well measured)</span>'
          : ref.e === 0 ? "< 0.0005" : fmt(ref.e, 3)],
        [`Inclination to ${plane}`, inc],
      );
      if (ref.e !== null) {
        rows.push([peri, au(ref.a_km * (1 - ref.e))], [apo, au(ref.a_km * (1 + ref.e))]);
      }
      rows.push(["Orbital period", duration(ref.period_d!)]);
      if (ref.obliquity_deg !== undefined) {
        physical.push(["Axial tilt", `${fmt(ref.obliquity_deg, 4)}°`]);
      }
    }

    const table = (title: string, items: [string, string][], note = "") => items.length
      ? `<h3>${title}${note ? ` <span class="dim">${note}</span>` : ""}</h3><dl>${items.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("")}</dl>`
      : "";

    const subtitle = parent ? `Moon of ${parent.name}` : b.status ?? KIND_LABEL[b.kind];
    this.body.innerHTML = `
      <div class="info-head">
        <span class="swatch" style="background:${b.color}"></span>
        <div>
          <h2>${b.name}</h2>
          <div class="info-kind">${subtitle}</div>
        </div>
      </div>
      <p class="info-desc">${b.description}</p>
      ${b.notes ? `<p class="info-note">${b.notes}</p>` : ""}
      ${table("Physical", physical)}
      ${table(hyperbolic ? "Path through the Solar System" : `Orbit around ${aroundText}`, rows)}
      ${b.around.length ? table("Now", [
        [`Distance from ${fromText}`, '<span class="live-dist"></span>'],
        ["Orbital speed", '<span class="live-speed"></span>'],
      ], "from the simulation") : ""}
      ${ref ? `<p class="info-source">Source: ${ref.source}; epoch ${ref.epoch}. Physical data: ${this.physicalSource}.</p>` : ""}
      <div class="info-actions"><button class="info-follow">Follow ${b.name}</button></div>
    `;
    this.body.querySelector<HTMLButtonElement>(".info-follow")!.onclick = () =>
      this.callbacks.onFollow(b.index);
    this.updateLive();
  }

  /** Refresh only the "Now" values (current distance and speed from the simulation). */
  updateLive(): void {
    const b = this.selected;
    if (!b || !b.around.length) return;
    const r = [0, 0, 0], v = [0, 0, 0];
    this.model.relativeState(b.index, r, v);
    const dist = this.body.querySelector(".live-dist");
    const speed = this.body.querySelector(".live-speed");
    if (dist) dist.innerHTML = distance(Math.hypot(r[0], r[1], r[2]), b.kind);
    if (speed) {
      const kms = (Math.hypot(v[0], v[1], v[2]) * KM_PER_AU) / SECONDS_PER_DAY;
      speed.textContent = `${fmt(kms, 4)} km/s`;
    }
  }
}
