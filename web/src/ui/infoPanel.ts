import { formatUtc, type Body, type Kind, type SolarSystemSim } from "../sim/solarSystem";

/**
 * Info card for a selected body: description, physical data (from the JPL
 * masses and radii in the data file) and published reference orbital
 * elements (static). Only the "Now" section (current distance and speed)
 * comes from the live simulation.
 */

const KM_PER_AU = 149597870.7;
const SECONDS_PER_DAY = 86400;
const G_SI = 6.6743e-11; // m^3 kg^-1 s^-2 (CODATA 2018)
const EARTH_MASS_KG = 5.9722e24;

const KIND_LABEL: Record<Kind, string> = {
  star: "Star", planet: "Planet", moon: "Moon", dwarf: "Dwarf planet", asteroid: "Asteroid",
  comet: "Comet", interstellar: "Interstellar object",
};

/** Bodies whose status differs from their catalog kind (only five dwarf planets are IAU-recognised). */
const STATUS: Record<string, string> = {
  Gonggong: "Dwarf planet candidate",
  Sedna: "Dwarf planet candidate",
};

const DESCRIPTIONS: Record<string, string> = {
  Sun: "The star at the center, holding 99.86% of the Solar System's mass.",
  Mercury: "Smallest planet. It rotates three times for every two orbits (a 3:2 spin–orbit resonance).",
  Venus: "Thick CO₂ atmosphere and the hottest surface of any planet. It spins backwards.",
  Earth: "Our home, and the only world known to host life.",
  Mars: "Cold desert planet with the Solar System's tallest volcano, Olympus Mons.",
  Jupiter: "Largest planet: more than twice the mass of all the other planets combined.",
  Saturn: "Gas giant with the most prominent ring system. Its average density is below water's.",
  Uranus: "Ice giant tipped on its side, with an axial tilt of about 98°.",
  Neptune: "Outermost planet, found in 1846 by predicting it from its pull on Uranus.",
  Moon: "Earth's only natural satellite. Tidally locked: it always shows the same face.",
  Phobos: "Mars's larger moon. It orbits faster than Mars rotates and is slowly spiralling inward.",
  Deimos: "Mars's small outer moon, about 12 km across.",
  Io: "The most volcanically active body in the Solar System, heated by Jupiter's tides.",
  Europa: "An ice shell over a global ocean of liquid water.",
  Ganymede: "Largest moon in the Solar System, bigger than Mercury, with its own magnetic field.",
  Callisto: "Ancient, heavily cratered surface. The outermost Galilean moon.",
  Titan: "Saturn's largest moon, with a thick nitrogen atmosphere and lakes of liquid methane.",
  Rhea: "Saturn's second-largest moon, an icy, cratered world.",
  Iapetus: "Two-toned moon: one hemisphere is dark, the other bright.",
  Dione: "Icy moon with bright ice cliffs, in a 1:2 orbital resonance with Enceladus.",
  Titania: "The largest moon of Uranus.",
  Oberon: "Outermost of Uranus's major moons, with an old, cratered surface.",
  Umbriel: "The darkest of Uranus's large moons.",
  Ariel: "The brightest of Uranus's large moons, with young, fractured terrain.",
  Triton: "Neptune's large moon orbits backwards: probably a captured Kuiper-belt object.",
  Proteus: "Dark, irregularly shaped moon of Neptune.",
  Nereid: "Neptune moon on one of the most eccentric orbits of any known moon.",
  Pluto: "Dwarf planet in a 3:2 resonance with Neptune. Shown here as the Pluto–Charon barycenter.",
  Ceres: "Largest object in the asteroid belt, visited by NASA's Dawn spacecraft.",
  Eris: "Distant dwarf planet, nearly Pluto's size and more massive.",
  Haumea: "Fast-spinning, elongated dwarf planet with a ring.",
  Makemake: "Bright dwarf planet in the Kuiper belt.",
  Gonggong: "Large, reddish dwarf planet beyond Neptune.",
  Sedna: "Detached object whose orbit carries it hundreds of AU from the Sun.",
  Vesta: "Second most massive asteroid, visited by NASA's Dawn spacecraft.",
  Pallas: "Large main-belt asteroid on a steeply inclined orbit.",
  Hygiea: "Fourth-largest asteroid; it may be round enough to count as a dwarf planet.",
  Eros: "Near-Earth asteroid; the first to be orbited and landed on (NEAR Shoemaker, 2001).",
  Bennu: "Near-Earth asteroid sampled by NASA's OSIRIS-REx in 2020.",
  Apophis: "Will pass about 32,000 km above Earth's surface on 13 April 2029.",
  Halley: "The famous periodic comet, returning about every 76 years.",
  "1I/ʻOumuamua": "First known interstellar object, found by Pan-STARRS in October 2017, after its " +
    "closest approach to the Sun. Only about 100 m across and very elongated or flat. It sped " +
    "up slightly as it left without showing a visible coma; the cause is still debated.",
  "2I/Borisov": "First interstellar comet, discovered by amateur astronomer Gennadiy Borisov in " +
    "August 2019. Its coma was unusually rich in carbon monoxide.",
  "3I/ATLAS": "Third interstellar object, found by the ATLAS survey on 1 July 2025: an active " +
    "comet on the fastest interstellar path yet seen, probably older than the Solar System.",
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

/** Distances: km for moons and small values, AU (plus million km) otherwise. */
function distance(au: number, kind: Kind): string {
  const km = au * KM_PER_AU;
  if (kind === "moon" || km < 2e6) return `${fmt(km, 4)} km`;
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
    private readonly model: SolarSystemSim,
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

    const gmKm3s2 = (b.gm * KM_PER_AU ** 3) / SECONDS_PER_DAY ** 2;
    const massKg = (gmKm3s2 * 1e9) / G_SI;
    const rM = b.radiusKm * 1e3;
    const hasMass = b.gm > 0;

    const physical: [string, string][] = [[
      "Mean radius",
      `${b.radiusKm < 1 ? `${fmt(b.radiusKm * 1000, 3)} m` : `${fmt(b.radiusKm, 4)} km`}${b.kind === "comet" || b.kind === "interstellar" || b.radiusKm < 1 ? " <span class=\"dim\">(approx.)</span>" : ""}`,
    ]];
    if (hasMass) {
      const earths = massKg / EARTH_MASS_KG;
      physical.push(["Mass", `${sci(massKg)} kg` +
        (earths > 1e-6 ? ` <span class="dim">(${sci(earths)} Earths)</span>` : "")]);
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
      const retro = ref.i_deg > 90 ? ' <span class="dim">(retrograde)</span>' : "";
      rows.push(
        ["Orbit", 'Hyperbolic <span class="dim">(unbound: passes through once)</span>'],
        ["Perihelion", au(ref.q_km!)],
        ["Perihelion date", formatUtc(ref.perihelion_jd_tdb!).date],
        ["Eccentricity", fmt(ref.e, 4)],
        ["Inclination to the ecliptic", `${fmt(ref.i_deg, 3)}°${retro}`],
        ["Speed far from the Sun", `${fmt(ref.v_inf_kms!, 3)} km/s <span class="dim">(hyperbolic excess)</span>`],
      );
    } else if (ref) {
      const kind = b.kind;
      const au = (km: number) => distance(km / KM_PER_AU, kind);
      const plane = {
        ecliptic: "the ecliptic",
        equator: `${parent?.name ?? "planet"}'s equator`,
        laplace: "its Laplace plane",
      }[ref.i_ref];
      const peri = parent ? "Closest approach" : "Perihelion";
      const apo = parent ? "Farthest point" : "Aphelion";
      const retro = ref.i_deg > 90 ? ' <span class="dim">(retrograde)</span>' : "";
      rows.push(
        ["Semi-major axis", au(ref.a_km)],
        ["Eccentricity", ref.e === 0 ? "< 0.0005" : fmt(ref.e, 3)],
        [`Inclination to ${plane}`, `${fmt(ref.i_deg, 3)}°${retro}`],
        [peri, au(ref.a_km * (1 - ref.e))],
        [apo, au(ref.a_km * (1 + ref.e))],
        ["Orbital period", duration(ref.period_d!)],
      );
      if (ref.obliquity_deg !== undefined) {
        physical.push(["Axial tilt", `${fmt(ref.obliquity_deg, 4)}°`]);
      }
    }

    const table = (title: string, items: [string, string][], note = "") => items.length
      ? `<h3>${title}${note ? ` <span class="dim">${note}</span>` : ""}</h3><dl>${items.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("")}</dl>`
      : "";

    const subtitle = parent ? `Moon of ${parent.name}` : STATUS[b.name] ?? KIND_LABEL[b.kind];
    this.body.innerHTML = `
      <div class="info-head">
        <span class="swatch" style="background:${b.color}"></span>
        <div>
          <h2>${b.name}</h2>
          <div class="info-kind">${subtitle}</div>
        </div>
      </div>
      <p class="info-desc">${DESCRIPTIONS[b.name] ?? ""}</p>
      ${table("Physical", physical)}
      ${table(parent ? `Orbit around ${parent.name}` : hyperbolic ? "Path through the Solar System" : "Orbit around the Sun", rows)}
      ${b.focus >= 0 ? table("Now", [
        [`Distance from ${parent ? parent.name : "the Sun"}`, '<span class="live-dist"></span>'],
        ["Orbital speed", '<span class="live-speed"></span>'],
      ], "from the simulation") : ""}
      ${ref ? `<p class="info-source">Source: ${ref.source}; epoch ${ref.epoch}. Physical data: JPL.</p>` : ""}
      <div class="info-actions"><button class="info-follow">Follow ${b.name}</button></div>
    `;
    this.body.querySelector<HTMLButtonElement>(".info-follow")!.onclick = () =>
      this.callbacks.onFollow(b.index);
    this.updateLive();
  }

  /** Refresh only the "Now" values (current distance and speed from the simulation). */
  updateLive(): void {
    const b = this.selected;
    if (!b || b.focus < 0) return;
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
