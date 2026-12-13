import "./style.css";

import { ellipsePoints, hyperbolaPoints, osculatingEllipse } from "./physics/kepler";
import { SceneView, type ViewName } from "./render/scene";
import { InfoPanel } from "./ui/infoPanel";
import {
  KINDS, SolarSystemSim, formatUtc, nowJdTdb, type Kind, type SolarData,
} from "./sim/solarSystem";

// ------------------------------------------------------------------ helpers

const $ = <T extends HTMLElement = HTMLElement>(id: string) => document.getElementById(id) as T;

const ICONS = {
  play: '<svg viewBox="0 0 24 24"><path d="M7 4.5v15l13-7.5z"/></svg>',
  pause: '<svg viewBox="0 0 24 24"><path d="M6 4.5h4v15H6zm8 0h4v15h-4z"/></svg>',
  backward: '<svg viewBox="0 0 24 24"><path d="M11.5 5v14L2 12zm10 0v14L12 12z"/></svg>',
  forward: '<svg viewBox="0 0 24 24"><path d="M12.5 5v14L22 12zm-10 0v14L12 12z"/></svg>',
};

const REAL_TIME = 1 / 86400; // one simulated second per second, in days per second
const SPEED_MIN = REAL_TIME; // simulated days per real second
const SPEED_MAX = 36525; // 100 years per second
const DEFAULT_SPEED = 30.4375; // one month per second

const speedToSlider = (days: number) =>
  (1000 * Math.log(days / SPEED_MIN)) / Math.log(SPEED_MAX / SPEED_MIN);
const sliderToSpeed = (v: number) => SPEED_MIN * (SPEED_MAX / SPEED_MIN) ** (v / 1000);

function formatSpeed(daysPerSec: number): string {
  const fmt = (x: number, unit: string) => {
    const s = x >= 10 ? x.toFixed(0) : x.toFixed(1).replace(/\.0$/, "");
    return `${s} ${unit}${s === "1" ? "" : "s"}`;
  };
  if (Math.abs(daysPerSec / REAL_TIME - 1) < 0.01) return "Real time";
  if (daysPerSec * 86400 < 60) return `1 s = ${fmt(daysPerSec * 86400, "second")}`;
  if (daysPerSec * 1440 < 60) return `1 s = ${fmt(daysPerSec * 1440, "minute")}`;
  if (daysPerSec < 1) return `1 s = ${fmt(daysPerSec * 24, "hour")}`;
  if (daysPerSec < 30) return `1 s = ${fmt(daysPerSec, "day")}`;
  if (daysPerSec < 365) return `1 s = ${fmt(daysPerSec / 30.4375, "month")}`;
  return `1 s = ${fmt(daysPerSec / 365.25, "year")}`;
}

// --------------------------------------------------------------------- boot

const data: SolarData = await fetch(`${import.meta.env.BASE_URL}data/solar_system.json`)
  .then((r) => r.json());
const model = new SolarSystemSim(data);
const view = new SceneView($("app"), model.bodies);

const state = {
  playing: true,
  direction: 1 as 1 | -1,
  speed: DEFAULT_SPEED,
  /** Live: locked to the current UTC time (set by "Today", cleared by any manual change). */
  live: false,
  zScale: 1,
  focus: 0, // body index to follow (0 = Sun)
};

const positions = model.bodies.map(() => new Float64Array(3));
const relPos = new Float64Array(3);
const relVel = new Float64Array(3);

function readPositions(): void {
  model.bodies.forEach((_, i) => model.position(i, positions[i]));
}

/** Interstellar paths are drawn out to at least this distance from the Sun [AU]. */
const HYPERBOLA_MIN_EXTENT_AU = 100;

/** Osculating orbit of every body around its focus (Sun, or the host planet for moons). */
function updateOrbits(): void {
  for (const b of model.bodies) {
    if (b.focus < 0) continue;
    model.relativeState(b.index, relPos, relVel);
    const el = osculatingEllipse(relPos, relVel, b.mu);
    if (b.kind === "interstellar") {
      // Open hyperbola, drawn out to well beyond the object's current distance.
      if (!(el.e > 1)) continue;
      const rMax = Math.max(HYPERBOLA_MIN_EXTENT_AU, 1.25 * Math.hypot(relPos[0], relPos[1], relPos[2]));
      view.setOrbit(b.index, hyperbolaPoints(el, 360, rMax), -el.a, state.zScale);
      continue;
    }
    if (!(el.e < 1)) continue; // unbound for the moment (not expected); keep the last ellipse
    view.setOrbit(b.index, ellipsePoints(el, 360), el.a, state.zScale);
  }
}

// ----------------------------------------------------------------- controls

const playBtn = $<HTMLButtonElement>("play");
const reverseBtn = $<HTMLButtonElement>("reverse");
const speedInput = $<HTMLInputElement>("speed");
const speedOut = $("speed-out");

function setPlaying(p: boolean): void {
  state.playing = p;
  playBtn.innerHTML = p ? ICONS.pause : ICONS.play;
}

function setDirection(d: 1 | -1): void {
  state.direction = d;
  reverseBtn.classList.toggle("reversed", d < 0);
  reverseBtn.innerHTML = d < 0 ? ICONS.forward : ICONS.backward;
  reverseBtn.title = d < 0 ? "Run time forward (R)" : "Reverse time (R)";
}

function setSpeed(days: number): void {
  state.speed = Math.min(SPEED_MAX, Math.max(SPEED_MIN, days));
  speedInput.value = String(speedToSlider(state.speed));
  speedOut.textContent = formatSpeed(state.speed);
  document.querySelectorAll<HTMLButtonElement>("#speed-presets button").forEach((b) => {
    b.classList.toggle("active", Math.abs(Number(b.dataset.days) / state.speed - 1) < 0.01);
  });
}

function setLive(live: boolean): void {
  state.live = live;
  liveEl.hidden = !live;
}

/** Jump to the current UTC time and keep tracking it. */
function goToday(): void {
  model.reset(model.snapshotBefore(nowJdTdb()));
  setSpeed(REAL_TIME);
  setDirection(1);
  setPlaying(true);
  setLive(true);
  updateOrbits();
}

/** Wrap a user action so it leaves live mode first. */
const manual = (action: () => void) => () => {
  setLive(false);
  action();
};

function reset(): void {
  model.reset();
  updateOrbits();
}

playBtn.onclick = manual(() => setPlaying(!state.playing));
reverseBtn.onclick = manual(() => setDirection(state.direction > 0 ? -1 : 1));
$("today").onclick = goToday;
$("reset").onclick = manual(reset);
speedInput.oninput = manual(() => setSpeed(sliderToSpeed(Number(speedInput.value))));
document.querySelectorAll<HTMLButtonElement>("#speed-presets button").forEach((b) => {
  b.onclick = manual(() => setSpeed(Number(b.dataset.days)));
});

document.querySelectorAll<HTMLButtonElement>("#views button").forEach((b) => {
  b.onclick = () => {
    document.querySelectorAll("#views button").forEach((x) => x.classList.remove("active"));
    b.classList.add("active");
    view.setView(b.dataset.view as ViewName);
  };
});

const focusSelect = $<HTMLSelectElement>("focus");
const GROUP_LABELS: Record<Kind, string> = {
  star: "Star", planet: "Planets", moon: "Moons", dwarf: "Dwarf planets", asteroid: "Asteroids",
  comet: "Comets", interstellar: "Interstellar objects",
};
for (const kind of KINDS) {
  const members = model.bodies.filter((b) => b.kind === kind);
  const group = kind === "star" ? focusSelect : document.createElement("optgroup");
  if (group instanceof HTMLOptGroupElement) {
    group.label = GROUP_LABELS[kind];
    focusSelect.add(group);
  }
  for (const b of members) {
    const parent = b.kind === "moon" ? ` (${model.bodies[b.focus].name})` : "";
    group.appendChild(new Option(b.name + parent, String(b.index)));
  }
}
function setFocus(index: number): void {
  state.focus = index;
  focusSelect.value = String(index);
  view.setFocusBody(index);
  view.refocus();
}
focusSelect.onchange = () => setFocus(Number(focusSelect.value));

const info = new InfoPanel(model, {
  onFollow: (i) => setFocus(i),
  onClose: () => view.setSelected(null),
});
view.onFocus = (i) => setFocus(i); // double-click: center on and follow the body
view.onSelect = (i) => {
  info.show(i);
  view.setSelected(i);
};
view.setFocusBody(state.focus);

function bindSlider(id: string, apply: (v: number) => void, format: (v: number) => string) {
  const input = $<HTMLInputElement>(id);
  const out = $(`${id}-out`);
  const update = () => {
    const v = Number(input.value);
    out.textContent = format(v);
    apply(v);
  };
  input.oninput = update;
  update();
}

bindSlider("zscale", (v) => {
  state.zScale = v;
  updateOrbits();
}, (v) => `×${v}`);
bindSlider("planet-size", (v) => view.setPlanetSize(v), (v) => `×${v.toFixed(1)}`);
bindSlider("glow", (v) => view.setGlow(v), (v) => v.toFixed(2));

const bindToggle = (id: string, apply: (v: boolean) => void) => {
  const input = $<HTMLInputElement>(id);
  input.onchange = () => apply(input.checked);
  apply(input.checked);
};
bindToggle("show-labels", (v) => view.setLabelsVisible(v));
bindToggle("show-orbits", (v) => view.setOrbitsVisible(v));
bindToggle("spread-moons", (v) => view.setSpreadMoons(v));
for (const kind of ["moon", "dwarf", "asteroid", "comet", "interstellar"] as Kind[]) {
  bindToggle(`show-${kind}`, (v) => view.setKindVisible(kind, v));
}

$("panel-toggle").onclick = () => $("panel").classList.toggle("collapsed");

window.addEventListener("keydown", (e) => {
  if (e.target instanceof HTMLInputElement || e.target instanceof HTMLSelectElement) return;
  if (e.code === "Space") {
    e.preventDefault();
    manual(() => setPlaying(!state.playing))();
  } else if (e.code === "Escape") {
    info.close();
  } else if (e.code === "KeyR") {
    manual(() => setDirection(state.direction > 0 ? -1 : 1))();
  } else if (e.code === "Home") {
    manual(reset)();
  } else if (e.code === "KeyT") {
    goToday();
  } else if (e.code === "BracketRight" || e.code === "Equal") {
    manual(() => setSpeed(state.speed * 2))();
  } else if (e.code === "BracketLeft" || e.code === "Minus") {
    manual(() => setSpeed(state.speed / 2))();
  }
});

/** Integration step for the stats panel: hours, or minutes/seconds when tiny. */
function formatStep(days: number): string {
  if (days * 24 >= 0.1) return `${(days * 24).toFixed(1)} h`;
  if (days * 1440 >= 1) return `${(days * 1440).toFixed(1)} min`;
  return `${(days * 86400).toFixed(2)} s`;
}

/** "3.2 years ago", "in 5 days", "now". */
function relativeToNow(days: number): string {
  const a = Math.abs(days);
  if (a < 5 / 86400) return "now";
  const [value, unit] = a < 1 / 24 ? [a * 1440, "minute"] : a < 1 ? [a * 24, "hour"]
    : a < 365.25 ? [a, "day"] : [a / 365.25, "year"];
  const v = value < 10 ? value.toFixed(1) : value.toFixed(0);
  const text = `${v} ${unit}${v === "1.0" ? "" : "s"}`;
  return days < 0 ? `${text} ago` : `in ${text}`;
}

// -------------------------------------------------------------- main loop

const dateEl = $("date");
const elapsedEl = $("elapsed");
const timeEl = $("time");
const liveEl = $("live");
const statEnergy = $("stat-energy");
const statDt = $("stat-dt");
const statSteps = $("stat-steps");
const statMoonSteps = $("stat-moon-steps");
const limitedEl = $("speed-limited");

setSpeed(DEFAULT_SPEED);
setPlaying(true);
setDirection(1);
reset();

let last = performance.now();
let frame = 0;

function tick(now: number): void {
  const realDt = Math.min((now - last) / 1000, 0.1);
  last = now;

  let result = { steps: 0, dt: 0, moonSteps: 0, limited: false };
  let syncing = false;
  if (state.live) {
    // Track the wall clock exactly (also catches up after the tab was asleep).
    const togo = model.advanceTo(nowJdTdb(), 30);
    syncing = Math.abs(togo) > 2 / 86400;
    result = model.lastResult;
  } else if (state.playing) {
    result = model.advance(state.speed * realDt * state.direction);
  }
  readPositions();
  view.setPositions(positions, state.zScale);
  view.follow(view.bodyPosition(state.focus), realDt);

  if (frame % 10 === 0) updateOrbits();
  if (frame % 10 === 0) info.updateLive();
  if (frame % 15 === 0) {
    const { date, time } = formatUtc(model.jd);
    dateEl.textContent = date;
    timeEl.textContent = time;
    elapsedEl.textContent = syncing ? "syncing to now…" : relativeToNow(model.jd - nowJdTdb());
    statEnergy.textContent = model.energyDrift().toExponential(1);
    statDt.textContent = state.playing || state.live ? formatStep(result.dt) : "–";
    statSteps.textContent = String(result.steps);
    statMoonSteps.textContent = state.playing ? String(result.moonSteps) : "–";
    limitedEl.hidden = !result.limited;
  }

  view.render();
  frame++;
  requestAnimationFrame(tick);
}

requestAnimationFrame(tick);

// Dev-only handle for debugging from the browser console.
if (import.meta.env.DEV) Object.assign(window, { view, model });
