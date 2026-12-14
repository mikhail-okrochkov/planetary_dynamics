import "./style.css";

import {
  eccentricAnomaly, ellipsePoints, hyperbolaPoints, osculatingEllipse,
} from "./physics/kepler";
import { SceneView } from "./render/scene";
import { InfoPanel } from "./ui/infoPanel";
import {
  KINDS, SystemSim, formatUtc, nowJdTdb, type Kind, type SystemData, type SystemEntry,
} from "./sim/system";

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

// Which system: ?system=<id> in the URL, else the first in the index.
const DATA_URL = `${import.meta.env.BASE_URL}data/`;
const systems: SystemEntry[] = await fetch(`${DATA_URL}systems.json`).then((r) => r.json());
const requested = new URLSearchParams(location.search).get("system");
const entry = systems.find((s) => s.id === requested) ?? systems[0];
const data: SystemData = await fetch(`${DATA_URL}systems/${entry.id}.json`).then((r) => r.json());

const systemSelect = $<HTMLSelectElement>("system");
for (const s of systems) systemSelect.add(new Option(s.name, s.id, false, s.id === entry.id));
// Switching reloads the page with the new ?system= (each system builds its own scene).
systemSelect.onchange = () => {
  const url = new URL(location.href);
  url.searchParams.set("system", systemSelect.value);
  location.assign(url);
};
$("title").textContent = data.name;
$("subtitle").textContent = data.subtitle;
$("credits").innerHTML = data.credits;
document.title = `${data.name} · N-body`;

const model = new SystemSim(data);
const view = new SceneView($("app"), model.bodies, { up: data.up, extentAu: data.extentAu });
const indexOf = (name: string | null) =>
  name === null ? -1 : model.bodies.findIndex((b) => b.name === name);

const state = {
  playing: true,
  direction: 1 as 1 | -1,
  speed: data.defaultSpeed ?? DEFAULT_SPEED,
  /** Live: locked to the current UTC time (set by "Today", cleared by any manual change). */
  live: false,
  zScale: 1,
  focus: indexOf(data.defaultFocus), // body index to follow (-1 = the display origin)
};

const positions = model.bodies.map(() => new Float64Array(3));
const relPos = new Float64Array(3);
const relVel = new Float64Array(3);

function readPositions(): void {
  model.bodies.forEach((_, i) => model.position(i, positions[i]));
}

/** Interstellar paths are drawn out to at least this distance from their star [AU]. */
const HYPERBOLA_MIN_EXTENT_AU = 100;

/** Osculating orbit of every body around what it orbits (star, planet, or barycenter of several). */
function updateOrbits(): void {
  for (const b of model.bodies) {
    if (!b.around.length) continue;
    model.orbitState(b.index, relPos, relVel);
    const el = osculatingEllipse(relPos, relVel, b.mu);
    if (b.kind === "interstellar") {
      // Open hyperbola, drawn out to well beyond the object's current distance.
      if (!(el.e > 1)) continue;
      const rMax = Math.max(HYPERBOLA_MIN_EXTENT_AU, 1.25 * Math.hypot(relPos[0], relPos[1], relPos[2]));
      view.setOrbit(b.index, hyperbolaPoints(el, 360, rMax), -el.a, state.zScale, relPos);
      continue;
    }
    if (!(el.e < 1)) continue; // unbound for the moment (not expected); keep the last ellipse
    const points = ellipsePoints(el, 360, undefined, eccentricAnomaly(el, relPos));
    view.setOrbit(b.index, points, el.a, state.zScale, relPos);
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

const viewButtons = data.views.map((preset, k) => {
  const b = document.createElement("button");
  b.textContent = preset.label;
  b.classList.toggle("active", k === 0);
  b.onclick = () => {
    viewButtons.forEach((x) => x.classList.toggle("active", x === b));
    if (preset.target !== null) setFocus(indexOf(preset.target));
    view.setView(preset);
  };
  $("views").appendChild(b);
  return b;
});

const focusSelect = $<HTMLSelectElement>("focus");
if (data.origin.length > 1) focusSelect.add(new Option(data.originLabel, "-1"));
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

const info = new InfoPanel(model, data.physicalSource, {
  onFollow: (i) => setFocus(i),
  onClose: () => view.setSelected(null),
});
view.onFocus = (i) => setFocus(i); // double-click: center on and follow the body
view.onSelect = (i) => {
  info.show(i);
  view.setSelected(i);
};
view.setFocusBody(state.focus);
focusSelect.value = String(state.focus);
view.setView(data.views[0], true);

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
// Show/hide toggles for the kinds of small body this system has.
const TOGGLE_LABELS: Partial<Record<Kind, string>> = {
  moon: "Moons", dwarf: "Dwarf planets", asteroid: "Asteroids", comet: "Comets",
  interstellar: "Interstellar",
};
const spreadRow = $("spread-moons-row");
for (const kind of KINDS) {
  const text = TOGGLE_LABELS[kind];
  if (!text || !model.bodies.some((b) => b.kind === kind)) continue;
  const label = document.createElement("label");
  label.innerHTML = `<input type="checkbox" id="show-${kind}" checked /> ${text}`;
  spreadRow.before(label);
  bindToggle(`show-${kind}`, (v) => view.setKindVisible(kind, v));
}
// "Spread moons" / "Spread planets": names the kinds of satellite this system has.
const satelliteKinds = [...new Set(model.bodies.filter((b) => b.satellite).map((b) => b.kind))];
const spreadNames = satelliteKinds.map((k) => (k === "moon" ? "moons" : `${k}s`));
const binary = model.bodies.some((b) => b.kind === "star" && b.around.length === 1 &&
  model.bodies[b.around[0]].kind === "star");
if (binary) spreadNames.push("binary stars");
spreadRow.hidden = spreadNames.length === 0;
spreadRow.lastChild!.textContent = ` Spread ${spreadNames.join(" & ")} (zoomed out)`;
bindToggle("spread-moons", (v) => view.setSpreadMoons(v));
$("zscale-row").hidden = !data.zExaggeration;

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
const statInnerSteps = $("stat-inner-steps");
const limitedEl = $("speed-limited");

setSpeed(data.defaultSpeed ?? DEFAULT_SPEED);
setPlaying(true);
setDirection(1);
reset();

let last = performance.now();
let frame = 0;

function tick(now: number): void {
  const realDt = Math.min((now - last) / 1000, 0.1);
  last = now;

  let result = { steps: 0, dt: 0, innerSteps: 0, limited: false };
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
    statInnerSteps.textContent = state.playing ? String(result.innerSteps) : "–";
    limitedEl.hidden = !result.limited;
  }

  view.render();
  frame++;
  requestAnimationFrame(tick);
}

requestAnimationFrame(tick);

// Dev-only handle for debugging from the browser console.
if (import.meta.env.DEV) Object.assign(window, { view, model });
