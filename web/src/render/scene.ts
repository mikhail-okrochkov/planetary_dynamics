import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import { EffectComposer } from "three/examples/jsm/postprocessing/EffectComposer.js";
import { OutputPass } from "three/examples/jsm/postprocessing/OutputPass.js";
import { RenderPass } from "three/examples/jsm/postprocessing/RenderPass.js";
import { ShaderPass } from "three/examples/jsm/postprocessing/ShaderPass.js";
import { UnrealBloomPass } from "three/examples/jsm/postprocessing/UnrealBloomPass.js";
import { CSS2DObject, CSS2DRenderer } from "three/examples/jsm/renderers/CSS2DRenderer.js";

import { KINDS, type Body, type Kind, type ViewPreset } from "../sim/system";
import { BodyMesh, auPerPixel } from "./bodies";
import { glowTexture, rng } from "./textures";

/** Scene units are AU, in the system's own frame (its "up" is set by the data). */

const LABEL_MIN_SEPARATION_PX = 26;
const ORBIT_POINTS = 360;
const ORBIT_OPACITY: Record<Kind, number> = {
  star: 0.25, planet: 0.22, moon: 0.3, dwarf: 0.16, asteroid: 0.13, comet: 0.18, interstellar: 0.3,
};
/** Moon orbits fade in between these on-screen radii [px]; moon labels need the larger one. */
const MOON_ORBIT_FADE_PX: [number, number] = [6, 30];
const MOON_LABEL_MIN_PX = 18;
/**
 * "Spread moons": when zoomed out, moon distances are log-compressed so every
 * moon clears its planet's (enlarged) disk: the innermost moon sits
 * ``gapPx`` outside the disk and each doubling of true distance adds
 * ``pxPerOctave``. True distances take over as soon as they are larger.
 */
const MOON_SPREAD = { gapPx: 7, pxPerOctave: 14, maxOctaves: 4, pxPerExtraOctave: 4 };
/**
 * Binary stars (two stars that orbit each other) are pushed apart about their
 * barycenter when zoomed out, so both discs and labels stay visible: on-screen
 * separation at least ``discs`` x (sum of the two disc radii) + ``gapPx``, and
 * never below ``minPx``. It scales with (r / a)^``shape`` so periastron and
 * apastron stay distinguishable. True separations take over once larger.
 */
const BINARY_SPREAD = { discs: 2, gapPx: 10, minPx: 28, shape: 0.3 };
/** Moon systems fade out when their planet is this close to the display origin on screen [px]. */
const MOON_SYSTEM_FADE_PX: [number, number] = [35, 80];

interface Tween {
  from: THREE.Vector3; // camera offset from target
  to: THREE.Vector3;
  start: number;
  duration: number;
}

export interface SceneOptions {
  /** Camera "up" direction (e.g. ecliptic north, or celestial north for a sky frame). */
  up: [number, number, number];
  /** Rough size of the system [AU]: zoom-out limit, far plane and star-field distance. */
  extentAu: number;
}

interface Item {
  body: Body;
  mesh: BodyMesh;
  /** Stars: their light (follows the star) and their glow sprite. */
  light: THREE.PointLight | null;
  corona: THREE.Sprite | null;
  label: CSS2DObject;
  /** Closed loop for bound orbits, open line for hyperbolic ones. */
  orbit: THREE.Line | null;
  /** Semi-major axis of the current orbit [AU] (|a| if hyperbolic). */
  orbitA: number;
  /**
   * Where the line's vertices are measured from, relative to the orbit's
   * center: the body's (scaled) position when the orbit was computed. Vertices
   * stay small near the body, so float32 is precise where the camera looks
   * (it is ~0.001 AU at 13,000 AU).
   */
  orbitAnchor: THREE.Vector3;
  /** Current display spreading of a binary star about its pair's barycenter (1 = true). */
  spread: number;
  /** True orbit ellipse relative to the focus (moons only; displayed after spreading). */
  orbitBase: Float32Array | null;
}

export class SceneView {
  readonly renderer: THREE.WebGLRenderer;
  readonly camera: THREE.PerspectiveCamera;
  readonly controls: OrbitControls;
  private readonly scene = new THREE.Scene();
  /** Renders only the stars and blurs them into a glow. */
  private readonly bloomComposer: EffectComposer;
  /** Renders the full scene and adds the bloom on top. */
  private readonly finalComposer: EffectComposer;
  private readonly bloom: UnrealBloomPass;
  private readonly labelRenderer: CSS2DRenderer;
  /** The only objects that glow: stars and their coronas. Everything else stays crisp. */
  private readonly glowing = new Set<THREE.Object3D>();
  private readonly items: Item[] = [];
  /** Items in label priority order (stars, planets, dwarfs, moons, ...; heavier first). */
  private readonly labelOrder: Item[];
  private readonly hiddenKinds = new Set<Kind>();
  private labelsVisible = true;
  private orbitsVisible = true;
  private spreadMoons = true;
  /** Semi-major axis of the innermost moon of each planet [AU], keyed by planet index. */
  private readonly innermostMoonA = new Map<number, number>();
  /** Binary stars: [i, j, relative semi-major axis at the epoch (AU)]. */
  private readonly binaries: [number, number, number][] = [];
  private sizeScale = 1;
  private tween: Tween | null = null;
  private followBlend = 1;
  /** Followed body's position last frame (null right after refocusing). */
  private followLast: THREE.Vector3 | null = null;
  /** Called with the body under the pointer on double-click. */
  onFocus: ((index: number) => void) | null = null;
  /** Called when the user clicks a body or its label. */
  onSelect: ((index: number) => void) | null = null;
  private selected: Item | null = null;
  private readonly selectRing: CSS2DObject;
  private readonly up: THREE.Vector3;
  /** Position of the display origin (the follow target "-1"). */
  private readonly originPoint = new THREE.Vector3();

  constructor(container: HTMLElement, bodies: Body[], options: SceneOptions) {
    this.up = new THREE.Vector3(...options.up).normalize();
    const extent = options.extentAu;
    this.renderer = new THREE.WebGLRenderer({
      antialias: true,
      powerPreference: "high-performance",
      // Scales span ~1e-7 AU (zoomed in on a small moon) to ~1e5 AU (background stars).
      logarithmicDepthBuffer: true,
    });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    this.renderer.setClearColor(0x000000); // space is black
    container.appendChild(this.renderer.domElement);

    this.labelRenderer = new CSS2DRenderer();
    Object.assign(this.labelRenderer.domElement.style, {
      position: "fixed", inset: "0", pointerEvents: "none",
    });
    container.appendChild(this.labelRenderer.domElement);

    this.camera = new THREE.PerspectiveCamera(45, 1, 1e-9, 20 * extent);
    this.camera.up.copy(this.up);
    this.camera.position.copy(this.up).multiplyScalar(3);

    this.controls = new OrbitControls(this.camera, this.renderer.domElement);
    this.controls.enableDamping = true;
    this.controls.dampingFactor = 0.08;
    this.controls.minDistance = 0.05;
    this.controls.maxDistance = 2.5 * extent;
    this.controls.zoomSpeed = 1.2;
    // Map-style: drag pans; right-drag (or Shift/Ctrl/Cmd + drag) rotates.
    // Touch: one finger pans, two fingers pinch-zoom and rotate.
    this.controls.mouseButtons = {
      LEFT: THREE.MOUSE.PAN, MIDDLE: THREE.MOUSE.DOLLY, RIGHT: THREE.MOUSE.ROTATE,
    };
    this.controls.touches = { ONE: THREE.TOUCH.PAN, TWO: THREE.TOUCH.DOLLY_ROTATE };
    this.controls.addEventListener("start", () => (this.tween = null));

    // Selective bloom: a glow pass with only the stars visible, added over the normal render.
    this.bloomComposer = new EffectComposer(this.renderer);
    this.bloomComposer.renderToScreen = false;
    this.bloomComposer.addPass(new RenderPass(this.scene, this.camera));
    this.bloom = new UnrealBloomPass(new THREE.Vector2(1, 1), 1.1, 0.45, 0.05);
    this.bloomComposer.addPass(this.bloom);

    const mix = new ShaderPass(new THREE.ShaderMaterial({
      uniforms: {
        baseTexture: { value: null },
        bloomTexture: { value: this.bloomComposer.renderTarget2.texture },
      },
      vertexShader: `varying vec2 vUv;
        void main() { vUv = uv; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }`,
      fragmentShader: `uniform sampler2D baseTexture; uniform sampler2D bloomTexture; varying vec2 vUv;
        void main() { gl_FragColor = texture2D(baseTexture, vUv) + texture2D(bloomTexture, vUv); }`,
    }), "baseTexture");
    mix.needsSwap = true;
    this.finalComposer = new EffectComposer(this.renderer);
    this.finalComposer.addPass(new RenderPass(this.scene, this.camera));
    this.finalComposer.addPass(mix);
    this.finalComposer.addPass(new OutputPass());

    // Starlight comes from lights that follow each star (see addBody).
    // Soft fill so night sides read as dim discs rather than black holes.
    this.scene.add(new THREE.AmbientLight(0xc8d4ff, 0.32));

    this.addStars(8 * extent);
    for (const b of bodies) this.addBody(b);

    for (const b of bodies) {
      const partner = b.around.length === 1 ? bodies[b.around[0]] : null;
      if (b.kind === "star" && partner?.kind === "star" && partner.index > b.index &&
          partner.around.length === 1 && partner.around[0] === b.index && b.period > 0) {
        const a = Math.cbrt(b.mu * (b.period / (2 * Math.PI)) ** 2);
        this.binaries.push([b.index, partner.index, a]);
      }
    }

    const rank = (k: Kind) => KINDS.indexOf(k);
    this.labelOrder = [...this.items].sort(
      (a, b) => rank(a.body.kind) - rank(b.body.kind) || b.body.gm - a.body.gm,
    );

    const ring = document.createElement("div");
    ring.className = "select-ring";
    this.selectRing = new CSS2DObject(ring);
    this.selectRing.visible = false;
    this.setupPicking();

    window.addEventListener("resize", () => this.resize());
    this.resize();
  }

  // -------------------------------------------------------------- picking

  /** Clicks (not drags) on the canvas select the nearest body under the pointer. */
  private setupPicking(): void {
    const canvas = this.renderer.domElement;
    let down: { x: number; y: number; t: number } | null = null;
    canvas.addEventListener("pointerdown", (e) => {
      down = { x: e.clientX, y: e.clientY, t: performance.now() };
    });
    canvas.addEventListener("pointerup", (e) => {
      if (!down) return;
      const moved = Math.hypot(e.clientX - down.x, e.clientY - down.y);
      const quick = performance.now() - down.t < 500;
      down = null;
      if (moved > 5 || !quick) return;
      const i = this.pick(e.clientX, e.clientY);
      if (i !== null) this.onSelect?.(i);
    });
    canvas.addEventListener("dblclick", (e) => {
      const i = this.pick(e.clientX, e.clientY);
      if (i !== null) this.onFocus?.(i);
    });
    canvas.addEventListener("pointermove", (e) => {
      if (e.buttons) return;
      canvas.style.cursor = this.pick(e.clientX, e.clientY) !== null ? "pointer" : "";
    });
  }

  /**
   * Body under screen point (clientX, clientY), or null. Uses screen space with
   * a generous hit radius so tiny bodies are easy to click; nearer to the
   * pointer wins, then nearer to the camera.
   */
  pick(clientX: number, clientY: number): number | null {
    const rect = this.renderer.domElement.getBoundingClientRect();
    const ndc = new THREE.Vector3();
    let best: { i: number; score: number; depth: number } | null = null;
    for (const it of this.items) {
      if (!it.mesh.group.visible) continue;
      ndc.copy(it.mesh.group.position).project(this.camera);
      if (ndc.z > 1) continue; // behind the camera
      const x = rect.left + ((ndc.x + 1) / 2) * rect.width;
      const y = rect.top + ((1 - ndc.y) / 2) * rect.height;
      const d = Math.hypot(x - clientX, y - clientY);
      const radius = Math.max(it.mesh.pixelRadius + 4, 10);
      if (d > radius) continue;
      const score = d / radius;
      const depth = this.camera.position.distanceTo(it.mesh.group.position);
      if (!best || score < best.score - 0.1 || (score < best.score + 0.1 && depth < best.depth)) {
        best = { i: it.body.index, score, depth };
      }
    }
    return best?.i ?? this.labelAt(clientX, clientY);
  }

  /**
   * Body whose label text is under the point, or null. Labels ignore the
   * pointer (CSS pointer-events: none) so wheel, pinch and drag always reach
   * the canvas controls; clicks on label text are hit-tested here instead.
   * The label box is padded to start at the body's center, so only the text
   * part (right of the padding) counts.
   */
  private labelAt(clientX: number, clientY: number): number | null {
    for (const it of this.items) {
      const el = it.label.element;
      if (!it.label.visible || !it.mesh.group.visible || el.style.display === "none") continue;
      const r = el.getBoundingClientRect();
      const left = r.left + (parseFloat(el.style.paddingLeft) || 0);
      if (clientX >= left && clientX <= r.right && clientY >= r.top && clientY <= r.bottom) {
        return it.body.index;
      }
    }
    return null;
  }

  /** Highlight a body with a ring (null clears it). */
  setSelected(index: number | null): void {
    this.selectRing.removeFromParent();
    this.selected = index === null ? null : this.items[index];
    if (this.selected) {
      this.selected.mesh.group.add(this.selectRing);
      this.selectRing.element.style.borderColor = this.selected.body.color;
    }
    this.selectRing.visible = this.selected !== null;
  }

  // ---------------------------------------------------------------- setup

  private addStars(radius: number): void {
    const random = rng(20000101);
    const layer = (count: number, size: number, brightness: number) => {
      const pos = new Float32Array(3 * count);
      const col = new Float32Array(3 * count);
      const tint = [new THREE.Color("#9db4ff"), new THREE.Color("#ffffff"),
        new THREE.Color("#fff4e0"), new THREE.Color("#ffd2a1"), new THREE.Color("#ffb38a")];
      for (let i = 0; i < count; i++) {
        // Uniform on a sphere, slightly concentrated toward a "galactic" band.
        const u = random() * 2 - 1;
        const band = random() < 0.35 ? 0.25 : 1;
        const zc = u * band;
        const phi = random() * 2 * Math.PI;
        const s = Math.sqrt(1 - zc * zc);
        const r = radius;
        // Tilt the band ~60 degrees to the ecliptic, roughly like the Milky Way.
        const x = s * Math.cos(phi), y = s * Math.sin(phi), z = zc;
        const tilt = 1.05;
        pos[3 * i] = r * x;
        pos[3 * i + 1] = r * (y * Math.cos(tilt) - z * Math.sin(tilt));
        pos[3 * i + 2] = r * (y * Math.sin(tilt) + z * Math.cos(tilt));
        const c = tint[Math.floor(random() * tint.length)];
        const b = brightness * (0.35 + 0.65 * random() ** 2);
        col[3 * i] = c.r * b; col[3 * i + 1] = c.g * b; col[3 * i + 2] = c.b * b;
      }
      const geo = new THREE.BufferGeometry();
      geo.setAttribute("position", new THREE.BufferAttribute(pos, 3));
      geo.setAttribute("color", new THREE.BufferAttribute(col, 3));
      const mat = new THREE.PointsMaterial({
        size, sizeAttenuation: false, vertexColors: true, depthWrite: false,
        transparent: true, blending: THREE.AdditiveBlending,
      });
      this.scene.add(new THREE.Points(geo, mat));
    };
    layer(9000, 1.1, 0.45);
    layer(700, 1.8, 0.75);
    layer(60, 2.8, 1.0);
  }

  private addBody(body: Body): void {
    const mesh = new BodyMesh(body, this.up);
    this.scene.add(mesh.group);

    let light: THREE.PointLight | null = null;
    let corona: THREE.Sprite | null = null;
    if (body.kind === "star") {
      // No falloff with distance (outer planets stay visible); optionally a range,
      // so in a multiple system each star lights only its own neighbourhood.
      light = new THREE.PointLight(0xffffff, 3.2, body.lightRange, 0);
      this.scene.add(light);
      corona = new THREE.Sprite(new THREE.SpriteMaterial({
        map: glowTexture(256, 0.08, 2.0),
        color: body.name === "Sun" ? 0xff9d3c : body.color,
        transparent: true, opacity: 0.3,
        blending: THREE.AdditiveBlending, depthWrite: false, sizeAttenuation: false,
      }));
      corona.scale.setScalar(0.12 * mesh.minPx / 15);
      this.scene.add(corona);
      this.glowing.add(corona);
      this.glowing.add(mesh.group);
    }

    const div = document.createElement("div");
    div.className = `label label-${body.kind}`;
    div.textContent = body.name;
    div.style.color = body.color;
    const label = new CSS2DObject(div);
    label.center.set(0, 0.5); // text starts just right of the body
    mesh.group.add(label);

    let orbit: THREE.Line | null = null;
    if (body.orbitCenter.length) {
      const geo = new THREE.BufferGeometry();
      geo.setAttribute("position", new THREE.BufferAttribute(new Float32Array(3 * ORBIT_POINTS), 3));
      const Kind = body.kind === "interstellar" ? THREE.Line : THREE.LineLoop;
      orbit = new Kind(geo, new THREE.LineBasicMaterial({
        color: body.color, transparent: true, opacity: ORBIT_OPACITY[body.kind], depthWrite: false,
      }));
      orbit.frustumCulled = false;
      this.scene.add(orbit);
    }
    this.items.push({
      body, mesh, light, corona, label, orbit, orbitA: 0, orbitAnchor: new THREE.Vector3(),
      spread: 1, orbitBase: null,
    });
    if (body.satellite) {
      const a = Math.cbrt(body.mu * (body.period / (2 * Math.PI)) ** 2);
      this.innermostMoonA.set(body.focus, Math.min(a, this.innermostMoonA.get(body.focus) ?? a));
    }
  }

  // -------------------------------------------------------------- updates

  /**
   * Body positions (AU from the display origin, index = body index) -> display
   * positions. Vertical exaggeration applies to z; moons keep their true
   * direction from their (exaggerated) planet, with distances spread out when
   * zoomed out (see MOON_SPREAD).
   */
  setPositions(positions: ArrayLike<number>[], zScale: number): void {
    // Hosts first (true positions, then binaries spread), then satellites around them.
    for (const it of this.items) {
      if (it.body.satellite) continue;
      const p = positions[it.body.index];
      it.mesh.group.position.set(p[0], p[1], p[2] * zScale);
      it.spread = 1;
    }
    if (this.spreadMoons) for (const pair of this.binaries) this.spreadBinary(...pair);
    for (const it of this.items) {
      const p = positions[it.body.index];
      const f = it.body.focus;
      if (it.body.satellite) {
        const host = this.items[f].mesh.group.position;
        const q = positions[f];
        const dx = p[0] - q[0], dy = p[1] - q[1], dz = p[2] - q[2];
        const pxPerAu = 1 / auPerPixel(this.camera, host, window.innerHeight);
        const k = this.moonScale(f, Math.hypot(dx, dy, dz), pxPerAu);
        it.mesh.group.position.set(host.x + k * dx, host.y + k * dy, host.z + k * dz);
      }
      it.light?.position.copy(it.mesh.group.position);
      it.corona?.position.copy(it.mesh.group.position);
    }
  }

  /**
   * Orbit (ellipse, or open hyperbola) of body ``i`` as a flat xyz array
   * relative to what it orbits; drawn scaled by the body's ``orbitScale``
   * about its ``orbitCenter`` (see Body). ``at``: the body's current position
   * on it (same frame), which becomes the line's local origin.
   */
  setOrbit(i: number, points: ArrayLike<number>, a: number, zScale: number, at: ArrayLike<number>): void {
    const it = this.items[i];
    if (!it.orbit) return;
    const attr = it.orbit.geometry.getAttribute("position") as THREE.BufferAttribute;
    const arr = attr.array as Float32Array;
    it.orbitA = a;
    if (it.body.satellite) {
      it.orbitBase = Float32Array.from(points); // spread and written every frame
      return;
    }
    const s = it.body.orbitScale;
    it.orbitAnchor.set(at[0] * s, at[1] * s, at[2] * s * zScale);
    for (let k = 0; k < points.length; k += 3) {
      arr[k] = (points[k] - at[0]) * s;
      arr[k + 1] = (points[k + 1] - at[1]) * s;
      arr[k + 2] = (points[k + 2] - at[2]) * s * zScale;
    }
    attr.needsUpdate = true;
  }

  /** Push binary stars i and j apart about their barycenter if they'd overlap on screen. */
  private spreadBinary(i: number, j: number, a: number): void {
    const pi = this.items[i].mesh.group.position, pj = this.items[j].mesh.group.position;
    const wi = this.items[i].body.gm, wj = this.items[j].body.gm;
    const center = pi.clone().multiplyScalar(wi).addScaledVector(pj, wj).divideScalar(wi + wj);
    const r = pi.distanceTo(pj);
    if (r <= 0) return;
    const truePx = r / auPerPixel(this.camera, center, window.innerHeight);
    const { discs, gapPx, minPx, shape } = BINARY_SPREAD;
    const discPx = this.items[i].mesh.pixelRadius + this.items[j].mesh.pixelRadius;
    const wantPx = Math.max(minPx, discs * discPx + gapPx) * (r / a) ** shape;
    const k = Math.max(1, wantPx / truePx);
    if (k === 1) return;
    for (const p of [pi, pj]) p.sub(center).multiplyScalar(k).add(center);
    this.items[i].spread = k;
    this.items[j].spread = k;
  }

  /** Display scale factor for a moon at true distance ``r`` [AU] from planet ``host``. */
  private moonScale(host: number, r: number, pxPerAu: number): number {
    if (!this.spreadMoons || r <= 0) return 1;
    const aMin = this.innermostMoonA.get(host)!;
    const octaves = Math.log2(Math.max(r, 0.5 * aMin) / aMin);
    const { gapPx, pxPerOctave, maxOctaves, pxPerExtraOctave } = MOON_SPREAD;
    const spreadPx = this.items[host].mesh.pixelRadius + gapPx +
      pxPerOctave * Math.min(octaves, maxOctaves) +
      pxPerExtraOctave * Math.max(0, octaves - maxOctaves);
    const truePx = r * pxPerAu;
    return Math.max(truePx, spreadPx) / truePx;
  }

  setSpreadMoons(v: boolean): void {
    this.spreadMoons = v;
  }

  /** Displayed position of body ``i``; -1 is the display origin. */
  bodyPosition(i: number): THREE.Vector3 {
    return i < 0 ? this.originPoint : this.items[i].mesh.group.position;
  }

  /** GM-weighted center of the displayed positions of ``indices``. */
  private centerOf(indices: number[], out: THREE.Vector3): THREE.Vector3 {
    out.set(0, 0, 0);
    let total = 0;
    for (const j of indices) total += this.items[j].body.gm;
    for (const j of indices) {
      const w = total > 0 ? this.items[j].body.gm / total : 1 / indices.length;
      out.addScaledVector(this.items[j].mesh.group.position, w);
    }
    return out;
  }

  setPlanetSize(scale: number): void {
    this.sizeScale = scale;
  }

  /** Allow zooming in to just above the true surface of the followed body (-1: the origin). */
  setFocusBody(index: number): void {
    this.controls.minDistance = index < 0 ? 0.01 : this.items[index].mesh.radiusAu * 1.6;
  }

  setGlow(strength: number): void {
    this.bloom.strength = strength;
  }

  setLabelsVisible(v: boolean): void {
    this.labelsVisible = v;
  }

  setOrbitsVisible(v: boolean): void {
    this.orbitsVisible = v;
  }

  setKindVisible(kind: Kind, visible: boolean): void {
    if (visible) this.hiddenKinds.delete(kind);
    else this.hiddenKinds.add(kind);
  }

  /** Per-frame: body sizes, moon orientation, orbit placement and fading. */
  private updateBodies(): void {
    const h = window.innerHeight;
    for (const it of this.items) {
      const { body, mesh, orbit } = it;
      const shown = !this.hiddenKinds.has(body.kind);
      mesh.group.visible = shown;
      if (!shown) {
        if (orbit) orbit.visible = false;
        continue;
      }
      mesh.updateScale(this.camera, h, this.sizeScale);
      let systemFade = 1;
      if (body.satellite) {
        const host = this.items[body.focus].mesh.group.position;
        mesh.faceToward(host);
        if (this.spreadMoons) {
          // Hide spread-out moon systems when the planet itself is crowded near the origin.
          const helioPx = host.length() / auPerPixel(this.camera, host, h);
          systemFade = THREE.MathUtils.smoothstep(helioPx, ...MOON_SYSTEM_FADE_PX);
          mesh.group.visible = systemFade > 0.05;
        }
      }
      if (orbit) {
        // Binary stars: the orbit is spread with the stars (same barycenter, same factor).
        this.centerOf(body.orbitCenter, orbit.position).addScaledVector(it.orbitAnchor, it.spread);
        orbit.scale.setScalar(it.spread);
        const focus = body.focus >= 0 ? this.items[body.focus].mesh.group.position : null;
        let opacity = ORBIT_OPACITY[body.kind];
        if (body.satellite && focus) {
          const pxPerAu = 1 / auPerPixel(this.camera, focus, h);
          if (this.spreadMoons) {
            opacity *= systemFade;
          } else {
            const [lo, hi] = MOON_ORBIT_FADE_PX;
            opacity *= THREE.MathUtils.smoothstep(it.orbitA * pxPerAu, lo, hi);
          }
          if (it.orbitBase && opacity > 0.003) this.writeMoonOrbit(it, pxPerAu);
        }
        (orbit.material as THREE.LineBasicMaterial).opacity = opacity;
        orbit.visible = this.orbitsVisible && opacity > 0.003;
      }
    }
  }

  /** Moon orbit with the same distance spreading as the moon itself. */
  private writeMoonOrbit(it: Item, pxPerAu: number): void {
    const base = it.orbitBase!;
    const attr = it.orbit!.geometry.getAttribute("position") as THREE.BufferAttribute;
    const arr = attr.array as Float32Array;
    for (let k = 0; k < base.length; k += 3) {
      const s = this.moonScale(it.body.focus, Math.hypot(base[k], base[k + 1], base[k + 2]), pxPerAu);
      arr[k] = base[k] * s;
      arr[k + 1] = base[k + 1] * s;
      arr[k + 2] = base[k + 2] * s;
    }
    attr.needsUpdate = true;
  }

  /** Show labels by priority, hiding any that would overlap one already shown. */
  private declutterLabels(): void {
    const w = window.innerWidth / 2;
    const h = window.innerHeight / 2;
    const placed: [number, number][] = [];
    const ndc = new THREE.Vector3();
    for (const it of this.labelOrder) {
      const { label, body, mesh } = it;
      let show = this.labelsVisible && !this.hiddenKinds.has(body.kind);
      if (show && body.satellite) {
        // Only label moons once their orbit is clearly separated from the planet.
        const focus = this.items[body.focus].mesh.group.position;
        show = it.orbitA / auPerPixel(this.camera, focus, window.innerHeight) > MOON_LABEL_MIN_PX;
      }
      if (show) {
        label.getWorldPosition(ndc).project(this.camera);
        const x = ndc.x * w;
        const y = ndc.y * h;
        show = ndc.z < 1 &&
          placed.every(([px, py]) => Math.hypot(px - x, py - y) > LABEL_MIN_SEPARATION_PX);
        if (show) placed.push([x, y]);
      }
      label.visible = show;
      const pad = `${Math.round(mesh.pixelRadius + 5)}px`;
      if (show && label.element.style.paddingLeft !== pad) label.element.style.paddingLeft = pad;
    }
  }

  // --------------------------------------------------------------- camera

  /**
   * Move the camera to a preset direction (and distance, if given) from the
   * current target: smoothly, or at once with ``instant``.
   */
  setView(view: ViewPreset, instant = false): void {
    const offset = this.camera.position.clone().sub(this.controls.target);
    const to = new THREE.Vector3(...view.direction).normalize()
      .multiplyScalar(view.distance ?? offset.length());
    if (instant) {
      this.camera.position.copy(this.controls.target).add(to);
      this.tween = null;
    } else {
      this.tween = { from: offset, to, start: performance.now(), duration: 1100 };
    }
  }

  /** Start following a new target; the camera eases onto it (centering it). */
  refocus(): void {
    this.followBlend = 0;
    this.followLast = null;
  }

  /**
   * Move the camera with the followed body. While easing in (after refocus)
   * the view centers on it; after that the camera moves by the body's motion
   * only, so a pan away from it is kept (the view travels with the body).
   */
  follow(target: THREE.Vector3, realDt: number): void {
    let delta: THREE.Vector3;
    if (this.followBlend < 1) {
      this.followBlend = Math.min(1, this.followBlend + realDt / 0.8);
      const k = this.followBlend < 1 ? 0.15 + 0.85 * this.followBlend ** 3 : 1;
      delta = target.clone().sub(this.controls.target).multiplyScalar(k);
    } else {
      delta = this.followLast ? target.clone().sub(this.followLast) : new THREE.Vector3();
    }
    this.followLast = (this.followLast ?? new THREE.Vector3()).copy(target);
    this.controls.target.add(delta);
    this.camera.position.add(delta);
  }

  // --------------------------------------------------------------- frame

  render(): void {
    if (this.tween) {
      const { from, to, start, duration } = this.tween;
      const u = Math.min(1, (performance.now() - start) / duration);
      const e = u < 0.5 ? 4 * u ** 3 : 1 - (-2 * u + 2) ** 3 / 2; // easeInOutCubic
      // Interpolate direction and distance separately for a smooth arc.
      const dir = from.clone().normalize().lerp(to.clone().normalize(), e).normalize();
      const len = Math.exp(THREE.MathUtils.lerp(Math.log(from.length()), Math.log(to.length()), e));
      this.camera.position.copy(this.controls.target).addScaledVector(dir, len);
      if (u >= 1) this.tween = null;
    }

    this.controls.update();
    this.updateBodies();
    this.declutterLabels();
    if (this.selected) {
      const size = `${Math.round(2 * this.selected.mesh.pixelRadius + 12)}px`;
      const st = this.selectRing.element.style;
      if (st.width !== size) {
        st.width = size;
        st.height = size;
      }
    }

    // Bloom pass with everything except the stars hidden (lights stay on).
    const children = this.scene.children;
    const shown = children.map((o) => o.visible);
    children.forEach((o) => {
      if (!(o instanceof THREE.Light) && !this.glowing.has(o)) o.visible = false;
    });
    this.bloomComposer.render();
    children.forEach((o, i) => (o.visible = shown[i]));
    this.finalComposer.render();
    this.labelRenderer.render(this.scene, this.camera);
  }

  private resize(): void {
    const w = window.innerWidth;
    const h = window.innerHeight;
    this.camera.aspect = w / h;
    this.camera.updateProjectionMatrix();
    this.renderer.setSize(w, h);
    this.bloomComposer.setSize(w, h);
    this.finalComposer.setSize(w, h);
    this.bloom.resolution.set(w, h);
    this.labelRenderer.setSize(w, h);
  }
}
