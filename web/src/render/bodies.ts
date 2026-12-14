import * as THREE from "three";

import type { Body, Kind } from "../sim/system";

/**
 * Sun-lit spheres for every body: textured where a real map exists (Sun,
 * planets, the Moon), plain coloured spheres otherwise.
 *
 * True sizes are far below a pixel at solar-system scale, so each body keeps a
 * minimum on-screen radius and only reaches its true size when the camera is
 * close. Spin axes use the IAU pole directions from the data file (correct
 * axial tilts, Saturn's ring plane, Uranus on its side). Moons are tidally
 * locked: their prime meridian is turned toward their planet.
 */

const KM_PER_AU = 149597870.7;
const R_SUN_KM = 695700; // IAU nominal solar radius

const TEXTURES: Record<string, string> = {
  Sun: "sun.jpg", Mercury: "mercury.jpg", Venus: "venus.jpg", Earth: "earth.jpg",
  Mars: "mars.jpg", Jupiter: "jupiter.jpg", Saturn: "saturn.jpg", Uranus: "uranus.jpg",
  Neptune: "neptune.jpg", Moon: "moon.jpg",
};

const RINGS: Record<string, { innerKm: number; outerKm: number; texture: string }> = {
  Saturn: { innerKm: 74500, outerKm: 140220, texture: "saturn_ring.png" },
};

/** Minimum on-screen radius [px] at planet size 1x. */
const MIN_PX: Record<string, number> = {
  Sun: 15, Mercury: 5, Venus: 7, Earth: 7.5, Mars: 6, Jupiter: 13, Saturn: 11, Uranus: 9,
  Neptune: 9, Moon: 3.5, Pluto: 4.5,
};
const MIN_PX_BY_KIND: Record<Kind, number> = {
  star: 15, planet: 6, moon: 2.5, dwarf: 3.5, asteroid: 2.5, comet: 3, interstellar: 3,
};

/** Size relative to the Sun used for star display, sqrt(R / R_sun), within limits. */
function starScale(radiusKm: number): number {
  return THREE.MathUtils.clamp(Math.sqrt(radiusKm / R_SUN_KM), 0.35, 1.15);
}

/** Minimum on-screen radius of a star: the Sun's 15 px, scaled gently with its radius. */
function starMinPx(radiusKm: number): number {
  return Math.max(6, 15 * starScale(radiusKm));
}

/**
 * Display colour of an untextured star. Brightness above 1 drives the bloom;
 * it is set so a Sun-sized star glows like the textured Sun (whose material
 * colour (1.9, 1.55, 1.15) times its mean texel (0.95, 0.53, 0.16) has
 * luminance ~1.0), scaled by starScale: a red dwarf glows far less. A display
 * choice, not photometry.
 */
function starColor(hex: string, radiusKm: number): THREE.Color {
  const c = new THREE.Color(hex);
  const luminance = 0.2126 * c.r + 0.7152 * c.g + 0.0722 * c.b;
  return c.multiplyScalar(starScale(radiusKm) / luminance);
}

const sphereGeometry = new THREE.SphereGeometry(1, 64, 40);
const textureLoader = new THREE.TextureLoader();

function loadTexture(name: string): THREE.Texture {
  const tex = textureLoader.load(`${import.meta.env.BASE_URL}textures/${name}`);
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.anisotropy = 8;
  return tex;
}

/** Flat ring in the body's equatorial plane, radii in units of the body radius. */
function ringMesh(inner: number, outer: number, texture: string): THREE.Mesh {
  const geo = new THREE.RingGeometry(inner, outer, 160, 1);
  // Map texture u from the inner edge (0) to the outer edge (1).
  const pos = geo.getAttribute("position");
  const uv = geo.getAttribute("uv");
  for (let i = 0; i < pos.count; i++) {
    const r = Math.hypot(pos.getX(i), pos.getY(i));
    uv.setXY(i, (r - inner) / (outer - inner), 0.5);
  }
  geo.rotateX(-Math.PI / 2); // ring normal +Z -> +Y (the body's spin axis)
  const mat = new THREE.MeshLambertMaterial({
    map: loadTexture(texture),
    side: THREE.DoubleSide,
    transparent: true,
  });
  return new THREE.Mesh(geo, mat);
}

export class BodyMesh {
  /** Positioned at the body's center; scaled to the displayed radius. */
  readonly group = new THREE.Group();
  readonly radiusAu: number;
  readonly minPx: number;
  /** Current on-screen radius in pixels (after the last updateScale). */
  pixelRadius = 0;
  private readonly spin = new THREE.Group();
  private readonly mesh: THREE.Mesh;

  /** ``up``: spin axis to use when the body's pole is unknown. */
  constructor(body: Body, up: THREE.Vector3) {
    this.radiusAu = body.radiusKm / KM_PER_AU;
    this.minPx = MIN_PX[body.name] ??
      (body.kind === "star" ? starMinPx(body.radiusKm) : MIN_PX_BY_KIND[body.kind]);

    const texture = TEXTURES[body.name];
    const material = body.kind === "star"
      ? new THREE.MeshBasicMaterial({
        map: texture ? loadTexture(texture) : null,
        // > 1 so stars drive the bloom; the Sun's texture carries its own colour.
        color: texture ? new THREE.Color(1.9, 1.55, 1.15)
          : starColor(body.color, body.radiusKm),
      })
      : new THREE.MeshLambertMaterial({
        map: texture ? loadTexture(texture) : null,
        color: texture ? 0xffffff : body.color,
      });
    this.mesh = new THREE.Mesh(sphereGeometry, material);

    // Sphere poles are along +Y: rotate +Y onto the true spin axis (the scene's up if unknown).
    const pole = body.poleVector ? new THREE.Vector3(...body.poleVector).normalize() : up.clone();
    this.spin.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), pole);
    this.spin.add(this.mesh);
    const ring = RINGS[body.name];
    if (ring) {
      const r = body.radiusKm;
      this.spin.add(ringMesh(ring.innerKm / r, ring.outerKm / r, ring.texture));
    }
    this.group.add(this.spin);
  }

  /** Scale to max(true size, minimum on-screen size) for the current camera. */
  updateScale(camera: THREE.PerspectiveCamera, viewportHeight: number, sizeScale: number): void {
    const auPerPx = auPerPixel(camera, this.group.position, viewportHeight);
    const radius = Math.max(this.radiusAu, this.minPx * sizeScale * auPerPx);
    this.group.scale.setScalar(radius);
    this.pixelRadius = radius / auPerPx;
  }

  /** Turn the body about its spin axis so its prime meridian faces ``target`` (tidal locking). */
  faceToward(target: THREE.Vector3): void {
    const local = target.clone().sub(this.group.position)
      .applyQuaternion(this.spin.quaternion.clone().invert());
    // Longitude 0 of an equirectangular map sits on the sphere's +X axis.
    this.mesh.rotation.y = Math.atan2(-local.z, local.x);
  }
}

/** Size of one pixel, in AU, at ``point`` for the current camera. */
export function auPerPixel(
  camera: THREE.PerspectiveCamera, point: THREE.Vector3, viewportHeight: number,
): number {
  const dist = camera.position.distanceTo(point);
  return (2 * dist * Math.tan(THREE.MathUtils.degToRad(camera.fov) / 2)) / viewportHeight;
}
