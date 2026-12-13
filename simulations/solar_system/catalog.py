"""Catalog of bodies for the full solar-system model (planets, moons, minor bodies).

Each entry gives the JPL Horizons target, mass (GM), size, colour, and for
planets with moons the oblateness term J2 that their moons feel.

Sources
-------
- GM of the Sun, Pluto system: JPL DE440 (Park et al. 2021, AJ 161, 105).
- GM of planets (body only) and moons: JPL Horizons physical data pages,
  from the JPL planetary/satellite ephemerides (DE440, JUP365, SAT441,
  URA111, NEP097).
- Phobos: Pätzold et al. 2014 (GM 7.087e-4); Deimos: Jacobson 2010 (9.62e-5).
- Small bodies: JPL Small-Body Database (sbdb.api) GM where measured; bodies
  without a measured mass are massless test particles (they feel gravity but
  exert none). Their pull on the planets is negligible.
- J2 and reference radii: Earth IERS 2010; Mars Genova et al. 2016;
  Jupiter Iess et al. 2018 (Juno); Saturn Iess et al. 2019 (Cassini);
  Uranus Jacobson 2014; Neptune Jacobson 2009.
- Spin poles (RA, Dec of the north pole, ICRF): IAU WGCCRE 2015 (Archinal et
  al. 2018). Moons without an entry are drawn with their planet's pole.
- Radii: Horizons / SBDB mean radii; rough values for Haumea, Sedna, Halley.
- Interstellar objects (massless, on hyperbolic orbits): sizes are rough.
  1I/ʻOumuamua ~100 m across (Jewitt et al. 2017); 2I/Borisov nucleus radius
  0.2-0.5 km (Jewitt et al. 2020); 3I/ATLAS nucleus radius <= 2.8 km (HST,
  Jewitt et al. 2025). JPL's orbit solutions for all three include
  non-gravitational accelerations, which this model omits (see
  interstellar.py for the effect).

Not modelled: Charon (Pluto is its system barycenter), comet outgassing,
relativistic terms other than the Sun's 1PN correction, the moons' own shapes,
J4 and higher harmonics.
"""

from __future__ import annotations

from dataclasses import dataclass

KINDS = ("star", "planet", "moon", "dwarf", "asteroid", "comet", "interstellar")


@dataclass(frozen=True)
class Body:
    name: str
    horizons: str  # Horizons COMMAND
    kind: str
    gm: float  # km^3/s^2; 0 = massless test particle
    radius_km: float
    color: str
    parent: str | None = None  # host planet, for moons
    pole: tuple[float, float] | None = None  # north pole RA, Dec [deg]
    j2: tuple[float, float] | None = None  # (J2, reference radius km), for hosts


BODIES: list[Body] = [
    Body("Sun", "10", "star", 132712440041.279419, 695700.0, "#ffd75e", pole=(286.13, 63.87)),
    # Planets (body centers, not system barycenters)
    Body("Mercury", "199", "planet", 22031.86855, 2439.4, "#b9b4ad", pole=(281.01, 61.41)),
    Body("Venus", "299", "planet", 324858.592, 6051.8, "#e8c27a", pole=(272.76, 67.16)),
    Body(
        "Earth",
        "399",
        "planet",
        398600.435436,
        6371.0,
        "#4f9df7",
        pole=(0.0, 90.0),
        j2=(1.08262545e-3, 6378.137),
    ),
    Body(
        "Mars",
        "499",
        "planet",
        42828.375662,
        3389.9,
        "#e0603a",
        pole=(317.68, 52.89),
        j2=(1.9555e-3, 3396.0),
    ),
    Body(
        "Jupiter",
        "599",
        "planet",
        126686531.9,
        69911.0,
        "#d9a066",
        pole=(268.06, 64.50),
        j2=(1.4696572e-2, 71492.0),
    ),
    Body(
        "Saturn",
        "699",
        "planet",
        37931206.234,
        58232.0,
        "#e9d58f",
        pole=(40.59, 83.54),
        j2=(1.6290573e-2, 60330.0),
    ),
    Body(
        "Uranus",
        "799",
        "planet",
        5793950.6103,
        25362.0,
        "#8fd8e0",
        pole=(257.31, -15.18),
        j2=(3.5107e-3, 25559.0),
    ),
    Body(
        "Neptune",
        "899",
        "planet",
        6835099.97,
        24624.0,
        "#5a7cf2",
        pole=(299.36, 43.46),
        j2=(3.4084e-3, 25225.0),
    ),
    # Moons
    Body("Moon", "301", "moon", 4902.800066, 1737.4, "#cfcfcf", "Earth", pole=(269.9949, 66.5392)),
    Body("Phobos", "401", "moon", 7.087e-4, 11.1, "#8a7a6a", "Mars"),
    Body("Deimos", "402", "moon", 9.62e-5, 6.2, "#a39480", "Mars"),
    Body("Io", "501", "moon", 5959.9155, 1821.5, "#e8d36a", "Jupiter"),
    Body("Europa", "502", "moon", 3202.7121, 1560.8, "#d8c8a8", "Jupiter"),
    Body("Ganymede", "503", "moon", 9887.8328, 2631.2, "#a89a8a", "Jupiter"),
    Body("Callisto", "504", "moon", 7179.2834, 2410.3, "#7a6e60", "Jupiter"),
    Body("Titan", "606", "moon", 8978.14, 2575.5, "#e0a84a", "Saturn"),
    Body("Rhea", "605", "moon", 153.94, 764.5, "#c8c4bc", "Saturn"),
    Body("Iapetus", "608", "moon", 120.52, 734.5, "#a08a6a", "Saturn"),
    Body("Dione", "604", "moon", 73.116, 562.5, "#d0d0d0", "Saturn"),
    Body("Titania", "703", "moon", 222.8, 788.9, "#b8aca0", "Uranus"),
    Body("Oberon", "704", "moon", 205.34, 761.4, "#9c8c80", "Uranus"),
    Body("Umbriel", "702", "moon", 85.40, 584.7, "#76716a", "Uranus"),
    Body("Ariel", "701", "moon", 83.43, 578.9, "#c0bcb8", "Uranus"),
    Body("Triton", "801", "moon", 1428.495, 1352.6, "#d8c0b8", "Neptune"),
    Body("Proteus", "808", "moon", 2.58, 208.0, "#8a8278", "Neptune"),
    Body("Nereid", "802", "moon", 0.0, 170.0, "#a0a0a0", "Neptune"),
    # Dwarf planets and other large trans-Neptunian objects
    Body("Pluto", "9", "dwarf", 975.5, 1188.3, "#d8b48c"),  # Pluto-Charon barycenter
    Body("Ceres", "1;", "dwarf", 62.6284, 469.7, "#a29d96"),
    Body("Eris", "136199;", "dwarf", 0.0, 1163.0, "#e8e8e8"),
    Body("Haumea", "136108;", "dwarf", 0.0, 780.0, "#e0e0ea"),
    Body("Makemake", "136472;", "dwarf", 0.0, 715.0, "#d89c74"),
    Body("Gonggong", "225088;", "dwarf", 0.0, 615.0, "#c46a50"),
    Body("Sedna", "90377;", "dwarf", 0.0, 500.0, "#c8503c"),
    # Asteroids
    Body("Vesta", "4;", "asteroid", 17.2882844, 261.4, "#b0a898"),
    Body("Pallas", "2;", "asteroid", 13.63, 256.5, "#9a9aa0"),
    Body("Hygiea", "10;", "asteroid", 7.0, 203.6, "#7a7a7a"),
    Body("Eros", "433;", "asteroid", 4.463e-4, 8.4, "#c09060"),
    Body("Bennu", "101955;", "asteroid", 4.8904e-9, 0.245, "#6a6a6a"),
    Body("Apophis", "99942;", "asteroid", 0.0, 0.17, "#a07860"),
    # Comets
    Body("Halley", "DES=1P;CAP;", "comet", 0.0, 5.5, "#8fe0ff"),
    # Interstellar objects (hyperbolic, passing through once)
    Body("1I/ʻOumuamua", "DES=1I;", "interstellar", 0.0, 0.05, "#e09a72"),
    Body("2I/Borisov", "DES=2I;", "interstellar", 0.0, 0.4, "#9fd0ff"),
    Body("3I/ATLAS", "DES=3I;", "interstellar", 0.0, 1.0, "#a8f0b8"),
]

BY_NAME = {b.name: b for b in BODIES}


def moons_of(planet: str) -> list[Body]:
    return [b for b in BODIES if b.parent == planet]


def pole_of(body: Body) -> tuple[float, float] | None:
    """Spin pole, falling back to the host planet's pole for moons."""
    if body.pole is None and body.parent is not None:
        return BY_NAME[body.parent].pole
    return body.pole
