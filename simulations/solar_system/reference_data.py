"""Published reference orbital data for every body (for display, not simulation).

The simulation's own (osculating) elements wobble as bodies perturb each
other. For the info cards we show standard published values instead:

- Planets: semi-major axis, eccentricity, inclination from Standish's J2000
  mean elements ("Keplerian Elements for Approximate Positions of the Major
  Planets", JPL SSD); sidereal period, mean orbital speed and obliquity from
  the JPL Horizons physical-data pages.
- Moons: semi-major axis, eccentricity, inclination (and its reference plane)
  from the JPL planetary satellite mean elements
  (https://ssd.jpl.nasa.gov/sats/elem/). The period is the *mean sidereal*
  period measured from the JPL ephemeris itself (the moon's average angular
  rate around its mean orbit over many orbits). The table's own "P" column is
  not the sidereal period for moons with fast-precessing orbits (it gives
  1.7627 d for Io, whose sidereal period is 1.7691 d).
- Asteroids: JPL Small-Body Database heliocentric osculating elements.
- Objects beyond Neptune (Pluto, dwarf planets, Sedna) and Halley's comet:
  *barycentric* osculating elements from JPL Horizons. For distant, slow
  bodies heliocentric elements are distorted by the Sun's own wobble around
  the barycenter (Sedna: 12,900 vs 11,400 years); barycentric elements are
  the standard for them.
- Interstellar objects: SBDB heliocentric osculating elements of their
  hyperbolic orbit (perihelion distance, eccentricity, inclination, time of
  perihelion). The hyperbolic excess speed v_inf = sqrt(GM_sun / |a|) is the
  speed the object would have far from the Sun; there is no period.

Results are cached in data/reference_elements.json (committed). Run with
--refresh to re-fetch.

Usage:
    uv run simulations/solar_system/reference_data.py [--refresh]
"""

from __future__ import annotations

import argparse
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

from catalog import BODIES, Body

CACHE = Path(__file__).parent / "data" / "reference_elements.json"
KM_PER_AU = 149597870.7

# Standish J2000 mean elements: a [AU], e, i [deg].
STANDISH_J2000 = {
    "Mercury": (0.38709927, 0.20563593, 7.00497902),
    "Venus": (0.72333566, 0.00677672, 3.39467605),
    "Earth": (1.00000261, 0.01671123, -0.00001531),
    "Mars": (1.52371034, 0.09339410, 1.84969142),
    "Jupiter": (5.20288700, 0.04838624, 1.30439695),
    "Saturn": (9.53667594, 0.05386179, 2.48599187),
    "Uranus": (19.18916464, 0.04725744, 0.77263783),
    "Neptune": (30.06992276, 0.00859048, 1.77004347),
}
STANDISH_SOURCE = "JPL SSD, Standish J2000 mean elements"

# Small-body database designations (Pluto is a barycenter in Horizons).
SBDB_ID = {
    "Pluto": "134340",
    "Halley": "1P",
    "1I/ʻOumuamua": "1I",
    "2I/Borisov": "2I",
    "3I/ATLAS": "3I",
}
# Bodies whose heliocentric aphelion exceeds this get barycentric elements.
BARYCENTRIC_BEYOND_AU = 30.0
ELEMENTS_EPOCH_JD = 2461000.5  # 2025-Sep-19 TDB, for the barycentric elements


def _get(url: str, **params: str) -> str:
    full = url + ("?" + urllib.parse.urlencode(params) if params else "")
    for attempt in range(4):
        try:
            with urllib.request.urlopen(full, timeout=60) as resp:
                return resp.read().decode()
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2 * 2**attempt)
    raise AssertionError("unreachable")


# ---------------------------------------------------------------------------
# Planets: Horizons physical data
# ---------------------------------------------------------------------------


def _horizons_planet(body: Body) -> dict:
    text = json.loads(
        _get(
            "https://ssd.jpl.nasa.gov/api/horizons.api",
            format="json",
            COMMAND=f"'{body.horizons}'",
            OBJ_DATA="YES",
            MAKE_EPHEM="NO",
        )
    )["result"]

    def find(pattern: str, what: str) -> re.Match:
        m = re.search(pattern, text, re.IGNORECASE)
        if not m:
            raise RuntimeError(f"could not find {what} for {body.name} in Horizons header")
        return m

    # "Sidereal orb. per. = 87.97 d", "Sidereal orb. per., d = 224.7",
    # "Mean sidereal orb per = 686.98 d"
    period = find(
        r"sidereal orb[^=\n]*?(?:,\s*d\s*=\s*([0-9.]+)|=\s*([0-9.]+)\s*d\b)", "sidereal period"
    )
    period_d = float(period.group(1) or period.group(2))
    # "Obliquity to orbit = 177.3 deg", "Obliquity to orbit, deg = 23.44", Mercury: "= 2.11'"
    obl = find(r"obliquity to orbit[^=\n]*=\s*([0-9.]+)\s*(')?", "obliquity")
    obliquity = float(obl.group(1)) / (60 if obl.group(2) else 1)
    # "Mean Orbit vel. km/s = 47.36", "Orbital speed, km/s = 29.79",
    # "Mean orbit velocity = 9.68 km/s"
    speed = find(r"orbit(?:al)?\s+(?:vel\.|velocity|speed)[^=\n]*=\s*([0-9.]+)", "orbital speed")

    a, e, i = STANDISH_J2000[body.name]
    return {
        "a_km": a * KM_PER_AU,
        "e": e,
        "i_deg": i,
        "i_ref": "ecliptic",
        "period_d": period_d,
        "speed_kms": float(speed.group(1)),
        "obliquity_deg": obliquity,
        "epoch": "J2000",
        "source": f"{STANDISH_SOURCE}; period, speed, obliquity: JPL Horizons",
    }


# ---------------------------------------------------------------------------
# Moons: JPL satellite mean elements table
# ---------------------------------------------------------------------------


def _satellite_table() -> dict[str, list[str]]:
    html = _get("https://ssd.jpl.nasa.gov/sats/elem/")

    def clean(cell: str) -> str:
        return " ".join(re.sub(r"<[^>]+>", " ", cell).replace("&nbsp;", " ").split())

    rows = {}
    for row in re.findall(r"<tr.*?</tr>", html, re.S):
        cells = [clean(c) for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.S)]
        # ID, Planet, Satellite, Code, Ephemeris, Frame, Epoch, a, e, w, M, i, node, P, ...
        if len(cells) >= 14 and cells[3].isdigit():
            rows.setdefault(cells[3], cells)  # first entry per Horizons code
    return rows


def _moon(body: Body, table: dict[str, list[str]]) -> dict:
    row = table.get(body.horizons)
    if row is None:
        raise RuntimeError(f"{body.name} ({body.horizons}) not in the JPL satellite table")
    frame = row[5].lower()
    host = next(b for b in BODIES if b.name == body.parent)
    return {
        "a_km": float(row[7]),
        "e": float(row[8]),
        "i_deg": float(row[11]),
        "i_ref": {"laplace": "laplace", "equatorial": "equator"}.get(frame, "ecliptic"),
        "period_d": _mean_sidereal_period(body.horizons, host.horizons, float(row[13])),
        "epoch": row[6],
        "source": f"JPL planetary satellite mean elements ({row[4]}); period: mean sidereal, "
        "measured from the JPL ephemeris",
    }


def _horizons_csv(command: str, center: str, ephem: str, **params: str) -> list[dict[str, str]]:
    """Rows of a Horizons CSV table as dicts keyed by column name."""
    text = json.loads(
        _get(
            "https://ssd.jpl.nasa.gov/api/horizons.api",
            format="json",
            COMMAND=f"'{command}'",
            OBJ_DATA="NO",
            MAKE_EPHEM="YES",
            EPHEM_TYPE=ephem,
            CENTER=f"'{center}'",
            REF_PLANE="ECLIPTIC",
            OUT_UNITS="KM-S",
            CSV_FORMAT="YES",
            TIME_TYPE="TDB",
            **params,
        )
    )["result"]
    if "$$SOE" not in text:
        raise RuntimeError(f"Horizons returned no data for {command}: {text[:500]}")
    header, body = text.split("$$SOE")
    cols = [c.strip() for c in header.strip().splitlines()[-2].split(",")]
    rows = []
    for line in body.split("$$EOE")[0].strip().splitlines():
        rows.append(dict(zip(cols, (v.strip() for v in line.split(",")), strict=False)))
    return rows


def _mean_sidereal_period(moon: str, host: str, approx_period: float) -> float:
    """Mean sidereal period [days] from the JPL ephemeris.

    Samples the moon's position relative to its planet ~20 times per orbit over
    many orbits, measures the angle swept around the mean orbit normal, and
    fits the average angular rate (over 100 orbits, at most 40 years, so periodic
    perturbations such as the Sun's on the Moon average out).
    """
    import numpy as np

    span = min(40 * 365.25, max(365.25, 100 * approx_period))
    step_min = max(1, round(approx_period / 20 * 1440))
    rows = _horizons_csv(
        moon,
        f"500@{host}",
        "VECTORS",
        START_TIME=f"'JD {ELEMENTS_EPOCH_JD}'",
        STOP_TIME=f"'JD {ELEMENTS_EPOCH_JD + span}'",
        STEP_SIZE=f"'{step_min} m'",
        VEC_TABLE="2",
    )
    t = np.array([float(r["JDTDB"]) for r in rows])
    r = np.array([[float(row[k]) for k in ("X", "Y", "Z")] for row in rows])
    v = np.array([[float(row[k]) for k in ("VX", "VY", "VZ")] for row in rows])
    normal = np.cross(r, v).mean(axis=0)
    normal /= np.linalg.norm(normal)
    e1 = np.cross(normal, [1.0, 0.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    angle = np.unwrap(np.arctan2(r @ e2, r @ e1))
    rate = np.polyfit(t - t[0], angle, 1)[0]  # rad/day, positive (prograde about the normal)
    return float(2 * np.pi / rate)


# ---------------------------------------------------------------------------
# Small bodies: SBDB
# ---------------------------------------------------------------------------


def _small_body(body: Body) -> dict:
    sstr = SBDB_ID.get(body.name, body.horizons.rstrip(";"))
    d = json.loads(_get("https://ssd-api.jpl.nasa.gov/sbdb.api", sstr=sstr, **{"full-prec": "1"}))
    el = {x["name"]: float(x["value"]) for x in d["orbit"]["elements"] if x["value"] is not None}
    epoch = d["orbit"]["epoch"]
    name = d["object"]["fullname"].strip()
    if el["e"] >= 1:
        return _hyperbolic(el, epoch, name)
    if el["a"] * (1 + el["e"]) > BARYCENTRIC_BEYOND_AU:
        return _barycentric(body, name)
    return {
        "a_km": el["a"] * KM_PER_AU,
        "e": el["e"],
        "i_deg": el["i"],
        "i_ref": "ecliptic",
        "period_d": el["per"],
        "epoch": f"JD {epoch} (osculating)",
        "source": f"JPL Small-Body Database ({d['object']['fullname'].strip()})",
    }


def _hyperbolic(el: dict[str, float], epoch: str, name: str) -> dict:
    """Unbound (interstellar) orbit: no period; perihelion and excess speed instead."""
    gm_sun = BODIES[0].gm  # km^3/s^2
    a_km = el["a"] * KM_PER_AU  # negative
    return {
        "a_km": a_km,
        "e": el["e"],
        "i_deg": el["i"],
        "i_ref": "ecliptic",
        "period_d": None,
        "q_km": el["q"] * KM_PER_AU,
        "v_inf_kms": (gm_sun / abs(a_km)) ** 0.5,
        "perihelion_jd_tdb": el["tp"],
        "epoch": f"JD {epoch} (osculating)",
        "source": f"JPL Small-Body Database ({name})",
    }


def _barycentric(body: Body, name: str) -> dict:
    """Osculating elements relative to the solar-system barycenter (JPL Horizons)."""
    row = _horizons_csv(body.horizons, "500@0", "ELEMENTS", TLIST=f"'{ELEMENTS_EPOCH_JD}'")[0]
    return {
        "a_km": float(row["A"]),
        "e": float(row["EC"]),
        "i_deg": float(row["IN"]),
        "i_ref": "ecliptic",
        "period_d": float(row["PR"]) / 86400,
        "epoch": f"JD {ELEMENTS_EPOCH_JD} (osculating, barycentric)",
        "source": f"JPL Horizons barycentric elements ({name})",
    }


# ---------------------------------------------------------------------------


def build(skip: frozenset[str] = frozenset()) -> dict[str, dict]:
    """Fetch reference data for every body except the Sun and those in ``skip``."""
    table = None
    out = {}
    for b in BODIES:
        if b.kind == "star" or b.name in skip:
            continue
        if b.kind == "planet":
            out[b.name] = _horizons_planet(b)
        elif b.kind == "moon":
            table = table or _satellite_table()
            out[b.name] = _moon(b, table)
        else:
            out[b.name] = _small_body(b)
        time.sleep(0.2)
    return out


def load(refresh: bool = False) -> dict[str, dict]:
    """Cached reference data; bodies missing from the cache are fetched and added."""
    cached = json.loads(CACHE.read_text()) if CACHE.exists() and not refresh else {}
    wanted = {b.name for b in BODIES if b.kind != "star"}
    if wanted <= cached.keys():
        return cached
    fetched = build(skip=frozenset(cached))
    data = {b.name: (cached | fetched)[b.name] for b in BODIES if b.name in wanted}
    CACHE.write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n")
    return data


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--refresh", action="store_true", help="re-fetch from JPL")
    data = load(parser.parse_args().refresh)
    for name, r in data.items():
        a = r["a_km"]
        a_txt = f"{a:,.0f} km" if abs(a) < 2e7 else f"{a / KM_PER_AU:.4f} AU"
        extra = f" tilt {r['obliquity_deg']:.2f} deg" if "obliquity_deg" in r else ""
        if r["period_d"]:
            motion = f"P={r['period_d']:12.4f} d"
        else:
            motion = f"v_inf={r['v_inf_kms']:.2f} km/s"
        print(
            f"{name:12} a={a_txt:>15}  e={r['e']:.4f}  i={r['i_deg']:7.2f} ({r['i_ref']:8})"
            f"  {motion}{extra}"
        )


if __name__ == "__main__":
    main()
