"""Build the local star-name table from the HYG database.

Reads the HYG v3 catalogue (Hipparcos / Yale Bright Star / Gliese,
119,626 rows) and writes ``data/star_names.json``: every star that
has a proper name, a Bayer designation or a Flamsteed number, with
its J2000 position propagated to epoch 2016.0 (the Gaia DR3 epoch
the Tetra3rs catalog uses) and a display name.

Display name rules
------------------
- A proper name wins: ``Vega``, ``Sirius``, ``Betelgeuse``.
- Otherwise a Bayer designation: ``alpha`` + constellation, e.g.
  ``alpha Lyr`` is rendered as ``α Lyr``; ``The-1`` (theta-1) as
  ``θ¹ Ori``.
- Otherwise a Flamsteed number: ``42 Ori``.
- A curated Chinese name is attached for the best-known stars
  (``织女星`` for Vega, ``天狼星`` for Sirius, ...), keyed by the
  English proper name. Keys that match no HYG proper name are
  reported so the map stays honest. Stars with no HYG proper
  name take a Chinese name from ``CHINESE_NAMES_BY_DESIG``,
  keyed by Bayer/Flamsteed designation string instead.
- Each entry also carries the HYG B-V colour index (``bv``),
  so ``match_image.py`` can widen its V-vs-G magnitude check
  for red stars, whose Gaia G is much brighter than V.

The table is deliberately small (~3,400 stars): only stars with a
name are kept. ``match_image.py`` looks names up by Hipparcos
number (Tetra3rs uses negative Hipparcos ids for the brightest
stars) or, for Gaia ids, by nearest position within 20 arcsec
with a magnitude check.

Usage
-----
    python scripts/build_name_table.py [--input data/hyg_v38.csv.gz]
                                       [--output data/star_names.json]

Source: https://github.com/astronexus/HYG-Database
(hyg/v3/hyg_v38.csv.gz, downloaded 2026-12-10, kept in data/).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
from pathlib import Path

GREEK = {
    "alp": "α", "bet": "β", "gam": "γ", "del": "δ", "eps": "ε",
    "zet": "ζ", "eta": "η", "the": "θ", "iot": "ι", "kap": "κ",
    "lam": "λ", "mu": "μ", "nu": "ν", "xi": "ξ", "omi": "ο",
    "pi": "π", "rho": "ρ", "sig": "σ", "tau": "τ", "ups": "υ",
    "phi": "φ", "chi": "χ", "psi": "ψ", "ome": "ω",
}
SUPERSCRIPT = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")

# Curated Chinese names for the best-known stars, keyed by the
# English proper name exactly as it appears in HYG. Only names
# from the traditional Chinese star system that are unambiguous
# for the star in question are listed here.
CHINESE_NAMES = {
    "Sirius": "天狼星",
    "Canopus": "老人星",
    "Arcturus": "大角星",
    "Vega": "织女星",
    "Capella": "五车二",
    "Rigel": "参宿七",
    "Procyon": "南河三",
    "Achernar": "水委一",
    "Betelgeuse": "参宿四",
    "Altair": "牛郎星",
    "Aldebaran": "毕宿五",
    "Antares": "心宿二",
    "Spica": "角宿一",
    "Pollux": "北河三",
    "Fomalhaut": "北落师门",
    "Deneb": "天津四",
    "Regulus": "轩辕十四",
    "Castor": "北河二",
    "Bellatrix": "参宿五",
    "Alnilam": "参宿二",
    "Alnitak": "参宿一",
    "Mintaka": "参宿三",
    "Saiph": "参宿六",
    "Alpheratz": "壁宿二",
    "Mirach": "奎宿九",
    "Algenib": "壁宿一",
    "Polaris": "北极星",
    "Acrux": "十字架一",
    "Mimosa": "十字架二",
    "Gacrux": "十字架三",
    "Rigil Kentaurus": "南门二",
    "Hadar": "马腹一",
    "Alcyone": "昴宿六",
    "Mirfak": "天船三",
    "Dubhe": "天枢",
    "Merak": "天璇",
    "Phecda": "天玑",
    "Megrez": "天权",
    "Alioth": "玉衡",
    "Mizar": "开阳",
    "Alkaid": "摇光",
    "Alphard": "星宿一",
    "Algol": "大陵五",
    "Hamal": "娄宿三",
    "Menkar": "天囷一",
    "Diphda": "土司空",
    "Alhena": "井宿三",
    "Mirzam": "军市一",
    "Wezen": "弧矢一",
    "Adhara": "弧矢七",
    "Aludra": "弧矢二",
    "Thuban": "右枢",
    "Eltanin": "天棓四",
    "Rastaban": "天棓三",
    "Algieba": "轩辕二",
    "Denebola": "五帝座一",
    "Vindemiatrix": "东上相",
    "Caph": "王良一",
    "Schedar": "王良四",
    "Ruchbah": "王良三",
    "Sadr": "天津一",
    "Tarazed": "河鼓一",
    "Alshain": "河鼓三",
}


# Curated Chinese names keyed by Bayer/Flamsteed designation
# string, for stars with no HYG proper name (the dict above
# cannot reach them). Delta2 Lyrae has no HYG proper name
# (proper == "", bayer == "Del-2"); the IAU named it Jiantai
# in June 2026, after the Chinese asterism 建台.
CHINESE_NAMES_BY_DESIG = {
    "δ² Lyr": "建台",
}


def bayer_designation(bayer: str, con: str) -> str | None:
    """Render a HYG Bayer value like 'Alp' or 'The-1' as 'α Lyr'."""
    match = re.match(r"^([A-Za-z]+)-?(\d*)$", bayer.strip())
    if not match:
        return None
    letter = GREEK.get(match.group(1).lower())
    if letter is None:
        return None
    suffix = match.group(2).translate(SUPERSCRIPT) if match.group(2) else ""
    return f"{letter}{suffix} {con}"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", default="data/hyg_v38.csv.gz",
        help="HYG csv.gz input, default data/hyg_v38.csv.gz",
    )
    parser.add_argument(
        "--output", default="data/star_names.json",
        help="Output JSON path, default data/star_names.json",
    )
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    in_path = Path(args.input)
    if not in_path.is_absolute():
        in_path = root / in_path
    out_path = Path(args.output)
    if not out_path.is_absolute():
        out_path = root / out_path

    entries: list[dict] = []
    seen_hip: dict[int, dict] = {}
    n_rows = n_proper = n_bayer = n_flam = 0
    with gzip.open(in_path, "rt", newline="") as handle:
        for row in csv.DictReader(handle):
            n_rows += 1
            proper = (row.get("proper") or "").strip()
            bayer = (row.get("bayer") or "").strip()
            flam = (row.get("flam") or "").strip()
            con = (row.get("con") or "").strip()
            if proper == "Sol":
                continue
            if not (proper or bayer or flam):
                continue
            if proper:
                n_proper += 1
            if bayer:
                n_bayer += 1
            if flam:
                n_flam += 1
            desig = None
            if bayer:
                desig = bayer_designation(bayer, con)
            if desig is None and flam and con:
                desig = f"{flam} {con}"
            name = proper if proper else desig
            if name is None:
                continue
            try:
                ra_deg = math.degrees(float(row["rarad"]))
                dec_deg = math.degrees(float(row["decrad"]))
                mag = float(row["mag"]) if row.get("mag") else None
                pmra = float(row["pmra"]) if row.get("pmra") else 0.0
                pmdec = float(row["pmdec"]) if row.get("pmdec") else 0.0
            except (ValueError, KeyError):
                continue
            # Propagate J2000.0 -> 2016.0 (Gaia DR3 epoch), 16 years.
            # pmra/pmdec are mas/yr; pmra is along RA, so divide by
            # cos(dec). Most named stars move <1"/yr, so this is a
            # sub-arcsecond correction except for a few fast movers
            # (Arcturus ~2"/yr, Sirius ~1.3"/yr).
            cos_dec = max(math.cos(math.radians(dec_deg)), 1e-6)
            ra_deg += pmra * 16.0 / (3.6e6 * cos_dec)
            dec_deg += pmdec * 16.0 / 3.6e6
            hip = None
            if row.get("hip"):
                try:
                    hip = int(row["hip"])
                except ValueError:
                    hip = None
            entry = {
                "name": name,
                "zh": CHINESE_NAMES.get(proper) if proper
                      else CHINESE_NAMES_BY_DESIG.get(desig),
                "desig": desig if proper else None,
                "hip": hip,
                "ra": round(ra_deg % 360.0, 6),
                "dec": round(dec_deg, 6),
                "mag": mag,
                "bv": float(row["ci"]) if row.get("ci") else None,
            }
            # Dedupe by Hipparcos number, keeping the brightest row
            # (HYG lists some stars twice, e.g. components).
            if hip is not None:
                prev = seen_hip.get(hip)
                if prev is not None:
                    if (mag is not None and prev.get("mag") is not None
                            and mag < prev["mag"]):
                        prev.update(entry)
                    continue
                seen_hip[hip] = entry
            entries.append(entry)

    entries.sort(key=lambda e: (e["mag"] is None, e["mag"] or 99.0))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        json.dumps(
            {
                "source": "HYG v38, https://github.com/astronexus/HYG-Database "
                          "(hyg/v3/hyg_v38.csv.gz); positions propagated "
                          "from J2000.0 to epoch 2016.0",
                "count": len(entries),
                "entries": entries,
            },
            indent=1, ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    all_names = {e["name"] for e in entries}
    unmatched = sorted(
        [key for key in CHINESE_NAMES if key not in all_names]
        + [key for key in CHINESE_NAMES_BY_DESIG
           if key not in all_names]
    )
    print(f"rows: {n_rows}, proper: {n_proper}, bayer: {n_bayer}, "
          f"flam: {n_flam}, named entries: {len(entries)}")
    print(f"wrote {out_path}")
    if unmatched:
        print("Chinese-name keys with no HYG proper-name match "
              f"(fix or drop): {unmatched}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
