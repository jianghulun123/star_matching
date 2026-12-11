"""Draw labelled circles on a solved star photo.

A small reusable annotator for the star_matching skill: given the
original photo and a labels file (a JSON list of ``{name, pixel_x,
pixel_y}`` entries, as saved in the ``stars`` list of a
``*_result.json``), draw a gold circle around each star and its
name next to it. Used to correct the photo-5 annotation on
2026-12-10, when the local star-name table showed the star
labelled Bellatrix at (1852, 531) is really Alnilam.

Label language: a label shows its Chinese name when the star has
one, and its English name otherwise. The Chinese name comes from
the label's ``name_zh`` field when present, or from the local
star-name table (``data/star_names.json``) by matching the label's
English name or designation -- see ``enrich_labels()``. Stars with
no curated Chinese name (most Bayer/Flamsteed-only stars, nebulae
such as M42, clusters such as the Pleiades) keep their English
name. The label font is Noto Sans CJK, because DejaVu has no
Chinese glyphs and would draw boxes.

Label placement: by default the name goes to the right of the
circle. A label entry may carry ``dx`` / ``dy`` (pixels, relative
to the circle centre) and ``anchor`` (a PIL text anchor such as
``"la"`` or ``"ra"``) to move its text, which is how the crowded
Orion belt labels are kept readable. The same overrides can be
supplied in a separate JSON file with ``--overrides``, keyed by
the label's ``name``.

Usage
-----
    python scripts/annotate.py --image photo.jpg \
        --labels labels.json --out annotated.jpg

    python scripts/annotate.py --image photo.jpg \
        --labels star_photo5_result.json --labels-key stars \
        --out annotated.jpg

    python scripts/annotate.py --image photo.jpg \
        --labels star_photo5_result.json --labels-key stars \
        --overrides star_photo5_label_overrides.json \
        --out annotated.jpg
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

GOLD = (255, 215, 0)
RADIUS = 28

# Noto Sans CJK first: DejaVu (the previous font) has no Chinese
# glyphs, so a Chinese label drawn with it comes out as boxes.
FONT_PATHS = (
    "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc",
    "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    "/usr/share/fonts/TTF/DejaVuSans.ttf",
)

GREEK_WORDS = {
    "alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ",
    "epsilon": "ε", "zeta": "ζ", "eta": "η", "theta": "θ",
    "iota": "ι", "kappa": "κ", "lambda": "λ", "mu": "μ",
    "nu": "ν", "xi": "ξ", "pi": "π", "rho": "ρ", "sigma": "σ",
    "tau": "τ", "upsilon": "υ", "phi": "φ", "chi": "χ",
    "psi": "ψ", "omega": "ω",
}
SUPERSCRIPT = {"1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵"}
# Latin genitive constellation names -> the 3-letter abbreviation
# used in Bayer/Flamsteed designations.
GENITIVE = {
    "cygni": "Cyg", "cephei": "Cep", "orionis": "Ori",
    "cassiopeiae": "Cas", "andromedae": "And", "pegasi": "Peg",
    "aquilae": "Aql", "ophiuchi": "Oph", "scorpii": "Sco",
    "sagittarii": "Sgr", "capricorni": "Cap",
    "canis majoris": "CMa", "canis minoris": "CMi",
    "eridani": "Eri", "leporis": "Lep", "hydrae": "Hya",
    "columbae": "Col", "tauri": "Tau", "geminorum": "Gem",
    "aurigae": "Aur", "lyrae": "Lyr", "leonis": "Leo",
    "virginis": "Vir", "bootis": "Boo", "draconis": "Dra",
    "persei": "Per", "ceti": "Cet", "arietis": "Ari",
    "ursae majoris": "UMa", "ursae minoris": "UMi",
}


def load_font(size: int = 28):
    for path in FONT_PATHS:
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def label_text(label: dict) -> str:
    """Chinese name when the label has one, else the English name.

    The English fallback drops a trailing parenthetical
    designation, so 'Nunki (sigma Sgr)' draws as 'Nunki' and
    'Pleiades (M45)' as 'Pleiades': the designation is still in
    the result JSON, but it only makes picture labels longer.
    """
    zh = label.get("name_zh")
    if zh:
        return str(zh)
    name = str(label["name"])
    m = re.match(r"^(.*?)\s*\([^)]*\)\s*$", name)
    return m.group(1) if m else name


def normalise_designation(text: str) -> str:
    """'alpha Cyg' -> 'α cyg'; 'theta-1 Ori' -> 'θ¹ ori';
    'Xi Cygni' -> 'ξ cyg'; '42 Ori' -> '42 ori'."""
    text = text.strip().lower().replace("-", " ")
    if not text:
        return ""
    parts = text.split()
    first = parts[0]
    rest = " ".join(parts[1:])
    m = re.match(r"^([a-z]+)(\d)$", first)
    if m and m.group(1) in GREEK_WORDS:
        first = GREEK_WORDS[m.group(1)] + SUPERSCRIPT[m.group(2)]
    elif first in GREEK_WORDS:
        first = GREEK_WORDS[first]
    if rest:
        rest = GENITIVE.get(rest, rest)
    return (first + " " + rest).strip().lower()


def build_name_index(table_path: str | Path):
    """Index the star-name table by proper name and by designation.

    Returns (by_proper, by_desig, by_name): by_proper maps a
    spaceless lowercased proper name (e.g. 'elnath') to the entry;
    by_desig maps a normalised designation ('α cyg') to the entry;
    by_name maps the entry's own display name, lowercased.
    """
    data = json.loads(Path(table_path).read_text(encoding="utf-8"))
    by_proper: dict[str, dict] = {}
    by_desig: dict[str, dict] = {}
    by_name: dict[str, dict] = {}
    for entry in data["entries"]:
        name = str(entry["name"])
        by_name[name.lower()] = entry
        by_proper[re.sub(r"[\s\-]", "", name.lower())] = entry
        desig = entry.get("desig")
        if desig:
            by_desig[str(desig).lower()] = entry
    return by_proper, by_desig, by_name


def lookup_zh(name: str, index) -> str | None:
    """Chinese name for a label's English name, or None.

    Tries, in order: a parenthetical designation ('Deneb (alpha
    Cyg)'), the leading name as a proper name ('El Nath' ->
    'Elnath'), the leading name as a designation ('Gamma Cas' ->
    'γ Cas', 'Xi Cygni' -> 'ξ Cyg', '42 Orionis' -> '42 Ori').
    A star found in the table but without a curated Chinese name
    returns None, which is the fallback to English.
    """
    by_proper, by_desig, by_name = index
    m = re.match(r"^(.*?)\s*\(([^)]*)\)\s*$", name)
    head, paren = (m.group(1), m.group(2)) if m else (name, None)
    if paren:
        key = normalise_designation(paren)
        entry = by_desig.get(key) or by_name.get(key)
        if entry is not None:
            return entry.get("zh")
    key = re.sub(r"[\s\-]", "", head.lower())
    entry = by_proper.get(key)
    if entry is not None:
        return entry.get("zh")
    key = normalise_designation(head)
    entry = by_desig.get(key) or by_name.get(key)
    if entry is not None:
        return entry.get("zh")
    return None


def enrich_labels(labels: list[dict], table_path: str | Path) -> None:
    """Attach ``name_zh`` to each label that has a Chinese name.

    Modifies the label dicts in place. Labels already carrying
    ``name_zh`` are left alone; labels with no Chinese name in
    the table keep no ``name_zh`` and draw in English.
    """
    index = build_name_index(table_path)
    for label in labels:
        if label.get("name_zh"):
            continue
        zh = lookup_zh(str(label["name"]), index)
        if zh:
            label["name_zh"] = zh


def default_table_path() -> Path:
    return Path(__file__).parent.parent / "data" / "star_names.json"


def annotate(image_path: str, labels: list[dict], out_path: str,
             overrides: dict | None = None) -> None:
    with Image.open(image_path).convert("RGB") as base:
        draw = ImageDraw.Draw(base)
        font = load_font()
        for label in labels:
            x = float(label["pixel_x"])
            y = float(label["pixel_y"])
            draw.ellipse(
                [x - RADIUS, y - RADIUS, x + RADIUS, y + RADIUS],
                outline=GOLD, width=3,
            )
            text = label_text(label)
            ov = (overrides or {}).get(str(label["name"]), {})
            dx = float(ov.get("dx", label.get("dx", RADIUS + 10)))
            dy = float(ov.get("dy", label.get("dy", -14)))
            anchor = str(ov.get("anchor", label.get("anchor", "la")))
            draw.text((x + dx, y + dy), text, fill=GOLD, font=font,
                      anchor=anchor)
        base.save(out_path)
    print(f"wrote {out_path} ({len(labels)} labels)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True, help="Original photo")
    parser.add_argument("--labels", required=True,
                        help="JSON file with the labels")
    parser.add_argument("--labels-key", default=None,
                        help="Key holding the label list inside the "
                        "JSON file (e.g. 'stars'); omit when the file "
                        "itself is the list")
    parser.add_argument("--overrides", default=None,
                        help="JSON file mapping a label name to "
                        "{dx, dy, anchor} placement overrides")
    parser.add_argument("--names-table", default=None,
                        help="Star-name table JSON for Chinese names. "
                        "Default: the skill's data/star_names.json "
                        "when present; use --no-names to skip lookup.")
    parser.add_argument("--no-names", action="store_true",
                        help="Do not look up Chinese names")
    parser.add_argument("--out", required=True, help="Output image path")
    args = parser.parse_args()
    data = json.loads(Path(args.labels).read_text(encoding="utf-8"))
    labels = data[args.labels_key] if args.labels_key else data
    if not args.no_names:
        table = args.names_table or default_table_path()
        if Path(table).exists():
            enrich_labels(labels, table)
            n_zh = sum(1 for lab in labels if lab.get("name_zh"))
            print(f"Chinese names for {n_zh}/{len(labels)} labels")
        else:
            print(f"name table not found at {table}; labels stay English")
    overrides = None
    if args.overrides:
        overrides = json.loads(Path(args.overrides).read_text(
            encoding="utf-8"))
    annotate(args.image, labels, args.out, overrides)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
