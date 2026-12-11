# Local star-name table

`match_image.py` reports catalog ids (Gaia DR3 source ids, or
negative Hipparcos numbers for the brightest stars). An id alone
does not tell the user which star that is. The local name table
attaches a name to every `--list-brightest` entry and to the
circled star's nearest catalog star, so the output reads
`Vega (织女星, α Lyr)` instead of `id=-91262`.

## Source and build

- Source: the HYG database v38
  (`https://github.com/astronexus/HYG-Database`,
  `hyg/v3/hyg_v38.csv.gz`, 119,626 rows), kept in `data/` next
  to the built table.
- Build: `python scripts/build_name_table.py` reads the HYG
  CSV and writes `data/star_names.json` (472 KB, 3,433
  entries). Rebuild it if HYG releases a newer version.
- Every star with a proper name, a Bayer designation or a
  Flamsteed number is kept; unnamed stars are not in the
  table at all. Counts: 443 proper names, 1,537 Bayer,
  2,737 Flamsteed, 3,433 entries after dedupe by Hipparcos
  number.

## Display-name rules

- A proper name wins: `Vega`, `Sirius`, `Betelgeuse`.
- Otherwise a Bayer designation, rendered with a Greek
  letter: `Alp Lyr` becomes `α Lyr`; `The-1` (theta-1)
  becomes `θ¹ Ori`.
- Otherwise a Flamsteed number: `42 Ori`.
- A curated Chinese name is attached for 63 of the
  best-known stars, keyed by the English proper name
  (`Vega` → `织女星`, `Sirius` → `天狼星`, `Betelgeuse` →
  `参宿四`, `Rigel` → `参宿七`, `Deneb` → `天津四`,
  `Altair` → `牛郎星`, ...). Only unambiguous traditional
  names are listed. The build script prints any Chinese
  key that matches no HYG proper name, so a wrong key
  cannot silently survive.
- Positions are HYG J2000.0 positions propagated to epoch
  2016.0 (the Gaia DR3 epoch) using the catalogued proper
  motions, so fast movers such as Arcturus (~2 arcsec/yr)
  and Sirius (~1.3 arcsec/yr) still match.

## Lookup rules (`StarNameTable` in `match_image.py`)

- Tetra3rs ids below zero are Hipparcos numbers: look the
  star up directly by `hip = -catalog_id`. This is exact
  and needs no position.
- Otherwise (Gaia ids), find the nearest table entry within
  20 arcsec and require its V magnitude to agree with the
  catalog G magnitude within a colour-dependent tolerance:
  1.0 mag for blue stars, widening with the entry's B-V
  colour index to at most 2.0 mag
  (`tol = min(2.0, 1.0 + max(0, B-V - 1.0))`). Gaia G is
  much redder than Johnson V, so for red stars G is
  brighter than V by up to ~2 mag; a flat 1.0 mag check
  rejected them outright (see the Delta2 Lyrae case below).
  Both sides are catalog positions, so 20 arcsec is generous;
  the magnitude check guards against attaching a bright
  neighbour's name to a faint field star. Entries with no
  B-V in the table keep the old 1.0 mag tolerance, so an
  old table still behaves as before.
- A star with no name in the table is reported by catalog
  id, as before. On a zoomed field most entries are faint
  stars with no name; that is expected, not a failure.
- The table loads lazily from `data/star_names.json` next
  to the skill. Use `--names-table <path>` to use another
  table, or `--no-names` to disable lookup. If the file is
  absent the script runs exactly as before, with ids only.

## The mislabelling this table caught

In the Sirius photo (2026-12-10, see `references/wide-field.md`)
the star at pixel (1852, 531) was first labelled Bellatrix,
with "Hipparcos -26311" attached from memory. The name table
says HIP 26311 is Alnilam (ε Ori, RA 84.053°, Dec −1.202°),
and the Tetra3rs catalog star −26311 sits at the same
position, 0.7 arcmin from the peak. Bellatrix is HIP 25336
(γ Ori, RA 81.283°, Dec +6.350°), and it projects to
x=2055, just outside the 2048 px frame — it was never in
the photo at all. The annotated image, the saved result
JSON and the written record were all corrected to Alnilam
on 2026-12-10. The lesson is the table's reason to exist:
do not name a star from a remembered catalog number.

## Red stars: the magnitude check widens with B-V

In the Vega photo re-sent on 2026-12-11, the brightest
unnamed peak (pixel (627, 624), G 2.92, 0.1 arcmin from
its catalog star) turned out to be Delta2 Lyrae
(δ² Lyr, HIP 92791, M4II red giant, V 4.22). The table
knew the star — its entry is `δ² Lyr`, B-V 1.575 — but
the old flat |V − G| ≤ 1.0 check rejected it
(|4.22 − 2.92| = 1.30). Gaia G covers much redder light
than Johnson V, so for red stars G is brighter than V
by up to ~2 mag. Fixed 2026-12-11: each table entry now
carries its HYG B-V (`bv`), and the check widens with
colour (`tol = min(2.0, 1.0 + max(0, B-V - 1.0))`;
Delta2 needs 1.30 at B-V 1.58 and gets 1.58). The star
also gained its IAU Chinese name 建台 (Jiantai, adopted
June 2026): it has no HYG proper name, so the name comes
from a designation-keyed map (`CHINESE_NAMES_BY_DESIG`
in `build_name_table.py`), not the proper-name map.
Regression on all seven photos (2026-12-11): no
previously named star changed its name; the only
differences are the script's own compact designations
(`ξ Cyg` for the manually written `Xi Cygni`,
`Aljanah` for the mistaken `Gienah`, `Errai` for
`Alrai`) and new names the wider `--list-brightest 40`
run caught, including Delta2 Lyrae itself.

## Labels on annotated images

`scripts/annotate.py` draws each label in Chinese when the star
has a curated Chinese name, and in English otherwise. The
English fallback drops a trailing parenthetical designation, so
`Nunki (sigma Sgr)` draws as `Nunki` and `Pleiades (M45)` as
`Pleiades`; the full name stays in the result JSON. The font is
Noto Sans CJK, because DejaVu has no Chinese glyphs.

`annotate.py` fills in `name_zh` from the table by matching the
label's English name: a parenthetical designation first
(`Deneb (alpha Cyg)` -> `α Cyg`), then the leading name as a
proper name (`El Nath` -> `Elnath`), then as a designation
(`Gamma Cas` -> `γ Cas`, `Xi Cygni` -> `ξ Cyg`,
`42 Orionis` -> `42 Ori`). Greek words, Latin genitives and
`theta-1` style superscripts are normalised before matching.

Coverage on the six solved photos (2026-12-10): Vega 3/5,
Orion 12/15, Cygnus 6/17, Sagittarius 2/14, Sirius 12/17,
zoomed Orion sword 0/3. The misses are stars with no curated
Chinese name in the table, not matching failures: Bayer-only
stars (`η Ori`, `42 Ori`), proper names outside the 64 curated
ones (`Fawaris`, `Alderamin`, `Rasalhague`, `Nunki`), the nebula
M42 and the Pleiades cluster. Two HYG naming quirks surfaced
while checking the matcher: γ Cep is `Errai` in HYG, not
`Alrai`, and ε Cyg is `Aljanah`, not `Gienah` (the other
`Gienah` is γ Crv); both labels resolve through their
designations and still draw with the names the photos were
identified under.

## Limits

- The table covers named stars only. A G 6.5 field star
  with no Bayer or Flamsteed designation has no name to
  attach, in any catalog.
- HYG proper motions are J2000.0 values; the 16-year
  propagation is good to a few arcseconds for named stars,
  far inside the 20 arcsec match radius.
- The Chinese names cover 64 stars. A star with a proper
  name but no curated Chinese name (e.g. `Theemin`) is
  reported with its English name and designation only.
- The table does not know about planets, nebulae or
  galaxies: the M42 core still matches the θ¹ Ori entry
  and is still flagged suspect by `--list-brightest`,
  correctly, because it is not a star.
