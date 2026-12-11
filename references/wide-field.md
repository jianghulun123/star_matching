# Ultra-wide solve: sparse phone photo, Orion case

This is the third stage of the standard ladder in
`scripts/match_image.py`. Use it whenever a photo is a sparse
phone wide-angle sky (few, dim stars, no Milky Way band) and
the dense-field stage has already failed, or directly with
`--ultra-wide` when the photo is known to be a phone
wide-angle shot.

## The case that forced it

- Photo: `1000125910_0_wzg6.jpg`, 2048x1536 RGB JPEG, 43 KB,
  median grey 22, p99 grey 37. No EXIF (0 tags), so no focal
  length, pointing, location or time was available.
- Question: "这些都是什么星星" — what are all the stars in it?
- Result: **Orion–Taurus–Gemini.** Field centre RA 92.27°,
  Dec 21.34°, roll −116.5°, **FOV 73.7°**, 17 matches at
  match_radius 0.001 (RMSE 136.6 arcsec), 37 matches at
  0.01 (RMSE 300.8 arcsec). Result file:
  `~/workspace/star_photo2_orion_result.json`, annotated
  image: `~/workspace/star_photo2_orion_annotated.jpg`.
- Identified: Betelgeuse, Rigel, Orion's belt
  (Alnitak / Alnilam / Mintaka, refined separations
  68.8 / 76.4 / 69.7 arcsec), Bellatrix, Aldebaran,
  El Nath, Alhena, Capella, Pollux, Castor, Procyon,
  and the **Pleiades (M45)** at the bottom right.
- The brightest object in the photo, at pixel (926, 452),
  refined RA 106.95° Dec 22.96°, is **not a star**: no
  catalog star brighter than G 4.5 within 2°, yet it is
  brighter in the image than Betelgeuse and Capella.
  It is almost certainly a planet. Do not name it
  Jupiter from this photo alone: on 2026-12-10 Jupiter
  is in Leo at RA 149.5° Dec +13°, far from this
  position; it only fits Jupiter (or Mars) if the photo
  is older, from when Jupiter was in Gemini. The
  shooting date settles it — ask the user, it is not
  in the EXIF.
- Astrometry.net Nova was unreachable in all browsers
  in the same session, so no upload or solve happened
  there.

## Why the earlier stages failed

1. **The FOV was outside every earlier database.**
   Default (FOV 20° estimate) covers 14–30°; dense-field
   covers 10–45°. The real FOV is 73.7°. A 50–80°
   database was needed, and the script used to clamp
   its database to 60° max — that clamp is now removed.
2. **A fixed peak threshold of 120 is too high for a
   dim phone photo.** At threshold 120 the photo gave
   only 13 peaks; at 80 it gave 27; at 60 it gave 41;
   at 40 it gave 118. The standard ladder now
   auto-lowers 120 → 80 → 60 → 40 until at least 40
   peaks are found (see `extract_peak_centroids_auto`).
3. **Flips, sigma sweeps and deblend changes did not
   help.** Tetra3rs at sigma 3–12, `deblend="reject"`
   and `"off"`, centroid subsets of 24–200, horizontal /
   vertical flips and 180° rotation, FOV estimates
   5–80° against 10–45° / 30–60° / 40–70° / 50–80°
   databases — all no match until the 50–80° database
   was paired with peak centroids at threshold 60,
   top 40, FOV estimate 70°.

## The scheme (stage 3 of the standard ladder)

- Peak centroids, auto-lowering threshold (120 / 80 /
  60 / 40), keep the brightest 40 (top 40 was what
  solved; 120 also works but is slower to pattern-match).
- Database: Gaia DR3 + Hipparcos, mag limit 10,
  FOV 50–80°. First build is slow (minutes, ~44k
  patterns for 50–80°); the cache makes later runs fast.
- FOV estimates in order: 50, 60, 70, 80°. Only 70°
  solved.
- Match radii tight-first: 0.001, then 0.01. Tight
  gave 17 matches, RMSE 136.6 arcsec; loose gave
  37 matches, RMSE 300.8 arcsec. Report both; the
  tight one is the identification, the loose one is
  supporting evidence, not a better solve.
- Affine refinement as in the dense-field stage, then
  nearest-star lookup on the refined position.

## How to run it

```
python match_image.py --image photo.jpg --fov-deg 70 --ultra-wide \
    --out result.json
```

Or, when the FOV is unknown, the standard ladder:

```
python match_image.py --image photo.jpg --fov-deg 20 \
    --centroid-method auto --out result.json
```

`--centroid-method auto` runs, in order: (1) default
Tetra3rs, (2) dense-field peaks with a 10–45° database,
(3) ultra-wide peaks with a 50–80° database. The
output JSON records `solve_stage`, `fov_estimate_deg`,
`match_radius` and `peak_threshold`, so a later reader
can see which stage actually solved it.

## Accept / reject

Accept when all of these hold:

- At least 10 matches in the tight-radius solve, and
  the matched list includes the brightest catalog
  stars in the field (here Betelgeuse, Rigel,
  Aldebaran, Capella, Pollux).
- A recognisable asterism is tight: here Orion's
  belt trio at ~70 arcsec each, and the Pleiades
  cluster landing at RA ~56.5° Dec ~24.2°, against
  catalog centre RA 56.87° Dec 24.12°.
- Edge stars may be 0.2–0.5° off catalog
  (Capella 0.49°, Pollux 0.32°, Castor 0.31°,
  Procyon 0.22°). That is phone wide-angle barrel
  distortion on a ~74° field, which Tetra3rs'
  linear model cannot capture — it does not by
  itself invalidate the field, as long as the
  asterism combination (Orion + Taurus + Gemini)
  is unique and the centre/belt are tight.

Do **not** name a bright object that has no bright
catalog star nearby. Check the refined position
against the catalog first: if nothing brighter than
G 4.5 is within 2° and the object outshines the
brightest stars in the photo, say planet, not a
star name, and ask for the shooting date.

## What the later photos added (2026-12-10)

Three more photos were solved with the same ladder
after the Orion case, and each one taught something
the ladder did not yet cover. They are now part of
the standard process through `--list-brightest` in
`scripts/match_image.py` (function
`identify_brightest`).

### Ground lights are the brightest peaks, not stars

- Sagittarius photo (`1000125914_1_c99m.jpg`):
  centre RA 266.65° Dec −14.25°, FOV 79.56°,
  34 matches, RMSE 143.4 arcsec. The five
  brightest peaks in the image, at the bottom
  right (pixels ~1415–1513, y ~1911–2002), are
  town lights. They are brighter than Antares
  in the image, yet the brightest catalog star
  within 0.5° of each one is G 6.5–8.5.
- Sirius photo (`1000125915_2_eq1n.jpg`):
  centre RA 110.41° Dec −19.97°, FOV 72.94°,
  19 matches, RMSE 136.6 arcsec. Peaks with
  y > 1400 sit on a building and on town lights
  at the bottom edge; they match only G 5–9
  catalog stars.
- The solve tolerates these peaks as outliers —
  both photos solved with them included — but
  naming them would be wrong. The discriminator
  that works is **catalog brightness, not
  separation**: every real bright-star peak
  matched a catalog star brighter than G 3.5,
  even when distortion put it 10–18 arcmin
  off (Alphard 17.9′, Procyon 12′). A peak
  whose brightest catalog star within 0.5° is
  fainter than G 4.5 is flagged `suspect` by
  `--list-brightest`.
- The flag is a screen, not proof. In the
  Sirius photo one town light at (1872, 1504)
  coincided with a real G 3.57 star's position
  and was not flagged. Always check whether a
  peak sits on a building, the horizon, or the
  image edge before naming it.

### List the brightest stars, brightest-within-0.5°

The manual procedure used for the Cygnus, Sagittarius
and Sirius photos — top peaks by image brightness,
each converted to RA/Dec, then the **brightest**
catalog star within 0.5° — is now `--list-brightest N`.
Nearest-by-angle is wrong here: on a wide field the
distortion offsets are 1–10 arcmin and a faint field
star can be angularly closer than the real bright star.
The Sagittarius run with `--list-brightest 20` also
found one star the manual pass had missed: Acrab
(β Scorpii, G 2.56) at pixel (1163, 1179), 3.9 arcmin
from catalog.

### Split peaks: one star, two peaks

In the Sirius photo one star produced two peaks
13 px apart, (1803, 646) and (1795, 659), both
matching the same catalog star (Gaia DR3
3017190546641718144, G 2.74). The peak-detection
minimum separation of 12 px does not always stop
a bright star's halo from splitting. When two
peaks match the same catalog star, keep the one
with the smaller angular separation (here 3.1′
against 28.6′). `--list-brightest` dedupes this
way; the Sagittarius run exercised it in the
wild, where two town-light peaks matched one
catalog star and only the closer one was kept.

### Blended close stars at ultra-wide FOV

The three belt stars in the Sirius photo (Alnilam, Alnitak,
Mintaka) are only 35–45 px apart at 73° FOV, so their circles
overlap even though each has its own peak. Stars less than
about 0.5° apart can merge into one peak at ultra-wide FOV.
Before claiming a star is absent — or naming a peak from
memory — project its catalog position into pixels with the
solved field (`result.world_to_pixel`) and check whether it
falls on another star's peak or outside the frame. In the
Sirius photo the star first labelled Bellatrix at (1852, 531)
turned out to be Alnilam: its Hipparcos number is 26311, which
had been misremembered as Bellatrix's, and Bellatrix itself
(HIP 25336) projects to x=2055, just outside the 2048 px
frame. The local name table (see `references/star-names.md`)
now does the naming, so a misremembered catalog number can
no longer relabel a star.

### Satellite trails and clouds

The Sirius photo has a dotted satellite trail
across the right side. It makes a line of
spurious peaks, and the solver tolerated it.
If a solve fails, look for a straight dotted
line in the photo. Thin cloud in the lower half
of the same photo did not stop the solve.

### The 80° ceiling (wide end)

The Sagittarius photo solved at FOV estimate
80°, the ladder's maximum at the wide end. A
photo wider than 80° is outside what the
standard ladder covers; that is a known
limit, not a bug to chase by widening the
sweep. The small end now reaches 1° (see
"Narrow photo" below), so the ladder as a
whole covers 1–80°.

## Zoomed photo: FOV below 10 degrees

This is the third stage of the standard ladder
in `scripts/match_image.py` (between dense-field
and ultra-wide). Use it whenever a photo is a
zoomed or cropped view — a phone zoom, a crop
of a wider shot, a small telescope field — and
the dense-field stage has already failed, or
directly with `--zoomed` when the photo is
known to be zoomed.

### The case that forced it

- Photo: `1000125916_3_yenk.jpg`, 920x2048
  portrait RGB JPEG, median grey 12. No EXIF.
- Question: "这是一张星空摄影的放大图片，
  识别一下图中比较大的星星分别是什么".
- The standard ladder failed all three stages:
  default Tetra3rs, dense-field peaks, and
  ultra-wide peaks all reported no match.
  The gap was at the **small** end: every
  database started at 10° or wider, but the
  real FOV is **2.24°** (horizontal; about
  5.0° vertical).
- Result: **Orion's sword region.** Field
  centre RA 82.27° Dec −3.40°, roll 139.55°,
  **FOV 2.24°**, 62 matches at match_radius
  0.001 (RMSE 4.9 arcsec) with 120 peaks at
  threshold 60; 23 matches (RMSE 5.0 arcsec)
  with 45 peaks at threshold 120. Result file:
  `~/workspace/star_photo6_result.json`,
  annotated image:
  `~/workspace/star_photo6_annotated.jpg`.
- Identified: **Eta Orionis (η Ori)**, the
  brightest star in the frame at pixel
  (551, 405), G 3.62, V 3.35, about 980 ly;
  **42 Orionis (c Ori)** at (352, 1893),
  G 4.49, V 4.58, about 880 ly; and the pink
  blob at the bottom edge, pixel (509, 2045),
  is the **Orion Nebula M42** (centre RA
  83.82° Dec −5.39°, 1.6 arcmin from the
  peak), with the Trapezium θ¹ Ori at its
  core. The belt stars are outside the frame.
- The other visible stars are mostly G 5.5–7.5
  and largely unnamed. On a zoomed field the
  stars in frame are genuinely faint, so most
  `--list-brightest` entries are flagged
  `suspect` (best match fainter than G 4.5)
  even though they are real stars. On a zoomed
  photo the flag means "no bright catalog star
  here", not "ground light". The M42 core also
  trips the flag, correctly, because a nebula
  core is not a star.

### The scheme (stage 3 of the standard ladder)

- Peak centroids, auto-lowering threshold
  (120 / 80 / 60 / 40), as in the other peak
  stages. 45 peaks at threshold 120 already
  solve this photo; 120 peaks at threshold 60
  give more matches.
- Database: Gaia DR3 + Hipparcos, mag limit
  10, FOV 2–10°. The build is fast (small
  FOV, few patterns); the cache makes later
  runs fast.
- FOV estimates in order: 5, 3, 7, 10°.
  Only 5° solved.
- Match radius 0.001. A narrow field has
  almost no distortion, so the solve is
  precise: RMSE ~5 arcsec here, against
  74–143 arcsec on the wide phone fields.

### How to run it

```
python match_image.py --image photo.jpg --fov-deg 20 --zoomed \
    --out result.json
```

Or, when the FOV is unknown, the standard ladder:

```
python match_image.py --image photo.jpg --fov-deg 20 \
    --centroid-method auto --out result.json
```

`--centroid-method auto` runs, in order: (1) default
Tetra3rs, (2) dense-field peaks with a 10–45°
database, (3) zoomed peaks with a 2–10° database,
(4) ultra-wide peaks with a 50–80° database,
(5) narrow peaks with a 1–2° database.

## Narrow photo: FOV 1–2 degrees

This is the fifth stage of the standard ladder
in `scripts/match_image.py`, last on purpose:
wide phone photos are the common case, and the
1–2° database is the largest one, so a narrow
photo fails the cheap ultra-wide stage first
(the 50–80° database is only ~23 MB) and only
then pays to load the narrow database. Use it
directly with `--narrow` for a telescope photo
with a 1–2° field, or let `auto` reach it.

### The case that proved it

- Photo: a central crop of the Orion sword
  photo `1000125916_3_yenk.jpg` (920x2048,
  FOV 2.24° horizontal). Crop box x[321,781),
  y[0,1024), 460x1024, centred on Eta Orionis
  (original pixel (551, 405)). Expected
  horizontal FOV 2.24° × 460/920 = **1.12°**;
  expected centre, from the full photo's own
  solve, RA 81.2887° Dec −2.5919°. Saved as
  `~/workspace/star_photo6_crop_narrow.jpg`,
  result `~/workspace/star_photo6_crop_narrow_result.json`.
- `--narrow` solved it at the first FOV
  estimate (1.12°): centre RA 81.2892° Dec
  −2.5926° (about 3 arcsec from the expected
  centre), roll 139.60°, **FOV 1.12°**, 12
  matches, RMSE 2.29 arcsec. Brightest star:
  **Eta Orionis (η Ori)** at crop pixel
  (230, 405), G 3.62, separation 0.1 arcmin —
  the same star as in the full photo, at the
  same position. The crop holds no M42 or
  42 Orionis (both are below y=1024 in the
  original); the other listed stars are
  faint G 5.5–8.6 field stars, flagged suspect
  as expected on a narrow field.
- `--centroid-method auto` on the crop solved
  it one stage earlier, via zoomed-peaks at
  FOV estimate 5.0°: same centre (RA
  81.2893° Dec −2.5926°), FOV 1.12°, 12
  matches, RMSE 2.10 arcsec, same η Ori.
  The 2–10° database can still catch a 1.12°
  field; the narrow stage is what covers a
  field the zoomed sweep cannot reach.
- Hint path: `--approx-ra 81.28865
  --approx-dec -2.59195` (the expected crop
  centre, default radius 10°) loaded 18 of
  768 tiles — 1,926,515 of 67,814,002
  patterns, 17.8 MB of 627.3 MB (2.8%) — and
  solved identically (narrow-peaks, 12
  matches, RMSE 2.29 arcsec).
- Synthetic check: catalog stars projected
  into 1.5° and 1.2° fields (1024x1024,
  rolls 35° and −120°, 0.05 px noise) both
  solved at the first FOV estimate with
  centre errors 0.15 and 0.29 arcsec and
  RMSE 0.42 and 0.36 arcsec.

### The scheme (stage 5 of the standard ladder)

- Peak centroids, auto-lowering threshold
  (120 / 80 / 60 / 40), as in the other peak
  stages.
- Database: Gaia DR3 + Hipparcos, mag limit
  10, FOV 1–2°, built with the same V6
  method as the other ranges (V4 12-byte
  entries, V5 delta encoding + shared star
  catalog, V6 tiles). 67,814,002 patterns;
  pattern table 627,279,584 bytes; tile set
  627,416,132 bytes (0.02% overhead). The
  old V2-law estimate for a 1–2° database
  was ~2.5 GB, so the V6 method saves about
  three quarters. Build took 359 s wall
  (322.7 s pattern generation + 36.2 s tile
  split), peak RSS 3,489 MB, at the default
  50 patterns per lattice field — no
  reduction was needed. See
  `references/tetra3-notes.md`.
- FOV estimates in order: the user estimate,
  then 1.5, 1.0, 2.0°. Match radius 0.001.
  A narrow field has almost no distortion,
  so the solve is precise: RMSE ~2 arcsec
  here.
- `--narrow` tries the narrow stage first
  and falls through to ultra-wide on failure,
  like `--zoomed` does. In `auto` the narrow
  stage runs last, after ultra-wide.

### How to run it

```
python match_image.py --image photo.jpg --fov-deg 1.5 --narrow \
    --out result.json
```

Or, when the FOV is unknown, the standard ladder:

```
python match_image.py --image photo.jpg --fov-deg 20 \
    --centroid-method auto --out result.json
```

A field narrower than 1° is outside the ladder:
use approximate pointing plus a Gaia cone
search (`scripts/query_gaia.py`) instead of
blind solving.
