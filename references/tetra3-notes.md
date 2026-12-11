# Tetra3rs notes

Use this reference when the matching in `scripts/match_image.py` needs tuning. It records the Tetra3rs 0.14 API that the script was written against and the failure modes that matter in practice.

## What was verified

- `tetra3rs` 0.14.1 imports cleanly with `astroquery` 0.4.12 and `astropy` 8.0.3 in a Python 3.12 virtual environment.
- `SolverDatabase.generate_from_gaia` with no catalog path uses the bundled Gaia DR3 plus Hipparcos catalog and returns a database. A 10 to 20 degree database built in the test run had 55,231 stars and 1,083,805 patterns.
- `SolverDatabase.save_to_file` and `load_from_file` round trip the same database.
- `extract_centroids` finds synthetic Gaussian stars on a noisy background. A test image with 20 synthetic stars returned 18 centroids.
- `CatalogStar` carries `id`, `ra_deg`, `dec_deg` and `magnitude`. The `id` is a Gaia `source_id` for Gaia stars and a negative Hipparcos number for the brightest stars that Gaia saturates on.
- `SolveResult` carries `ra_deg`, `dec_deg`, `roll_deg`, `fov_deg`, `num_matches`, `rmse_arcsec`, `solve_time_ms`, `matched_centroids`, `matched_catalog_ids` and `pixel_to_world`.

## API shape used by the script

- Build the database with `generate_from_gaia` and pass `max_fov_deg`, `min_fov_deg` and `star_max_magnitude`. Keep the magnitude limit at 10 for a phone field and 12 for a DSLR field.
- Extract centroids with `extract_centroids` and pass `sigma_threshold`, `max_centroids` and `deblend` set to reject. Rejected blends avoid a wrong midpoint centroid.
- Solve with `solve_from_centroids` and pass the centroids, `fov_estimate_deg` and `image_shape` as a height and width pair. Centroid coordinates use the image centre as the origin, with positive x to the right and positive y down.
- Convert a circled pixel with `pixel_to_world`. Convert the user pixel first by subtracting half the image width minus half a pixel from x and half the image height minus half a pixel from y, that is `(width - 1) / 2` and `(height - 1) / 2`, because Tetra3rs centres its coordinates on the middle pixel. Using `width / 2` shifts the target by half a pixel, about 50 arcseconds on a 20 degree field at 1024 pixels wide.
- Look up the nearest bright star with `cone_search` on the database. Use a 0.05 degree radius and pick the smallest angular separation.

## Failure modes

- Fewer than four centroids means the solver cannot run. Lower the sigma threshold, lengthen the exposure, or check that the image is a star field and not a cloudy sky.
- A wrong field of view estimate is the most common cause of a no match result. Widen the range by raising the maximum and lowering the minimum field of view, and check the focal length and sensor size that produced the estimate.
- Bright planets, the Moon, satellites and hot pixels look like stars to a centroid extractor. The sharpness filter in `extract_centroids` rejects most hot pixels, and a satellite trail usually fails the elongation check.
- A solved field with a root mean square error above a few arcseconds usually means a wrong match or a strong lens distortion. Re solve with fewer, brighter centroids and check the matched star count.
- **Dense fields: `deblend="reject"` drops the brightest star.** On a real 1280x1280 Milky Way photo (2026-12-10, see `references/dense-field.md`), the saturated brightest star at (750, 550) had no centroid within 30 px under `deblend="reject"`, appeared under `deblend="off"` at (113.8, -88.8) centred with brightness 264,584, but `deblend="off"` merged neighbouring stars into blobs with covariance traces of 200-3,600 (a point star is ~3-10) and still gave no solve at any FOV from 3° to 30°. Simple thresholding at 80-200 grey levels also gave no solve. Downsampling to 1/2, 1/4 and 1/8 did not fix it either. The fix is the local-maxima peak method in `extract_peak_centroids`, a wide 10-45° database, an FOV sweep, and match radius 0.001; that solved the field at FOV 34.31° with 27 matches and RMSE 73.8 arcsec and identified the star as Vega.
- **Ultra-wide fields: the FOV can be 50-80°, outside every earlier database.** On a real 2048x1536 sparse phone photo (2026-12-10, see `references/wide-field.md`), the default and dense-field stages failed at every FOV from 5° to 80° against 10-45° / 30-60° / 40-70° databases, at sigma 3-12, both deblend settings, flips and 180° rotation, and peak thresholds 40-80. The fix is a 50-80° database, peak centroids with an auto-lowering threshold (120 gave only 13 peaks, 60 gave 41), FOV estimate 70°, and match radii 0.001 then 0.01; that solved the field at FOV 73.7° with 17 tight matches (RMSE 136.6 arcsec) and identified Orion, Taurus, Gemini and the Pleiades. The script used to clamp its database to 60° max; that clamp is now 80°.
- **Zoomed photos: the FOV can be below 10°, outside every earlier database at the small end.** On a real 920x2048 zoomed photo of Orion's sword (2026-12-10, see `references/wide-field.md`, "Zoomed photo"), the default, dense-field and ultra-wide stages all failed, because every database started at 10° or wider while the real FOV is 2.24°. Widening the FOV estimate does not help; the gap is at the small end. The fix is a 2-10° database, peak centroids with an auto-lowering threshold, FOV estimates 5, 3, 7, 10°, and match radius 0.001; that solved the field at FOV estimate 5° with 23 matches (RMSE 5.0 arcsec, 45 peaks at threshold 120) and 62 matches (RMSE 4.9 arcsec, 120 peaks at threshold 60), identifying Eta Orionis, 42 Orionis and the Orion Nebula M42. A narrow field has almost no distortion, so expect a single-digit-arcsecond RMSE, not the 70-150 arcsec of the wide phone fields.
- **A fixed peak threshold is exposure-dependent.** Do not stop at 120 grey levels on a dim photo: auto-lower 120 -> 80 -> 60 -> 40 until at least 40 peaks are found.
- **A loose match radius can fake a solve.** At FOV ~35° with match radius 0.01, the same peak centroids returned 118 matches at RMSE 273 arcsec. Tighten to 0.001 for wide dense fields and require the matched list to include the brightest catalog stars. On ultra-wide fields the loose radius is a supporting second solve (37 matches, RMSE 300.8 arcsec on the Orion photo), not a replacement for the tight one.
- **The brightest object in a photo may be a planet.** On the Orion photo the brightest object at (926, 452), refined RA 106.95° Dec 22.96°, has no catalog star brighter than G 4.5 within 2° yet outshines Betelgeuse and Capella. Check the refined position against the catalog before naming it, and ask for the shooting date.
- The full end to end solve was tested on a synthetic photo built from the catalog itself. A 1024 by 1024 image was rendered around Vega at right ascension 279.2347 and declination 38.7837 with a 15 degree field of view. The script solved it to right ascension 279.2260 and declination 38.7923 with 35 matches and a root mean square error of 16.47 arcseconds in 3.5 milliseconds after the database loaded. The circled centre pixel was identified as the nearest catalog star with identifier minus 91262, magnitude 0.07 and a separation of 38.0 arcseconds, which is Vega in Hipparcos. A second synthetic test (1024x768, 20° FOV around Vega) after the half-pixel fix gave 128 matches, RMSE 3.54 arcsec, and the circled Vega at 0.5 arcsec separation. Six real sky photos have now also been solved (see `references/dense-field.md` and `references/wide-field.md`): the 1280x1280 Milky Way photo, identified as Vega with a refined separation of 80.5 arcsec (36 matches, RMSE 75.6 arcsec); the 2048x1536 sparse phone photo, identified as Orion–Taurus–Gemini with the Pleiades, centre RA 92.27° Dec 21.34°, FOV 73.7°, 17 tight matches, RMSE 136.6 arcsec; a Cygnus–Cepheus–Cassiopeia photo, FOV 56.91°, 19 matches, RMSE 106.8 arcsec; a Sagittarius–Scorpius–Ophiuchus photo, FOV 79.56°, 34 matches, RMSE 143.4 arcsec; a Canis Major–Orion–Lepus photo, FOV 72.94°, 19 matches, RMSE 136.6 arcsec; and the 920x2048 zoomed Orion sword photo, FOV 2.24°, 62 matches, RMSE 4.9 arcsec.

## Database format version 3 (local fork, 2026-12-11)

The work environment runs a local fork of tetra3rs (`tetra3rs 0.14.1+v3`,
source in `~/workspace/tetra3rs-fork/`, notes in `FORK_NOTES.md` there),
not upstream 0.14.1. The Python API is unchanged, so `match_image.py`
needs no changes; only the on-disk database format differs.

- **Packed entry 22 → 16 bytes.** Four star indices are stored as `u24`
  (exact; the catalog holds ≤ 3M stars, far below 2²⁴, and generation
  rejects a larger catalog instead of truncating), the largest edge as a
  `u16` quantized on the fixed scale π (step ≈ 9.9 arcsec, max error
  ≈ 4.9 arcsec), and the key hash as an unchanged `u16`. The stored edge
  is only used for the FOV-consistency pre-filter; the final attitude is
  computed from star vectors, so the rounding cannot change a solve.
  Dedup needed no change: generation already dedupes four-star patterns
  with a `HashSet`.
- **Measured sizes (mag 10).** 2–10° database: 644,652,592 → 476,759,530
  bytes (−26.0%). 10–45° database: 47,728,877 → 40,804,007 bytes
  (−14.5%; the star catalog is a larger fraction of a small file).
  A V2 file re-saved with the new wheel is byte-identical in size to a
  freshly generated V3 file.
- **Backward compatible.** V2 cache files still load (their 22-byte
  entries are converted on load). V1 files (0.13 and earlier) no longer
  load; regenerate them. A V3 file is recognizable by the header version
  byte 3 after the `T3DB` magic. V3 caches live in
  `~/workspace/.cache-star-v3/`; the V2 caches in
  `~/workspace/.cache-star-test/` were left in place.
- **Verified end to end, 2026-12-11.** All six real photos re-solved
  through V3 databases with `--centroid-method auto` and reproduced the
  V2 baselines exactly: same stage, match count, RMSE, matched catalog
  IDs, centres/roll/FOV, and `--list-brightest` names — Vega 36 matches /
  75.59″ (refined sep 80.5″), Orion 11 / 57.69″, Cygnus 19 / 106.82″,
  Sagittarius 34 / 143.39″, Sirius 19 / 136.57″, zoomed Orion sword 23 /
  4.98″. `cargo test` in the fork: 87 lib tests + 4 doc tests pass.
- **Rollback.** Upstream 0.14.1 wheel:
  `~/workspace/tetra3rs-fork/rollback/tetra3rs-0.14.1-cp312-cp312-manylinux_2_28_x86_64.whl`.
  Reinstall it with `pip install --force-reinstall --no-deps` to go back;
  V2 caches still load under either wheel, V3 caches only under the fork.

## Database format version 6 (local fork, 2026-12-11; current)

The work environment now runs `tetra3rs 0.14.1+v6`. One change: each
pattern table can be split into per-tile files by sky region, so a
solve with a coarse pointing loads only the tiles covering the search
disc. The solver is untouched, so solve results are identical.

- **Tiles: HEALPix nside 8, 768 tiles.** Each pattern is assigned to
  exactly one tile — the tile holding its centre (mean of its four
  star unit vectors) — so the tile files together hold exactly the
  full pattern table with no duplication. Each tile gets its own
  pattern hash table, rebuilt by re-hashing its entries. A tile file
  is a pattern-table payload under its own magic `T3DT` (version 6),
  one `tile_NNNNN.bin` per non-empty tile in a
  `tetra3_g<mag>_fov<min>-<max>.tiles/` directory, plus a
  `manifest.json` (tile list, per-tile pattern counts and byte sizes,
  fingerprint, FOV range, magnitude limit).
- **Loading a hint: disc intersection, not just the hint tile.** A
  solve loads every tile intersecting the search disc (radius =
  pointing uncertainty + field radius). A pattern whose stars all lie
  in the photo has its centre inside the photo, hence inside the disc
  when the disc covers the photo, so its tile is loaded regardless of
  tile boundaries. Selection is conservative: a tile is included when
  its centre is within the disc radius plus the tile circumradius
  (8°; the sampled maximum centre-to-point distance at nside 8 is
  7.46°). The loaded tiles are merged into one database — same star
  catalog, same properties except `num_patterns`, which is the loaded
  total. The merged table's slot layout differs from the full table's,
  but verification is deterministic given a candidate attitude, so
  the solve does not change.
- **`match_image.py` gains `--approx-ra / --approx-dec /
  --approx-radius-deg`.** The radius must cover the pointing
  uncertainty plus the field radius (half the FOV or more); the
  default is `max(--fov-deg, 10)`. Each ladder stage loads the tiles
  covering the disc (building the tile set first if needed) and the
  output JSON records the hint and the byte counts (`approx_hint`,
  `hint_tiles`). Without a coarse pointing the full database loads
  exactly as before; a tile-load failure falls back to the full
  database with `hint_fallback: true` in the output. Python API:
  `tetra3rs.tiles_for_disc(ra_deg, dec_deg, radius_deg)`,
  `SolverDatabase.save_tile_set(dir, catalog)`,
  `SolverDatabase.load_tile_set(dir, catalog, tiles)`.
- **Measured sizes (mag 10).** Tile files total vs the full pattern
  table: 2–10° 258,882,097 vs 258,835,206 (+0.02%);
  10–45° 11,337,874 vs 11,292,782 (+0.40%); 14–30° 5,415,218 vs
  5,370,291 (+0.84%); 50–80° 859,219 vs 817,174 (+5.14% — its tiles
  hold only ~57 patterns each, so the per-file framing is a bigger
  fraction; 42 KB in absolute terms). All 768 tiles are non-empty in
  every range. Hint loads on the solving stage: Vega photo 100 tiles,
  1,467,688 / 11,292,782 bytes (13.0%); Orion 327 tiles, 367,085 /
  817,174 (44.9%); Cygnus 221 tiles, 229,495 / 817,174 (28.1%);
  Sagittarius 368 tiles, 415,003 / 817,174 (50.8%); Sirius 324
  tiles, 371,195 / 817,174 (45.4%); zoomed Orion sword 17 tiles,
  5,747,021 / 258,835,206 (2.2%). The saving is biggest on narrow
  fields; on ultra-wide photos the search disc already covers 40–50%
  of the sky. Across a whole hint run (the ladder attempts earlier
  stages first, each loading its own tile set) photo 2 reads 117.7 MB
  in total vs 276.3 MB of full pattern tables, photo 6 reads 6.1 MB
  vs 275.5 MB.
- **Verified end to end, 2026-12-11.** All six real photos re-solved
  with `--centroid-method auto` and reproduced the V5 baselines
  exactly on the hint path (hint = known solved centre, radius =
  max(solved FOV, 10°)), the no-hint path, and the baseline: same
  stage, match count, RMSE, matched catalog IDs, centres/roll/FOV,
  and identified stars — Vega 36 matches / 75.59″, Orion 11 /
  57.69″, Cygnus 19 / 106.82″, Sagittarius 34 / 143.39″, Sirius 19 /
  136.57″, zoomed Orion sword 23 / 4.98″. With the hint moved +5° in
  RA from the true centre (same radius), all six still solve
  identically. `cargo test` in the fork: 111 lib tests + 4 doc tests
  pass.
- **Versioning and backward compatibility.** `DB_FORMAT_VERSION`
  5 → 6, but the payload layout is unchanged from version 5 — the
  version bump marks the tile split. Single-file and pattern-table
  files written now carry version 6; version-5 files still load, as
  do V2/V3/V4 files. Tile files (`T3DT` v6) only load under the V6
  wheel. V6 caches live in `~/workspace/.cache-star-v6/` (shared
  catalog and pattern tables copied from V5 — the catalog is
  unchanged — plus one `.tiles/` directory per FOV range); the V5
  caches in `~/workspace/.cache-star-v5/` were left in place and
  still load.
- **Rollback.** V6 wheel:
  `~/workspace/tetra3rs-fork/rollback/tetra3rs-0.14.1+v6-cp312-cp312-linux_x86_64.whl`;
  V5 wheel:
  `~/workspace/tetra3rs-fork/rollback/tetra3rs-0.14.1+v5-cp312-cp312-linux_x86_64.whl`;
  V4, V3 and upstream 0.14.1 wheels as above. Reinstall with
  `pip install --force-reinstall --no-deps`; V2/V3/V4/V5 caches still
  load under the V6 wheel, V6 tile files only under the V6 wheel. To
  go back to pure V5 caches, delete `~/.cache-star-v6`.

## 1–2° narrow database (V6 wheel, 2026-12-11; no fork change)

A fifth ladder stage for telescope fields of 1–2°. No fork code
change was needed: `generate_from_gaia` accepts `min_fov_deg=1.0`
(the only guard is the `MAX_LATTICE_POINTS` ceiling of 10⁸ lattice
points, and 1° needs about 5.25 million field centres, well under
it), and the skill's `match_image.py` gained a `narrow` mode and a
`narrow-peaks` stage instead.

- **Measured size (mag 10).** 67,814,002 patterns; pattern table
  `tetra3_g10_fov1.0-2.0.pattern.bin` 627,279,584 bytes; tile set
  `tetra3_g10_fov1.0-2.0.tiles/` 627,416,132 bytes (768 files:
  768 tile files + `manifest.json`, +0.02% overhead). It reuses the
  existing shared catalog `shared_g10.bin` (482,176 stars). The old
  V2-law estimate for a 1–2° database was ~2.5 GB, so the V6 method
  (V4 12-byte entries, V5 delta encoding, shared catalog) saves
  about three quarters.
- **Build.** 359 s wall (322.7 s pattern generation + 36.2 s tile
  split), peak RSS 3,489 MB, at the default 50 patterns per lattice
  field — no reduction was needed. Free memory was ~6.8 GB at build
  time (an earlier reading of 449 MB available turned out to be
  reclaimable; a 4 GB allocation test passed before building).
- **Overflow.** Effectively zero: the V5 dec-band bound covers
  1–2° quads too (a quad spans at most 2° in declination, and the
  densest 2° declination band holds far fewer than 65,535 stars),
  and the file size corroborates it — after the ~17.0 MB occupancy
  bitmap, the entries section matches 9 bytes × 67,814,002 patterns
  to within ~100 bytes.
- **Verified end to end, 2026-12-11.** Synthetic 1.5° and 1.2°
  fields (catalog stars projected with roll, 0.05 px noise) both
  solve at the first FOV estimate with centre errors 0.15 and 0.29
  arcsec. A central 460x1024 crop of the Orion sword photo
  (expected FOV 1.12°, centre RA 81.2887° Dec −2.5919°) solves via
  narrow-peaks at 12 matches / RMSE 2.29 arcsec, centre about
  3 arcsec from expected, identifying η Ori; the hint path (18 of
  768 tiles, 17.8 MB of 627.3 MB) solves identically. All six real
  photos re-solved with `--centroid-method auto` and reproduced the
  V6 baselines exactly (see `references/wide-field.md`, "Narrow
  photo"). The narrow stage is stage 5 in `auto` (last, after
  ultra-wide); `--narrow` runs it first and falls through to
  ultra-wide.

## Database format version 5 (local fork, 2026-12-11; superseded by version 6 above)

The work environment now runs `tetra3rs 0.14.1+v5`. Two changes, both
storage-only — the solver is untouched, so solve results are identical.

- **Delta encoding, 12 → 9 bytes per entry.** At generation time the
  star catalog is re-ranked by HEALPix ring pixel (nside=512); a quad
  stores a base rank plus three `u16` deltas instead of four absolute
  indices. Base ranks and deltas are exact, no quantization. Entries
  that do not fit (base ≥ 2²¹ or spread > 65,535) go to an overflow
  table as full 12-byte entries, flagged per entry — never silently
  truncated. Measured overflow: 2–10° 0 of 27,982,177 (provably zero:
  ring ranks increase with declination and the largest 10° declination
  band holds 37,526 stars < 65,535); 10–45° 4.45%; 14–30° 5.29%;
  50–80° 78.14% (wide quads span huge declination bands).
- **Shared star catalog.** The star data can be split out of a
  database file: `tetra3rs.SharedCatalog.from_database(db)` extracts
  it, `db.save_pattern_table(path, catalog)` saves a pattern table
  without it, and `SolverDatabase.load_pattern_table(path, catalog)`
  reattaches it. Both files store a deterministic FNV-1a 64-bit
  fingerprint of the star data, compared before any decoding — a
  pattern table loaded against a different catalog fails loudly
  instead of decoding to wrong stars. The bundled mag-10 catalog's
  fingerprint is `0xc5f018724cdc9c20`.
- **`match_image.py` gains `--shared-catalog PATH`.** PATH is a stem;
  the actual file inserts the magnitude limit before the suffix
  (`shared.bin` → `shared_g10.bin`, because the dense stage uses mag
  11 while the others use mag 10), and each FOV range is saved as a
  `*.pattern.bin` pattern table in the cache dir. Without the option,
  each database is a single file exactly as before.
- **Measured sizes (mag 10).** Single-file V5 vs V4: 2–10°
  364,830,822 → 280,884,301 bytes (−23.0%); 10–45° 36,187,427 →
  33,341,877 (−7.9%); 14–30° 28,704,018 → 27,419,386 (−4.5%); 50–80°
  22,586,524 → 22,866,269 (+1.2% — 78% overflow entries cost 21
  bytes each, and the ~19 MB star catalog dominates the file; the
  delta encoding only pays off on narrow fields). Pattern tables:
  2–10° 258,835,206; 10–45° 11,292,782; 14–30° 5,370,291; 50–80°
  817,174; shared catalog 22,049,111 bytes. Four ranges together:
  V4 452,308,791; V5 single-file 364,511,833 (−19.4%); V5 shared
  set 298,364,564 (−34.0%).
- **Backward compatible.** V2, V3 and V4 cache files still load (their
  entries are converted on load). A V5 file is recognizable by the
  header version byte 5 after the `T3DB` magic; a pattern table by the
  `T3DP` magic. V5 caches live in `~/workspace/.cache-star-v5/`
  (single files, `*.pattern.bin` tables, `shared_g10.bin`); the V4
  caches in `~/workspace/.cache-star-v4/` were left in place and
  still load.
- **Verified end to end, 2026-12-11.** All six real photos re-solved
  through V5 databases with `--centroid-method auto` and reproduced
  the V4 baselines exactly, three ways — old single-file path,
  shared-catalog path, and V5 wheel against the old V4 cache: same
  stage, match count, RMSE, matched catalog IDs, centres/roll/FOV,
  and identified stars — Vega 36 matches / 75.59″, Orion 11 /
  57.69″, Cygnus 19 / 106.82″, Sagittarius 34 / 143.39″, Sirius 19 /
  136.57″, zoomed Orion sword 23 / 4.98″. `cargo test` in the fork:
  102 lib tests + 4 doc tests pass.
- **Rollback.** V5 wheel:
  `~/workspace/tetra3rs-fork/rollback/tetra3rs-0.14.1+v5-cp312-cp312-linux_x86_64.whl`;
  V4 wheel:
  `~/workspace/tetra3rs-fork/rollback/tetra3rs-0.14.1+v4-cp312-cp312-linux_x86_64.whl`;
  V3 wheel:
  `~/workspace/tetra3rs-fork/rollback/tetra3rs-0.14.1+v3-cp312-cp312-linux_x86_64.whl`;
  upstream 0.14.1 wheel as above. Reinstall with
  `pip install --force-reinstall --no-deps`; V2/V3/V4 caches still load
  under the V5 wheel, V5 caches only under the V5 wheel. Pattern
  tables need a V5 wheel and the matching shared catalog.

## Database format version 4 (local fork, 2026-12-11; superseded by version 5 above)

The work environment ran `tetra3rs 0.14.1+v4` before version 5. The Python API is
unchanged, so `match_image.py` needs no changes; only the on-disk
database format differs.

- **Packed entry 16 → 12 bytes.** Four `u24` star indices only. The
  `u16` key hash pre-filter and the stored largest edge are both gone:
  the solver checks every entry on a probed hash chain against the edge
  ratios, and recomputes the largest edge from star vectors for the
  FOV-consistency check (the same computation the ratio check needs
  anyway). The final attitude was already computed from star vectors.
- **Why it was safe to drop both — A/B measured 2026-12-11.**
  Temporary env switches on the V3 wheel, timing pure `solve_time_ms`:
  six real photos, 7 reps each — medians moved −9% to +11% (largest
  rise +5.6%, photo 1, 41.9 → 44.2 ms), all solved 7/7; synthetic
  benchmark (30 random pointings × FOV 5°/35°/70°) — pooled p90
  75.0 ms control vs 78.9 ms (+5.2%) for each field dropped, also with
  `fov_max_error=3°` active. Failure path only: dropping the key hash
  roughly doubles no-match searches (17.7 → 33.9 ms on random fields),
  still under the 2× gate and tens of milliseconds in absolute terms.
- **Measured sizes (mag 10).** 2–10° database: 476,759,530 →
  364,830,822 bytes (−23.5%). 10–45°: 40,804,007 → 36,187,427
  (−11.3%). 14–30°: 30,877,038 → 28,704,018 (−7.0%). 50–80°:
  22,761,996 → 22,586,524 (−0.8%; only 43,868 patterns, so the ~19 MB
  star catalog dominates it).
- **Backward compatible.** V2 and V3 cache files still load (their
  entries are converted on load, dropping the edge and hash). V1 files
  (0.13 and earlier) still do not load; regenerate them. A V4 file is
  recognizable by the header version byte 4 after the `T3DB` magic.
  V4 caches live in `~/workspace/.cache-star-v4/`; the V3 caches in
  `~/workspace/.cache-star-v3/` were left in place and still load.
- **Verified end to end, 2026-12-11.** All six real photos re-solved
  through V4 databases with `--centroid-method auto` and reproduced the
  V3 baselines exactly: same stage, match count, RMSE, matched catalog
  IDs, centres/roll/FOV, and `--list-brightest` names — Vega 36 matches /
  75.59″, Orion 11 / 57.69″, Cygnus 19 / 106.82″, Sagittarius 34 /
  143.39″, Sirius 19 / 136.57″, zoomed Orion sword 23 / 4.98″.
  `cargo test` in the fork: 89 lib tests + 4 doc tests pass.
- **Rollback.** V4 wheel:
  `~/workspace/tetra3rs-fork/rollback/tetra3rs-0.14.1+v4-cp312-cp312-linux_x86_64.whl`;
  V3 wheel:
  `~/workspace/tetra3rs-fork/rollback/tetra3rs-0.14.1+v3-cp312-cp312-linux_x86_64.whl`;
  upstream 0.14.1 wheel as above. Reinstall with
  `pip install --force-reinstall --no-deps`; V2/V3 caches still load
  under the V4 wheel, V4 caches only under the V4 wheel.
