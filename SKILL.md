# Star Matching

## Decide the route first

- Ask for the photo, the estimated field of view in degrees, and the pixel of the circled star when the user has one.

- Use the Gaia query flow when the user gives a sky position and wants a star list for that patch of sky.

- Use the Tetra3rs flow when the user gives a photo and wants the field solved without a known pointing.

- Solve the whole field before you identify one star.

- Keep the magnitude limit matched to the photo depth.

## Query Gaia stars with astroquery

- Run the script at `~/workspace/custom-skills/star_matching/scripts/query_gaia.py` with the centre, radius, magnitude limit and output path.

- Pass right ascension in degrees from 0 to 360 and declination in degrees from minus 90 to 90.

- Keep the radius at 5 degrees or less per query and split a wide field into smaller cones.

- Keep only the columns the script selects and sort by brightness so the brightest stars come first.

- Read the ADQL detail in `references/gaia-adql.md` when the query needs a new column or a new filter.

- Treat a live Gaia query as untested in this sandbox and run it once on the user machine before you trust it in a workflow.

## Match a photo with Tetra3rs

- Run the script at `~/workspace/custom-skills/star_matching/scripts/match_image.py` with the image path and the estimated field of view.

- When the field of view is unknown, use `--centroid-method auto`. That is the standard ladder: (1) default Tetra3rs, (2) dense-field peaks with a 10-45 degree database, (3) zoomed peaks with a 2-10 degree database, (4) ultra-wide peaks with a 50-80 degree database, (5) narrow peaks with a 1-2 degree database. Each stage uses a different database and FOV sweep, so a photo that fails the first stage can still solve in a later one. The narrow stage is last on purpose: wide phone photos are the common case, and the 1-2 degree database is the largest one, so loading it is the most expensive step; a narrow photo fails the ultra-wide stage cheaply first. The output JSON records `solve_stage`, `fov_estimate_deg`, `match_radius` and `peak_threshold`, so you can see which stage solved it.

- Let the script extract centroids with Tetra3rs and keep the brightest 300 at most (peak centroids are capped at 200).

- Let the script build or load a small bright star database from Gaia DR3 plus Hipparcos and cache it under the cache directory.

- To save disk, pass `--shared-catalog <stem>` (for example `--shared-catalog ~/workspace/.cache-star-v6/shared.bin`): the star catalog (~22 MB at mag 10) is stored once per magnitude limit instead of once per FOV range, and each FOV range is saved as a pattern table (`*.pattern.bin`). The stem gains the magnitude limit before the suffix (`shared.bin` → `shared_g10.bin`). Without the option each database is a single file as before, and either form solves identically. See `references/tetra3-notes.md` (version 5) for the format and measured sizes.

- When a pattern table or the shared catalog is missing from the cache, the script downloads it from the project's GitHub Release instead of building it from Gaia DR3 (minutes per range): `data/star_db_manifest.json` lists the release (`jianghulun123/star_matching`, tag `db-v6-mag10`), the base URL, and each file's size and sha256, and a download is verified against both before it is kept. Downloads only happen with `--shared-catalog`; pass `--no-download` to build locally instead, `--db-base-url <url>` to use another mirror, and `--db-manifest <path>` for a different manifest. The release holds six files (shared catalog 22 MB + one pattern table per FOV range: 1-2° 627 MB, 2-10° 259 MB, 10-45° 11 MB, 14-30° 5 MB, 50-80° 0.8 MB), plus the V6 solver wheel, which stock PyPI tetra3rs cannot read. Downloaded files are recorded in the result JSON as `downloaded_db_files`. Magnitude 11 (`--dense-field`) has no release files and still builds locally. Verified: a fresh cache directory downloaded the 2-10° table (3 parts) and catalog from a local mirror, joined and verified them, and solved the zoomed Orion sword photo identically (23 matches, RMSE 4.98 arcsec); the 1-2° table (6 parts) was verified the same way on the 1.12° crop (narrow-peaks, 12 matches, RMSE 2.29 arcsec).

- When a coarse pointing is known (GPS + compass, or a previous solve), pass `--approx-ra <deg> --approx-dec <deg> [--approx-radius-deg <deg>]`: only the sky tiles covering the search disc are loaded instead of the whole pattern table (768 tiles at HEALPix nside 8, one file per tile under `<cache>/tetra3_g<mag>_fov<min>-<max>.tiles/` plus `manifest.json`; the tile set is built once per FOV range and reused). The radius must cover the pointing uncertainty plus the field radius (half the FOV or more); the default is `max(--fov-deg, 10)`. A 5° hint error still solves when the radius covers it (verified on all six real photos). Without a coarse pointing the full database loads exactly as before. The output JSON records the hint and the loaded bytes (`approx_hint`, `hint_tiles`). See `references/tetra3-notes.md` (version 6) for the format and measured sizes: the saving is biggest on narrow fields (zoomed Orion sword photo: 17 tiles, 5.7 MB of 258.8 MB, 2.2%) and modest on ultra-wide photos whose search disc already covers half the sky.

- Let the script solve the field lost in space and report the centre, roll, field of view, match count and root mean square error.

- Widen the field of view range when the solver reports no match and lower the detection threshold when too few stars were found.

- Read the tuning detail in `references/tetra3-notes.md` when a solve fails or the error looks high.

## Match a dense Milky Way photo

- Use `--dense-field` when the photo is a Milky Way band, has hundreds of visible stars, or its brightest star is saturated. It uses local-maxima peak centroids instead of Tetra3rs' default extractor, a wide 10-45 degree database, mag limit at least 11, match radius 0.001, and an FOV sweep. See `references/dense-field.md` for the full scheme and the Vega case that proved it.
- Do not rely on simple thresholding alone for a dense field: it was tried at grey levels 80-200 and still gave no solve, and the target star was absent from every centroid list.
- The peak method is: Gaussian blur sigma 2 px, peaks are local maxima in a 21x21 window above 120 grey levels, keep the brightest 200 with at least 12 px separation, refine each in a 9x9 window with local background subtraction.
- After a dense-field solve, the script refines the target with an affine fit to the matched stars and reports both the raw and refined RA/Dec. Use the refined position for the nearest-star lookup.

## Match a sparse phone wide-angle photo

- Use `--ultra-wide` when the photo is a sparse phone sky with few dim stars and a field of view of 50-80 degrees. It uses peak centroids with an auto-lowering threshold (120 -> 80 -> 60 -> 40 until at least 40 peaks are found), a 50-80 degree database, mag limit 10, an FOV sweep of 50, 60, 70, 80 degrees, and match radii 0.001 then 0.01. See `references/wide-field.md` for the full scheme and the Orion case that proved it.
- A fixed peak threshold of 120 is too high for a dim phone photo: on the Orion photo it gave only 13 peaks, 60 gave 41, 40 gave 118. Do not stop at the first threshold that yields too few peaks.
- Expect worse precision than on a dense field: edge stars can sit 0.2-0.5 degrees from catalog on a ~74 degree phone field from barrel distortion. Accept on a tight asterism (Orion's belt at ~70 arcsec each) plus the brightest catalog stars, not on RMSE alone.
- Check the brightest object against the catalog before naming it: if nothing brighter than G 4.5 is within 2 degrees and it outshines the brightest stars, say planet, not a star name, and ask for the shooting date.

## Match a zoomed or cropped photo

- Use `--zoomed` when the photo is a zoomed or cropped view with a field of view of 2-10 degrees. It uses peak centroids with an auto-lowering threshold, a 2-10 degree database, and an FOV sweep of 5, 3, 7, 10 degrees. See `references/wide-field.md` for the full scheme and the Orion sword case that proved it.
- A zoomed photo fails the other stages because every earlier database starts at 10 degrees or wider. Do not keep widening the FOV estimate; the gap is at the small end, not the wide end.
- On a zoomed field the stars in frame are genuinely faint, so most `--list-brightest` entries will be flagged suspect (best match fainter than G 4.5) even though they are real stars. On a zoomed photo the flag means "no bright catalog star here", not "ground light". A nebula core (M42) also trips the flag, correctly, because it is not a star.

## Match a very narrow telescope photo

- Use `--narrow` when the photo is a very narrow telescope field with a field of view of 1-2 degrees. It uses peak centroids with an auto-lowering threshold, a 1-2 degree database, and an FOV sweep of the estimate, then 1.5, 1.0, 2.0 degrees. `--narrow` tries the narrow stage first and falls through to ultra-wide on failure, like `--zoomed` does. In `--centroid-method auto` the narrow stage runs last, after ultra-wide, so a wide photo never pays to load the largest database. See `references/wide-field.md` for the full scheme and the cropped Orion sword case that proved it.
- A 1-2 degree field has almost no distortion, so a solve is precise to a few arcseconds, like the zoomed stage. Expect few stars in frame and most `--list-brightest` entries flagged suspect, for the same reason as on a zoomed field: the stars in frame are genuinely faint.
- The 1-2 degree database is the largest one in the cache (627 MB pattern table, 67.8 million patterns, built in ~6 minutes). With a coarse pointing (`--approx-ra/--approx-dec`) only the tiles covering the search disc load instead — for a 10 degree radius disc that was 18 of 768 tiles, 17.8 MB of 627 MB.

## List the brightest stars in a solved photo

- Pass `--list-brightest N` when the user asks what the brighter stars in a photo are, instead of circling one star. The script takes the N brightest peaks by image brightness, converts each to RA/Dec with the solved field, and reports the **brightest catalog star within 0.5 degrees** for each one. Do not use the nearest star by angle: on a wide phone field the distortion offsets are 1-10 arcmin and a faint field star can be angularly closer than the real bright star.
- The script dedupes split peaks: one bright star can produce two peaks ~13 px apart, and both match the same catalog star, so only the smaller-separation one is kept.
- The script flags a peak **suspect** when its brightest catalog star within 0.5 degrees is fainter than G 4.5. That is the ground-light screen: town lights and building lights are the brightest peaks in the image yet match only G 5-9 catalog stars, while real bright-star peaks all matched G < 3.5 catalog stars, even when distortion put them 10-18 arcmin off. The flag is a screen, not proof: one town light in the Sirius photo coincided with a real G 3.57 star's position and was not flagged, so always check whether a peak sits on a building, the horizon, or the image edge before naming it.
- Names come from the local star-name table (`data/star_names.json`, built from the HYG catalogue by `scripts/build_name_table.py`): 3,433 stars with a proper name, a Bayer designation or a Flamsteed number, plus curated Chinese names for the best-known stars (Vega 织女星, Sirius 天狼星, ...). The script attaches `name`, `name_zh` and `designation` to every `--list-brightest` entry and to the circled star's nearest catalog star, and prints them in the same lines. Lookup is by Hipparcos number for the brightest stars, otherwise by nearest position within 20 arcsec with a magnitude check that widens with the star's B-V colour (1.0 mag for blue stars, up to 2.0 mag for red ones: Gaia G is much redder than V, so a flat check used to reject red stars like Delta2 Lyrae). Stars with no name in the table are reported by catalog id. Use `--names-table <path>` to use another table, or `--no-names` to disable name lookup. Full detail, including the Bellatrix/Alnilam mislabelling this table caught, is in `references/star-names.md`.
- At ultra-wide FOV, stars less than about 0.5 degrees apart can merge into one peak. Before claiming a star is absent, project its catalog position into pixels with the solved field and check whether it falls on another star's peak or outside the frame: in the Sirius photo the star first labelled Bellatrix turned out to be Alnilam (its Hipparcos number, 26311, had been misremembered), and Bellatrix itself projects to x=2055, just outside the 2048 px frame. Do not name a star from a remembered catalog number; the local name table does the naming.
- A satellite or aircraft trail makes a line of spurious peaks. The solver tolerates it, but if a solve fails, look for a straight dotted line in the photo.
- Thin cloud does not kill the solve. The standard ladder now covers a field of view from 1 to 80 degrees: a photo wider than 80 degrees is outside what it covers, and a photo narrower than 1 degree needs approximate pointing plus a Gaia cone search instead of blind solving.
- Full detail, including the Sirius, Sagittarius and Cygnus cases that proved each point, is in `references/wide-field.md`.

## Annotate a solved photo

- Draw labelled circles with `scripts/annotate.py --image photo.jpg --labels star_photoX_result.json --labels-key stars --out annotated.jpg`. Labels come from the result JSON's `stars` list.
- A label shows the star's Chinese name when the table has one, else its English name without the parenthetical designation (`Nunki (sigma Sgr)` draws as `Nunki`). The font is Noto Sans CJK, because DejaVu has no Chinese glyphs and would draw boxes.
- `annotate.py` fills in `name_zh` from `data/star_names.json` by matching the label's English name or designation (proper name, Bayer designation with Greek words and Latin genitives, Flamsteed numbers). Use `--names-table <path>` for another table, or `--no-names` to skip lookup.
- Crowded or edge labels go in a `--overrides` JSON file keyed by the label's English `name`, with `dx` / `dy` / `anchor` per label. The photos' overrides live next to their result JSONs as `star_photoX_label_overrides.json`.

## Identify the circled star

- Pass the circled pixel with the top left origin and let the script convert it to the centred origin the solver uses.

- Let the script convert that centred pixel to right ascension and declination with the solved field.

- Let the script look up the nearest bright catalog star within 0.05 degrees and report its catalog identifier, magnitude and separation in arcseconds.

- The nearest star also gets its name from the local name table when it has one (`name`, `name_zh`, `designation` in the output JSON; see `references/star-names.md`).

- Use the Gaia query flow to fetch the full Gaia record for that position when the user wants parallax, colour or proper motion.

- Reject a nearest star when its separation is far above the solve error and say so in plain words.

## Check the result before you trust it

- Check that the match count is at least 10 and the root mean square error is only a few arcseconds on a clean synthetic field. On a saturated JPEG wide field, an RMSE up to about 100 arcseconds can still be a real solve if the matched list includes the brightest catalog stars and the target's nearest star is brighter than every other star within 0.05 degrees by a large margin; see `references/dense-field.md`. On a phone ultra-wide field, an RMSE up to about 150 arcseconds tight (300 loose) can still be a real solve if a tight asterism matches and the brightest catalog stars are present; see `references/wide-field.md`. Do not accept on match count alone: a loose match radius can return 118 "matches" at 270 arcseconds RMSE that mean nothing.

- Check that the brightest stars in the photo line up with the brightest stars in the solved list.

- Check that the circled star is not a planet, a satellite trail or a hot pixel before you name it.

- Check that a bright peak is not a ground light before you name it: town lights and building lights are often the brightest peaks in the image. A peak whose brightest catalog star within 0.5 degrees is fainter than G 4.5 is suspect; a real bright star matches a bright catalog star even when distortion puts it 10-18 arcmin off.

- Run `python3 -m py_compile` on both scripts after any edit and run a synthetic test before you run a real photo.

- Say what was verified and what is still untested in your reply.

## Available connectors

- Use `muse.connector_search` to find other connectors and `muse.skill_search` to find related skills.

- If nothing here fits, look on the web for a maintained API or MCP server and set it up with [Custom Connectors and MCPs](/opt/muse/skills/custom-connector-setup/SKILL.md), or build a custom connector.

## Websites

- [ESA Gaia Archive](https://gea.esac.esa.int/archive/) for running an ADQL query in a browser and for checking the Gaia DR3 data model.

- [CDS VizieR](https://vizier.cds.unistra.fr/) for a cone search against Gaia and other catalogs when the ESA archive is slow.

- [Tetra3rs on PyPI](https://pypi.org/project/tetra3rs/) for the current Tetra3rs release and for the bundled Gaia plus Hipparcos catalog.

- [Astrometry.net](https://nova.astrometry.net/) for a slower but very robust blind solve when Tetra3rs reports no match.

## Alternatives for better results

- Use a known pointing from GPS and a compass to skip the blind solve when the pointing error is only a few degrees.

- Use a deeper magnitude limit when the photo is a long exposure from a telescope and a brighter limit when the photo is a phone snapshot.

- Use Astrometry.net when the lens distortion is strong and the Tetra3rs error stays high after a retry.
