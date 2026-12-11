# Dense-field solve: Milky Way photo, Vega case

This is the scheme that solved a real dense-field photo after the
default Tetra3rs flow failed on it. Use it whenever a photo is a
Milky Way band, a wide field with hundreds of visible stars, or a
saturated bright star that the default extractor drops.

## The case that forced it

- Photo: `1000125909_0_ypcj.jpg`, 1280x1280 RGB JPEG, 743 KB.
  No focal length, pointing, location or time was given.
- Question: what is the brightest blue star, at about pixel
  (750, 550) top-left origin?
- Result: **Vega / 织女星, α Lyrae, Hipparcos -91262, G=0.07,
  RA 279.2365°, Dec 38.7857°.** Field centre RA 283.2089°,
  Dec 36.4515°, FOV 34.31°, roll 178.54°, 36 matches, RMSE
  75.6 arcsec. Refined target RA 279.23540°, Dec 38.80803°,
  80.5 arcsec from Vega. The nearest other catalog star in
  that patch is G=9.67, so the identification is unambiguous
  despite the large RMSE. (An earlier run with the 120-peak
  cap gave 27 matches, RMSE 73.8 arcsec and a 37.2 arcsec
  refined separation; keeping 200 peaks adds matches but
  moves the refined position within the solve error. Both
  runs identify Vega.) Result file:
  `~/workspace/star_photo_vega_result.json`.
- Astrometry.net Nova (`nova.astrometry.net`) was unreachable
  from all three browser routes in the same session (main site
  loaded, Nova subdomain connection reset), so no upload or
  solve happened there. This scheme is the local fallback.

## Why the default flow failed

1. **Thresholding alone does not fix it.** Cutting the image
   at grey levels 80 / 120 / 150 / 180 / 200 and re-running
   Tetra3rs gave 16-200 centroids but still no solve, and the
   target star was absent from every centroid list.
2. **`deblend="reject"` drops the target.** Tetra3rs' default
   in `match_image.py` rejects blended stars. In a dense field
   the brightest star is saturated and blended with neighbours,
   so it was rejected outright. With `deblend="reject"` there
   was no centroid within 30 px of the target; with
   `deblend="off"` it appeared at centred (113.8, -88.8) with
   brightness 264,584, the third brightest in the image.
3. **`deblend="off"` merges stars.** The brightest
   `deblend="off"` centroids had covariance traces of
   200-3,600 (a point star is ~3-10), i.e. whole clusters
   merged into one blob with a wrong centroid. Solving with
   those centroids failed at every FOV from 3° to 30°.
4. **Downsampling does not fix it either.** At 1/2, 1/4 and
   1/8 scale the same split held: `reject` gave point-like
   centroids but no target, `off` gave huge blobs. No solve.
5. **The true FOV was outside the default database.**
   The default database for a 20° estimate covers only
   14-30°. The field is ~34°. A solve needs a database
   built for 10-45°.

## The scheme

### 1. Find peaks, don't fit blobs

Use local maxima, implemented in
`scripts/match_image.py: extract_peak_centroids` (scipy,
already in `requirements.txt`):

- Gaussian-blur the grey image, sigma 2 px, to suppress
  single-pixel noise and JPEG artefacts.
- A pixel is a peak when it equals the maximum in a 21x21
  window and is above a threshold, 120 grey levels for a
  0-255 JPG. This splits stars that the deblender either
  rejects or merges.
- Keep the brightest peaks, enforcing a minimum separation
  of 12 px, up to 200 peaks. On the Vega photo this gave
  701 peaks above 120, 200 kept, and the target was the
  brightest peak, at (749, 549), peak 249.
- Refine each peak in a 9x9 window: subtract the median
  of a surrounding 40x40 patch as background, then take
  the flux-weighted centroid. This gives sub-pixel
  positions even for saturated stars, whose flat cores
  defeat a Gaussian fit. The refined target was
  (749.06, 548.99).

If fewer than 20 peaks survive, lower the threshold
(120 -> 80 -> 50). If far more than 200 survive, the
brightest 200 are still the right set to solve with.

### 2. Build a wide database and sweep the FOV

- Database: Gaia DR3 + Hipparcos, mag limit 11, FOV
  10-45° (clamped to 60°). In the Vega case:
  482,176 stars, 1,154,145 patterns.
- Try FOV estimates in order: the user's estimate, then
  10, 15, 20, 25, 30, 35, 40°. Only 35° solved.
- Tighten the match radius to 0.001 of the FOV
  (default 0.01 accepts too many false matches at
  35°: 118 matches at RMSE 273 arcsec). With 0.001 the
  Vega solve gave 36 matches, RMSE 75.6 arcsec.
  A loose-radius solve that returns
  ~all centroids as matches at RMSE > 200 arcsec is a
  false positive, not a solve.

### 3. Refine the target with the matched stars

The raw solve can carry a systematic ~1 pixel error on
saturated JPEG fields (scale ~96 arcsec/px here, so
~70 arcsec RMSE). Fit an affine transform from centred
pixels to gnomonic coordinates around the solved centre,
using the matched centroid/catalog pairs
(`refine_target_with_matches` in the script), then
deproject the target pixel through that fit.

Before that, **snap the target to the nearest detected
centroid within 5 px**: the user pixel is usually
rounded, and on a wide field 1 px is ~100 arcsec.
In the Vega case the rounded (750, 550) is 1.4 px
from the refined peak (749.06, 548.99). Snapping
keeps the target on the detected star instead of on
empty sky 1.4 px away; with the 200-peak solve it
moves the refined separation from ~93 arcsec to
~80 arcsec. The script records both
the user pixel and `snapped_pixel_x/y` in the output.

- Vega case: raw target (750, 550) -> RA 279.21818°,
  Dec 38.77698°, 60 arcsec from Vega.
- Refined target (after snapping) -> RA 279.23540°,
  Dec 38.80803°, 80.5 arcsec from Vega, and the matched
  centroid for Vega itself at (749, 549) sits ~82 arcsec
  from catalog. All of these are within the ~76 arcsec
  solve RMSE, so they are consistent with one another;
  the identification rests on the brightness gap
  (G 0.07 vs 9.67 for the next star), not on arcsecond
  precision.
- Use the refined position for the nearest-star lookup,
  and keep both raw and refined coordinates in the
  output JSON.

### 4. Accept / reject

Accept when all of these hold:

- At least 10 matches, and the matched list includes
  the brightest catalog stars in the field (here Vega
  G=0.07, plus G=2.65 and G=2.92 stars).
- The target's nearest catalog star is brighter than
  every other star within ~0.05° by a large margin
  (here 0.07 vs 9.67).
- The refined separation is of the same order as the
  solve RMSE (here 80 arcsec vs 76 arcsec RMSE).

Do **not** accept on match count alone: a loose
match radius can return 118 "matches" at 270 arcsec
RMSE that mean nothing. Do not accept a nearest star
whose separation is far above the RMSE without a
brightness argument for why it must be that star.

## How to run it

```
python match_image.py --image photo.jpg --fov-deg 20 --dense-field \
  --target-x 750 --target-y 550 --out result.json
```

`--dense-field` implies peak centroids, a wide 10-45°
database, mag limit at least 11, match radius 0.001,
and the FOV sweep. `--centroid-method peaks` selects
only the peak extractor; `--centroid-method auto`
tries Tetra3rs first and falls back to peaks on
failure. `--peak-threshold` adjusts the peak cut
(default 120). The output JSON records
`centroid_method`, `fov_estimate_deg`, the raw target
RA/Dec, and `refined_ra_deg` / `refined_dec_deg`
when the affine refinement had at least 6 good pairs.

## What is still imperfect

- RMSE ~76 arcsec on the real photo vs 3.54 arcsec on
  the synthetic Vega test. The gap is saturated JPEG
  peaks, blending, and unmodelled distortion, not a
  wrong identification: the brightness gap and the
  direct Vega match carry the identification.
- The peak threshold is in absolute grey levels and
  depends on exposure. A percentile-based threshold
  would be more portable; that is the next improvement
  if a second dense photo needs a different cut.
- Live Gaia ADQL was still untested in the sandbox
  (ESA archive SSL failure); run `query_gaia.py` once
  on the user machine before trusting it.
