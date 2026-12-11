# Worked example

This example reproduces the synthetic test used to verify `match_image.py`. Use it to check a new install before running a real photo.

## Build a synthetic Vega field

Render a 1024 by 1024 image centred on Vega at right ascension 279.2347 and declination 38.7837 with a 15 degree field of view. Take catalog stars within 7 degrees from the Tetra3rs database, project them with a gnomonic projection, and draw each one as a Gaussian with a sigma of 1.5 pixels and an amplitude scaled by magnitude. Add a background of about 100 counts with a noise of 5 counts.

## Run the matcher

Run the matcher from the skill scripts folder with the synthetic image, a 15 degree field of view, and the centre pixel as the target.

```
python match_image.py --image synth.png --fov-deg 15 \
  --target-x 512 --target-y 512 --out result.json
```

## What a pass looks like

The test run solved to right ascension 279.2260 and declination 38.7923, which is about 31 arcseconds from the true centre. It reported 35 matches and a root mean square error of 16.47 arcseconds. The target was identified as the nearest catalog star with identifier minus 91262, magnitude 0.07 and a separation of 38.0 arcseconds, which is Vega in Hipparcos.

A pass is a centre within a few tens of arcseconds, at least 10 matches, and a target separation below about one arcminute. A fail is a no match status, a centre far from the known centre, or a target that resolves to a different bright star.

## Real photo: dense Milky Way field, Vega

This reproduces the real-photo solve from 2026-12-10. Full detail
is in `references/dense-field.md`; the numbers below are the
acceptance check.

```
python match_image.py --image 1000125909_0_ypcj.jpg --fov-deg 20 --dense-field \
  --target-x 750 --target-y 550 --out result.json
```

Expected: peak centroids 200, solved via peaks at FOV estimate
35°, centre RA 283.2089° Dec 36.4515°, FOV 34.31°, roll 178.54°,
36 matches, RMSE 75.6 arcsec. Target raw RA 279.21818°
Dec 38.77698°, refined RA 279.23540° Dec 38.80803°, nearest
catalog star Vega (织女星, α Lyr), Hipparcos -91262, G=0.07,
refined separation 80.5 arcsec. (An earlier run with the
120-peak cap gave 27 matches, RMSE 73.8 arcsec and a 37.2
arcsec refined separation; both runs identify Vega.) The
default Tetra3rs flow gives no match on this photo, so a pass
here is specifically a dense-field pass, not a default-flow
pass.

## Real photo: sparse phone wide-angle field, Orion

This reproduces the real-photo solve from 2026-12-10. Full detail
is in `references/wide-field.md`; the numbers below are the
acceptance check.

```
python match_image.py --image 1000125910_0_wzg6.jpg --fov-deg 20 \
  --centroid-method auto --out result.json
```

Expected: the standard ladder runs default Tetra3rs (no match),
then dense-field peaks (no match), then ultra-wide peaks:
peak threshold auto-lowers to 60, 41 peaks, 50-80° database,
solved at FOV estimate 70°, centre RA 92.2804° Dec 21.3173°,
roll -116.44°, FOV 73.70°, 11 matches at match radius 0.001,
RMSE 57.7 arcsec. Identified: Orion's belt, Betelgeuse,
Rigel, Aldebaran, Pleiades (M45) at the bottom right,
Capella, Pollux, Castor, Procyon. (An earlier manual run
with the top 40 peaks instead of 41 gave the same centre
and FOV with 17 matches, RMSE 136.6 arcsec; the field
identification is the same either way.) A pass here is
specifically an ultra-wide pass, and the first build of
the 50-80° database is slow (minutes); the cache makes
later runs fast.

## Real photo: winter sky, Sirius — list the brightest stars

This reproduces the `--list-brightest` run from
2026-12-10. Full detail is in
`references/wide-field.md` ("What the later photos
added").

```
python match_image.py --image 1000125915_2_eq1n.jpg --fov-deg 20 \
  --centroid-method auto --list-brightest 20 --out result.json
```

Expected: ultra-wide-peaks, peak threshold 80, 73 peaks,
solved at FOV estimate 70°, centre RA 110.4136°
Dec −19.9717°, roll −163.14°, FOV 72.94°, 19 matches,
RMSE 136.6 arcsec. The list starts Sirius (G −1.11,
5.0′), Rigel (G 0.18, 1.5′), Betelgeuse (G −0.05,
1.6′), Procyon (G 0.31, 12.0′), Alnilam (G 1.66,
0.7′), Alnitak (G 1.73, 1.3′). Peaks with y > 1400
are flagged `suspect` — they are building and town
lights, matching only G 5–9 catalog stars. Bellatrix
is not in the list: it projects to x=2055, just
outside the 2048 px frame. A pass is a list whose
non-suspect entries are all real bright stars (G < 3.5)
and whose suspect entries are all on the ground, a
building, or the image edge.

## Real photo: zoomed Orion sword — list the brightest stars

This reproduces the `--list-brightest` run from
2026-12-10. Full detail is in
`references/wide-field.md` ("Zoomed photo").

```
python match_image.py --image 1000125916_3_yenk.jpg --fov-deg 20 \
  --centroid-method auto --list-brightest 15 --out result.json
```

Expected: default Tetra3rs no match, dense-field
peaks no match, **zoomed-peaks solved** at FOV
estimate 5°, centre RA 82.2685° Dec −3.3981°,
roll 139.54°, FOV 2.24°, 23 matches, RMSE 5.0
arcsec (45 peaks at threshold 120; a manual run
with 120 peaks at threshold 60 gave 62 matches). The list starts
Eta Orionis (G 3.62, 0.1′), 42 Orionis (G 4.49,
0.2′), then the M42 core (G 4.96 match, 1.7′,
flagged suspect because a nebula core is not a
star). The remaining entries are G 5.5–7.5
stars, also flagged suspect because on a zoomed
field the stars in frame are genuinely faint.
A pass is a zoomed-peaks solve with a small
RMSE (single-digit arcsec) and a brightest entry
that is a real bright star.

## Run the Gaia query

The Gaia query needs network access to the ESA Gaia Archive. Run it with a small cone first.

```
python query_gaia.py --ra 279.2347 --dec 38.7837 --radius 0.2 \
  --mag-limit 9 --top 5
```

A successful run prints the centre, the row count and the brightest star, and writes the output file when `--out` is given. In the sandbox used to write this skill the call failed with an SSL error from the sandbox egress, so run this step once on the user machine before trusting it.
