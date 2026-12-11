# Gaia ADQL reference

Use this reference when the query in `scripts/query_gaia.py` needs to change. It records the exact ADQL shape, the columns that matter for matching, and the limits that catch people out.

## The query shape

The script queries `gaiadr3.gaia_source` with a cone search and a magnitude filter.

```
SELECT TOP 1000 source_id, ra, dec, phot_g_mean_mag, bp_rp,
  parallax, pmra, pmdec, ruwe
FROM gaiadr3.gaia_source
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec),
  CIRCLE('ICRS', 279.2347, 38.7837, 1.0))
  AND phot_g_mean_mag < 12
ORDER BY phot_g_mean_mag
```

Keep `SELECT TOP` in the query. ADQL has no `LIMIT` keyword, and a wide query without `TOP` can time out or be rejected. Never run `SELECT *` against `gaiadr3.gaia_source`. The table has more than 150 columns and about 1.8 billion rows.

## Columns to keep

- `source_id` is the stable Gaia identifier. Use it as the join key when a later step needs the full Gaia record.
- `ra` and `dec` are ICRS positions at epoch J2016.0.
- `phot_g_mean_mag` is the G band magnitude. Use it to match the photo depth and to sort by brightness.
- `bp_rp` is the colour. Use it only as a sanity check, not as a match key, because camera colour is not calibrated.
- `parallax`, `pmra` and `pmdec` let a caller propagate a position to the observation epoch. Apply proper motion when arcsecond accuracy matters over several years.
- `ruwe` below 1.4 marks a clean single star astrometric solution. Filter on it when a bad position would break a match.

## Limits to respect

- Anonymous ESA Gaia Archive jobs cap output at about 3,000,000 rows. A faint limit over a wide radius hits that cap fast.
- Keep the radius at 5 degrees or less per query. Split a wide field into smaller cones instead of widening one query.
- Pick the magnitude limit from the photo depth. A phone field is usually G brighter than 8 to 10, a DSLR field is usually G brighter than 12 to 14.
- The live ESA query was not run successfully in the sandbox used to write this skill. The network call to the Gaia Archive failed with an SSL error from the sandbox egress. The ADQL above follows the documented astroquery pattern, so treat the query as standard and untested live, and run the script once on the user machine before trusting it in a workflow.
