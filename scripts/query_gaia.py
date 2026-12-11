"""Query Gaia DR3 stars around a sky position with astroquery.gaia.

Usage
-----
Cone search around Vega, radius 1 degree, G brighter than 12, top 500:

    python query_gaia.py --ra 279.2347 --dec 38.7837 --radius 1.0 \
        --mag-limit 12 --top 500 --out stars.csv

Resolve a named object first, then query around it:

    python query_gaia.py --name "Vega" --radius 0.5 --mag-limit 10

The script uses one ADQL query against gaiadr3.gaia_source. It selects
only the columns the matching flow needs, filters on magnitude, and
orders by brightness so the brightest stars come first. Gaia DR3 positions
are epoch J2016.0, so the returned pmra and pmdec let a caller propagate
a star to the observation epoch when arcsecond accuracy matters.
"""

from __future__ import annotations

import argparse
import sys

from astropy.table import Table
from astroquery.gaia import Gaia
from astroquery.simbad import Simbad


COLUMNS = (
    "source_id, ra, dec, phot_g_mean_mag, bp_rp, "
    "parallax, pmra, pmdec, ruwe"
)


def resolve_name(name: str) -> tuple[float, float]:
    """Resolve an object name to RA and Dec in degrees with Simbad."""
    result = Simbad.query_object(name)
    if result is None or len(result) == 0:
        raise ValueError(f"Simbad could not resolve {name!r}")
    row = result[0]
    ra = float(row["ra"])
    dec = float(row["dec"])
    return ra, dec


def build_adql(
    ra_deg: float,
    dec_deg: float,
    radius_deg: float,
    mag_limit: float,
    top_n: int,
) -> str:
    """Build a cone search ADQL query for gaiadr3.gaia_source."""
    return (
        f"SELECT TOP {top_n} {COLUMNS} "
        "FROM gaiadr3.gaia_source "
        "WHERE 1 = CONTAINS("
        "POINT('ICRS', ra, dec), "
        f"CIRCLE('ICRS', {ra_deg}, {dec_deg}, {radius_deg})) "
        f"AND phot_g_mean_mag < {mag_limit} "
        "ORDER BY phot_g_mean_mag"
    )


def query_cone(
    ra_deg: float,
    dec_deg: float,
    radius_deg: float = 1.0,
    mag_limit: float = 12.0,
    top_n: int = 1000,
) -> Table:
    """Run a Gaia DR3 cone search and return the result as a Table."""
    if not 0.0 <= ra_deg < 360.0:
        raise ValueError("ra must be in the range 0 to 360 degrees")
    if not -90.0 <= dec_deg <= 90.0:
        raise ValueError("dec must be in the range -90 to 90 degrees")
    if radius_deg <= 0.0 or radius_deg > 5.0:
        raise ValueError("radius must be greater than 0 and at most 5 degrees")
    if not 3.0 <= mag_limit <= 21.0:
        raise ValueError("mag-limit must be in the range 3 to 21")
    if top_n <= 0:
        raise ValueError("top must be a positive integer")

    query = build_adql(ra_deg, dec_deg, radius_deg, mag_limit, top_n)
    job = Gaia.launch_job_async(query)
    table = job.get_results()
    return table


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Query Gaia DR3 stars in a cone around a sky position."
    )
    parser.add_argument("--ra", type=float, default=None,
                        help="Right ascension in degrees, 0 to 360")
    parser.add_argument("--dec", type=float, default=None,
                        help="Declination in degrees, -90 to 90")
    parser.add_argument("--name", type=str, default=None,
                        help="Object name to resolve with Simbad, e.g. Vega")
    parser.add_argument("--radius", type=float, default=1.0,
                        help="Cone radius in degrees, default 1.0")
    parser.add_argument("--mag-limit", type=float, default=12.0,
                        help="Faintest G magnitude to keep, default 12.0")
    parser.add_argument("--top", type=int, default=1000,
                        help="Maximum rows to return, default 1000")
    parser.add_argument("--out", type=str, default=None,
                        help="Output CSV path. Prints a summary when omitted")
    args = parser.parse_args(argv)

    if args.name:
        try:
            args.ra, args.dec = resolve_name(args.name)
        except Exception as exc:  # noqa: BLE001 - report and exit cleanly
            print(f"Could not resolve {args.name!r}: {exc}", file=sys.stderr)
            return 2
    if args.ra is None or args.dec is None:
        parser.error("give --ra and --dec, or give --name")

    try:
        table = query_cone(
            args.ra, args.dec, args.radius, args.mag_limit, args.top
        )
    except Exception as exc:  # noqa: BLE001 - network and TAP errors vary
        print(f"Gaia query failed: {exc}", file=sys.stderr)
        print("Check the network and the ESA Gaia Archive, then retry "
              "with a smaller radius or a brighter mag-limit.",
              file=sys.stderr)
        return 1

    print(f"centre ra={args.ra} dec={args.dec} radius={args.radius} deg")
    print(f"returned {len(table)} stars brighter than G={args.mag_limit}")
    if len(table):
        brightest = table[0]
        print(f"brightest source_id={brightest['source_id']} "
              f"G={brightest['phot_g_mean_mag']:.2f} "
              f"ra={brightest['ra']:.5f} dec={brightest['dec']:.5f}")
    if args.out:
        table.write(args.out, format="csv", overwrite=True)
        print(f"wrote {args.out}")
    else:
        print(table[:20])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
