"""Match a star photo to the bright star catalog with Tetra3rs.

Usage
-----
Solve a 20 degree field and identify the star at pixel (512, 384),
where pixel coordinates use the usual image origin at the top left:

    python match_image.py --image photo.jpg --fov-deg 20 \
        --target-x 512 --target-y 384 --out result.json

Solve only, without a target star:

    python match_image.py --image photo.jpg --fov-deg 12 --out result.json

Solve a dense Milky Way field (see references/dense-field.md):

    python match_image.py --image photo.jpg --fov-deg 20 --dense-field \
        --target-x 750 --target-y 550 --out result.json

Solve a sparse phone wide-angle field (see references/wide-field.md):

    python match_image.py --image photo.jpg --fov-deg 70 --ultra-wide \
        --out result.json

List the brightest stars in a solved photo instead of circling one
(see references/wide-field.md, "List the brightest stars"):

    python match_image.py --image photo.jpg --fov-deg 20 \
        --centroid-method auto --list-brightest 15 --out result.json

Solve a zoomed / cropped photo with a field of view below 10 degrees
(see references/wide-field.md, "Zoomed photo"):

    python match_image.py --image photo.jpg --fov-deg 20 --zoomed \
        --out result.json

Solve a very narrow telescope photo with a field of view of 1-2 degrees
(see references/wide-field.md, "Narrow photo"):

    python match_image.py --image photo.jpg --fov-deg 1.5 --narrow \
        --out result.json

When the field of view is unknown, use the standard ladder
``--centroid-method auto``: Tetra3rs first, then the dense-field
peak fallback, then the zoomed peak fallback, then the ultra-wide
fallback, then the narrow peak fallback. Each stage uses a
different database and FOV sweep, so a photo that fails the
first stage can still solve in a later one. The narrow stage is
last on purpose: wide phone photos are the common case, and the
1-2 degree database is the largest one, so loading it is the most
expensive step; a narrow photo fails the ultra-wide stage cheaply
(the 50-80 degree database is only ~23 MB) before reaching it.

The flow is deliberately split into three stages. First the script
extracts star centroids from the image. Then it solves the whole
field lost in space against a small bright star database built from
Gaia DR3 plus Hipparcos for the brightest stars. Only after the
field is solved does it convert the circled pixel to RA and Dec and
look up the nearest catalog star. A single star has no pattern of
its own, so matching it before solving the field cannot identify it
reliably.

Dense fields need a different first stage. Tetra3rs' default
centroid extractor with ``deblend="reject"`` drops saturated and
blended bright stars, and ``deblend="off"`` merges neighbouring
stars into one huge blob with a wrong centroid. The dense-field
mode therefore finds local maxima first (see
``extract_peak_centroids``), keeps only the brightest peaks, and
refines each one in a small window. That is the method that solved
the real 1280x1280 Milky Way photo in references/dense-field.md,
identifying its brightest blue star as Vega.

The database is cached under --cache-dir. The cache file name encodes
the magnitude limit and the field of view range, so a new limit or a
new field of view builds a new database instead of reusing the wrong one.

With --shared-catalog PATH (database format V5), the star catalog
(~19 MB at magnitude 10) is stored once per magnitude limit instead
of once per FOV range: PATH is a stem, the actual file inserts the
magnitude limit before the suffix (``shared.bin`` -> ``shared_g10.bin``),
and each FOV range is saved as a pattern table
(``tetra3_g10_fov10.0-45.0.pattern.bin``) that reattaches the shared
catalog on load. Without the option, each database is a single file
exactly as before.

When a pattern table or the shared catalog is missing from the
cache, the script downloads it from the project's GitHub Release
instead of building it from Gaia DR3 (which takes minutes per
range): the bundled ``data/star_db_manifest.json`` lists the
release tag, base URL, and each file's size and sha256, and a
downloaded file is verified against both before it is kept.
The two largest tables (1–2° and 2–10°) are split into ~100 MB
parts in the release (``*.part01`` …) and are joined back together
after download; the manifest lists each part's size and sha256.
Downloads only happen with --shared-catalog; use --no-download
to disable them, --db-base-url to point at another mirror, and
--db-manifest to use a different manifest. Magnitude 11
(``--dense-field``) has no release files and still builds locally.

With --approx-ra/--approx-dec (database format V6), only the sky
tiles covering the search disc are loaded instead of the whole
pattern table: each FOV range is split once into per-tile pattern
tables under ``<cache>/tetra3_g<mag>_fov<min>-<max>.tiles/`` (768
tiles at HEALPix nside 8, one file per tile plus ``manifest.json``),
and a solve loads the tiles intersecting the disc of radius
--approx-radius-deg (default max(--fov-deg, 10)) around the coarse
pointing. The radius must cover the pointing uncertainty plus the
field radius. Without a coarse pointing the full database loads
exactly as before.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shutil
import sys
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

import tetra3rs
from tetra3rs import Centroid, SolverDatabase


def load_image(path: str) -> np.ndarray:
    """Load a JPG, PNG, TIFF or FITS image as a float32 2D array."""
    suffix = Path(path).suffix.lower()
    if suffix in {".fits", ".fit", ".fts"}:
        from astropy.io import fits

        with fits.open(path) as handle:
            data = np.asarray(handle[0].data, dtype=np.float32)
        if data.ndim == 3:
            data = data[0]
        return data
    with Image.open(path) as image:
        grey = image.convert("L")
        return np.asarray(grey, dtype=np.float32)


def angular_sep_deg(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    """Return the angular separation of two sky positions in degrees."""
    ra1r, dec1r, ra2r, dec2r = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_sep = (
        math.sin(dec1r) * math.sin(dec2r)
        + math.cos(dec1r) * math.cos(dec2r) * math.cos(ra1r - ra2r)
    )
    cos_sep = max(-1.0, min(1.0, cos_sep))
    return math.degrees(math.acos(cos_sep))


class StarNameTable:
    """Local star-name lookup built from the HYG catalogue.

    Entries come from ``data/star_names.json`` (see
    ``scripts/build_name_table.py``): ~3,400 stars with a proper
    name, a Bayer designation or a Flamsteed number, positions
    propagated to epoch 2016.0. Lookup is by Hipparcos number
    for Tetra3rs ids below zero (the merged Gaia+Hipparcos
    catalog uses negative Hipparcos ids for the brightest stars),
    otherwise by nearest position within 20 arcsec with a
    magnitude check (|V - G| <= tol, where tol is 1.0 for blue
    stars and widens with the entry's B-V colour index to at
    most 2.0: tol = min(2.0, 1.0 + max(0, B-V - 1.0))). Gaia G
    is much redder than Johnson V, so for red stars G is
    brighter than V by up to ~2 mag; the old flat 1.0 check
    rejected them outright (Delta2 Lyrae: B-V 1.58, V - G
    1.30). The position match uses catalog positions on both
    sides, so 20 arcsec is generous; the magnitude check guards
    against attaching a bright neighbour's name to a faint field
    star.
    """

    def __init__(self, entries: list[dict]):
        self._by_hip: dict[int, dict] = {}
        vecs = []
        self._entries: list[dict] = []
        for entry in entries:
            if entry.get("hip") is not None:
                self._by_hip.setdefault(int(entry["hip"]), entry)
            ra, dec = math.radians(entry["ra"]), math.radians(entry["dec"])
            vecs.append((
                math.cos(dec) * math.cos(ra),
                math.cos(dec) * math.sin(ra),
                math.sin(dec),
            ))
            self._entries.append(entry)
        self._tree = None
        if vecs:
            from scipy.spatial import cKDTree

            self._tree = cKDTree(np.asarray(vecs, dtype=float))

    def lookup(
        self, catalog_id: int, ra_deg: float, dec_deg: float, magnitude: float
    ) -> dict | None:
        if catalog_id < 0:
            entry = self._by_hip.get(-catalog_id)
            if entry is not None:
                return entry
        if self._tree is None:
            return None
        ra, dec = math.radians(ra_deg), math.radians(dec_deg)
        vec = (
            math.cos(dec) * math.cos(ra),
            math.cos(dec) * math.sin(ra),
            math.sin(dec),
        )
        # 20 arcsec as a chord length on the unit sphere.
        chord = 2.0 * math.sin(math.radians(20.0 / 3600.0) / 2.0)
        _, idxs = self._tree.query(vec, k=3, distance_upper_bound=chord)
        for idx in np.atleast_1d(idxs):
            if int(idx) >= len(self._entries):
                continue
            entry = self._entries[int(idx)]
            if entry.get("mag") is None:
                return entry
            # Colour-dependent magnitude tolerance: Gaia G is much
            # redder than Johnson V, so for red stars G is brighter
            # than V by up to ~2 mag. Blue stars keep the old 1.0.
            bv = entry.get("bv")
            tol = 1.0
            if bv is not None:
                tol = min(2.0, 1.0 + max(0.0, bv - 1.0))
            if abs(entry["mag"] - magnitude) <= tol:
                return entry
        return None


def load_star_names(path: str | None = None) -> StarNameTable | None:
    """Load the bundled name table, or None when it is absent."""
    if path is None:
        path = (
            Path(__file__).resolve().parent.parent
            / "data" / "star_names.json"
        )
    else:
        path = Path(path)
    if not path.exists():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    entries = data.get("entries", [])
    print(f"loaded {len(entries)} star names from {path.name}")
    return StarNameTable(entries)


def format_star_name(found: dict | None) -> str:
    """Render a name-table hit as 'Vega (织女星, α Lyr)'.

    Accepts both the name-table record (keys ``zh`` / ``desig``)
    and an output entry (keys ``name_zh`` / ``designation``).
    Returns "" when the record carries no name.
    """
    if not found or "name" not in found:
        return ""
    text = found["name"]
    zh = found.get("zh") or found.get("name_zh")
    desig = found.get("desig") or found.get("designation")
    extra = [part for part in (zh, desig) if part]
    if extra:
        text += " (" + ", ".join(extra) + ")"
    return text


SKILL_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DB_MANIFEST = SKILL_ROOT / "data" / "star_db_manifest.json"


def load_db_manifest(path: Path) -> dict | None:
    """Load the star-database release manifest, or None if unreadable."""
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        print(f"warning: cannot read star DB manifest {path}: {exc}",
              file=sys.stderr)
        return None
    if not isinstance(manifest, dict) or "files" not in manifest:
        print(f"warning: star DB manifest {path} has no 'files' entry",
              file=sys.stderr)
        return None
    return manifest


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


class StarDbDownloader:
    """Download missing star-database files from a GitHub Release.

    The manifest (``data/star_db_manifest.json``) lists the release
    base URL and, for each file, its size and sha256. A download
    streams to a temporary file in the destination directory, is
    verified against size and sha256, and only then replaces the
    destination, so a failed or interrupted download never leaves a
    half-written database behind. A file that already exists with
    the manifest size is trusted without re-downloading; the
    Tetra3rs format itself refuses a corrupt file on load (the
    pattern table's catalog fingerprint check, and the tile
    manifest check), so a bad local copy still fails loudly.
    """

    def __init__(
        self,
        manifest: dict | None,
        base_url: str | None = None,
        enabled: bool = True,
    ):
        self.manifest = manifest or {}
        self.base_url = base_url or self.manifest.get("base_url")
        self.enabled = enabled and bool(self.base_url)
        self.downloaded: list[str] = []

    def entry(self, filename: str) -> dict | None:
        files = self.manifest.get("files")
        if not isinstance(files, dict):
            return None
        entry = files.get(filename)
        return entry if isinstance(entry, dict) else None

    def download(self, filename: str, dest: Path) -> bool:
        """Fetch ``filename`` into ``dest``; True when dest is usable."""
        if not self.enabled:
            return False
        entry = self.entry(filename)
        if dest.exists():
            if entry is None:
                return True
            if dest.stat().st_size == entry.get("size"):
                return True
            print(f"cached {dest} has the wrong size "
                  f"({dest.stat().st_size} != {entry.get('size')}); "
                  f"re-downloading")
        parts = entry.get("parts") if entry else None
        if parts:
            return self._download_parts(filename, entry, parts, dest)
        return self._download_one(filename, dest, entry)

    def _download_one(
        self, filename: str, dest: Path, entry: dict | None,
        record: bool = True,
    ) -> bool:
        """Download one file; True when ``dest`` is a verified copy."""
        expected_size = entry.get("size") if entry else None
        expected_sha256 = entry.get("sha256") if entry else None
        if dest.exists():
            if entry is None:
                return True
            if dest.stat().st_size == expected_size:
                print(f"using cached {filename} "
                      f"({dest.stat().st_size / (1 << 20):.1f} MB)")
                return True
            print(f"cached {filename} has the wrong size "
                  f"({dest.stat().st_size} != {expected_size}); "
                  f"re-downloading")
        url = f"{self.base_url.rstrip('/')}/{filename}"
        print(f"downloading {filename} from {url}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp_path = None
        try:
            request = urllib.request.Request(
                url, headers={"User-Agent": "star_matching/1.0"}
            )
            with urllib.request.urlopen(request, timeout=120) as response:
                with tempfile.NamedTemporaryFile(
                    dir=dest.parent, prefix=dest.name + ".",
                    suffix=".download", delete=False
                ) as tmp:
                    tmp_path = Path(tmp.name)
                    received = 0
                    last_reported = -1
                    while True:
                        chunk = response.read(1 << 20)
                        if not chunk:
                            break
                        tmp.write(chunk)
                        received += len(chunk)
                        if expected_size:
                            pct = int(received * 100 / expected_size)
                            if pct >= last_reported + 10:
                                last_reported = pct - (pct % 10)
                                print(f"  {filename}: {received / (1 << 20):.0f} "
                                      f"of {expected_size / (1 << 20):.0f} MB "
                                      f"({pct}%)")
            if expected_size is not None and received != expected_size:
                raise ValueError(
                    f"size mismatch: got {received}, expected {expected_size}"
                )
            if expected_sha256 is not None:
                actual = _sha256_file(tmp_path)
                if actual != expected_sha256:
                    raise ValueError(
                        f"sha256 mismatch: got {actual}, "
                        f"expected {expected_sha256}"
                    )
            os.replace(tmp_path, dest)
            tmp_path = None
        except (urllib.error.URLError, OSError, ValueError) as exc:
            print(f"download of {filename} failed ({exc}); "
                  f"will build the database locally instead",
                  file=sys.stderr)
            if tmp_path is not None:
                try:
                    tmp_path.unlink()
                except OSError:
                    pass
            return False
        print(f"downloaded {filename} "
              f"({dest.stat().st_size / (1 << 20):.1f} MB, sha256 OK)")
        if record:
            self.downloaded.append(filename)
        return True

    def _download_parts(
        self, filename: str, entry: dict, parts: list, dest: Path
    ) -> bool:
        """Download ``parts`` (``*.part01`` ...) and join them into ``dest``.

        The two largest pattern tables are split into ~100 MB parts
        in the release because the upload channel caps single files;
        each part is verified on its own, and the joined file is
        verified against the whole-file size and sha256 before it
        replaces the destination. Part files are deleted after a
        successful join; a part that already exists with the right
        size is reused, so an interrupted run resumes instead of
        starting over.
        """
        part_paths = []
        for part in parts:
            part_dest = dest.parent / part["name"]
            if not self._download_one(
                part["name"], part_dest, part, record=False
            ):
                return False
            part_paths.append(part_dest)
        tmp_path = None
        try:
            dest.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(
                dir=dest.parent, prefix=dest.name + ".",
                suffix=".download", delete=False
            ) as tmp:
                tmp_path = Path(tmp.name)
                for part_dest in part_paths:
                    with part_dest.open("rb") as handle:
                        shutil.copyfileobj(handle, tmp, length=1 << 20)
            expected_size = entry.get("size")
            if (
                expected_size is not None
                and tmp_path.stat().st_size != expected_size
            ):
                raise ValueError(
                    f"size mismatch: got {tmp_path.stat().st_size}, "
                    f"expected {expected_size}"
                )
            expected_sha256 = entry.get("sha256")
            if expected_sha256 is not None:
                actual = _sha256_file(tmp_path)
                if actual != expected_sha256:
                    raise ValueError(
                        f"sha256 mismatch: got {actual}, "
                        f"expected {expected_sha256}"
                    )
            os.replace(tmp_path, dest)
            tmp_path = None
        except (OSError, ValueError) as exc:
            print(f"joining parts of {filename} failed ({exc})",
                  file=sys.stderr)
            if tmp_path is not None:
                try:
                    tmp_path.unlink()
                except OSError:
                    pass
            return False
        for part_dest in part_paths:
            try:
                part_dest.unlink()
            except OSError:
                pass
        print(f"downloaded {filename} "
              f"({dest.stat().st_size / (1 << 20):.1f} MB, sha256 OK)")
        self.downloaded.append(filename)
        return True


class SharedCatalogCache:
    """Load-or-build pattern tables sharing one star catalog (format V5).

    The star catalog is stored once per magnitude limit under the stem
    given by --shared-catalog (``shared.bin`` -> ``shared_g10.bin``),
    instead of once per FOV range inside every database file. Each FOV
    range is a pattern table that reattaches the catalog on load; the
    fingerprint check in the V5 format refuses a pattern table loaded
    against a different catalog, so a stale or mismatched catalog fails
    loudly instead of decoding to wrong stars.

    The cache is keyed by magnitude limit because the dense stage uses
    mag 11 while the other stages use mag 10, so the two limits need
    different shared catalogs.
    """

    def __init__(
        self, stem: Path, downloader: StarDbDownloader | None = None
    ):
        self.stem = stem
        self.downloader = downloader
        self._catalogs: dict[float, tetra3rs.SharedCatalog] = {}

    def _catalog_path(self, mag_limit: float) -> Path:
        stem = self.stem
        return stem.with_name(f"{stem.stem}_g{mag_limit:g}{stem.suffix}")

    def _load_or_extract(
        self, mag_limit: float, database: SolverDatabase | None = None
    ) -> tetra3rs.SharedCatalog:
        if mag_limit in self._catalogs:
            return self._catalogs[mag_limit]
        path = self._catalog_path(mag_limit)
        if path.exists():
            catalog = tetra3rs.SharedCatalog.load_from_file(str(path))
        elif (
            database is None
            and self.downloader is not None
            and self.downloader.download(path.name, path)
        ):
            catalog = tetra3rs.SharedCatalog.load_from_file(str(path))
        elif database is not None:
            catalog = tetra3rs.SharedCatalog.from_database(database)
            path.parent.mkdir(parents=True, exist_ok=True)
            catalog.save_to_file(str(path))
        else:
            raise FileNotFoundError(
                f"pattern table exists but the shared catalog {path} "
                "is missing; delete the pattern table or regenerate "
                "the shared catalog"
            )
        self._catalogs[mag_limit] = catalog
        return catalog

    def get_database(
        self,
        mag_limit: float,
        fov_min: float,
        fov_max: float,
        pattern_path: Path,
    ) -> SolverDatabase:
        """Load a cached pattern table, or generate one and save it.

        The full database is generated (exactly as get_database does),
        then split: the star catalog is extracted once per magnitude
        limit and the pattern table is saved without it.
        """
        if pattern_path.exists():
            catalog = self._load_or_extract(mag_limit)
            return SolverDatabase.load_pattern_table(str(pattern_path), catalog)
        if (
            self.downloader is not None
            and self.downloader.download(pattern_path.name, pattern_path)
        ):
            catalog = self._load_or_extract(mag_limit)
            return SolverDatabase.load_pattern_table(str(pattern_path), catalog)
        database = SolverDatabase.generate_from_gaia(
            max_fov_deg=fov_max,
            min_fov_deg=fov_min,
            star_max_magnitude=mag_limit,
        )
        catalog = self._load_or_extract(mag_limit, database)
        database.save_pattern_table(str(pattern_path), catalog)
        return database


def fov_range_for_mode(mode: str, fov_deg: float) -> tuple[float, float]:
    """FOV range (min, max) in degrees for a database mode.

    Modes:
    - ``normal``: 0.7x to 1.5x of the estimated FOV, up to 80°.
    - ``wide``: 10 to 45° (dense / unknown-FOV fields).
    - ``ultra``: 50 to 80° (sparse phone wide-angle fields).
    - ``zoomed``: 2 to 10° (zoomed / cropped photos).
    - ``narrow``: 1 to 2° (very narrow telescope photos).
    """
    if mode == "narrow":
        return 1.0, 2.0
    if mode == "zoomed":
        return 2.0, 10.0
    if mode == "ultra":
        return 50.0, 80.0
    if mode == "wide":
        return (
            max(2.0, min(10.0, fov_deg * 0.7)),
            min(80.0, max(45.0, fov_deg * 1.5)),
        )
    return (
        max(2.0, fov_deg * 0.7),
        min(80.0, max(5.0, fov_deg * 1.5)),
    )


def get_database(
    fov_deg: float,
    mag_limit: float,
    cache_dir: Path,
    mode: str = "normal",
    shared_catalog: SharedCatalogCache | None = None,
) -> SolverDatabase:
    """Load a cached Tetra3rs database or build one from Gaia DR3.

    Modes: see ``fov_range_for_mode``. A field whose true FOV is outside
    its database range cannot solve, which is why the ladder in main()
    tries wider databases on failure instead of only widening the FOV
    estimate.

    With ``shared_catalog`` given, each database is a pattern table
    (``*.pattern.bin``) sharing that catalog; without it, each
    database is a single file as before.
    """
    fov_min, fov_max = fov_range_for_mode(mode, fov_deg)
    cache_dir.mkdir(parents=True, exist_ok=True)
    if shared_catalog is not None:
        pattern_path = (
            cache_dir
            / f"tetra3_g{mag_limit:g}_fov{fov_min:.1f}-{fov_max:.1f}.pattern.bin"
        )
        return shared_catalog.get_database(
            mag_limit, fov_min, fov_max, pattern_path
        )
    cache_path = cache_dir / f"tetra3_g{mag_limit:g}_fov{fov_min:.1f}-{fov_max:.1f}.bin"
    if cache_path.exists():
        return SolverDatabase.load_from_file(str(cache_path))
    database = SolverDatabase.generate_from_gaia(
        max_fov_deg=fov_max,
        min_fov_deg=fov_min,
        star_max_magnitude=mag_limit,
    )
    database.save_to_file(str(cache_path))
    return database


def get_tile_database(
    fov_deg: float,
    mag_limit: float,
    cache_dir: Path,
    mode: str,
    shared_catalog: SharedCatalogCache | None,
    approx: tuple[float, float, float],
) -> tuple[SolverDatabase, dict]:
    """Load only the sky tiles covering a coarse pointing (format V6).

    ``approx`` is (ra_deg, dec_deg, radius_deg); the radius must cover
    the pointing uncertainty plus the field radius (half the FOV or
    more). The full database is loaded or built exactly as
    ``get_database`` does, then split once into per-tile pattern tables
    under ``<cache>/tetra3_g<mag>_fov<min>-<max>.tiles/`` (with a
    ``manifest.json`` recording each tile's pattern count and byte
    size); later runs reuse the tile set. Only the tiles intersecting
    the search disc are loaded and merged into one database — the star
    catalog is the full shared catalog either way, so cone searches
    and target identification are unaffected.

    Returns (database, info) where info records the loaded tile ids,
    their total bytes, the full pattern-table (or single-file) bytes
    for comparison, and the FOV range. Raises on a stale manifest or
    a tile load failure; the caller falls back to the full database.
    """
    fov_min, fov_max = fov_range_for_mode(mode, fov_deg)
    database = get_database(
        fov_deg, mag_limit, cache_dir, mode=mode, shared_catalog=shared_catalog
    )
    if shared_catalog is not None:
        catalog = shared_catalog._load_or_extract(mag_limit)
        full_path = (
            cache_dir
            / f"tetra3_g{mag_limit:g}_fov{fov_min:.1f}-{fov_max:.1f}.pattern.bin"
        )
    else:
        catalog = tetra3rs.SharedCatalog.from_database(database)
        full_path = (
            cache_dir
            / f"tetra3_g{mag_limit:g}_fov{fov_min:.1f}-{fov_max:.1f}.bin"
        )
    tile_dir = (
        cache_dir
        / f"tetra3_g{mag_limit:g}_fov{fov_min:.1f}-{fov_max:.1f}.tiles"
    )
    manifest_path = tile_dir / "manifest.json"
    manifest = None
    if manifest_path.exists():
        try:
            candidate = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            candidate = None
        if (
            candidate is not None
            and candidate.get("catalog_fingerprint") == catalog.fingerprint
            and candidate.get("tile_nside") == tetra3rs.TILE_NSIDE
            and candidate.get("total_patterns") == database.num_patterns
            # Floats: the manifest stores FOV/magnitude back-converted
            # from f32 radians, so compare with tolerance, not == (30 deg
            # round-trips to 30.0000019, and 20 * 0.7 is
            # 14.000000000000002 in float). 1e-4 deg is 0.36 arcsec,
            # far below any meaningful FOV difference.
            and abs(float(candidate.get("min_fov_deg", -1)) - fov_min) < 1e-4
            and abs(float(candidate.get("max_fov_deg", -1)) - fov_max) < 1e-4
            and abs(float(candidate.get("star_max_magnitude", -1)) - mag_limit) < 1e-4
        ):
            manifest = candidate
        else:
            print(f"tile manifest {manifest_path} is stale; rebuilding tile set")
    if manifest is None:
        manifest = database.save_tile_set(str(tile_dir), catalog)
        manifest_path.write_text(
            json.dumps(manifest, indent=2), encoding="utf-8"
        )
        print(f"built tile set in {tile_dir} "
              f"({manifest['num_tiles']} tiles, "
              f"{manifest['total_patterns']} patterns)")
    ra_deg, dec_deg, radius_deg = approx
    tiles = tetra3rs.tiles_for_disc(ra_deg, dec_deg, radius_deg)
    tile_db = SolverDatabase.load_tile_set(str(tile_dir), catalog, tiles)
    by_id = {entry["tile"]: entry for entry in manifest["tiles"]}
    tiles_bytes = sum(by_id[t]["bytes"] for t in tiles if t in by_id)
    full_bytes = full_path.stat().st_size if full_path.exists() else None
    info = {
        "tiles_loaded": [int(t) for t in tiles],
        "num_tiles_loaded": len(tiles),
        "num_tiles_total": int(manifest["num_tiles"]),
        "tiles_bytes": int(tiles_bytes),
        "full_pattern_bytes": int(full_bytes) if full_bytes is not None else None,
        "patterns_loaded": int(tile_db.num_patterns),
        "patterns_total": int(database.num_patterns),
        "fov_range_deg": [float(fov_min), float(fov_max)],
        "mag_limit": float(mag_limit),
    }
    print(f"[tiles] loaded {len(tiles)} of {manifest['num_tiles']} tiles "
          f"({tile_db.num_patterns} of {database.num_patterns} patterns, "
          f"{tiles_bytes} of {full_bytes} bytes) for the hint disc")
    return tile_db, info


def extract_centroids(
    image: np.ndarray,
    sigma: float,
    max_centroids: int,
) -> list[Centroid]:
    """Extract star centroids with Tetra3rs and keep the brightest ones."""
    result = tetra3rs.extract_centroids(
        image,
        sigma_threshold=sigma,
        max_centroids=max_centroids,
        deblend="reject",
    )
    centroids = sorted(
        result.centroids, key=lambda c: c.brightness, reverse=True
    )
    return centroids


def extract_peak_centroids(
    image: np.ndarray,
    peak_threshold: float = 120.0,
    window: int = 21,
    min_sep: int = 12,
    max_centroids: int = 200,
    blur_sigma: float = 2.0,
    refine_half: int = 4,
) -> list[Centroid]:
    """Find stars as local maxima, for dense / saturated fields.

    Steps, verified on a real 1280x1280 Milky Way photo (2026-12-10,
    see references/dense-field.md):
    1. Gaussian-blur the image (sigma 2 px) to suppress single-pixel
       noise and JPEG artefacts.
    2. A pixel is a peak when it equals the maximum in a 21x21
       window and is above ``peak_threshold``. This splits stars
       that Tetra3rs' deblender either rejects or merges.
    3. Keep the brightest peaks, enforcing a minimum separation of
       12 px so one star does not produce several peaks.
    4. Refine each peak in a 9x9 window: subtract the median of a
       surrounding 40x40 patch as background, then take the
       flux-weighted centroid. This gives sub-pixel positions even
       for saturated stars, whose flat cores defeat a Gaussian fit.

    Returns centroids in Tetra3rs centred coordinates, sorted by
    peak brightness descending. Requires scipy (already in
    requirements.txt). If the threshold yields fewer than 20 peaks,
    the caller should lower it; the function itself does not guess.
    """
    from scipy import ndimage

    height, width = image.shape
    blurred = ndimage.gaussian_filter(image, blur_sigma)
    local_max = ndimage.maximum_filter(blurred, size=window)
    peak_mask = (blurred == local_max) & (blurred > peak_threshold)
    ys, xs = np.where(peak_mask)
    values = blurred[ys, xs]
    order = np.argsort(values)[::-1]
    kept: list[tuple[int, int, float]] = []
    for i in order:
        x, y = int(xs[i]), int(ys[i])
        if any((x - kx) ** 2 + (y - ky) ** 2 < min_sep**2 for kx, ky, _ in kept):
            continue
        kept.append((x, y, float(values[i])))
        if len(kept) >= max_centroids:
            break
    centroids: list[Centroid] = []
    for x, y, peak in kept:
        x0, x1 = max(0, x - refine_half), min(width, x + refine_half + 1)
        y0, y1 = max(0, y - refine_half), min(height, y + refine_half + 1)
        patch = image[y0:y1, x0:x1].astype(float)
        bg = float(np.median(
            image[max(0, y - 20): y + 20, max(0, x - 20): x + 20]
        ))
        weights = np.clip(patch - bg, 0, None)
        if weights.sum() == 0:
            cx, cy = float(x), float(y)
        else:
            yy, xx = np.mgrid[y0:y1, x0:x1]
            cx = float((xx * weights).sum() / weights.sum())
            cy = float((yy * weights).sum() / weights.sum())
        # Tetra3rs centred origin: middle pixel is ((w-1)/2, (h-1)/2).
        centroids.append(Centroid(
            x=cx - (width - 1) / 2.0,
            y=cy - (height - 1) / 2.0,
            brightness=peak,
        ))
    return centroids


def extract_peak_centroids_auto(
    image: np.ndarray,
    max_centroids: int = 200,
    thresholds: tuple[float, ...] = (120.0, 80.0, 60.0, 40.0),
) -> tuple[list[Centroid], float]:
    """Peak centroids with an auto-lowering threshold.

    Try the thresholds in order and stop at the first one that
    yields at least 40 peaks. A fixed threshold of 120 grey
    levels works for a bright Milky Way photo but yields only
    13 peaks on a dim phone photo (median grey ~22).
    Returns (centroids, threshold_used). On the second real
    photo (Orion, see references/wide-field.md) threshold 60
    gave 41 peaks and threshold 40 gave 118; 60 was used.
    """
    cents: list[Centroid] = []
    threshold = thresholds[-1]
    for threshold in thresholds:
        cents = extract_peak_centroids(
            image, peak_threshold=threshold, max_centroids=max_centroids
        )
        print(f"peak centroids: {len(cents)} (threshold {threshold})")
        if len(cents) >= 40:
            return cents, threshold
    return cents, threshold


def identify_brightest(
    database: SolverDatabase,
    result,
    centroids: list[Centroid],
    image_shape: tuple[int, int],
    top_n: int,
    names: StarNameTable | None = None,
) -> list[dict]:
    """Identify the brightest stars in a solved photo.

    Takes the brightest peaks by image brightness, converts each
    to RA/Dec with the solved field, and reports the **brightest**
    catalog star within 0.5 degrees — not the nearest by angle.
    On a wide phone field the distortion offsets are 1–10 arcmin
    and a faint field star can be angularly closer than the real
    bright star, so nearest-by-angle misidentifies; brightest
    within 0.5 degrees does not. This is the procedure used for
    the real photos in references/wide-field.md.

    Two safeguards, both learned from real photos:

    - Dedupe: one bright star can produce two peaks ~13 px apart
      (photo 5, 2026-12-10). When two peaks match the same catalog
      star, keep the one with the smaller angular separation.
    - Suspect flag: a peak whose brightest catalog star within
      0.5 degrees is fainter than G 4.5 is probably not a star at
      all — town lights and building lights (photos 4 and 5) are
      the brightest peaks in the image yet match only G 5–9
      catalog stars. Real bright-star peaks all matched G < 3.5
      catalog stars, even when distortion put them 10–18 arcmin
      off (Alphard 17.9 arcmin, Procyon 12 arcmin), so the check
      is catalog brightness, not separation alone.
    """
    height, width = image_shape
    ranked = sorted(centroids, key=lambda c: c.brightness, reverse=True)
    entries: list[dict] = []
    for centroid in ranked[: max(top_n * 3, top_n + 10)]:
        ra, dec = result.pixel_to_world(centroid.x, centroid.y)
        nearby = database.cone_search(ra, dec, 0.5)
        if not nearby:
            continue
        best = min(nearby, key=lambda s: s.magnitude)
        found = (
            names.lookup(best.id, best.ra_deg, best.dec_deg, best.magnitude)
            if names is not None else None
        )
        entry = {
            "pixel_x": float(centroid.x + (width - 1) / 2.0),
            "pixel_y": float(centroid.y + (height - 1) / 2.0),
            "brightness": float(centroid.brightness),
            "ra_deg": float(ra),
            "dec_deg": float(dec),
            "catalog_id": int(best.id),
            "magnitude": float(best.magnitude),
            "separation_arcmin": float(
                angular_sep_deg(ra, dec, best.ra_deg, best.dec_deg) * 60.0
            ),
            "suspect": bool(best.magnitude > 4.5),
        }
        if found is not None:
            entry["name"] = found["name"]
            if found.get("zh"):
                entry["name_zh"] = found["zh"]
            if found.get("desig"):
                entry["designation"] = found["desig"]
        entries.append(entry)
    by_id: dict[int, dict] = {}
    for entry in entries:
        previous = by_id.get(entry["catalog_id"])
        if previous is None or (
            entry["separation_arcmin"] < previous["separation_arcmin"]
        ):
            by_id[entry["catalog_id"]] = entry
    deduped = sorted(
        by_id.values(), key=lambda e: e["brightness"], reverse=True
    )
    return deduped[:top_n]


def identify_target(
    database: SolverDatabase,
    ra_deg: float,
    dec_deg: float,
    names: StarNameTable | None = None,
) -> dict | None:
    """Find the nearest bright catalog star to a solved RA and Dec."""
    nearby = database.cone_search(ra_deg, dec_deg, 0.05)
    if not nearby:
        return None
    best = min(
        nearby,
        key=lambda s: angular_sep_deg(ra_deg, dec_deg, s.ra_deg, s.dec_deg),
    )
    result = {
        "catalog_id": int(best.id),
        "ra_deg": float(best.ra_deg),
        "dec_deg": float(best.dec_deg),
        "magnitude": float(best.magnitude),
        "separation_arcsec": float(
            angular_sep_deg(ra_deg, dec_deg, best.ra_deg, best.dec_deg)
            * 3600.0
        ),
    }
    if names is not None:
        found = names.lookup(
            best.id, best.ra_deg, best.dec_deg, best.magnitude
        )
        if found is not None:
            result["name"] = found["name"]
            if found.get("zh"):
                result["name_zh"] = found["zh"]
            if found.get("desig"):
                result["designation"] = found["desig"]
    return result


def refine_target_with_matches(
    database: SolverDatabase,
    result,
    centroids: list[Centroid],
    target_x_centred: float,
    target_y_centred: float,
) -> tuple[float, float] | None:
    """Refine the target RA/Dec with an affine fit to matched stars.

    The raw Tetra3rs solve can carry a systematic ~1 pixel error on
    saturated JPEG fields (RMSE ~74 arcsec in the Vega case). Fit an
    affine transform from centred pixels to gnomonic coordinates
    around the solved centre, using the matched centroid/catalog
    pairs, then deproject the target pixel through that fit.
    Returns (ra_deg, dec_deg) or None when fewer than 6 good pairs
    are available.
    """
    pairs: list[tuple[float, float, float, float]] = []
    for index, catalog_id in zip(result.matched_centroids, result.matched_catalog_ids):
        centroid = centroids[int(index)]
        ra, dec = result.pixel_to_world(centroid.x, centroid.y)
        near = database.cone_search(ra, dec, 0.03)
        star = [s for s in near if s.id == catalog_id]
        if not star:
            continue
        pairs.append((centroid.x, centroid.y, star[0].ra_deg, star[0].dec_deg))
    if len(pairs) < 6:
        return None
    ra0, dec0 = math.radians(result.ra_deg), math.radians(result.dec_deg)

    def project(ra_deg: float, dec_deg: float) -> np.ndarray:
        ra, dec = math.radians(ra_deg), math.radians(dec_deg)
        d = (math.sin(dec) * math.sin(dec0)
             + math.cos(dec) * math.cos(dec0) * math.cos(ra - ra0))
        xi = math.cos(dec) * math.sin(ra - ra0) / d
        eta = (math.sin(dec) * math.cos(dec0)
               - math.cos(dec) * math.sin(dec0) * math.cos(ra - ra0)) / d
        return np.array([xi, eta])

    xy = np.array([[p[0], p[1]] for p in pairs], float)
    uv = np.array([project(p[2], p[3]) for p in pairs])
    design = np.hstack([xy, np.ones((len(xy), 1))])
    coef, *_ = np.linalg.lstsq(design, uv, rcond=None)
    xi, eta = np.array([target_x_centred, target_y_centred, 1.0]) @ coef
    rho = math.hypot(xi, eta)
    if rho == 0:
        return float(result.ra_deg), float(result.dec_deg)
    c = math.atan(rho)
    dec = math.asin(
        math.cos(c) * math.sin(dec0)
        + eta * math.sin(c) * math.cos(dec0) / rho
    )
    ra = ra0 + math.atan2(
        xi * math.sin(c),
        rho * math.cos(dec0) * math.cos(c) - eta * math.sin(dec0) * math.sin(c),
    )
    return math.degrees(ra) % 360.0, math.degrees(dec)


def try_solve(
    database: SolverDatabase,
    centroids: list[Centroid],
    image_shape: tuple[int, int],
    fov_estimates: list[float],
    match_radii: list[float] | float,
):
    """Try FOV estimates and match radii in order; return first solve.

    ``match_radii`` is tried tight-first: 0.001 rejects false
    matches on wide fields, 0.01 is the looser fallback that
    solved the Orion wide field with 37 matches (RMSE 301")
    after the tight radius gave 17 matches (RMSE 137").
    Returns (result, fov_estimate, match_radius_used).
    """
    if isinstance(match_radii, float):
        match_radii = [match_radii]
    for radius in match_radii:
        for fov in fov_estimates:
            result = database.solve_from_centroids(
                centroids,
                fov_estimate_deg=fov,
                image_shape=image_shape,
                solve_timeout_ms=15000,
                match_radius=radius,
            )
            if result:
                return result, fov, radius
    return None, None, None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Solve a star photo with Tetra3rs and identify a star."
    )
    parser.add_argument("--image", required=True,
                        help="Input image path, JPG, PNG, TIFF or FITS")
    parser.add_argument("--fov-deg", type=float, required=True,
                        help="Estimated horizontal field of view in degrees")
    parser.add_argument("--mag-limit", type=float, default=10.0,
                        help="Faintest catalog G magnitude, default 10.0")
    parser.add_argument("--sigma", type=float, default=5.0,
                        help="Centroid detection threshold in sigma, default 5")
    parser.add_argument("--max-centroids", type=int, default=300,
                        help="Maximum centroids to keep, default 300 "
                        "(peak centroids are capped at 200)")
    parser.add_argument("--dense-field", action="store_true",
                        help="Dense Milky Way / saturated field: use local-maxima "
                        "peak centroids, a wide FOV database, and an FOV sweep. "
                        "See references/dense-field.md.")
    parser.add_argument("--ultra-wide", action="store_true",
                        help="Sparse phone wide-angle field (FOV 50-80 deg): "
                        "peak centroids with auto-lowering threshold, a "
                        "50-80 deg database, and an FOV sweep to 80 deg. "
                        "See references/wide-field.md.")
    parser.add_argument("--zoomed", action="store_true",
                        help="Zoomed / cropped photo (FOV 2-10 deg): peak "
                        "centroids with auto-lowering threshold, a 2-10 deg "
                        "database, and an FOV sweep of 5, 3, 7, 10 deg. "
                        "See references/wide-field.md.")
    parser.add_argument("--narrow", action="store_true",
                        help="Very narrow telescope photo (FOV 1-2 deg): peak "
                        "centroids with auto-lowering threshold, a 1-2 deg "
                        "database, and an FOV sweep of the estimate, then "
                        "1.5, 1.0, 2.0 deg. See references/wide-field.md.")
    parser.add_argument("--centroid-method", choices=["tetra", "peaks", "auto"],
                        default=None,
                        help="Centroid extractor: tetra (default), peaks "
                        "(local maxima), or auto (standard ladder: tetra, "
                        "then dense-field peaks, then zoomed peaks, then "
                        "ultra-wide peaks, then narrow peaks). "
                        "Implied by --dense-field / --ultra-wide / "
                        "--zoomed / --narrow when not given.")
    parser.add_argument("--peak-threshold", type=float, default=None,
                        help="Peak brightness threshold for peak centroids, "
                        "in image grey levels (0-255 for JPG). When given, "
                        "that single threshold is used; otherwise the "
                        "standard ladder auto-lowers 120 -> 80 -> 60 -> 40 "
                        "until at least 40 peaks are found.")
    parser.add_argument("--match-radius", type=float, default=0.01,
                        help="Tetra3rs match radius as a fraction of FOV, "
                        "default 0.01. Use 0.001 for wide dense fields to "
                        "reject false matches.")
    parser.add_argument("--target-x", type=float, default=None,
                        help="Circled star x in pixels, origin top left")
    parser.add_argument("--target-y", type=float, default=None,
                        help="Circled star y in pixels, origin top left")
    parser.add_argument("--list-brightest", type=int, default=0,
                        help="After solving, identify the N brightest stars "
                        "in the photo (see identify_brightest): each peak is "
                        "matched to the brightest catalog star within 0.5 "
                        "degrees, split peaks are deduped, and peaks whose "
                        "best match is fainter than G 4.5 are flagged "
                        "suspect (ground lights). 0 disables it.")
    parser.add_argument("--names-table", type=str, default=None,
                        help="Star-name table JSON (see "
                        "scripts/build_name_table.py). Default: the "
                        "bundled data/star_names.json when present; "
                        "use --no-names to disable name lookup.")
    parser.add_argument("--no-names", action="store_true",
                        help="Disable star-name lookup")
    parser.add_argument("--cache-dir", type=str, default=".cache/star_matching",
                        help="Directory for the cached Tetra3rs database")
    parser.add_argument("--shared-catalog", type=str, default=None,
                        help="Path stem for the shared star catalog "
                        "(database format V5): the star catalog is "
                        "stored once per magnitude limit (e.g. "
                        "shared.bin -> shared_g10.bin) and each FOV "
                        "range is saved as a pattern table "
                        "(*.pattern.bin) instead of a full database. "
                        "Without it, each database is a single file "
                        "as before.")
    parser.add_argument("--db-manifest", type=str, default=None,
                        help="Star-database release manifest JSON "
                        "(default: the bundled "
                        "data/star_db_manifest.json when present). "
                        "Lists the GitHub Release files, sizes and "
                        "sha256 checksums used for downloads.")
    parser.add_argument("--db-base-url", type=str, default=None,
                        help="Base URL for star-database downloads "
                        "(default: the manifest's base_url). Use a "
                        "local mirror or http://127.0.0.1:PORT to "
                        "test downloads.")
    parser.add_argument("--no-download", action="store_true",
                        help="Do not download missing star-database "
                        "files from the GitHub Release; build them "
                        "from Gaia DR3 locally instead (slow).")
    parser.add_argument("--approx-ra", type=float, default=None,
                        help="Coarse pointing: right ascension in "
                        "degrees, [0, 360]. With --approx-dec, only "
                        "the sky tiles covering the search disc are "
                        "loaded (database format V6) instead of the "
                        "whole database. See --approx-radius-deg.")
    parser.add_argument("--approx-dec", type=float, default=None,
                        help="Coarse pointing: declination in degrees, "
                        "[-90, 90]. Must be given with --approx-ra.")
    parser.add_argument("--approx-radius-deg", type=float, default=None,
                        help="Search-disc radius in degrees around the "
                        "coarse pointing. It must cover the pointing "
                        "uncertainty plus the field radius (half the "
                        "FOV or more). Default: max(--fov-deg, 10). "
                        "Without --approx-ra/--approx-dec this is "
                        "ignored.")
    parser.add_argument("--out", type=str, default=None,
                        help="Output JSON path for the solve result")
    parser.add_argument("--annotate", type=str, default=None,
                        help="Output image path with the target circled")
    args = parser.parse_args(argv)

    if (args.target_x is None) != (args.target_y is None):
        parser.error("give both --target-x and --target-y, or neither")
    if (args.approx_ra is None) != (args.approx_dec is None):
        parser.error("give both --approx-ra and --approx-dec, or neither")
    if args.approx_ra is not None:
        if not 0.0 <= args.approx_ra <= 360.0:
            parser.error("approx-ra must be in the range 0 to 360 degrees")
        if not -90.0 <= args.approx_dec <= 90.0:
            parser.error("approx-dec must be in the range -90 to 90 degrees")
        if args.approx_radius_deg is not None and not (
            0.0 < args.approx_radius_deg <= 180.0
        ):
            parser.error("approx-radius-deg must be in the range (0, 180]")
    approx = None
    if args.approx_ra is not None:
        approx = (
            float(args.approx_ra),
            float(args.approx_dec),
            float(args.approx_radius_deg)
            if args.approx_radius_deg is not None
            else max(float(args.fov_deg), 10.0),
        )
    if not 1.0 <= args.fov_deg <= 80.0:
        parser.error("fov-deg must be in the range 1 to 80 degrees")

    # Standard ladder (see references/dense-field.md and
    # references/wide-field.md). --dense-field, --zoomed, --narrow and
    # --ultra-wide are entry points into the ladder, not dead
    # ends: a dense run that fails falls through to ultra-wide,
    # a zoomed run that fails falls through to ultra-wide, a
    # narrow run that fails falls through to ultra-wide, and
    # auto runs the whole ladder from the top. The narrow stage
    # is last in auto on purpose: wide phone photos are the
    # common case and the 1-2 degree database is the largest
    # one, so a narrow photo fails the cheap ultra-wide stage
    # first (the 50-80 degree database is only ~23 MB) and only
    # then pays to load the narrow database.
    method = args.centroid_method
    if method is None:
        if args.ultra_wide:
            method = "ultra"
        elif args.dense_field:
            method = "dense"
        elif args.zoomed:
            method = "zoomed"
        elif args.narrow:
            method = "narrow"
        else:
            method = "tetra"
    if args.dense_field:
        args.mag_limit = max(args.mag_limit, 11.0)
    if args.ultra_wide:
        args.mag_limit = min(args.mag_limit, 10.0)

    image = load_image(args.image)
    height, width = image.shape
    names = None if args.no_names else load_star_names(args.names_table)

    # Each stage: (name, database mode, centroid source,
    #            FOV estimates, match radii, peak threshold mode)
    # Stage order is the standard process. A stage that builds
    # a new database is slow the first time (minutes for the
    # 50-80 deg database); the cache makes later runs fast.
    stages: list[dict] = []
    if method in ("tetra", "auto"):
        stages.append({
            "name": "default-tetra",
            "db_mode": "normal",
            "source": "tetra",
            "fovs": [args.fov_deg],
            "radii": [args.match_radius],
        })
    if method in ("dense", "ultra", "auto", "peaks"):
        stages.append({
            "name": "dense-peaks",
            "db_mode": "wide",
            "source": "peaks-auto",
            "fovs": [args.fov_deg] + [f for f in
                (10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0)
                if f != args.fov_deg],
            "radii": [0.001],
        })
    if method in ("zoomed", "auto"):
        stages.append({
            "name": "zoomed-peaks",
            "db_mode": "zoomed",
            "source": "peaks-auto",
            "fovs": [5.0, 3.0, 7.0, 10.0],
            "radii": [0.001],
        })
    # The narrow stage is defined once and placed by method: first for
    # --narrow (fall through to ultra-wide on failure), last for auto
    # (wide photos are the common case and the 1-2 deg database is
    # the largest one to load).
    narrow_stage = {
        "name": "narrow-peaks",
        "db_mode": "narrow",
        "source": "peaks-auto",
        "fovs": [args.fov_deg] + [f for f in
            (1.5, 1.0, 2.0)
            if f != args.fov_deg],
        "radii": [0.001],
    }
    if method == "narrow":
        stages.append(narrow_stage)
    if method in ("ultra", "auto", "dense", "zoomed", "narrow"):
        stages.append({
            "name": "ultra-wide-peaks",
            "db_mode": "ultra",
            "source": "peaks-auto",
            "fovs": [50.0, 60.0, 70.0, 80.0],
            "radii": [0.001, 0.01],
        })
    if method == "auto":
        stages.append(narrow_stage)
    if method == "peaks":
        # Explicit peaks without a stage flag: dense stage only,
        # as before, so a single --centroid-method peaks call
        # does not silently build the 50-80 deg database.
        stages = [s for s in stages if s["name"] == "dense-peaks"]

    result = None
    centroids: list[Centroid] = []
    used_stage = None
    used_fov = None
    used_radius = None
    peak_threshold_used = None
    manifest_path = (
        Path(args.db_manifest)
        if args.db_manifest
        else DEFAULT_DB_MANIFEST
    )
    manifest = (
        load_db_manifest(manifest_path) if manifest_path.exists() else None
    )
    downloader = StarDbDownloader(
        manifest,
        base_url=args.db_base_url,
        enabled=not args.no_download,
    )
    shared_catalog = (
        SharedCatalogCache(Path(args.shared_catalog), downloader=downloader)
        if args.shared_catalog
        else None
    )
    tile_info = None
    for stage in stages:
        if approx is not None:
            try:
                database, tile_info = get_tile_database(
                    args.fov_deg, args.mag_limit, Path(args.cache_dir),
                    mode=stage["db_mode"],
                    shared_catalog=shared_catalog,
                    approx=approx,
                )
            except Exception as exc:  # tile path failed: fall back to full DB
                print(f"tile load failed ({exc}); falling back to the full "
                      f"database for stage {stage['name']}", file=sys.stderr)
                tile_info = {"hint_fallback": True, "error": str(exc)}
                database = get_database(
                    args.fov_deg, args.mag_limit, Path(args.cache_dir),
                    mode=stage["db_mode"],
                    shared_catalog=shared_catalog,
                )
        else:
            database = get_database(
                args.fov_deg, args.mag_limit, Path(args.cache_dir),
                mode=stage["db_mode"],
                shared_catalog=shared_catalog,
            )
        print(f"[{stage['name']}] catalog {database.num_stars} stars, "
              f"{database.num_patterns} patterns")
        if stage["source"] == "tetra":
            centroids = extract_centroids(image, args.sigma, args.max_centroids)
        else:
            thresholds = (
                (args.peak_threshold,)
                if args.peak_threshold is not None
                else (120.0, 80.0, 60.0, 40.0)
            )
            centroids, peak_threshold_used = extract_peak_centroids_auto(
                image, max_centroids=min(args.max_centroids, 200),
                thresholds=thresholds,
            )
        print(f"image {width}x{height}, extracted {len(centroids)} centroids "
              f"via {stage['source']} [{stage['name']}]")
        if len(centroids) < 4:
            print(f"Too few centroids in stage {stage['name']}.",
                  file=sys.stderr)
            continue
        result, used_fov, used_radius = try_solve(
            database, centroids, image.shape,
            stage["fovs"], stage["radii"],
        )
        if result:
            used_stage = stage["name"]
            break
        print(f"No match in stage {stage['name']} "
              f"(fovs {stage['fovs']}, radii {stage['radii']}).",
              file=sys.stderr)
    if not result:
        print("No match in any stage: try --centroid-method auto, "
              "lower --sigma / --peak-threshold, or raise --mag-limit.",
              file=sys.stderr)
        return 3

    output: dict = {
        "centre_ra_deg": float(result.ra_deg),
        "centre_dec_deg": float(result.dec_deg),
        "roll_deg": float(result.roll_deg),
        "fov_deg": float(result.fov_deg),
        "num_matches": int(result.num_matches),
        "rmse_arcsec": float(result.rmse_arcsec),
        "solve_time_ms": float(result.solve_time_ms),
        "solve_stage": used_stage,
        "centroid_method": used_stage,
        "fov_estimate_deg": float(used_fov),
        "match_radius": float(used_radius),
        "peak_threshold": peak_threshold_used,
        "downloaded_db_files": downloader.downloaded,
        "matched": [],
    }
    if approx is not None:
        output["approx_hint"] = {
            "ra_deg": float(approx[0]),
            "dec_deg": float(approx[1]),
            "radius_deg": float(approx[2]),
        }
        output["hint_tiles"] = tile_info
    print(f"solved via {used_stage} (fov estimate {used_fov}, "
          f"match radius {used_radius}) "
          f"ra={result.ra_deg:.4f} dec={result.dec_deg:.4f} "
          f"roll={result.roll_deg:.2f} fov={result.fov_deg:.2f} "
          f"matches={result.num_matches} rmse={result.rmse_arcsec:.2f} arcsec")
    for index, catalog_id in zip(
        result.matched_centroids, result.matched_catalog_ids
    ):
        centroid = centroids[int(index)]
        ra, dec = result.pixel_to_world(centroid.x, centroid.y)
        output["matched"].append(
            {
                "x_centred": float(centroid.x),
                "y_centred": float(centroid.y),
                "ra_deg": float(ra),
                "dec_deg": float(dec),
                "catalog_id": int(catalog_id),
            }
        )

    if args.target_x is not None and args.target_y is not None:
        # Tetra3rs centres its coordinates on the middle pixel, which is
        # at ((width - 1) / 2, (height - 1) / 2), not (width / 2, height / 2).
        # Using width / 2 shifts the target by half a pixel, about 50
        # arcseconds on a 20 degree field at 1024 pixels wide.
        x_centred = args.target_x - (width - 1) / 2.0
        y_centred = args.target_y - (height - 1) / 2.0
        # Snap to the nearest detected centroid within 5 px when there
        # is one: the user pixel is usually rounded, and on a wide
        # field 1 px is ~100 arcsec. In the Vega case the rounded
        # (750, 550) is 1.4 px from the refined peak (749.06, 548.99);
        # snapping changes the refined separation to Vega from
        # ~104 arcsec to ~37 arcsec.
        snapped = None
        for centroid in centroids:
            if math.hypot(centroid.x - x_centred, centroid.y - y_centred) <= 5.0:
                if snapped is None or math.hypot(centroid.x - x_centred, centroid.y - y_centred) < math.hypot(snapped.x - x_centred, snapped.y - y_centred):
                    snapped = centroid
        if snapped is not None:
            x_centred, y_centred = float(snapped.x), float(snapped.y)
            print(f"target snapped to nearest centroid at "
                  f"pixel ({x_centred + (width - 1) / 2.0:.2f}, "
                  f"{y_centred + (height - 1) / 2.0:.2f})")
        target_ra, target_dec = result.pixel_to_world(x_centred, y_centred)
        target = {
            "pixel_x": float(args.target_x),
            "pixel_y": float(args.target_y),
            "ra_deg": float(target_ra),
            "dec_deg": float(target_dec),
        }
        if snapped is not None:
            target["snapped_pixel_x"] = float(
                snapped.x + (width - 1) / 2.0)
            target["snapped_pixel_y"] = float(
                snapped.y + (height - 1) / 2.0)
        refined = refine_target_with_matches(
            database, result, centroids, x_centred, y_centred
        )
        if refined is not None:
            target["refined_ra_deg"] = float(refined[0])
            target["refined_dec_deg"] = float(refined[1])
            nearest = identify_target(
                database, float(refined[0]), float(refined[1]), names
            )
            print(f"target refined ra={refined[0]:.5f} dec={refined[1]:.5f}")
        else:
            nearest = identify_target(
                database, float(target_ra), float(target_dec), names
            )
        target["nearest_catalog_star"] = nearest
        output["target"] = target
        print(f"target ra={target_ra:.5f} dec={target_dec:.5f}")
        if nearest:
            label = format_star_name(nearest) or f"id={nearest['catalog_id']}"
            print(f"nearest catalog star {label} "
                  f"G={nearest['magnitude']:.2f} "
                  f"sep={nearest['separation_arcsec']:.1f} arcsec")
        else:
            print("No bright catalog star within 0.05 degrees of the target.")
        if args.annotate:
            with Image.open(args.image).convert("RGB") as base:
                draw = ImageDraw.Draw(base)
                r = 28
                draw.ellipse(
                    [args.target_x - r, args.target_y - r,
                     args.target_x + r, args.target_y + r],
                    outline=(255, 0, 0), width=3,
                )
                base.save(args.annotate)
            print(f"wrote {args.annotate}")

    if args.list_brightest and args.list_brightest > 0:
        brightest = identify_brightest(
            database, result, centroids, image.shape, args.list_brightest,
            names,
        )
        output["brightest_stars"] = brightest
        for entry in brightest:
            flag = " SUSPECT (ground light?)" if entry["suspect"] else ""
            label = format_star_name(entry) or f"id={entry['catalog_id']}"
            print(f"brightest: {label} "
                  f"px=({entry['pixel_x']:.0f},"
                  f"{entry['pixel_y']:.0f}) "
                  f"G={entry['magnitude']:.2f} "
                  f"sep={entry['separation_arcmin']:.1f} arcmin{flag}")

    if args.out:
        Path(args.out).write_text(
            json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
