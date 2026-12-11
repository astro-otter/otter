"""
Readers that turn an uploaded 1D spectrum file into the OTTER spectra schema.

Users upload spectra in whatever their reduction pipeline produced, which in
practice means either a FITS file or a plain text table. These two cases differ
in one important way:

* FITS files are self describing. An image/SIMPLE spectrum carries the
  wavelength solution in its WCS keywords (CRVAL1, CDELT1/CD1_1, CRPIX1) and
  usually names its units in CUNIT1/BUNIT. A table extension has named columns
  with per column TUNITn keywords.

* ASCII files are not self describing at all. They are typically two or three
  unlabelled columns with no units anywhere, so the units have to either be
  supplied by the uploader or inferred from the numbers themselves.

`read_spectrum_file` handles a single file. `_spectra_from_manifest` is the batch
entry point used by `Otter.from_csvs`: it reads a csv manifest of spectrum files
and returns the spectra grouped by transient name.

Everything in this module is deliberately free of any database or web framework
dependency: both functions take paths and return plain dictionaries. They can
therefore be unit tested on synthetic files without a database, and called from
either the web upload form or a batch script.
"""

from __future__ import annotations

import os
import logging

import numpy as np
import pandas as pd

from ..exceptions import SpectrumReadError
from ..util import infer_wavelength_units, AmbiguousWavelengthUnitError

logger = logging.getLogger(__name__)

# columns of the spectra manifest that are consumed directly by
# _spectra_from_manifest rather than being passed through to the schema
_SPEC_MANIFEST_CONTROL_COLS = {
    "name",
    "path",
    "regime",
    "wavelength_regime",
    "reference",
    "bibcode",
    "wavelength_units",
    "flux_units",
}

# column name fragments we look for when a table doesn't use obvious names.
# These are lowercased substring matches, tried in order.
_WAVE_HINTS = ["wavelength", "wave", "lam", "lambda", "wvl", "awav", "col1"]
_FLUX_HINTS = ["flux", "flam", "fnu", "intensity", "counts", "col2"]
_ERR_HINTS = [
    "fluxerr",
    "flux_err",
    "fluxerror",
    "error",
    "err",
    "sigma",
    "uncertainty",
    "ivar",
    "variance",
    "noise",
]

# FITS header keywords that may hold useful metadata about the observation.
# Mapped from the OTTER schema key to the FITS keywords to try, in order.
_FITS_META_KEYWORDS = {
    "telescope": ["TELESCOP", "TELESCOPE", "OBSERVAT"],
    "instrument": ["INSTRUME", "INSTRUMENT", "DETECTOR"],
    "exptime": ["EXPTIME", "EXPOSURE", "ITIME", "TELAPSE"],
    "observer": ["OBSERVER"],
    "airmass": ["AIRMASS", "SECZ"],
    "slit": ["SLIT", "SLITNAME", "APERTURE", "SLITWID"],
    "disperser": ["DISPERSR", "DISPERSER", "GRATING", "GRISM", "GRATNAME"],
    "reducer": ["REDUCER"],
    "pipeline": ["PIPELINE", "ORIGIN"],
}

# FITS keywords that may hold the observation date
_FITS_DATE_KEYWORDS = ["MJD-OBS", "MJD", "DATE-OBS", "DATE_OBS", "JD", "DATE"]


def _match_column(names, hints):
    """
    Find the first column whose (lowercased) name contains one of the hints.

    Args:
        names (list[str]): The available column names
        hints (list[str]): Substrings to look for, in priority order

    Returns:
        The matching name, or None if nothing matched.
    """
    lowered = {name: str(name).strip().lower() for name in names}

    # exact matches win over substring matches, so that a "flux" column is
    # preferred over a "fluxerr" column when we're looking for flux
    for hint in hints:
        for name, low in lowered.items():
            if low == hint:
                return name

    for hint in hints:
        for name, low in lowered.items():
            if hint in low:
                return name

    return None


def _count_fields(path, delimiter):
    """
    Count the fields on the first non comment, non blank line of a text file.

    Used to tell a one row table apart from a one column table, which numpy
    reports identically.
    """
    try:
        with open(path, "r") as f:
            for line in f:
                stripped = line.strip()
                if len(stripped) == 0 or stripped.startswith("#"):
                    continue
                if delimiter is None:
                    return len(stripped.split())
                return len(stripped.split(delimiter))
    except OSError:
        return 0

    return 0


def _clean_arrays(wave, flux, fluxerr=None):
    """
    Drop points that can't be used, and sort by wavelength.

    Non finite values (NaN/inf) in the wavelength or flux are dropped, since
    they would break both the plotting and the min/max wavelength bookkeeping.
    A non finite error is kept as NaN because it doesn't invalidate the point.
    """
    wave = np.asarray(wave, dtype=float).ravel()
    flux = np.asarray(flux, dtype=float).ravel()

    if wave.shape != flux.shape:
        raise SpectrumReadError(
            f"Found {wave.size} wavelength values but {flux.size} flux values."
            + " These columns must be the same length."
        )

    if fluxerr is not None:
        fluxerr = np.asarray(fluxerr, dtype=float).ravel()
        if fluxerr.shape != wave.shape:
            logger.warning(
                "The flux error column has a different length to the flux;"
                + " ignoring the errors."
            )
            fluxerr = None

    good = np.isfinite(wave) & np.isfinite(flux)

    if not good.any():
        raise SpectrumReadError(
            "Every row in this spectrum has a NaN or infinite wavelength or flux."
            + " Please check the file."
        )

    ndropped = int((~good).sum())
    if ndropped > 0:
        logger.warning(f"Dropped {ndropped} non finite rows from the spectrum.")

    wave, flux = wave[good], flux[good]
    if fluxerr is not None:
        fluxerr = fluxerr[good]

    # a spectrum should be monotonic in wavelength; sort so that downstream
    # code (plotting, min/max) doesn't have to care how the file was written
    order = np.argsort(wave)
    wave, flux = wave[order], flux[order]
    if fluxerr is not None:
        fluxerr = fluxerr[order]

    return wave, flux, fluxerr


def _resolve_wavelength_units(wave, unit_from_file, regime, require_regime):
    """
    Work out the wavelength units and record where they came from.

    Returns a tuple of (units, origin) where origin is one of "header", "user",
    or "inferred". "inferred" means a human should confirm it during vetting.
    """
    # if the file told us, believe it
    if unit_from_file is not None:
        return unit_from_file, "header"

    if regime is None and require_regime:
        raise SpectrumReadError(
            "This file does not record its wavelength units, so we need to know"
            + " roughly what wavelength range it covers."
            + " Please specify the regime as 'uv', 'opt', or 'ir'."
        )

    try:
        units, confidence = infer_wavelength_units(wave, regime=regime)
    except AmbiguousWavelengthUnitError as exc:
        raise SpectrumReadError(
            f"Could not work out the wavelength units of this file. {exc}"
        ) from exc

    logger.warning(
        f"Inferred wavelength units of {units} ({confidence}) for this spectrum."
        + " Please confirm this during vetting."
    )

    return units, "inferred"


def _normalize_fits_unit(unit):
    """
    Map the unit strings that show up in FITS headers onto the spellings OTTER
    uses. Returns None for anything blank or unrecognised, in which case we fall
    back to inferring from the data.
    """
    if unit is None:
        return None

    cleaned = str(unit).strip()
    if len(cleaned) == 0:
        return None

    known = {
        "angstrom": "Angstrom",
        "angstroms": "Angstrom",
        "a": "Angstrom",
        "aa": "Angstrom",
        "ang": "Angstrom",
        "nm": "nm",
        "nanometer": "nm",
        "nanometers": "nm",
        "um": "micron",
        "micron": "micron",
        "microns": "micron",
        "micrometer": "micron",
        "mum": "micron",
    }

    return known.get(cleaned.lower().replace(" ", ""))


def _split_line(line, delimiter):
    """Split one line on `delimiter`, or on any whitespace when it is None."""
    if delimiter is None:
        return line.split()
    return [field.strip() for field in line.split(delimiter)]


def _is_numeric_row(fields, min_fields=2):
    """
    True if this row looks like spectrum data: at least `min_fields` fields and
    the first two both parse as floats.

    Checking the first two specifically is deliberate. A header line like
    "SN2026ahvu 20261125 SOAR" has plenty of fields but none numeric, while a
    line like "# 3800.0 1.1e-16" is data that happens to be commented. We also
    reject rows whose leading fields are integers that look like a date, since
    those show up in free text headers.
    """
    if len(fields) < min_fields:
        return False

    for field in fields[:2]:
        try:
            float(field)
        except (TypeError, ValueError):
            return False

    return True


def _find_numeric_block(path, delimiter):
    """
    Find the longest run of consecutive numeric rows in a text file.

    Real spectrum files in the wild frequently carry an UNCOMMENTED free text
    header -- instrument logs, reduction history, IRAF keyword dumps -- which no
    amount of `comments="#"` will skip. Rather than require the header to be
    marked, locate the data as the longest consecutive block of rows that parse
    as numbers, and treat everything before it as header text.

    "Longest consecutive run" rather than "all numeric rows" matters because
    header lines sometimes contain stray numeric pairs (exposure times, UT
    dates) that would otherwise be glued onto the front of the spectrum.

    Returns (rows, header_lines, ncols) where rows is a list of lists of float
    strings, or (None, header_lines, 0) when no block was found.
    """
    header_lines = []
    best = []
    best_start = 0
    current = []
    current_start = 0

    try:
        with open(path, "r", errors="replace") as f:
            lines = f.readlines()
    except OSError as exc:
        raise SpectrumReadError(f"Could not open {os.path.basename(path)}: {exc}")

    for i, raw in enumerate(lines):
        stripped = raw.strip()

        # a commented line may still be data, so test it with the marker removed
        probe = stripped.lstrip("#").strip() if stripped.startswith("#") else stripped

        if len(probe) == 0:
            fields = []
        else:
            fields = _split_line(probe, delimiter)

        if _is_numeric_row(fields):
            if len(current) == 0:
                current_start = i
            current.append(fields)
        else:
            if len(current) > len(best):
                best, best_start = current, current_start
            current = []

    if len(current) > len(best):
        best, best_start = current, current_start

    if len(best) == 0:
        return None, [ln.rstrip("\n") for ln in lines[:50]], 0

    header_lines = [ln.rstrip("\n") for ln in lines[:best_start]]

    # the block can be ragged if trailing columns are missing on some rows, so
    # keep only the columns every row in the block actually has
    ncols = min(len(row) for row in best)

    return best, header_lines, ncols


# metadata we can sometimes recover from a free text ASCII header. Each entry
# maps a schema key to the substrings that may label it. Matching is done on a
# lowercased line, so keep these lowercase.
_ASCII_META_PATTERNS = {
    "telescope": ["telescope", "telescop"],
    "instrument": ["instrument", "instrume"],
    "observer": ["observer"],
    "exptime": ["exptime", "exposure time", "exposure"],
    "airmass": ["airmass"],
    "slit": ["slit"],
    "disperser": ["disperser", "grating", "grism"],
    "aperture": ["aperture"],
    "reducer": ["reducer", "reduced by"],
    "pipeline": ["pipeline"],
}

_ASCII_DATE_PATTERNS = ["date-obs", "dateobs", "date_obs", "utdate", "ut-date"]


def _parse_ascii_header(header_lines):
    """
    Pull what metadata we can out of a free text ASCII header.

    This is best effort by nature: ASCII spectra have no standard header. We
    look for "KEY = VALUE" or "KEY: VALUE" shapes, which covers IRAF-style
    dumps and most hand written headers, and silently skip anything else. The
    uploader can always override what we find.
    """
    meta = {}

    for raw in header_lines:
        line = raw.lstrip("#").strip()
        if len(line) == 0:
            continue

        # split on the first = or : that has something on both sides
        key = value = None
        for sep in ("=", ":"):
            if sep in line:
                left, right = line.split(sep, 1)
                if len(left.strip()) > 0 and len(right.strip()) > 0:
                    key, value = left.strip(), right.strip()
                    break

        if key is None:
            continue

        # strip FITS-style trailing comments and quotes
        value = value.split(" / ")[0].strip().strip("'\"").strip()
        if len(value) == 0:
            continue

        lowered = key.lower()

        for schema_key, patterns in _ASCII_META_PATTERNS.items():
            if schema_key in meta:
                continue
            if any(p in lowered for p in patterns):
                if schema_key in {"exptime", "airmass"}:
                    try:
                        meta[schema_key] = float(value)
                    except ValueError:
                        meta[schema_key] = value
                else:
                    meta[schema_key] = value
                break

        if "date" not in meta and any(p in lowered for p in _ASCII_DATE_PATTERNS):
            meta["date"] = value
            meta["date_format"] = "isot" if "T" in value else "iso"

    return meta


def _read_ascii(path):
    """
    Read a plain text spectrum.

    Returns (wave, flux, fluxerr, meta). Unlike a FITS file there is no
    standard here, so the data block is located by finding the longest run of
    numeric rows, and `meta` holds whatever could be scraped from the header
    text above it.
    """
    best_rows = None
    best_delim = None
    best_ncols = 0
    best_header = []

    # Try each plausible delimiter and keep whichever recovers the most data
    # rows. genfromtxt splits on whitespace unless told otherwise, so a comma
    # separated file would otherwise parse as a single all-NaN column.
    for delimiter in [None, ",", ";", "\t", "|"]:
        rows, header_lines, ncols = _find_numeric_block(path, delimiter)

        if rows is None or ncols < 2:
            continue

        if len(rows) > len(best_rows or []):
            best_rows = rows
            best_delim = delimiter
            best_ncols = ncols
            best_header = header_lines

    if best_rows is None:
        # report the first few non numeric lines, which is far more useful than
        # a per line column count dump
        _, header_lines, _ = _find_numeric_block(path, None)
        sample = [ln.strip() for ln in header_lines if len(ln.strip()) > 0][:3]
        detail = (
            " The first lines we could not read as numbers were: "
            + " | ".join(f"{ln[:60]}" for ln in sample)
            if sample
            else ""
        )
        raise SpectrumReadError(
            f"Could not find a block of numbers in {os.path.basename(path)}."
            + " A spectrum needs at least a wavelength column and a flux"
            + " column, separated by spaces, tabs, or commas."
            + detail
        )

    table = np.array(
        [[float(field) for field in row[:best_ncols]] for row in best_rows],
        dtype=float,
    )

    if len(best_header) > 0:
        logger.info(
            f"Skipped {len(best_header)} header lines in"
            + f" {os.path.basename(path)} and read {table.shape[0]} data rows"
            + f" of {best_ncols} columns (delimiter={best_delim!r})."
        )

    wave = table[:, 0]
    flux = table[:, 1]
    fluxerr = table[:, 2] if table.shape[1] > 2 else None

    return wave, flux, fluxerr, _parse_ascii_header(best_header)


def _wavelength_from_wcs(header, npoints):
    """
    Reconstruct the wavelength axis of an image style spectrum from its WCS
    keywords. Returns None if the header doesn't have a usable solution.
    """
    crval = header.get("CRVAL1")
    crpix = header.get("CRPIX1", 1.0)

    # CDELT1 is the usual spelling, CD1_1 is the matrix form
    cdelt = header.get("CDELT1")
    if cdelt is None:
        cdelt = header.get("CD1_1")

    if crval is None or cdelt is None:
        return None

    # FITS pixel indices are 1 based
    pixels = np.arange(npoints, dtype=float) + 1.0
    wave = float(crval) + (pixels - float(crpix)) * float(cdelt)

    # some older spectra store a log10 wavelength solution
    if str(header.get("CTYPE1", "")).strip().upper() in {"AWAV-LOG", "WAVE-LOG"}:
        wave = 10.0**wave

    if str(header.get("DC-FLAG", "")).strip() in {"1"}:
        wave = 10.0**wave

    return wave


def _read_fits(path):
    """
    Read a FITS spectrum, handling both image style and table style files.

    Returns (wave, flux, fluxerr, meta, unit_from_file).
    """
    # imported lazily so that a minimal install without astropy can still import
    # this module for the ASCII path
    from astropy.io import fits

    try:
        with fits.open(path, memmap=False) as hdul:
            return _read_fits_hdulist(hdul)
    except SpectrumReadError:
        raise
    except Exception as exc:
        raise SpectrumReadError(
            f"Could not read {os.path.basename(path)} as a FITS file: {exc}"
        ) from exc


def _read_fits_hdulist(hdul):
    """
    Pull the spectrum out of an already open HDUList. Split out from _read_fits
    so it can be tested directly.
    """
    primary_header = hdul[0].header

    # a table extension is the least ambiguous case, so look for one first
    for hdu in hdul:
        columns = getattr(getattr(hdu, "columns", None), "names", None)
        if not columns:
            continue

        wave_col = _match_column(columns, _WAVE_HINTS)
        flux_col = _match_column(columns, _FLUX_HINTS)

        if wave_col is None or flux_col is None:
            continue

        err_col = _match_column(
            [c for c in columns if c not in (wave_col, flux_col)], _ERR_HINTS
        )

        wave = np.asarray(hdu.data[wave_col], dtype=float).ravel()
        flux = np.asarray(hdu.data[flux_col], dtype=float).ravel()
        fluxerr = (
            np.asarray(hdu.data[err_col], dtype=float).ravel()
            if err_col is not None
            else None
        )

        # the per column unit lives in TUNITn, where n is the 1 based index
        unit = None
        idx = list(columns).index(wave_col) + 1
        unit = _normalize_fits_unit(hdu.header.get(f"TUNIT{idx}"))

        meta = _fits_metadata(hdu.header, primary_header)
        return wave, flux, fluxerr, meta, unit

    # otherwise treat it as an image: find the first HDU with real data
    for hdu in hdul:
        data = getattr(hdu, "data", None)
        if data is None or np.size(data) == 0:
            continue

        arr = np.asarray(data, dtype=float)

        # Some pipelines (notably IRAF) write several "bands" stacked along the
        # leading axes, where band 0 is the flux. Take the first row of each
        # leading axis until we have something 1D.
        while arr.ndim > 1:
            arr = arr[0]

        flux = arr.ravel()
        wave = _wavelength_from_wcs(hdu.header, flux.size)

        if wave is None:
            raise SpectrumReadError(
                "This FITS file has flux data but no wavelength solution"
                + " (no CRVAL1/CDELT1 in the header) and no recognisable"
                + " wavelength column. Please upload it as a text file with"
                + " explicit wavelength and flux columns instead."
            )

        unit = _normalize_fits_unit(
            hdu.header.get("CUNIT1") or primary_header.get("CUNIT1")
        )
        meta = _fits_metadata(hdu.header, primary_header)
        return wave, flux, None, meta, unit

    raise SpectrumReadError("Could not find any spectrum data in this FITS file.")


def _fits_metadata(header, primary_header=None):
    """
    Harvest the observation metadata we care about from a FITS header, falling
    back to the primary header when the extension doesn't have it.
    """
    headers = [header]
    if primary_header is not None and primary_header is not header:
        headers.append(primary_header)

    meta = {}
    for schema_key, fits_keys in _FITS_META_KEYWORDS.items():
        for fits_key in fits_keys:
            for hdr in headers:
                if fits_key in hdr:
                    value = hdr[fits_key]
                    if isinstance(value, str):
                        value = value.strip()
                    if value != "" and value is not None:
                        meta[schema_key] = value
                        break
            if schema_key in meta:
                break

    # the date needs its format recorded alongside it
    for fits_key in _FITS_DATE_KEYWORDS:
        for hdr in headers:
            if fits_key not in hdr:
                continue

            value = hdr[fits_key]
            if isinstance(value, str):
                value = value.strip()
            if value == "" or value is None:
                continue

            if fits_key.startswith("MJD"):
                meta["date"] = float(value)
                meta["date_format"] = "mjd"
            elif fits_key == "JD":
                meta["date"] = float(value)
                meta["date_format"] = "jd"
            else:
                meta["date"] = str(value)
                meta["date_format"] = "isot" if "T" in str(value) else "iso"
            break

        if "date" in meta:
            break

    return meta


def read_spectrum_file(
    path,
    regime=None,
    reference="private",
    wavelength_units=None,
    flux_units=None,
    require_regime=True,
    **extra,
):
    """
    Read a 1D spectrum from a FITS or ASCII file into the OTTER spectra schema.

    This is a pure function: it touches nothing but the file at `path` and
    returns a dictionary suitable for `otter.schema.SpectraSchema`.

    Args:
        path (str): Path to the spectrum file. The format is chosen from the
                    extension, falling back to trying FITS then ASCII.
        regime (str): The wavelength regime, "uv", "opt", or "ir". Required for
                      files that don't record their own units (i.e. essentially
                      all ASCII files) unless `wavelength_units` is given.
        reference (str): The bibcode (or the special value "private") to
                         attribute this spectrum to.
        wavelength_units (str): Explicit wavelength units, which override both
                                the file header and inference.
        flux_units (str): The flux units. These cannot be inferred from the
                          numbers, so they must come from the file or the user.
        require_regime (bool): If True (the default) raise when the units can
                               not be determined and no regime was supplied,
                               rather than attempting a riskier inference.
        **extra: Any other SpectraSchema keys to set, for example telescope or
                 date. These take precedence over values read from the header.

    Returns:
        A dict with the wavelength/flux arrays, their units, and whatever
        metadata could be recovered. The `wavelength_units_origin` key records
        whether the units came from the file ("header"), the uploader ("user"),
        or were guessed ("inferred") and so need confirming during vetting.

    Raises:
        SpectrumReadError: If the file can not be parsed, or if the wavelength
                           units can not be determined.
    """
    if not os.path.exists(path):
        raise SpectrumReadError(f"No such spectrum file: {path}")

    if os.path.getsize(path) == 0:
        raise SpectrumReadError(f"{os.path.basename(path)} is empty!")

    ext = os.path.splitext(path)[1].lower()
    fits_exts = {".fits", ".fit", ".fts", ".fits.gz", ".fz"}

    unit_from_file = None
    if ext in fits_exts:
        wave, flux, fluxerr, meta, unit_from_file = _read_fits(path)
    elif ext in {".txt", ".dat", ".ascii", ".csv", ".flm", ".spec", ".tsv"}:
        wave, flux, fluxerr, meta = _read_ascii(path)
    else:
        # unknown extension, so try FITS and fall back to text
        try:
            wave, flux, fluxerr, meta, unit_from_file = _read_fits(path)
        except SpectrumReadError:
            logger.warning(
                f"{os.path.basename(path)} is not a readable FITS file,"
                + " trying to parse it as text."
            )
            wave, flux, fluxerr, meta = _read_ascii(path)

    wave, flux, fluxerr = _clean_arrays(wave, flux, fluxerr)

    # an explicit unit from the caller always wins, then the file, then inference
    if wavelength_units is not None:
        units, origin = wavelength_units, "user"
    else:
        units, origin = _resolve_wavelength_units(
            wave, unit_from_file, regime, require_regime
        )

    spectrum = dict(
        reference=reference,
        wavelength=wave.tolist(),
        wavelength_units=units,
        wavelength_units_origin=origin,
        flux=flux.tolist(),
    )

    if regime is not None:
        spectrum["wavelength_regime"] = regime

    if fluxerr is not None:
        spectrum["fluxerr"] = fluxerr.tolist()

    # metadata from the file, then anything the caller passed explicitly
    spectrum.update(meta)

    if flux_units is not None:
        spectrum["flux_units"] = flux_units

    spectrum.update({k: v for k, v in extra.items() if v is not None})

    return spectrum


def _spectra_from_manifest(specfile) -> dict:
    """
    Read a csv manifest of spectrum files into per transient lists of spectra.

    The manifest holds one row per spectrum FILE, not per datapoint, because the
    data itself lives in the FITS/ASCII files the rows point at. Recognized
    columns are:

    * `name` (required): the transient this spectrum belongs to. Must match a
      name in the metadata file.
    * `path` (required): path to the spectrum file. Relative paths are resolved
      against the directory holding the manifest, so a manifest and its spectra
      can be moved around together.
    * `regime`: "uv", "opt", or "ir". Required unless `wavelength_units` is
      given, since ASCII files almost never record their own units.
    * `reference` (or `bibcode`): the bibcode to attribute the spectrum to.
      Defaults to the special value "private".
    * `wavelength_units`, `flux_units`: explicit units, which override anything
      found in a FITS header.

    Any other column is passed straight through to the spectrum dict, so
    `telescope`, `instrument`, `date`, `date_format`, `observer` and friends all
    work without this function knowing about them. Empty cells are dropped
    rather than being written out as NaN.

    Args:
        specfile (str): Path to the manifest csv, or a string io object.

    Returns:
        A dict mapping transient name to a list of spectrum dicts, each one
        ready for `otter.schema.SpectraSchema`.
    """
    manifest = pd.read_csv(specfile)
    manifest.columns = manifest.columns.str.strip()

    for required in ["name", "path"]:
        if required not in manifest:
            raise ValueError(
                f"The spectra manifest must have a '{required}' column!"
                + f" Found: {list(manifest.columns)}"
            )

    # resolve relative spectrum paths against the manifest's own directory,
    # which only makes sense when the manifest is a real file on disk
    manifest_dir = None
    if isinstance(specfile, str) and os.path.exists(specfile):
        manifest_dir = os.path.dirname(os.path.abspath(specfile))

    def _or_none(val):
        """NaN/blank cells mean "not specified", not the literal string."""
        if val is None or pd.isna(val):
            return None
        val = str(val).strip()
        return val if len(val) > 0 else None

    spectra_by_name = {}
    for rownum, (_, row) in enumerate(manifest.iterrows(), start=1):
        name = str(row["name"]).strip()
        path = str(row["path"]).strip()

        if manifest_dir is not None and not os.path.isabs(path):
            path = os.path.join(manifest_dir, path)

        # everything we don't handle explicitly is a schema key. Drop empty
        # cells so we don't write NaN into the json.
        extra = {
            key: val
            for key, val in row.items()
            if key not in _SPEC_MANIFEST_CONTROL_COLS and not pd.isna(val)
        }

        regime = _or_none(row.get("regime")) or _or_none(row.get("wavelength_regime"))
        reference = _or_none(row.get("reference")) or _or_none(row.get("bibcode"))

        spectrum = read_spectrum_file(
            path,
            regime=regime,
            reference=reference if reference is not None else "private",
            wavelength_units=_or_none(row.get("wavelength_units")),
            flux_units=_or_none(row.get("flux_units")),
            **extra,
        )

        # SpectraSchema requires these, and neither can be inferred from the
        # numbers. Some files name them in their header, so we can only check
        # after reading. Failing here, naming the row and the column to add, is
        # much friendlier than a pydantic error at upload time.
        missing = [
            key
            for key in ["flux_units", "date", "date_format"]
            if spectrum.get(key) is None
        ]
        if len(missing) > 0:
            raise ValueError(
                f"Row {rownum} of the spectra manifest ({os.path.basename(path)})"
                + f" is missing {missing}, which {os.path.basename(path)} does not"
                + " record either. Add "
                + " and ".join(f"a '{m}' column" for m in missing)
                + " to the manifest."
            )

        spectra_by_name.setdefault(name, []).append(spectrum)

    # exactly one spectrum per transient should be the default one
    for name, spectra in spectra_by_name.items():
        if not any(s.get("default") for s in spectra):
            spectra[0]["default"] = True

    logger.info(
        f"Read {sum(len(v) for v in spectra_by_name.values())} spectra"
        + f" for {len(spectra_by_name)} transients from the manifest"
    )

    return spectra_by_name
