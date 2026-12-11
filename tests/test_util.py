"""
Test the utility functions used throughout the OTTER API
"""

import json
from copy import deepcopy
from otter import util
from astropy import units as u
import pytest


def test_filter_to_obstype():
    """
    Test the converion from a filtername to a obstype variable. This is used a lot
    during the data cleaning process
    """

    assert util.filter_to_obstype("FUV") == "uvoir"
    assert util.filter_to_obstype("r") == "uvoir"

    with pytest.raises(Exception):
        util.filter_to_obstype("some fake filter name")


def test_infer_wavelength_units_with_regime():
    """
    With the regime supplied by the uploader, the common cases should all be
    pinned down exactly. These ranges are taken from real instruments.
    """
    cases = [
        # (wavelength range, regime, expected unit)
        ([3800, 9200], "opt", "Angstrom"),  # SDSS
        ([380, 920], "opt", "nm"),
        ([3500.003906, 9999], "opt", "Angstrom"),  # real AT2018hyz spectrum
        ([3200, 5500], "opt", "Angstrom"),  # blue-only
        ([3000, 24800], "opt", "Angstrom"),  # X-shooter, very broad
        ([1150, 3100], "uv", "Angstrom"),  # HST/STIS
        ([115, 310], "uv", "nm"),
        ([1.0, 2.4], "ir", "micron"),
        ([1000, 2400], "ir", "nm"),
        ([10000, 24000], "ir", "Angstrom"),
        ([5.0, 25.0], "ir", "micron"),  # JWST/MIRI
        ([5000, 25000], "ir", "nm"),
    ]

    for wave, regime, expected in cases:
        unit, confidence = util.infer_wavelength_units(wave, regime=regime)
        assert unit == expected, f"{wave} ({regime}) gave {unit}, want {expected}"
        assert confidence == "certain"

    # the regime spelling should be forgiving
    for spelling in ["opt", "optical", "OPT", " Optical "]:
        unit, _ = util.infer_wavelength_units([3800, 9200], regime=spelling)
        assert unit == "Angstrom"


def test_infer_wavelength_units_refuses_when_ambiguous():
    """
    This is the important behaviour: when the range is consistent with more than
    one unit we must refuse rather than silently mislabel the spectrum.
    """
    # 3800-9200 could be Angstroms in the optical or nm in the mid-IR
    with pytest.raises(util.AmbiguousWavelengthUnitError) as excinfo:
        util.infer_wavelength_units([3800, 9200])

    assert len(excinfo.value.candidates) > 1

    # nonsense ranges that match nothing should also raise, with no candidates
    for wave in [[0.01, 0.02], [1e7, 2e7]]:
        with pytest.raises(util.AmbiguousWavelengthUnitError) as excinfo:
            util.infer_wavelength_units(wave, regime="opt")
        assert excinfo.value.candidates == []


def test_infer_wavelength_units_bad_input():
    """
    Empty, non-positive, and unknown-regime inputs are errors
    """
    with pytest.raises(ValueError):
        util.infer_wavelength_units([])

    with pytest.raises(ValueError):
        util.infer_wavelength_units([0.0, 5000.0], regime="opt")

    with pytest.raises(ValueError):
        util.infer_wavelength_units([-1.0, 5000.0], regime="opt")

    with pytest.raises(ValueError):
        util.infer_wavelength_units([3800, 9200], regime="xray")


def test_freq_to_obstype():
    """
    Test the frequency conversion to an obstype
    """
    assert util.freq_to_obstype(1 * u.GHz) == "radio"


def test_wave_to_obstype():
    assert util.wave_to_obstype(100 * u.nm) == "uvoir"
    assert util.wave_to_obstype(1 * u.m) == "radio"
    assert util.wave_to_obstype(1e-3 * u.nm) == "xray"


def test_clean_schema():
    """
    Also used a lot during the data cleaning process. This function tests the
    clean_schema method.
    """

    subschema = deepcopy(util.distance_schema)

    subschema["value"] = "foo"
    subschema["reference"] = "bar"

    cleaned_schema = util.clean_schema(subschema)
    assert "unit" not in cleaned_schema
    assert "value" in cleaned_schema
    assert "reference" in cleaned_schema
    assert "error" not in cleaned_schema
    assert cleaned_schema["value"] == "foo"
    assert cleaned_schema["reference"] == "bar"


def test_bibcode_to_hrn():
    """
    Test the bibcode to hrn that only relies on a local file
    """
    bibcode_to_hrn = {"foo": "bar", "xyz": "wqr"}

    with open("reference_map_local.json", "w") as f:
        json.dump(bibcode_to_hrn, f, indent=4)

    # now we can actually test the local version
    bibcodes, hrns = util.bibcode_to_hrn("foo")
    assert bibcodes == ["foo"]
    assert hrns == ["bar"]

    bibcodes, hrns = util.bibcode_to_hrn(["foo", "xyz"])
    assert bibcodes == ["foo", "xyz"]
    assert hrns == ["bar", "wqr"]


def test_freq_to_band():
    """
    Test the conversion from a frequency quantity to a single band
    """

    res = util.freq_to_band(1.4 * u.GHz)
    assert res == "L"

    res = util.freq_to_band(10 * u.GHz)
    assert res == "X"

    with pytest.raises(ValueError):
        res = util.freq_to_band(1 * u.Hz)


def test_freqlist_to_band():
    res = util.freqlist_to_band([1, 10], ["GHz", "GHz"])
    assert res[0] == "UHF" and res[1] == "X"
