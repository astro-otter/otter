"""
Tests for merging photometry when two Transient objects are added together
"""

from copy import deepcopy

from otter import Transient


def _base_json(photometry):
    return {
        "schema_version": {"value": "0", "comment": "test"},
        "name": {
            "default_name": "AT2099abc",
            "alias": [{"value": "AT2099abc", "reference": ["2099TEST....1A"]}],
        },
        "coordinate": [
            {
                "ra": 150.0,
                "dec": 2.0,
                "ra_units": "deg",
                "dec_units": "deg",
                "reference": ["2099TEST....1A"],
                "coordinate_type": "equatorial",
                "default": True,
            }
        ],
        "reference_alias": [
            {"name": "2099TEST....1A", "human_readable_name": "Test A"},
            {"name": "2099TEST....2B", "human_readable_name": "Test B"},
        ],
        "filter_alias": [
            {
                "filter_key": "r",
                "filter_name": "r",
                "wave_eff": 620,
                "wave_units": "nm",
            },
            {
                "filter_key": "6GHz",
                "filter_name": "C",
                "freq_eff": 6,
                "freq_units": "GHz",
            },
        ],
        "photometry": photometry,
    }


def _optical(ref="2099TEST....1A", raw=(18.0, 18.5), date=(60000.0, 60001.0)):
    return {
        "reference": ref,
        "raw": list(raw),
        "raw_err": [0.1] * len(raw),
        "raw_units": "mag(AB)",
        "filter_key": "r",
        "obs_type": "uvoir",
        "date": list(date),
        "date_format": "MJD",
        "telescope": "ZTF",
        "upperlimit": [False] * len(raw),
    }


def _radio(ref="2099TEST....1A", raw=(100.0,), date=(60010.0,)):
    return {
        "reference": ref,
        "raw": list(raw),
        "raw_err": [10.0] * len(raw),
        "raw_units": "uJy",
        "filter_key": "6GHz",
        "obs_type": "radio",
        "date": list(date),
        "date_format": "MJD",
        "telescope": "VLA",
        "upperlimit": [False] * len(raw),
    }


def _merge(phot1, phot2):
    t1 = Transient(_base_json(phot1))
    t2 = Transient(_base_json(phot2))
    return t1 + t2


def test_merge_identical_photometry_is_not_duplicated():
    out = _merge([_optical()], [_optical()])
    assert len(out["photometry"]) == 1
    assert out["photometry"][0]["raw"] == [18.0, 18.5]


def test_merge_same_reference_adds_only_new_rows():
    out = _merge(
        [_optical()],
        [_optical(raw=(18.5, 19.0), date=(60001.0, 60002.0))],
    )
    assert len(out["photometry"]) == 1
    phot = out["photometry"][0]
    assert sorted(zip(phot["date"], phot["raw"])) == [
        (60000.0, 18.0),
        (60001.0, 18.5),
        (60002.0, 19.0),
    ]
    assert phot["reference"] == "2099TEST....1A"


def test_merge_same_reference_keeps_obs_types_separate():
    out = _merge(
        [_optical(), _radio()],
        [_radio(raw=(100.0, 80.0), date=(60010.0, 60020.0))],
    )
    assert len(out["photometry"]) == 2
    by_type = {p["obs_type"]: p for p in out["photometry"]}
    assert by_type["uvoir"]["raw"] == [18.0, 18.5]
    assert sorted(by_type["radio"]["raw"]) == [80.0, 100.0]


def test_merge_different_reference_is_appended():
    out = _merge([_optical()], [_optical(ref="2099TEST....2B")])
    refs = sorted(p["reference"] for p in out["photometry"])
    assert refs == ["2099TEST....1A", "2099TEST....2B"]


def test_merge_does_not_mutate_inputs():
    p1, p2 = [_optical()], [_optical(raw=(19.0,), date=(60005.0,))]
    t1, t2 = Transient(_base_json(deepcopy(p1))), Transient(_base_json(deepcopy(p2)))
    _ = t1 + t2
    assert t1["photometry"] == p1
    assert t2["photometry"] == p2
