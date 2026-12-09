"""
Tests for merging photometry when two Transient objects are added together
"""

from copy import deepcopy

import numpy as np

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


def _prov(field, source, status="direct", **kw):
    return dict(field=field, status=status, source=source, **kw)


def test_merge_keeps_photometry_provenance():
    p1 = _optical()
    p1["provenance"] = [_prov("raw", "Table 1")]
    p2 = _optical(raw=(19.0,), date=(60005.0,))
    p2["provenance"] = [
        _prov("raw", "Table 1"),
        _prov("corr_host", "Sec 2", status="inferred", quote="host subtracted"),
    ]
    out = _merge([p1], [p2])
    assert len(out["photometry"]) == 1
    assert out["photometry"][0]["provenance"] == p2["provenance"]


def test_merge_keeps_coordinate_alias_and_class_provenance():
    from otter.schema import OtterSchema

    j1 = _base_json([_optical()])
    j2 = _base_json([_optical()])

    j1["coordinate"][0]["provenance"] = [_prov("ra", "Table 1")]
    j2["coordinate"][0]["reference"] = ["2099TEST....2B"]
    j2["coordinate"][0]["provenance"] = [_prov("ra", "Sec 2.1")]

    j1["name"]["alias"][0]["provenance"] = [_prov("value", "Title")]
    j2["name"]["alias"][0]["reference"] = ["2099TEST....2B"]
    j2["name"]["alias"][0]["provenance"] = [_prov("value", "Abstract")]

    cls = {"object_class": "TDE", "confidence": 1, "reference": "2099TEST....1A"}
    j1["classification"] = {"value": [dict(cls, provenance=[_prov("x", "A")])]}
    j2["classification"] = {
        "value": [dict(cls, reference="2099TEST....2B", provenance=[_prov("x", "B")])]
    }

    out = Transient(j1) + Transient(j2)

    assert len(out["coordinate"]) == 1
    assert [p["source"] for p in out["coordinate"][0]["provenance"]] == [
        "Table 1",
        "Sec 2.1",
    ]
    assert [p["source"] for p in out["name"]["alias"][0]["provenance"]] == [
        "Title",
        "Abstract",
    ]
    assert [p["source"] for p in out["classification"]["value"][0]["provenance"]] == [
        "A",
        "B",
    ]

    OtterSchema.model_validate(dict(out))


def test_merge_without_provenance_adds_no_provenance_key():
    out = _merge([_optical()], [_optical(raw=(19.0,), date=(60005.0,))])
    assert "provenance" not in out["photometry"][0]
    assert "provenance" not in out["coordinate"][0]


def test_clean_photometry_ignores_provenance_length():
    p = _optical(raw=(18.0,), date=(60000.0,))
    p["provenance"] = [_prov("raw", "Table 1"), _prov("date", "Table 1")]
    phot = Transient(_base_json([p])).clean_photometry()
    ref = Transient(
        _base_json([_optical(raw=(18.0,), date=(60000.0,))])
    ).clean_photometry()
    assert len(phot) == 1
    assert np.isclose(phot["converted_flux"].iloc[0], ref["converted_flux"].iloc[0])


def test_merge_hosts_with_only_names():
    """
    Hosts with only a host_name are missing several consecutive merge subkeys
    (host_ra, host_dec, ...), which must all be dropped from the merge keys
    """
    j1 = _base_json([_optical()])
    j2 = _base_json([_optical()])
    j1["host"] = [{"host_name": "NGC 1", "reference": ["2099TEST....1A"]}]
    j2["host"] = [{"host_name": "NGC 1", "reference": ["2099TEST....2B"]}]

    out = Transient(j1) + Transient(j2)

    assert len(out["host"]) == 1
    assert out["host"][0]["host_name"] == "NGC 1"
    assert sorted(out["host"][0]["reference"]) == ["2099TEST....1A", "2099TEST....2B"]
