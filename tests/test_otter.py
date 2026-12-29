"""
Unit tests for the otter.Otter class methods
"""

import json
import os
from otter import Otter, Transient
from otter.exceptions import FailedQueryError
from astropy.coordinates import SkyCoord
from astropy.table import Table
import numpy as np
import pandas as pd
import pytest


def test_otter_constructor():
    """
    Just make sure everything constructs correctly
    """

    db = Otter()
    assert isinstance(db, Otter)

    # and using a custom local directory
    otter_test_dir = os.path.join(os.getcwd(), "otter-test")
    db = Otter(
        datadir=otter_test_dir,
        gen_summary=True,
    )

    assert os.path.exists(otter_test_dir)  # make sure it was created
    assert isinstance(db, Otter)


def test_get_meta():
    """
    Tests the Otter.get_meta method and make sure it returns as expected
    """

    db = Otter()

    # first make sure everything is just copied over correctly
    allmeta = db.get_meta()
    req_keys = ["name", "coordinate"]

    assert all(k in d for d in allmeta for k in req_keys)

    # now we can try real queries
    true_keys = ["name", "coordinate", "date_reference", "distance", "classification"]
    metahyz = db.get_meta(names="2018hyz")[0]
    assert isinstance(metahyz, Transient)
    assert all(k in metahyz for k in true_keys)
    assert metahyz["name/default_name"] == "2018hyz"
    assert metahyz["date_reference"][0]["value"] == "2018-10-14"
    assert metahyz["date_reference"][0]["date_format"] == "iso"
    assert metahyz["classification"]["value"][0]["object_class"] == "TDE"


def test_cone_search():
    """
    Tests the Otter.cone_search method
    """

    db = Otter()

    # just search around '2018hyz' coordinates to make sure it picks it up
    coord = SkyCoord(151.711964138, 1.69279894089, unit="deg")
    res = db.cone_search(coord)[0]
    assert res["name/default_name"] == "2018hyz"


def test_get_phot():
    """
    Tests the Otter.get_phot method

    We know from the transients.clean_photometry tests that the conversions
    work as expected. So, this will just test that everything comes out as expected.
    """

    db = Otter()

    true_keys = [
        "name",
        "converted_flux",
        "converted_flux_err",
        "converted_date",
        "converted_wave",
        "converted_freq",
        "converted_flux_unit",
        "converted_date_unit",
        "converted_wave_unit",
        "converted_freq_unit",
        "obs_type",
        "upperlimit",
        "reference",
    ]

    names = ["2018hyz", "2018zr", "ASASSN-14li", "2016fnl", "J123715"]

    # first with returning an astropy table (the default)
    allphot = db.get_phot(names=names)
    assert isinstance(allphot, Table)
    assert all(k in allphot.keys() for k in true_keys)
    assert len(np.unique(allphot["converted_flux_unit"])) == 1
    assert allphot["converted_flux_unit"][0] == "mag(AB)"

    # then with returning a pandas DataFrame
    allphot = db.get_phot(names=names, return_type="pandas")
    assert isinstance(allphot, pd.DataFrame)
    assert all(k in allphot for k in true_keys)
    assert len(np.unique(allphot.converted_flux_unit)) == 1
    assert allphot.converted_flux_unit.iloc[0] == "mag(AB)"

    # then make sure it throws the FailedQueryError
    with pytest.raises(FailedQueryError):
        db.get_phot(names="foo")

    # some other random tests
    with pytest.raises(OSError):
        db.get_phot(names="ASASSN-14li", return_type="foobar")


def test_query():
    """
    Tests the Otter.query method that basically all of this is based on

    A lot of these have been tested in other unit tests in thie file
    but lets make sure it's complete
    """

    db = Otter()

    # test min and max z queries
    zgtr1 = db.query(minz=1)
    assert len(zgtr1) >= 2
    true_result = ["Swift J2058.4+0516", "2022cmc", "CXOU J0332"]
    names = {t.default_name for t in zgtr1}
    assert all(r in names for r in true_result)

    zless001 = db.query(maxz=0.001)
    names = {t.default_name for t in zless001}
    result = ["NGC 247", "IGR J17361-4441"]
    assert all(r in names for r in result)

    # test refs
    # res = db.query(refs="2020MNRAS.tmp.2047S")[0]
    # assert res["name/default_name"] == "2018hyz"

    # test hasphot and hasspec
    assert len(db.query(hasspec=True)) == 0
    assert "ASASSN-20il" not in {t["name/default_name"] for t in db.query(hasphot=True)}

    # test has_*_phot
    assert len(db.query(has_radio_phot=True)) >= 92
    assert len(db.query(has_xray_phot=True)) >= 35
    assert len(db.query(has_uvoir_phot=True)) >= 120
    assert len(db.query(has_radio_phot=True, has_xray_phot=True)) < len(
        db.query(has_radio_phot=True)
    )

    # test classification related queries
    assert len(db.query(spec_classed=True)) > 140
    assert len(db.query(unambiguous=True)) > 190
    assert len(db.query(classification="SLSN")) >= 1

    # check that querying based on references works
    fake_test_bibcodes = ["'tasdfasdf...lkjsfd'", "'asfd...kjasdf...lkjs'"]
    assert len(db.query(refs=fake_test_bibcodes)) == 0
    assert len(db.query(refs=fake_test_bibcodes[0])) == 0

    # try querying with the fake "private" data
    db2 = Otter(
        datadir=os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "private_otter_data"
        ),
        gen_summary=True,
    )
    res = db2.query(names="2018hyz", query_private=True)
    assert res[0].default_name == "2018hyz"

    # check that some errors are thrown when appropriate
    with pytest.raises(Exception):
        db.query(names=10)
        db.query(refs=10)

    # try just retrieving all of the private data
    all_res = db2._query_datadir()
    assert len(all_res) == 1

    # check some other basic queries agains the private data
    res = db2.query(names=["2018hyz", "2022cmc"])
    assert len(res) == 2

    with pytest.raises(AttributeError):
        res = db2.query(names="2018hyz", hasspec=True, query_private=True)

    res = db2.query(names="2018hyz", hasphot=True, query_private=True)
    assert len(res) == 1

    res = db2.query(names="2018hyz", maxz=1, query_private=True)
    assert len(res) == 1

    res = db2.query(minz=1, query_private=True)
    assert len(res) >= 3
    assert "2018hyz" not in [t.default_name for t in res]

    res = db2._query_datadir(refs="2018TNSCR1764....1A")
    assert len(res) == 1

    res = db2._query_datadir(refs=["2018TNSCR1764....1A", "2018TNSTR1708....1B"])
    assert len(res) == 1

    # THESE ALL MUST HAPPEN AT THE END OF THE QUERYING
    # they are testing what happens if we mess with the summary table in the
    # private data directory
    summary_table_path = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "private_otter_data", "summary.csv"
    )
    summary_table = pd.read_csv(summary_table_path)
    summary_table.head(0).to_csv(summary_table_path)
    res = db2._query_datadir(names="2018hyz")
    assert isinstance(res, list)
    assert len(res) == 0

    # now delete the summary file because it should auto regenerate
    os.remove(summary_table_path)
    res = db2._query_datadir(names="2018hyz")
    assert len(res) == 1

    # test passing in lists and arrays of names
    res = db.query(names=["2018hyz", "2019azh"])
    assert len(res) == 2

    res = db.query(names=np.array(["2018hyz", "2019azh"]))
    assert len(res) == 2

    # Matching multiple aliases of one transient must not duplicate it.
    res = db.query(names=["2018HYZ", "2018hyz", "2019AzH"])
    assert len(res) == 2


@pytest.mark.parametrize("names", ["at2024MiX", ["AT2024MIX"], np.array(["at2024mix"])])
def test_local_alias_search_ignores_case(tmp_path, names):
    """Match complete aliases without changing the stored spelling."""
    db = Otter.__new__(Otter)
    db.DATADIR = str(tmp_path)
    path = tmp_path / "example.json"
    name = {"default_name": "Example", "alias": [{"value": "AT2024mix"}]}
    path.write_text(json.dumps({"name": name}))
    pd.DataFrame([{"alias": ["AT2024mix"], "json_path": str(path)}]).to_csv(
        tmp_path / "summary.csv", index=False
    )

    result = db._query_datadir(names=names)
    assert [row["name"] for row in result] == [name]
    assert db._query_datadir(names=["AT2024"]) == []


def test_from_csvs(fake_ads):
    """
    This tests the "from_csvs" method which allows for interaction with locally
    stored datasets (the ADS reference lookup is mocked)
    """

    metapath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "meta-test.csv")
    photpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "phot-test.csv")
    outpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "from-csvs-out")

    db = Otter.from_csvs(metafile=metapath, photfile=photpath, local_outpath=outpath)

    assert isinstance(db, Otter)

    metapath = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "gaia16aax-meta.csv"
    )
    photpath = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "gaia16aax-phot.csv"
    )
    outpath = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "from-csvs-out-gaia16aax"
    )

    db = Otter.from_csvs(metafile=metapath, photfile=photpath, local_outpath=outpath)

    assert isinstance(db, Otter)


def test_from_csvs_corr_flags_and_provenance(fake_ads, tmp_path):
    """
    from_csvs reads explicit corr_* columns and per-entry provenance columns
    """
    import json as _json
    from otter.schema import OtterSchema

    coord_prov = _json.dumps([{"field": "ra", "status": "direct", "source": "Table 1"}])
    z_prov = _json.dumps(
        {
            "field": "value",
            "status": "inferred",
            "source": "arXiv tex",
            "quote": "at a redshift of z = 0.05",
            "location": "Sec. 1",
        }
    )
    host_prov = _json.dumps(
        [
            {
                "field": "corr_host",
                "status": "inferred",
                "source": "arXiv tex",
                "quote": "All photometry is host subtracted.",
            }
        ]
    )
    raw_prov = _json.dumps([{"field": "raw", "status": "direct", "source": "Table 2"}])

    meta = pd.DataFrame(
        dict(
            name=["AT2099abc"],
            ra=[150.0],
            dec=[2.0],
            ra_unit=["deg"],
            dec_unit=["deg"],
            coord_bibcode=["2099TEST....1A"],
            coord_provenance=[coord_prov],
            redshift=[0.05],
            redshift_bibcode=["2099TEST....1A"],
            redshift_provenance=[z_prov],
        )
    )
    phot = pd.DataFrame(
        dict(
            name=["AT2099abc"] * 3,
            bibcode=["2099TEST....1A"] * 3,
            flux=[18.0, 18.5, 19.0],
            flux_err=[0.1] * 3,
            flux_unit=["mag(AB)"] * 3,
            date=[60000.0, 60001.0, 60002.0],
            date_format=["MJD"] * 3,
            filter=["r"] * 3,
            filter_eff=[620.0] * 3,
            filter_eff_units=["nm"] * 3,
            corr_host=[True, True, ""],
            corr_av=[False, False, False],
            provenance=[raw_prov, host_prov, ""],
        )
    )
    metafile, photfile = tmp_path / "meta.csv", tmp_path / "phot.csv"
    meta.to_csv(metafile, index=False)
    phot.to_csv(photfile, index=False)

    outpath = tmp_path / "out"
    Otter.from_csvs(
        metafile=str(metafile), photfile=str(photfile), local_outpath=str(outpath)
    )
    with open(outpath / "AT2099abc.json") as f:
        out = _json.load(f)

    OtterSchema.model_validate(out)

    ph = out["photometry"][0]
    assert ph["corr_host"] == [True, True, "null"]
    assert ph["corr_av"] == [False, False, False]
    assert [p["field"] for p in ph["provenance"]] == ["raw", "corr_host"]

    assert out["coordinate"][0]["provenance"][0]["source"] == "Table 1"
    z = [d for d in out["distance"] if d["distance_type"] == "redshift"][0]
    assert z["provenance"][0]["quote"] == "at a redshift of z = 0.05"
    assert "provenance" not in out["name"]["alias"][0]
