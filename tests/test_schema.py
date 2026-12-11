"""
Test the schema definitions and validators
"""

from otter.schema import (
    CoordinateSchema,
    DistanceSchema,
    PhotometrySchema,
    SpectraSchema,
    HostSchema,
    OtterSchema,
)
from pydantic import ValidationError
import pytest


def _spectrum(**overrides):
    """
    A minimal valid spectrum, with any keyword overridden for the test at hand
    """
    case = dict(
        reference="foo",
        wavelength=[4000.0, 5000.0, 6000.0],
        wavelength_units="Angstrom",
        flux=[1.0e-16, 2.0e-16, 1.5e-16],
        flux_units="erg/s/cm2/Angstrom",
        date=58000.0,
        date_format="mjd",
    )
    case.update(overrides)
    return case


def test_coordinate_validator():
    # first, some that should succeed
    case1 = dict(reference="foo", ra=1, dec=1, ra_units="deg", dec_units="deg")
    cs1 = CoordinateSchema(**case1)
    assert cs1.ra == 1 and cs1.dec == 1

    case2 = dict(reference="foo", l=1, b=1, l_units="deg", b_units="deg")
    cs1 = CoordinateSchema(**case2)
    assert cs1.l == 1 and cs1.b == 1

    case3 = dict(reference="foo", lon=1, lat=1, lon_units="deg", lat_units="deg")
    cs1 = CoordinateSchema(**case3)
    assert cs1.lon == 1 and cs1.lat == 1

    # now some cases that won't work
    del case1["dec_units"]
    with pytest.raises(ValueError):
        CoordinateSchema(**case1)

    del case1["ra_units"]
    with pytest.raises(ValueError):
        CoordinateSchema(**case1)

    del case2["b_units"]
    with pytest.raises(ValueError):
        CoordinateSchema(**case2)

    del case2["l_units"]
    with pytest.raises(ValueError):
        CoordinateSchema(**case2)

    del case3["lat_units"]
    with pytest.raises(ValueError):
        CoordinateSchema(**case3)

    del case3["lon_units"]
    with pytest.raises(ValueError):
        CoordinateSchema(**case3)

    case4 = {"reference": "foo"}
    with pytest.raises(ValueError):
        CoordinateSchema(**case4)


def test_distance_validator():
    case1 = dict(value=1, reference="foo", distance_type="redshift")

    case2 = dict(value=1, reference="foo", distance_type="luminosity", unit="cm")

    cs1 = DistanceSchema(**case1)
    assert cs1.value == 1
    assert cs1.reference == "foo"
    assert cs1.unit is None

    cs2 = DistanceSchema(**case2)
    assert cs2.value == 1
    assert cs2.reference == "foo"
    assert cs2.distance_type == "luminosity"
    assert cs2.unit == "cm"

    del case2["unit"]
    with pytest.raises(ValueError):
        DistanceSchema(**case2)


def test_photometry_validators():
    case1 = dict(
        reference="foo",
        raw=[1, 2],
        raw_err=[3, 4],
        raw_units="mJy",
        filter_key="X",
        obs_type="radio",
        date=[1, 2],
        date_format="mjd",
    )

    PhotometrySchema(**case1)

    case2 = dict(
        reference="foo",
        raw=1,
        raw_err=3,
        raw_units="mJy",
        filter_key="X",
        obs_type="radio",
        date=1,
        date_format="mjd",
    )

    with pytest.raises(ValueError):
        PhotometrySchema(**case2)


def test_spectra_required_keys():
    """
    The data arrays, their units, and the date are all required
    """
    SpectraSchema(**_spectrum())

    for required in [
        "reference",
        "wavelength",
        "wavelength_units",
        "flux",
        "flux_units",
        "date",
        "date_format",
    ]:
        case = _spectrum()
        del case[required]
        with pytest.raises(ValidationError):
            SpectraSchema(**case)


def test_spectra_array_lengths_must_match():
    """
    wavelength[i] has to correspond to flux[i], so a length mismatch in any of
    the parallel arrays is an error rather than something we silently accept
    """
    with pytest.raises(ValidationError):
        SpectraSchema(**_spectrum(flux=[1.0, 2.0]))

    for arrname in ["fluxerr", "raw", "raw_err", "sky", "lamp"]:
        with pytest.raises(ValidationError):
            SpectraSchema(**_spectrum(**{arrname: [1.0, 2.0]}))

        # but the right length is fine
        SpectraSchema(**_spectrum(**{arrname: [1.0, 2.0, 3.0]}))

    # and an empty spectrum is meaningless
    with pytest.raises(ValidationError):
        SpectraSchema(**_spectrum(wavelength=[], flux=[]))


def test_spectra_wave_range_autofilled():
    """
    min_wave/max_wave should be derived from the array when not given, so the
    website can filter on wavelength without unpacking the whole spectrum
    """
    spec = SpectraSchema(**_spectrum())
    assert spec.min_wave == 4000.0
    assert spec.max_wave == 6000.0

    # an explicitly provided range is respected
    spec = SpectraSchema(**_spectrum(min_wave=1.0, max_wave=2.0))
    assert spec.min_wave == 1.0
    assert spec.max_wave == 2.0


def test_spectra_unit_provenance_is_optional_but_preserved():
    """
    We track how the wavelength units were determined so that the vetting page
    can flag inferred units for a human to confirm
    """
    spec = SpectraSchema(**_spectrum())
    assert spec.wavelength_units_origin is None

    spec = SpectraSchema(
        **_spectrum(wavelength_units_origin="inferred", wavelength_regime="opt")
    )
    assert spec.wavelength_units_origin == "inferred"
    assert spec.wavelength_regime == "opt"


def test_otter_schema_accepts_spectra():
    """
    Spectra should validate as part of a whole transient document, and unlike
    photometry they should NOT require a filter_alias
    """
    case = dict(
        name=dict(default_name="foo", alias=[dict(value="foo", reference="foo")]),
        coordinate=[
            dict(ra=1, dec=1, ra_units="deg", dec_units="deg", reference="foo")
        ],
        spectra=[_spectrum()],
        reference_alias=[{"name": "foo", "human_readable_name": "foo"}],
    )

    validated = OtterSchema(**case)
    assert len(validated.spectra) == 1
    assert validated.spectra[0].wavelength_units == "Angstrom"

    # a bad spectrum inside an otherwise valid document should still fail
    case["spectra"] = [_spectrum(flux=[1.0])]
    with pytest.raises(ValidationError):
        OtterSchema(**case)


def test_host_validator():
    case1 = dict(reference="foo", ra=1, dec=1, ra_units="deg")

    with pytest.raises(ValueError):
        HostSchema(**case1)

    del case1["ra_units"]
    with pytest.raises(ValueError):
        HostSchema(**case1)

    case2 = dict(reference="foo", host_ra_units="deg", host_dec_units="deg")

    with pytest.raises(ValueError):
        HostSchema(**case2)

    case3 = dict(
        reference="foo",
        host_ra=1,
        host_ra_units="deg",
        host_dec_units="deg",
        host_name="foo",
    )

    with pytest.raises(ValueError):
        HostSchema(**case3)

    case4 = dict(
        reference="foo",
        host_ra=1,
        host_dec=1,
        host_ra_units="deg",
        host_dec_units="deg",
        host_name="foo",
    )

    case5 = dict(reference="foo", host_name="foo")

    case6 = dict(
        host_ra=1,
        host_dec=1,
        host_ra_units="deg",
        host_dec_units="deg",
    )

    HostSchema(**case4)
    HostSchema(**case5)

    with pytest.raises(ValidationError):
        HostSchema(**case6)


def test_otter_validator():
    case1 = dict(
        name=dict(default_name="foo", alias=[dict(value="foo", reference="foo")]),
        coordinate=[
            dict(ra=1, dec=1, ra_units="deg", dec_units="deg", reference="foo")
        ],
        photometry=[
            dict(
                reference="foo",
                raw=[1, 2],
                raw_err=[3, 4],
                raw_units="mJy",
                filter_key="X",
                obs_type="radio",
                date=[1, 2],
                date_format="mjd",
            )
        ],
        reference_alias=[{"name": "foo", "human_readable_name": "foo"}],
    )

    with pytest.raises(ValueError):
        OtterSchema(**case1)

    case1["filter_alias"] = [
        dict(filter_key="X", filter_name="X", wave_eff=1, wave_units="nm")
    ]

    OtterSchema(**case1)


def test_provenance_validator():
    from otter.schema import ProvenanceSchema

    ProvenanceSchema(field="raw", status="direct", source="Table 2")
    ProvenanceSchema(
        field="corr_host",
        status="inferred",
        source="arXiv tex",
        quote="All photometry is host-subtracted.",
    )
    ProvenanceSchema(
        field="date", status="derived", source="Table 2", method="MJD = t + 60000"
    )

    with pytest.raises(ValidationError):
        ProvenanceSchema(field="corr_host", status="inferred", source="text")
    with pytest.raises(ValidationError):
        ProvenanceSchema(field="date", status="derived", source="Table 2")
    with pytest.raises(ValidationError):
        ProvenanceSchema(field="raw", status="guessed", source="Table 2")

    # provenance is optional, and is accepted on reference-bearing entries
    phot = dict(
        reference="foo",
        raw=[1.0],
        raw_units="mag(AB)",
        filter_key="r",
        obs_type="uvoir",
        date=[1.0],
        date_format="MJD",
    )
    assert PhotometrySchema(**phot).provenance is None
    ps = PhotometrySchema(
        **phot, provenance=[dict(field="raw", status="direct", source="Table 1")]
    )
    assert ps.provenance[0].source == "Table 1"
    with pytest.raises(ValidationError):
        PhotometrySchema(**phot, provenance=[dict(field="raw", status="direct")])


def test_model_validators_return_the_model():
    """
    model_validate should return the validated model (not None) without warnings
    """
    import warnings

    phot = dict(
        reference="foo",
        raw=[1.0],
        raw_units="mag(AB)",
        filter_key="r",
        obs_type="uvoir",
        date=[1.0],
        date_format="MJD",
    )
    otter_json = dict(
        name=dict(default_name="foo", alias=[dict(value="foo", reference="foo")]),
        coordinate=[
            dict(reference="foo", ra=1, dec=1, ra_units="deg", dec_units="deg")
        ],
        reference_alias=[dict(name="foo", human_readable_name="Foo")],
        photometry=[phot],
        filter_alias=[dict(filter_key="r", filter_name="r")],
    )

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert isinstance(PhotometrySchema.model_validate(phot), PhotometrySchema)
        assert isinstance(OtterSchema.model_validate(otter_json), OtterSchema)
