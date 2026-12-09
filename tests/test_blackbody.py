"""
Tests for otter/io/blackbody.py and the blackbody/distance methods on Transient.

Run with:  pytest test_blackbody.py -v

Everything here uses fake photometry generated from a known blackbody, so the
tests check that the fit gets back the T, R and L that went in. No database
connection is needed.
"""

import logging

import numpy as np
import pandas as pd
import pytest
import astropy.units as u
from astropy import constants as const
from astropy.cosmology import Planck18, WMAP9, FlatLambdaCDM

from otter.exceptions import OtterLimitationError
from otter.io.transient import Transient
from otter.io.blackbody import (
    blackbody_lambda,
    fit_blackbody_curvefit,
    fit_blackbody_epochs,
    group_epochs,
)

logging.disable(logging.WARNING)  # clean_photometry is chatty

SIGMA_SB = const.sigma_sb.cgs.value
FILTERS = {"UVW2": 2030, "UVM2": 2231, "UVW1": 2634, "g": 4770, "r": 6231, "i": 7625}
cosmology = Planck18


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def observed_flam(wave_obs, R, T, z, cosmology=Planck18):
    """Observed F_lambda (erg/s/cm^2/A) of a blackbody of radius R (cm), temp T (K)."""
    d_l = cosmology.luminosity_distance(z).to(u.cm).value
    L_lam = blackbody_lambda(np.asarray(wave_obs) / (1 + z), R / 1e15, T / 1e4)
    return L_lam / (4 * np.pi * d_l**2 * (1 + z))


def fake_phot_df(epochs, z, frac_err=0.05, noise=False, seed=0):
    """
    DataFrame in the same format clean_photometry returns.
    epochs: list of (mjd, R, T)
    """
    rng = np.random.default_rng(seed)
    rows = []
    for mjd, R, T in epochs:
        for f, lam in FILTERS.items():
            F = observed_flam(lam, R, T, z)
            err = frac_err * F
            rows.append(
                dict(
                    converted_date=mjd + rng.uniform(-0.3, 0.3),
                    filter_name=f,
                    converted_wave=lam,
                    converted_flux=F + (rng.normal(0, err) if noise else 0),
                    converted_flux_err=err,
                )
            )
    return pd.DataFrame(rows)


def fake_transient(epochs, z=0.05, distances=None, mag_err=0.05):
    """A minimal OTTER-style Transient with AB-mag photometry."""
    dates, mags, keys = [], [], []
    for mjd, R, T in epochs:
        for f, lam in FILTERS.items():
            flam = observed_flam(lam, R, T, z)
            fnu = flam * lam**2 / (const.c.cgs.value * 1e8)
            dates.append(mjd)
            mags.append(-2.5 * np.log10(fnu) - 48.6)
            keys.append(f)

    if distances is None:
        distances = [{"value": z, "distance_type": "redshift", "reference": "x"}]

    return Transient(
        {
            "name": {"default_name": "2025test", "alias": []},
            "distance": distances,
            "filter_alias": [
                {"filter_key": f, "filter_name": f, "wave_eff": w, "wave_units": "AA"}
                for f, w in FILTERS.items()
            ],
            "photometry": [
                {
                    "reference": "x",
                    "raw": mags,
                    "raw_err": [mag_err] * len(mags),
                    "raw_units": "mag(AB)",
                    "filter_key": keys,
                    "obs_type": "uvoir",
                    "date": dates,
                    "date_format": "mjd",
                    "telescope": "fake",
                    "corr_host": True,
                    "upperlimit": [False] * len(mags),
                }
            ],
        }
    )


NO_DUST = {"phot_kwargs": {"correct_for_mw_dust": False}}


# ----------------------------------------------------------------------------
# blackbody.py: the physics
# ----------------------------------------------------------------------------
def test_blackbody_integrates_to_stefan_boltzmann():
    """Integral of L_lambda over all wavelengths must equal 4 pi R^2 sigma T^4."""
    R, T = 3e15, 2e4
    wl = np.logspace(1, 7, 200000)  # 10 A to 1 mm
    L_num = np.trapz(blackbody_lambda(wl, R / 1e15, T / 1e4), wl)
    L_true = 4 * np.pi * R**2 * SIGMA_SB * T**4
    assert L_num == pytest.approx(L_true, rel=1e-3)


@pytest.mark.parametrize(
    "R,T,z", [(2e15, 2.5e4, 0.05), (6e15, 1.2e4, 0.02), (1e15, 4e4, 0.3)]
)
def test_fit_recovers_noiseless_input(R, T, z):
    wave = np.array(list(FILTERS.values()), dtype=float)
    flam = observed_flam(wave, R, T, z)
    d_l = cosmology.luminosity_distance(z).to(u.cm).value
    res = fit_blackbody_curvefit(wave, flam, 0.05 * flam, z, d_l)

    assert res["T"] == pytest.approx(T, rel=1e-3)
    assert res["R"] == pytest.approx(R, rel=1e-3)
    assert res["L"] == pytest.approx(4 * np.pi * R**2 * SIGMA_SB * T**4, rel=1e-3)


def test_fit_with_noise_is_within_errors():
    """With 5% noise, the answer should be within ~3 sigma of the truth."""
    R, T, z = 3e15, 2e4, 0.05
    d_l = cosmology.luminosity_distance(z).to(u.cm).value
    df = fake_phot_df([(60000, R, T)], z, noise=True, seed=42)
    res = fit_blackbody_curvefit(
        df.converted_wave, df.converted_flux, df.converted_flux_err, z, d_l
    )
    assert abs(res["T"] - T) < 3 * res["T_err"]
    assert abs(res["R"] - R) < 3 * res["R_err"]
    assert res["T_err"] > 0 and res["R_err"] > 0


def test_unweighted_fit_when_no_errors():
    z = 0.05
    wave = np.array(list(FILTERS.values()), dtype=float)
    flam = observed_flam(wave, 2e15, 2e4, 0.05)
    d_l = cosmology.luminosity_distance(z).to(u.cm).value
    res = fit_blackbody_curvefit(wave, flam, None, 0.05, d_l)
    assert res["T"] == pytest.approx(2e4, rel=1e-3)
    assert np.isnan(res["chi2"])


# ----------------------------------------------------------------------------
# blackbody.py: distance and cosmology
# ----------------------------------------------------------------------------
@pytest.mark.parametrize(
    "cosmo", [Planck18, WMAP9, FlatLambdaCDM(H0=70, Om0=0.3)]
)
def test_luminosity_distance_matches_astropy(cosmo):
    t = fake_transient([(60961, 2e15, 2.5e4)], z=0.05)

    # what our method gives, as a plain number in Mpc
    ours = t.get_luminosity_distance(cosmology=cosmo).to_value(u.Mpc)

    # what astropy gives directly, also a plain number in Mpc
    expected = cosmo.luminosity_distance(0.05).to_value(u.Mpc)

    assert ours == pytest.approx(expected)


def test_default_cosmology_is_planck18():
    t = fake_transient([(60961, 2e15, 2.5e4)], z=0.05)

    # no cosmology passed, so it should use Planck18
    ours = t.get_luminosity_distance().to_value(u.Mpc)
    expected = Planck18.luminosity_distance(0.05).to_value(u.Mpc)

    assert ours == pytest.approx(expected)

def test_cosmology_changes_radius_not_temperature():
    """
    Changing the cosmology rescales d_L, which should scale R by the same factor
    and leave T unchanged (T comes only from the SED shape).
    """
    z = 0.05
    wave = np.array(list(FILTERS.values()), dtype=float)
    flam = observed_flam(wave, 2e15, 2e4, z)

    cosmo = FlatLambdaCDM(H0=50, Om0=0.3)  # very different H0
    d_planck = Planck18.luminosity_distance(z).to(u.cm).value
    d_other = cosmo.luminosity_distance(z).to(u.cm).value

    res_p = fit_blackbody_curvefit(wave, flam, 0.05 * flam, z, d_planck)
    res_c = fit_blackbody_curvefit(wave, flam, 0.05 * flam, z, d_other)

    assert res_c["T"] == pytest.approx(res_p["T"], rel=1e-4)
    assert res_c["R"] / res_p["R"] == pytest.approx(d_other / d_planck, rel=1e-4)




# ----------------------------------------------------------------------------
# blackbody.py: epochs
# ----------------------------------------------------------------------------
def test_group_epochs_does_not_overlap():
    dates = [10.0, 10.5, 11.2, 20.0, 20.3, 35.0]
    ids = group_epochs(dates, tol=1.0)
    assert list(ids) == [0, 0, 0, 1, 1, 2]


def test_group_epochs_keeps_input_order():
    ids = group_epochs([20.0, 10.0, 20.5, 10.2], tol=1.0)
    assert ids[0] == ids[2] and ids[1] == ids[3] and ids[0] != ids[1]


def test_fit_epochs_one_row_per_epoch():
    truth = [(60961, 2e15, 2.5e4), (60975, 5e15, 1.5e4), (60990, 7e15, 1.1e4)]
    d_l = Planck18.luminosity_distance(0.05).to(u.cm).value
    res = fit_blackbody_epochs(fake_phot_df(truth, 0.05), z=0.05, d_l=d_l)

    assert len(res) == 3
    for (_, R, T), (_, row) in zip(truth, res.iterrows()):
        assert row["T"] == pytest.approx(T, rel=1e-3)
        assert row["R"] == pytest.approx(R, rel=1e-3)


def test_fit_epochs_skips_too_few_filters():
    df = fake_phot_df([(60961, 2e15, 2.5e4)], 0.05)
    d_l = Planck18.luminosity_distance(0.05).to(u.cm).value
    res = fit_blackbody_epochs(df[df.filter_name.isin(["g", "r"])], z=0.05, d_l=d_l)
    assert len(res) == 0


def test_fit_epochs_date_range():
    truth = [(60961, 2e15, 2.5e4), (60975, 5e15, 1.5e4)]
    d_l = Planck18.luminosity_distance(0.05).to(u.cm).value
    res = fit_blackbody_epochs(
        fake_phot_df(truth, 0.05), z=0.05, d_l=d_l, date_range=(60970, 60980)
    )
    assert len(res) == 1
    assert res["T"].iloc[0] == pytest.approx(1.5e4, rel=1e-3)




# ----------------------------------------------------------------------------
# Transient.get_luminosity_distance
# ----------------------------------------------------------------------------
def test_distance_from_redshift():
    t = fake_transient([(60961, 2e15, 2.5e4)], z=0.05)
    assert t.get_luminosity_distance().to_value(u.Mpc) == pytest.approx(
        Planck18.luminosity_distance(0.05).to_value(u.Mpc)
    )


def test_distance_uses_given_cosmology():
    t = fake_transient([(60961, 2e15, 2.5e4)], z=0.05)
    d_p = t.get_luminosity_distance()
    d_w = t.get_luminosity_distance(cosmology=WMAP9)
    assert d_w.to_value(u.Mpc) == pytest.approx(
        WMAP9.luminosity_distance(0.05).to_value(u.Mpc)
    )
    assert d_w != d_p


def test_no_redshift_returns_none():
    dists = [{"value": 16.5, "unit": "Mpc", "distance_type": "luminosity",
              "reference": "y"}]
    t = fake_transient([(60961, 2e15, 2.5e4)], distances=dists)
    assert t.get_luminosity_distance() is None


def test_no_distance_returns_none():
    t = Transient({"name": {"default_name": "2025none", "alias": []}})
    assert t.get_luminosity_distance() is None


# ----------------------------------------------------------------------------
# Transient.fit_blackbody (through clean_photometry)
# ----------------------------------------------------------------------------
def test_transient_fit_end_to_end():
    truth = [(60961, 2e15, 2.5e4), (60975, 5e15, 1.5e4)]
    res = fake_transient(truth, z=0.05).fit_blackbody(**NO_DUST)

    assert len(res) == 2
    for (_, R, T), (_, row) in zip(truth, res.iterrows()):
        assert row["T"] == pytest.approx(T, rel=1e-3)
        assert row["R"] == pytest.approx(R, rel=1e-3)


def test_transient_fit_with_other_cosmology():
    t = fake_transient([(60961, 2e15, 2.5e4)], z=0.05)  # data made with Planck18
    cosmo = FlatLambdaCDM(H0=50, Om0=0.3)
    res = t.fit_blackbody(cosmology=cosmo, **NO_DUST)

    d_ratio = (
        cosmo.luminosity_distance(0.05).to(u.cm).value
        / Planck18.luminosity_distance(0.05).to(u.cm).value
    )
    assert res["T"].iloc[0] == pytest.approx(2.5e4, rel=1e-3)
    assert res["R"].iloc[0] == pytest.approx(2e15 * d_ratio, rel=1e-3)


def test_transient_fit_without_distance_raises():
    t = fake_transient([(60961, 2e15, 2.5e4)])
    del t["distance"]
    with pytest.raises(OtterLimitationError):
        t.fit_blackbody(**NO_DUST)


@pytest.mark.xfail(
    reason="clean_photometry underestimates flux errors for magnitude input",
    strict=True,
)
def test_transient_flux_errors_from_mags():
    """
    A 0.05 mag error should become a ~4.6% flux error (F * ln10/2.5 * 0.05).
    Expected to fail until the clean_photometry error propagation is fixed;
    after the fix, remove the xfail marker.
    """
    t = fake_transient([(60961, 2e15, 2.5e4)], mag_err=0.05)
    phot = t.clean_photometry(
        flux_unit="erg/(s cm2 AA)", wave_unit="AA", correct_for_mw_dust=False
    )
    frac = phot.converted_flux_err / phot.converted_flux
    np.testing.assert_allclose(frac, np.log(10) / 2.5 * 0.05, rtol=1e-3)