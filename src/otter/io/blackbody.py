"""
Blackbody fitting for UV/optical/IR photometry.

Fit parameters are scaled so curve_fit converges:
    R15 = R / 1e15 cm
    T4  = T / 1e4 K
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import astropy.units as u
from astropy import constants as const
from scipy.optimize import curve_fit

# cgs constants as plain floats (curve_fit calls the model many times)
_H = const.h.cgs.value
_C = const.c.cgs.value
_KB = const.k_B.cgs.value
_SIGMA_SB = const.sigma_sb.cgs.value

R_SCALE = 1e15  # cm
T_SCALE = 1e4  # K


def blackbody_lambda(wl, R15, T4):
    """
    Specific luminosity of a spherical blackbody, L_lambda = 4 pi R^2 * pi B_lambda.

    Args:
        wl (array): rest-frame wavelength in Angstrom
        R15 (float): radius in units of 1e15 cm
        T4 (float): temperature in units of 1e4 K

    Returns:
        L_lambda in erg / s / Angstrom
    """
    wl_cm = np.asarray(wl, dtype=float) * 1e-8
    T = T4 * T_SCALE
    R = R15 * R_SCALE

    x = _H * _C / (wl_cm * _KB * T)
    B_lambda = 2 * _H * _C**2 / wl_cm**5 / np.expm1(x)  # erg/s/cm^2/cm/sr

    # pi * B_lambda is the surface flux; times the surface area 4 pi R^2;
    # 1e-8 converts per-cm to per-Angstrom
    return 4 * np.pi * R**2 * np.pi * B_lambda * 1e-8


def fit_blackbody_curvefit(
    wave,
    flam,
    flam_err,
    z,
    cosmology=None,
    d_l=None,
    p0=(1.0, 1.0),
    bounds=(0, np.inf),
    maxfev=10000,
):
    """
    Fit a single-temperature blackbody to one epoch of photometry.

    Args:
        wave (array): observed-frame wavelength in Angstrom
        flam (array): observed F_lambda in erg/s/cm^2/Angstrom
        flam_err (array | None): uncertainty on flam. If None or not all
            finite and positive, the fit is unweighted.
        z (float): redshift. Used for the rest-frame shift and, unless d_l is
            given, to compute the luminosity distance.
        cosmology (astropy.cosmology.Cosmology): cosmology for the distance,
            defaults to Planck18
        d_l (float | astropy Quantity | None): optional override of the
            luminosity distance (cm if a float), e.g. a measured distance for a
            nearby object. Leave as None to compute it from z.
        p0 (tuple): initial guess for (R15, T4)

    Returns:
        dict with T, T_err (K), R, R_err (cm), L, L_err (erg/s),
        chi2, dof, n_points, popt and pcov (in scaled units)
    """
    d_l = _resolve_distance(z, d_l, cosmology)

    wave = np.asarray(wave, dtype=float)
    flam = np.asarray(flam, dtype=float)

    # observed -> rest frame:
    #   lambda_rest = lambda_obs / (1+z)
    #   L_lambda,rest = 4 pi D_L^2 F_lambda,obs (1+z)
    wave_rest = wave / (1 + z)
    lum_factor = 4 * np.pi * d_l**2 * (1 + z)
    L_lam = flam * lum_factor

    sigma = None
    if flam_err is not None:
        err = np.asarray(flam_err, dtype=float)
        if np.all(np.isfinite(err)) and np.all(err > 0):
            sigma = err * lum_factor

    popt, pcov = curve_fit(
        blackbody_lambda,
        wave_rest,
        L_lam,
        p0=p0,
        sigma=sigma,
        absolute_sigma=sigma is not None,
        bounds=bounds,
        maxfev=maxfev,
    )
    R15, T4 = popt
    perr = np.sqrt(np.diag(pcov))

    R = R15 * R_SCALE
    T = T4 * T_SCALE
    R_err = perr[0] * R_SCALE
    T_err = perr[1] * T_SCALE

    # bolometric luminosity, analytically: integral of pi B_lambda = sigma T^4
    L = 4 * np.pi * R**2 * _SIGMA_SB * T**4
    # propagate with the covariance: dlnL = 2 dlnR + 4 dlnT
    J = np.array([2 / R15, 4 / T4])
    L_err = L * np.sqrt(J @ pcov @ J)

    resid = L_lam - blackbody_lambda(wave_rest, *popt)
    chi2 = np.sum((resid / sigma) ** 2) if sigma is not None else np.nan

    return {
        "T": T,
        "T_err": T_err,
        "R": R,
        "R_err": R_err,
        "L": L,
        "L_err": L_err,
        "chi2": chi2,
        "dof": len(wave) - 2,
        "n_points": len(wave),
        "popt": popt,
        "pcov": pcov,
    }


def group_epochs(dates, tol=1.0):
    """
    Assign an epoch id to each date. Sorted dates separated by <= tol days
    go in the same epoch, so every point belongs to exactly one epoch.

    Returns an integer array aligned with the input order.
    """
    dates = np.asarray(dates, dtype=float)
    order = np.argsort(dates)
    gaps = np.diff(dates[order]) > tol
    ids_sorted = np.concatenate([[0], np.cumsum(gaps)])
    ids = np.empty_like(ids_sorted)
    ids[order] = ids_sorted
    return ids


def fit_blackbody_epochs(
    phot,
    z,
    cosmology=None,
    d_l=None,
    epoch_tol=1.0,
    min_points=3,
    min_filters=3,
    # max_bluest_wave=5000.0,
    date_range=None,
    wave_col="converted_wave",
    flux_col="converted_flux",
    err_col="converted_flux_err",
    date_col="converted_date",
    filter_col="filter_name",
    **fit_kwargs,
):
    """
    Group photometry into epochs and fit a blackbody to each.

    The column defaults match the output of Transient.clean_photometry
    with flux_unit="erg/(s cm2 AA)" and wave_unit="AA".

    Args:
        phot (DataFrame): photometry, detections only
        z (float): redshift; the luminosity distance is computed from it
        cosmology: cosmology for the distance, defaults to Planck18
        d_l: optional luminosity distance override (see fit_blackbody)
        epoch_tol (float): max gap in days between points in one epoch
        min_points (int): minimum number of points to attempt a fit
        min_filters (int): minimum number of distinct filters to attempt a fit
        max_bluest_wave (float | None): only fit epochs whose bluest point
            (observed frame, Angstrom) is at or below this; None disables
        date_range (tuple | None): (min, max) date to keep
        **fit_kwargs: passed to fit_blackbody

    Returns:
        DataFrame with one row per successfully fit epoch
    """

    phot = phot.copy()
    if date_range is not None:
        lo, hi = date_range
        phot = phot[(phot[date_col] >= lo) & (phot[date_col] <= hi)]

    phot = phot[np.isfinite(phot[flux_col].astype(float))]
    if len(phot) == 0:
        return pd.DataFrame()

    phot["_epoch"] = group_epochs(phot[date_col], tol=epoch_tol)

    rows = []
    for _, ep in phot.groupby("_epoch"):
        if len(ep) < min_points or ep[filter_col].nunique() < min_filters:
            continue

        err = ep[err_col].values if err_col in ep else None
        try:
            res = fit_blackbody_curvefit(
                ep[wave_col].values, ep[flux_col].values, err, z, d_l=d_l, **fit_kwargs
            )
        except (RuntimeError, ValueError):
            continue

        res.update(
            {
                "date": ep[date_col].mean(),
                "date_min": ep[date_col].min(),
                "date_max": ep[date_col].max(),
                "filters": ",".join(sorted(ep[filter_col].astype(str).unique())),
            }
        )
        rows.append(res)

    if not rows:
        return pd.DataFrame()

    out = pd.DataFrame(rows)
    first = ["date", "T", "T_err", "R", "R_err", "L", "L_err", "chi2", "dof"]
    return out[first + [c for c in out.columns if c not in first]]


def plot_epoch_fit(
    phot_epoch,
    fit,
    z,
    cosmology=None,
    d_l=None,
    ax=None,
    wave_col="converted_wave",
    flux_col="converted_flux",
    err_col="converted_flux_err",
    **kwargs,
):
    """
    Plot one epoch's rest-frame L_lambda with its best-fit blackbody.
    Kept separate from the fitting so fitting never opens figures.
    """
    import matplotlib.pyplot as plt

    d_l = _resolve_distance(z, d_l, cosmology)
    if ax is None:
        _, ax = plt.subplots()

    lum_factor = 4 * np.pi * d_l**2 * (1 + z)
    wave_rest = phot_epoch[wave_col].values / (1 + z)
    yerr = phot_epoch[err_col].values * lum_factor if err_col in phot_epoch else None
    pts = ax.errorbar(
        wave_rest, phot_epoch[flux_col].values * lum_factor, yerr=yerr, fmt="o", **kwargs
    )

    grid = np.linspace(wave_rest.min() * 0.8, wave_rest.max() * 1.2, 300)
    ax.plot(
        grid,
        blackbody_lambda(grid, *fit["popt"]),
        color=pts[0].get_color(),
        label=f"T = {fit['T']:.0f} K",
    )
    ax.set_xlabel(r"Rest wavelength ($\AA$)")
    ax.set_ylabel(r"$L_\lambda$ (erg s$^{-1}$ $\AA^{-1}$)")
    ax.legend()
    return ax