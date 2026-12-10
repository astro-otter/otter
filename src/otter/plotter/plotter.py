"""
Some utilities to create common plots for transients that use the OtterPlotter
"""

from __future__ import annotations
from warnings import warn

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .otter_plotter import OtterPlotter
from ..exceptions import FailedQueryError
from ..io.otter import Transient, Otter


def query_quick_view(
    db: Otter,
    ptype: str = "both",
    sed_dim: str = "freq",
    dt_over_t: float = 0,
    plotting_kwargs: dict = {},
    phot_cleaning_kwargs: dict = {},
    result_length_tol=10,
    **kwargs,
) -> list[plt.Figure]:
    """
    Queries otter and then plots all of the transients. It will either query the Otter
    object provided in db or construct an Otter object from otter_path.

    Args:
        db (otter.Otter) : The otter object to query
        ptype (str) : The plot type to generate. Valid options are
                      - both -> Plot both light curve and sed (default)
                      - sed -> Plot just the sed
                      - lc -> Plot just the light curve
        sed_dim (str) : The x dimension to plot in the SED. Options are "freq" or
                        "wave". Default is "freq".
        time_tol (float) : The tolerance to split the days by. Default is 1 day. must be
                           in units of days.
        plotting_kwargs (dict) : dictionary of key word arguments to pass to
                                 otter.plotter.plot_light_curve or
                                 otter.plotter.plot_sed.
        phot_cleaning_kwargs (dict) : Keyword arguments passed to
                                      otter.Transient.clean_photometry
        result_length_tol (int) : If the query result is longer than this it will throw
                                  an erorr to prevent 100s of plots from spitting out
                                  (and likely crashing your computer). Default is 10 but
                                  can be adjusted.
        **kwargs : Arguments to pass to otter.Otter.query

    Returns:
        A list of matplotlib pyplot Figure objects that we plotted

    """
    res = db.query(**kwargs)

    if len(res) > result_length_tol:
        raise RuntimeError(
            f"This query returned {len(res)} results which is greater than the given "
            + f"tolerance of {result_length_tol}! Either increase the result_length_tol"
            + " keyword or pass in a stricter query!"
        )

    figs = []
    for t in res:
        try:
            fig = quick_view(
                t, ptype, sed_dim, dt_over_t, plotting_kwargs, **phot_cleaning_kwargs
            )
        except (KeyError, FailedQueryError):
            warn(f"No photometry associated with {t.default_name}, skipping!")
            continue

        fig.suptitle(t.default_name)
        figs.append(fig)

    return figs


def quick_view(
    t: Transient,
    ptype: str = "both",
    sed_dim: str = "freq",
    dt_over_t: float = 0,
    plotting_kwargs: dict = {},
    **kwargs,
) -> plt.Figure:
    """
    Generate a quick view (not necessarily publication ready) of the transients light
    curve, SED, or both. Default is to do both.

    Args:
        t (otter.Transient) : An otter Transient object to grab photometry from
        ptype (str) : The plot type to generate. Valid options are
                      - both -> Plot both light curve and sed (default)
                      - sed -> Plot just the sed
                      - lc -> Plot just the light curve
        sed_dim (str) : The x dimension to plot in the SED. Options are "freq" or
                        "wave". Default is "freq".
        dt_over_t (float) : The tolerance to split the days by. Default is 1 day. must
                           be unitless.
        plotting_kwargs (dict) : dictionary of key word arguments to pass to
                                 otter.plotter.plot_light_curve or
                                 otter.plotter.plot_sed.
        **kwargs : Any other arguments to pass to otter.Transient.clean_photometry

    Returns:
        The matplotlib figure used for plotting.
    """
    backend = plotting_kwargs.get("backend", "matplotlib.pyplot")
    if backend not in {"matplotlib.pyplot", "matplotlib"}:
        raise ValueError(
            "Only matplotlib.pyplot backend is available for quick_view!"
            + " To use plotly, use the plotting functionality individually!"
        )

    allphot = t.clean_photometry(**kwargs)
    allphot = allphot.sort_values("converted_date")
    allphot["time_tol"] = dt_over_t * allphot["converted_date"]
    allphot["time_diff"] = allphot["converted_date"].diff().fillna(-np.inf)
    allphot["time_grp"] = (allphot.time_diff > allphot.time_tol).cumsum()

    plt_lc = (ptype == "both") or (ptype == "lc")
    plt_sed = (ptype == "both") or (ptype == "sed")

    if ptype == "both":
        fig, (lc_ax, sed_ax) = plt.subplots(1, 2)
    elif ptype == "sed":
        fig, sed_ax = plt.subplots()
    elif ptype == "lc":
        fig, lc_ax = plt.subplots()

    if np.all(pd.isna(allphot.converted_flux_err)):
        flux_err = None
    else:
        flux_err = allphot.converted_flux_err

    if plt_lc:
        for filt, phot in allphot.groupby("filter_name"):
            plot_light_curve(
                date=phot.converted_date,
                flux=phot.converted_flux,
                flux_err=flux_err[allphot.filter_name == filt],
                xlabel=f"Date [{phot.converted_date_unit.values[0]}]",
                ylabel=f"Flux [{phot.converted_flux_unit.values[0]}]",
                ax=lc_ax,
                label=filt,
                **plotting_kwargs,
            )

    if plt_sed:
        for grp_name, phot in allphot.groupby("time_grp"):
            if sed_dim == "wave":
                wave_or_freq = phot.converted_wave
                xlab = f"Wavelength [{phot.converted_wave_unit.values[0]}]"
            elif sed_dim == "freq":
                wave_or_freq = phot.converted_freq
                xlab = f"Frequency [{phot.converted_freq_unit.values[0]}]"
            else:
                raise ValueError("sed_dim value is not recognized!")

            plot_sed(
                wave_or_freq=wave_or_freq,
                flux=phot.converted_flux,
                flux_err=flux_err[allphot.time_grp == grp_name],
                ax=sed_ax,
                xlabel=xlab,
                ylabel=f"Flux [{phot.converted_flux_unit.values[0]}]",
                label=phot.converted_date.mean(),
                **plotting_kwargs,
            )

        sed_ax.set_xscale("log")

    return fig


def plot_light_curve(
    date: float,
    flux: float,
    date_err: float = None,
    flux_err: float = None,
    fig=None,
    ax=None,
    backend: str = "matplotlib",
    xlabel: str = "Date",
    ylabel: str = "Flux",
    **kwargs,
):
    """
    Plot the light curve for the input data

    Args:
        date (float): MJD dates
        flux (float): Flux
        date_err (float): optional error on the MJD dates
        flux_err (float): optional error on the flux
        fig (float): matplotlib fig object, optional. Will be created if not provided.
        ax (float): matplitlib axis object, optional. Will be created if not provided.
        backend (str): backend for plotting. options: "matplotlib" (default) or "plotly"
        xlabel (str): x-axis label
        ylabel (str): y-axis label
        **kwargs: keyword arguments to pass to either plotly.graph_objects.add_scatter
                  or matplotlib.pyplot.errorbar

    Returns:
       Either a matplotlib axis or plotly figure
    """

    plt = OtterPlotter(backend)
    fig = plt.plot(date, flux, date_err, flux_err, ax=ax, **kwargs)

    if backend == "matplotlib":
        fig.set_ylabel(ylabel)
        fig.set_xlabel(xlabel)

    elif backend == "plotly":
        fig.update_layout(xaxis_title=xlabel, yaxis_title=ylabel)

    return fig


def plot_sed(
    wave_or_freq: float,
    flux: float,
    wave_or_freq_err: float = None,
    flux_err: float = None,
    fig=None,
    ax=None,
    backend: str = "matplotlib",
    xlabel: str = "Frequency or Wavelength",
    ylabel: str = "Flux",
    **kwargs,
):
    """
    Plot the SED for the input data

    Args:
        wave_or_freq (float): wave or frequency array
        flux (float): Flux
        wave_or_freq_err (float): optional error on the MJD dates
        flux_err (float): optional error on the flux
        fig (float): matplotlib fig object, optional. Will be created if not provided.
        ax (float): matplitlib axis object, optional. Will be created if not provided.
        backend (str): backend for plotting. Options: "matplotlib" (default) or "plotly"
        xlabel (str): x-axis label
        ylabel (str): y-axis label
        **kwargs: keyword arguments to pass to either plotly.graph_objects.add_scatter
                  or matplotlib.pyplot.errorbar

    Returns:
       Either a matplotlib axis or plotly figure
    """

    plt = OtterPlotter(backend)
    fig = plt.plot(wave_or_freq, flux, wave_or_freq_err, flux_err, ax=ax, **kwargs)

    if backend == "matplotlib":
        fig.set_ylabel(ylabel)
        fig.set_xlabel(xlabel)

    elif backend == "plotly":
        fig.update_layout(xaxis_title=xlabel, yaxis_title=ylabel)

    return fig


def _spectrum_label(row, rest_frame=False):
    """
    Build a one line legend label for a spectrum from whatever metadata it has.

    Vetters and users identify a spectrum by its phase, telescope and
    instrument, so prefer those and fall back gracefully when they are absent
    rather than printing "None".
    """
    parts = []

    phase = row.get("phase")
    if phase is not None and not pd.isna(phase):
        frame = "rest" if rest_frame else "obs"
        parts.append(f"{float(phase):+.1f} d ({frame})")
    elif row.get("converted_date") is not None and not pd.isna(
        row.get("converted_date")
    ):
        parts.append(f"MJD {float(row['converted_date']):.2f}")

    for key in ["telescope", "instrument"]:
        value = row.get(key)
        if value is not None and not pd.isna(value) and str(value).strip() != "":
            parts.append(str(value))

    return " | ".join(parts) if len(parts) > 0 else "spectrum"


def plot_spectrum(
    wavelength,
    flux,
    fluxerr=None,
    wave_unit: str = "Angstrom",
    flux_unit: str = None,
    backend: str = "matplotlib",
    ax=None,
    label: str = None,
    offset: float = 0.0,
    show_err: bool = False,
    rest_frame: bool = False,
    xlabel: str = None,
    ylabel: str = None,
    **kwargs,
):
    """
    Plot a single 1D spectrum.

    Note this draws a LINE, not points with error bars like `plot_light_curve`
    and `plot_sed`. A spectrum is a densely sampled continuum, so error bars on
    all ~1000 points would obscure the very features you are looking at.
    `show_err` is therefore opt in, and renders as a shaded band rather than
    bars.

    Args:
        wavelength (array): The wavelength array.
        flux (array): The flux array, the same length as `wavelength`.
        fluxerr (array): Optional flux uncertainties, used only when
                         `show_err` is True.
        wave_unit (str): The wavelength units, used to label the x axis.
        flux_unit (str): The flux units, used to label the y axis. Spectra are
                         often in arbitrary or normalized units, so this may be
                         None.
        backend (str): "matplotlib" (default) or "plotly".
        ax: An existing matplotlib axis or plotly Figure to draw onto. Created
            if not given, which is what lets you stack several spectra.
        label (str): Legend label for this spectrum.
        offset (float): A constant added to the flux, for stacking several
                        spectra in one panel without them overlapping.
        show_err (bool): If True, shade the +/- fluxerr region. Default False.
        rest_frame (bool): Only affects the axis label, to record whether these
                           wavelengths were de-redshifted. The conversion itself
                           happens in `Transient.clean_spectra`.
        xlabel (str): Override the x axis label.
        ylabel (str): Override the y axis label.
        **kwargs: Passed through to matplotlib's `plot` or plotly's
                  `add_scatter`.

    Returns:
        Either a matplotlib axis or a plotly figure.

    Raises:
        ValueError: If the wavelength and flux arrays have different lengths,
                    since then the correspondence between them is meaningless.
    """
    wavelength = np.asarray(wavelength, dtype=float)
    flux = np.asarray(flux, dtype=float)

    if len(wavelength) != len(flux):
        raise ValueError(
            f"wavelength has {len(wavelength)} values but flux has {len(flux)}!"
            + " These arrays must be parallel."
        )

    if len(wavelength) == 0:
        raise ValueError("Cannot plot an empty spectrum!")

    flux = flux + offset

    if fluxerr is not None:
        fluxerr = np.asarray(fluxerr, dtype=float)
        if len(fluxerr) != len(wavelength):
            raise ValueError(
                f"fluxerr has {len(fluxerr)} values but wavelength has"
                + f" {len(wavelength)}! These arrays must be parallel."
            )

    if xlabel is None:
        frame = "Rest frame w" if rest_frame else "W"
        xlabel = f"{frame}avelength [{wave_unit}]"

    if ylabel is None:
        ylabel = f"Flux [{flux_unit}]" if flux_unit else "Flux"

    plotter = OtterPlotter(backend)

    if plotter.backend == "matplotlib.pyplot":
        if ax is None:
            _, ax = plotter.plotter.subplots()

        ax.plot(wavelength, flux, label=label, **kwargs)

        if show_err and fluxerr is not None:
            ax.fill_between(
                wavelength,
                flux - fluxerr,
                flux + fluxerr,
                alpha=0.25,
                linewidth=0,
            )

        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)

        return ax

    # plotly
    go_module = plotter.plotter
    fig = go_module.Figure() if ax is None else ax

    error_y = dict(type="data", array=fluxerr, visible=True) if show_err else None

    fig.add_scatter(
        x=wavelength,
        y=flux,
        mode="lines",
        name=label,
        error_y=error_y,
        **kwargs,
    )

    fig.update_layout(xaxis_title=xlabel, yaxis_title=ylabel)

    return fig


def plot_spectra(
    spectra: pd.DataFrame,
    backend: str = "matplotlib",
    ax=None,
    offset_step: float = 0.0,
    normalize: bool = False,
    show_err: bool = False,
    sort_by: str = "phase",
    **kwargs,
):
    """
    Plot every spectrum in a `clean_spectra` or `get_spec` result in one panel.

    This is the function the website and the vetting page want: it takes the
    DataFrame straight from `Transient.clean_spectra` or `Otter.get_spec` and
    draws the lot, labelled by phase and instrument.

    Args:
        spectra (pd.DataFrame): Output of `clean_spectra`/`get_spec`, i.e. one
                                row per spectrum with `wavelength` and `flux`
                                array columns.
        backend (str): "matplotlib" (default) or "plotly".
        ax: An existing axis or figure to draw onto.
        offset_step (float): Vertical offset added per spectrum, to stack them
                             instead of overplotting. In the same units as the
                             flux, unless `normalize` is True, in which case
                             something like 1.0 is sensible.
        normalize (bool): If True, divide each spectrum by its own median so
                          spectra with wildly different calibrations can be
                          compared. Useful because a normalized spectrum and an
                          absolutely calibrated one can differ by many orders
                          of magnitude.
        show_err (bool): Pass through to `plot_spectrum`.
        sort_by (str): Column to sort by before plotting, so the stack is in a
                       sensible order. Ignored if the column is absent.
        **kwargs: Passed through to `plot_spectrum`.

    Returns:
        Either a matplotlib axis or a plotly figure.

    Raises:
        FailedQueryError: If `spectra` is empty.
    """
    if len(spectra) == 0:
        raise FailedQueryError("There are no spectra to plot!")

    if sort_by is not None and sort_by in spectra.columns:
        spectra = spectra.sort_values(sort_by)

    # every row should agree on units, but don't assume it
    wave_units = {
        str(u) for u in spectra.get("converted_wave_unit", pd.Series(dtype=str))
    }
    if len(wave_units) > 1:
        warn(
            f"These spectra have mixed wavelength units ({wave_units})!"
            + " The x axis label will only name one of them."
        )

    wave_unit = wave_units.pop() if len(wave_units) > 0 else "Angstrom"

    flux_units = {str(u) for u in spectra.get("flux_units", pd.Series(dtype=str))}
    flux_unit = flux_units.pop() if len(flux_units) == 1 else None

    if normalize:
        flux_unit = "normalized"

    rest_frame = bool(spectra.get("rest_frame", pd.Series([False])).any())

    for i, (_, row) in enumerate(spectra.iterrows()):
        flux = np.asarray(row["flux"], dtype=float)
        fluxerr = row.get("fluxerr")

        if normalize:
            median = np.nanmedian(flux)
            if median != 0 and np.isfinite(median):
                flux = flux / median
                if fluxerr is not None:
                    fluxerr = np.asarray(fluxerr, dtype=float) / median
            else:
                warn(
                    "Could not normalize a spectrum because its median flux is"
                    + " zero or not finite, so it is plotted unnormalized."
                )

        ax = plot_spectrum(
            row["wavelength"],
            flux,
            fluxerr=fluxerr,
            wave_unit=wave_unit,
            flux_unit=flux_unit,
            backend=backend,
            ax=ax,
            label=_spectrum_label(row, rest_frame=rest_frame),
            offset=i * offset_step,
            show_err=show_err,
            rest_frame=rest_frame,
            **kwargs,
        )

    return ax
