"""
Class for a transient,
basically just inherits the dict properties with some overwriting
"""

from __future__ import annotations
import warnings
from copy import deepcopy
import re
import json
import functools
from collections.abc import MutableMapping
from typing import Callable
from typing_extensions import Self
import logging

import numpy as np
import pandas as pd

import astropy.units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord

from ..exceptions import (
    FailedQueryError,
    IOError,
    OtterLimitationError,
    TransientMergeError,
)
from ..util import XRAY_AREAS, _KNOWN_CLASS_ROOTS, _DuplicateFilter

np.seterr(divide="ignore")
logger = logging.getLogger(__name__)


@functools.lru_cache(maxsize=1)
def _vega_spectrum():
    """
    Load the Vega spectrum once per process; re-reading it for every data point in
    clean_photometry is very slow.
    """
    from synphot.spectrum import SourceSpectrum

    return SourceSpectrum.from_vega()


def _without_enabled_equivalencies(func):
    """
    Run func with astropy's globally enabled equivalencies turned off.

    Importing astropy.cosmology globally enables a redshift equivalency, and with
    that enabled astropy can no longer convert to function units like mag(AB).
    """

    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        with u.set_enabled_equivalencies([]):
            return func(*args, **kwargs)

    return wrapper


def _propagate_flux_err(f_out, y_in, dy_in, in_is_log, out_is_log):
    """
    First-order propagation of the uncertainty dy_in on y_in to the converted
    value f_out, where input/output may each be a magnitude (log unit) or a flux.
    """
    k = 2.5 / np.log(10)  # dm = k * dF/F
    f_out = np.asarray(f_out)
    if in_is_log and out_is_log:  # mag -> mag
        return np.abs(dy_in) * np.ones_like(f_out)
    if in_is_log:  # mag -> flux
        return np.abs(f_out) * np.abs(dy_in) / k
    if out_is_log:  # flux -> mag
        return k * np.abs(dy_in / y_in) * np.ones_like(f_out)
    return np.abs(f_out) * np.abs(dy_in / y_in)  # flux -> flux


class Transient(MutableMapping):
    def __init__(self, d={}, name=None):
        """
        Overwrite the dictionary init

        Args:
            d (dict): A transient dictionary
            name (str): The default name of the transient, default is None and it will
                        be inferred from the input dictionary.
        """
        self.data = d

        if "reference_alias" in self:
            self.srcmap = {
                ref["name"]: ref["human_readable_name"]
                for ref in self["reference_alias"]
            }
            self.srcmap["TNS"] = "TNS"
        else:
            self.srcmap = {}

        if "name" in self:
            if "default_name" in self["name"]:
                self.default_name = self["name"]["default_name"]
            else:
                raise AttributeError("Missing the default name!!")
        elif name is not None:
            self.default_name = name
        else:
            self.default_name = "Missing Default Name"

        # Make it so all coordinates are astropy skycoords

    def __getitem__(self, keys):
        """
        Override getitem to recursively access Transient elements
        """

        if isinstance(keys, (list, tuple)):
            return Transient({key: self[key] for key in keys if key in self})
        elif isinstance(keys, str) and "/" in keys:  # this is for a path
            s = "']['".join(keys.split("/"))
            s = "['" + s
            s += "']"
            return eval(f"self{s}")
        elif (
            isinstance(keys, int)
            or keys.isdigit()
            or (keys[0] == "-" and keys[1:].isdigit())
        ):
            # this is for indexing a sublist
            return self[int(keys)]
        else:
            return self.data[keys]

    def __setitem__(self, key, value):
        """
        Override set item to work with the '/' syntax
        """

        if isinstance(key, str) and "/" in key:  # this is for a path
            s = "']['".join(key.split("/"))
            s = "['" + s
            s += "']"
            exec(f"self{s} = value")
        else:
            self.data[key] = value

    def __delitem__(self, keys):
        if "/" in keys:
            raise OtterLimitationError(
                "For security, we can not delete with the / syntax!"
            )
        else:
            del self.data[keys]

    def __iter__(self):
        return iter(self.data)

    def __len__(self):
        return len(self.data)

    def __repr__(self):
        return f"Transient(\n\tName: {self.default_name},\n\tKeys: {self.keys()}\n)"

    def keys(self):
        return self.data.keys()

    def __add__(self, other, strict_merge=True):
        """
        Merge this transient object with another transient object

        Args:
            other [Transient]: A Transient object to merge with
            strict_merge [bool]: If True it won't let you merge objects that
                                 intuitively shouldn't be merged (ie. different
                                 transient events).
        """

        # first check that this object is within a good distance of the other object
        if (
            strict_merge
            and self.get_skycoord().separation(other.get_skycoord()) > 10 * u.arcsec
        ):
            raise TransientMergeError(
                "These two transients are not within 10 arcseconds!"
                + " They probably do not belong together! If they do"
                + " You can set strict_merge=False to override the check"
            )

        # create set of the allowed keywords
        allowed_keywords = {
            "name",
            "date_reference",
            "coordinate",
            "distance",
            "filter_alias",
            "schema_version",
            "photometry",
            "spectra",
            "classification",
            "host",
        }

        merge_subkeys_map = {
            "name": None,
            "date_reference": ["value", "date_format", "date_type"],
            "coordinate": None,  # may need to update this if we run into problems
            "distance": ["value", "distance_type", "unit"],
            "filter_alias": None,
            "schema_version": None,
            "photometry": None,
            "spectra": None,
            "classification": None,
            "host": [
                "host_ra",
                "host_dec",
                "host_ra_units",
                "host_dec_units",
                "host_name",
            ],
        }

        groupby_key_for_default_map = {
            "name": None,
            "date_reference": "date_type",
            "coordinate": "coordinate_type",
            "distance": "distance_type",
            "filter_alias": None,
            "schema_version": None,
            "photometry": None,
            "spectra": None,
            "classification": None,
            "host": None,
        }

        # create a blank dictionary since we don't want to overwrite this object
        out = {}

        # find the keys that are
        merge_keys = list(
            self.keys() & other.keys()
        )  # in both t1 and t2 so we need to merge these keys
        only_in_t1 = list(self.keys() - other.keys())  # only in t1
        only_in_t2 = list(other.keys() - self.keys())  # only in t2

        # now let's handle the merge keys
        for key in merge_keys:
            # reference_alias is special
            # we ALWAYS should combine these two
            if key == "reference_alias":
                out[key] = self[key]
                if self[key] != other[key]:
                    # only add t2 values if they aren't already in it
                    bibcodes = {ref["name"] for ref in self[key]}
                    for val in other[key]:
                        if val["name"] not in bibcodes:
                            out[key].append(val)
                continue

            # we can skip this merge process and just add the values from t1
            # if they are equal. We should still add the new reference though!
            if self[key] == other[key]:
                # set the value
                # we don't need to worry about references because this will
                # only be true if the reference is also equal!
                out[key] = deepcopy(self[key])
                continue

            # There are some special keys that we are expecting
            if key in allowed_keywords:
                Transient._merge_arbitrary(
                    key,
                    self,
                    other,
                    out,
                    merge_subkeys=merge_subkeys_map[key],
                    groupby_key=groupby_key_for_default_map[key],
                )
            else:
                # this is an unexpected key!
                if strict_merge:
                    # since this is a strict merge we don't want unexpected data!
                    raise TransientMergeError(f"{key} was not expected! Can not merge!")
                else:
                    # Throw a warning and only keep the old stuff
                    logger.warning(
                        f"{key} was not expected! Only keeping the old information!"
                    )
                    out[key] = deepcopy(self[key])

        # and now combining out with the stuff only in t1 and t2
        out = out | dict(self[only_in_t1]) | dict(other[only_in_t2])

        # now return out as a Transient Object
        return Transient(out)

    def get_meta(self, keys=None) -> Self:
        """
        Get the metadata (no photometry or spectra)

        This essentially just wraps on __getitem__ but with some checks

        Args:
            keys (list[str]) : list of keys to get the metadata for from the transient

        Returns:
            A Transient object of just the meta data
        """
        if keys is None:
            keys = list(self.keys())

            # note: using the remove method is safe here because dict keys are unique
            if "photometry" in keys:
                keys.remove("photometry")
            if "spectra" in keys:
                keys.remove("spectra")
        else:
            # run some checks
            if "photometry" in keys:
                logger.warning("Not returing the photometry!")
                _ = keys.pop("photometry")
            if "spectra" in keys:
                logger.warning("Not returning the spectra!")
                _ = keys.pop("spectra")

            curr_keys = self.keys()
            for key in keys:
                if key not in curr_keys:
                    keys.remove(key)
                    logger.warning(
                        f"Not returning {key} because it is not in this transient!"
                    )

        return self[keys]

    def get_skycoord(self, coord_format="icrs") -> SkyCoord:
        """
        Convert the coordinates to an astropy SkyCoord

        Args:
            coord_format (str): Astropy coordinate format to convert the SkyCoord to
                                defaults to icrs.

        Returns:
            Astropy.coordinates.SkyCoord of the default coordinate for the transient
        """

        # now we can generate the SkyCoord
        f = "df['coordinate_type'] == 'equatorial'"
        coord_dict = self._get_default("coordinate", filt=f)
        coordin = self._reformat_coordinate(coord_dict)
        coord = SkyCoord(**coordin).transform_to(coord_format)

        return coord

    def get_discovery_date(self) -> Time:
        """
        Get the default discovery date for this Transient

        Returns:
            astropy.time.Time of the default discovery date
        """
        key = "date_reference"
        try:
            date = self._get_default(key, filt='df["date_type"] == "discovery"')
        except KeyError:
            return None

        if date is None:
            return date

        if "date_format" in date:
            f = date["date_format"]
        else:
            f = "mjd"

        return Time(str(date["value"]).strip(), format=f)

    def get_redshift(self) -> float:
        """
        Get the default redshift of this Transient

        Returns:
            Float value of the default redshift
        """
        f = "df['distance_type']=='redshift'"
        default = self._get_default("distance", filt=f)
        if default is None:
            return default
        else:
            return float(default["value"])  # cast the redshift to a float

    def get_luminosity_distance(self, cosmology=None) -> u.Quantity | None:
        """
        Get the luminosity distance.

        Args:
            cosmology (astropy.cosmology.Cosmology): cosmology used to convert the
                redshift to a distance. Defaults to astropy's Planck18.

        Returns:
            astropy Quantity of the luminosity distance in Mpc, or None if there is
            not a redshift.
        """
        if "distance" not in self:
            return None

        z = self.get_redshift()
        if z is None:
            return None

        if cosmology is None:
            from astropy.cosmology import Planck18 as cosmology  # noqa

        return cosmology.luminosity_distance(z).to(u.Mpc)

    def get_classification(self) -> tuple(str, float, list):
        """
        Get the default classification of this Transient.
        This normally corresponds to the highest confidence classification that we have
        stored for the transient.

        Returns:
            The default object class as a string, the confidence level in that class,
            and a list of the bibcodes corresponding to that classification. Or, None
            if there is no classification.
        """
        default = self._get_default("classification/value")
        if default is None:
            return default
        return default.object_class, default.confidence, default.reference

    def get_host(self, max_hosts=3, search=False, **kwargs) -> list:
        """
        Gets the default host information of this Transient. This returns an otter.Host
        object. If search=True, it will also check the BLAST host association database
        for the best match and return it as well. Note that if search is True then
        this has the potential to return max_hosts + 1, if BLAST also returns a result.
        The BLAST result will always be the last value in the returned list.

        Args:
            max_hosts [int] : The maximum number of hosts to return, default is 3
            **kwargs : keyword arguments to be passed to getGHOST

        Returns:
            A list of otter.Host objects. This is useful becuase the Host objects have
            useful methods for querying public catalogs for data of the host.
        """
        # lazy load the host module since it includes optional dependencies
        try:
            from .host import Host
        except ModuleNotFoundError as exc:
            raise OtterLimitationError(
                "Please re-install OTTER with all dependencies to use the Host module!"
            ) from exc

        # first try to get the host information from our local database
        host = []
        if "host" in self:
            max_hosts = min([max_hosts, len(self["host"])])
            for h in self["host"][:max_hosts]:
                # only return hosts with their ra and dec stored
                if (
                    "host_ra" not in h
                    or "host_dec" not in h
                    or "host_ra_units" not in h
                    or "host_dec_units" not in h
                ):
                    continue

                # now we can construct a host object from this
                host.append(Host(transient_name=self.default_name, **dict(h)))

        # then try BLAST
        if search:
            logger.warning(
                "Trying to find a host with BLAST/astro-ghost. Note\
                 that this won't work for older targets! See https://blast.scimma.org"
            )

            # default_name should always be the TNS name if we have one
            print(self.default_name)
            blast_host = Host.query_blast(self.default_name.replace(" ", ""))
            print(blast_host)
            if blast_host is not None:
                host.append(blast_host)

        return host

    def get_wiserep_spec(self, **kwargs) -> dict:
        """
        Check WISeREP for spectra of this object. Note that this object must have a
        matching IAU name stored in OTTER!

        Args:
            **kwargs: Keyword arguments to be passed to DataFinder.query_wiserep.

        Returns:
            a tuple. First output is a metadata dataframe for the spectra. the second is
            a dictionary of pandas dataframes. The keys are the indices of the metadata
            dataframe. The dataframes will have a wave column and a flux column.
        """
        datafinder = self.get_data_finder()
        return datafinder.query_wiserep()

    def get_data_finder(self):
        try:
            from .data_finder import DataFinder
        except ModuleNotFoundError as exc:
            raise OtterLimitationError(
                "Please re-install OTTER with all dependencies to use the \
                DataFinder module!"
            ) from exc

        coord = self.get_skycoord()
        return DataFinder(
            coord.ra.deg, coord.dec.deg, "deg", "deg", name=self.default_name
        )

    def fit_blackbody(
        self,
        cosmology=None,
        epoch_tol: float = 1.0,
        min_points: int = 3,
        min_filters: int = 3,
        date_range: tuple | None = None,
        phot_kwargs: dict | None = None,
        **fit_kwargs,
    ) -> pd.DataFrame:
        """
        Fit a single-temperature blackbody to the UV/optical/IR photometry of this
        transient, one fit per epoch.

        Args:
            cosmology (astropy.cosmology.Cosmology): cosmology for converting the
                redshift to a luminosity distance. Defaults to Planck18.
            use_stored_distance (bool): If True (default), use a stored luminosity
                distance when there is one instead of computing it from redshift.
            epoch_tol (float): max gap (days) between points in the same epoch
            min_points (int): minimum number of points needed to fit an epoch
            min_filters (int): minimum number of distinct filters needed
            date_range (tuple): (min, max) MJD to fit
            phot_kwargs (dict): overrides for clean_photometry
            **fit_kwargs: passed to otter blackbody.fit_blackbody (e.g. p0, bounds)

        Returns:
            A pandas DataFrame with one row per epoch: date, T, R, L and their
            uncertainties (K, cm, erg/s), chi2 and the filters used.
        """
        try:
            from .blackbody import fit_blackbody_epochs
        except ModuleNotFoundError as exc:
            raise OtterLimitationError(
                "Please re-install OTTER with all dependencies to use blackbody "
                + "fitting!"
            ) from exc

        phot_kwargs = {
            "flux_unit": "erg/(s cm2 AA)",
            "wave_unit": "AA",
            "date_unit": "MJD",
            "obs_type": "uvoir",
        } | (phot_kwargs or {})
        phot = self.clean_photometry(**phot_kwargs)
        phot = phot[~phot.upperlimit.astype(bool)]

        d_l = self.get_luminosity_distance(cosmology=cosmology)
        if d_l is None:
            raise OtterLimitationError(
                f"{self.default_name} has no redshift, so a blackbody can not be fit!"
            )

        z = self.get_redshift() if "distance" in self else None

        if z is None and d_l is None:
            raise OtterLimitationError(
                f"{self.default_name} has no redshift or luminosity distance, so "
                + "a blackbody can not be fit!"
            )

        return fit_blackbody_epochs(
            phot,
            z=z if z is not None else 0.0,
            d_l=d_l.to(u.cm).value,
            epoch_tol=epoch_tol,
            min_points=min_points,
            min_filters=min_filters,
            date_range=date_range,
            **fit_kwargs,
        )

    def _get_default(self, key, filt=None):
        """
        Get the default of key

        Args:
            key [str]: key in self to look for the default of
            filt [str]: a valid pandas dataframe filter to index a pandas dataframe
                        called df.
        """
        if key not in self:
            raise KeyError(f"This transient does not have {key} associated with it!")

        df = pd.DataFrame(self[key])
        if len(df) == 0:
            raise KeyError(f"This transient does not have {key} associated with it!")

        if filt is not None:
            df = df[eval(filt)]  # apply the filters

        if "default" in df:
            # first try to get the default
            df_filtered = df[df.default == True]
            if len(df_filtered) == 0:
                df_filtered = df
        else:
            df_filtered = df

        if len(df_filtered) == 0:
            return None

        return df_filtered.iloc[0]

    def _reformat_coordinate(self, item):
        """
        Reformat the coordinate information in item
        """
        coordin = None
        if "ra" in item and "dec" in item:
            # this is an equatorial coordinate
            coordin = {
                "ra": item["ra"],
                "dec": item["dec"],
                "unit": (item["ra_units"], item["dec_units"]),
            }
        elif "l" in item and "b" in item:
            coordin = {
                "l": item["l"],
                "b": item["b"],
                "unit": (item["l_units"], item["b_units"]),
                "frame": "galactic",
            }

        return coordin

    @_without_enabled_equivalencies
    def clean_photometry(
        self,
        flux_unit: u.Unit = "mag(AB)",
        date_unit: u.Unit = "MJD",
        freq_unit: u.Unit = "GHz",
        wave_unit: u.Unit = "nm",
        obs_type: str = None,
        deduplicate: Callable | None = None,
        correct_for_mw_dust: bool = True,
        cleanup_uvoir_filternames: bool = True,
        drop_no_host_subtract: bool = False,
        drop_unclear_host_subtract: bool = False,
        snr_threshold: float = 3,
        use_ignore_flag: bool = True,
    ) -> pd.DataFrame:
        """
        Ensure the photometry associated with this transient is all in the same
        units/system/etc

        Args:
            flux_unit (astropy.unit.Unit): Either a valid string to convert
                                           or an astropy.unit.Unit, this can be either
                                           flux, flux density, or magnitude unit. This
                                           supports any base units supported by
                                           synphot
                                           (https://synphot.readthedocs.io/en/latest/synphot/units.html#flux-units).
            date_unit (str): Valid astropy date format string. See
                             https://docs.astropy.org/en/stable/time/index.html#time-format
            freq_unit (astropy.unit.Unit): The astropy unit or string representation of
                                           an astropy unit to convert and return the
                                           frequency as. Must have a base unit of
                                           1/time (Hz).
            wave_unit (astropy.unit.Unit): The astropy unit or string representation of
                                           an astropy unit to convert and return the
                                           wavelength as. Must have a base unit of
                                           length.
            obs_type (str): "radio", "xray", or "uvoir". If provided, it only returns
                            data taken within that range of wavelengths/frequencies.
                            Default is None which will return all of the data.
            deduplicate (Callable|None): A function to be used to remove duplicate
                                         reductions of the same data that produces
                                         different flux values. The default is the
                                         otter.deduplicate_photometry  method,
                                         but you can pass
                                         any callable that takes the output pandas
                                         dataframe as input. Set this to False if you
                                         don't want deduplication to occur.
            correct_for_mw_dust (bool): If True we will automatically correct photometry
                                        for MW dust extinction using the SFD dustmaps
                                        and the Gordon+23 extinction curve assuming
                                        R_V=3.1. Note that this will only correct
                                        photometry in the range 0.0912 - 32 um!
            cleanup_uvoir_filternames (bool): If True (the default) we will try to
                                              cleanup the UV/Optical/IR filter names to
                                              make them more standard.
            drop_no_host_subtract (bool): If True this will remove rows in the cleaned
                                          up photometry dataframe that have corr_host
                                          set to False. Default is
                                          drop_no_host_subtract = False.
            drop_unclear_host_subtract (bool): Same as drop_no_host_subtract, but for
                                               when corr_host is NaN (which is set for
                                               unclear host subtraction). Default is
                                               drop_unclear_host_subtract = False.
            snr_threshold (float): The signal-to-noise ratio to consider for
                                   upperlimits. Any flux measurement below (or above
                                   for magnitudes) this SNR will be flagged as an
                                   upperlimit. IMPORTANT: This does not re-compute
                                   the upperlimit boolean for literature values that
                                   were flagged as limits (because we trust the people
                                   that published the data to make a proper
                                   determination if this is a detection or not).
            use_ignore_flag (bool): If true (the default) it will ignore photometry
                                    tagged with "ignore=true" in the database. If false
                                    it will include photometry tagged as "ignored"
                                    in the output table.

        Returns:
            A pandas DataFrame of the cleaned up photometry in the requested units
        """
        if deduplicate is None:
            deduplicate = self.deduplicate_photometry

        warn_filt = _DuplicateFilter()
        logger.addFilter(warn_filt)

        # these imports need to be here for some reason
        # otherwise the code breaks
        from synphot.units import VEGAMAG, convert_flux

        # variable so this warning only displays a single time each time this
        # function is called
        source_map_warning = True

        # turn the photometry key into a pandas dataframe
        if "photometry" not in self:
            raise FailedQueryError("No photometry for this object!")

        dfs = []
        for item in self["photometry"]:
            max_len = 0
            for key, val in item.items():
                # reference and provenance are dataset-level, not per-row
                if isinstance(val, list) and key not in ("reference", "provenance"):
                    max_len = max(max_len, len(val))

            for key, val in item.items():
                if not isinstance(val, list) or (
                    isinstance(val, list) and len(val) != max_len
                ):
                    item[key] = [val] * max_len

            df = pd.DataFrame(item)
            dfs.append(df)

        if len(dfs) == 0:
            raise FailedQueryError("No photometry for this object!")
        c = pd.concat(dfs)

        # extract the filter information and substitute in any missing columns
        # because of how we handle this later, we just need to make sure the effective
        # wavelengths are never nan
        def fill_wave(row):
            if "wave_eff" not in row or (
                pd.isna(row.wave_eff) and not pd.isna(row.freq_eff)
            ):
                freq_eff = row.freq_eff * u.Unit(row.freq_units)
                wave_eff = freq_eff.to(u.Unit(wave_unit), equivalencies=u.spectral())
                return wave_eff.value, wave_unit
            elif not pd.isna(row.wave_eff):
                return row.wave_eff, row.wave_units
            else:
                raise ValueError("Missing frequency or wavelength information!")

        filters = pd.DataFrame(self["filter_alias"])
        res = filters.apply(fill_wave, axis=1)
        filters["wave_eff"], filters["wave_units"] = zip(*res)
        # merge the photometry with the filter information
        df = c.merge(filters, on="filter_key")

        # drop irrelevant obs_types before continuing
        if obs_type is not None:
            valid_obs_types = {"radio", "uvoir", "xray"}
            if obs_type not in valid_obs_types:
                raise IOError("Please provide a valid obs_type")
            df = df[df.obs_type == obs_type]

        # add some mockup columns if they don't exist
        if "value" not in df:
            df["value"] = np.nan
            df["value_err"] = np.nan
            df["value_units"] = "NaN"

        # fix some bad units that are old and no longer recognized by astropy
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            df.raw_units = df.raw_units.str.replace("ergs", "erg")
            df.raw_units = ["mag(AB)" if uu == "AB" else uu for uu in df.raw_units]
            df.value_units = df.value_units.str.replace("ergs", "erg")
            df.value_units = ["mag(AB)" if uu == "AB" else uu for uu in df.value_units]

        # merge the raw and value keywords based on the requested flux_units
        # first take everything that just has `raw` and not `value`
        df_raw_only = df[df.value.isna()]
        remaining = df[df.value.notna()]
        if len(remaining) == 0:
            df_raw = df_raw_only
            df_value = []  # this tricks the code later
        else:
            # then take the remaining rows and figure out if we want the raw or value
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore")
                flux_unit_astropy = u.Unit(flux_unit)

                val_unit_filt = np.array(
                    [
                        u.Unit(uu).is_equivalent(flux_unit_astropy)
                        for uu in remaining.value_units
                    ]
                )

            df_value = remaining[val_unit_filt]
            df_raw_and_value = remaining[~val_unit_filt]

            # then merge the raw dataframes
            df_raw = pd.concat([df_raw_only, df_raw_and_value], axis=0)

        # then add columns to these dataframes to convert stuff later
        df_raw = df_raw.assign(
            _flux=df_raw["raw"].values,
            _flux_units=df_raw["raw_units"].values,
            _flux_err=(
                df_raw["raw_err"].values
                if "raw_err" in df_raw
                else [np.nan] * len(df_raw)
            ),
        )

        if len(df_value) == 0:
            df = df_raw
        else:
            df_value = df_value.assign(
                _flux=df_value["value"].values,
                _flux_units=df_value["value_units"].values,
                _flux_err=(
                    df_value["value_err"].values
                    if "value_err" in df_value
                    else [np.nan] * len(df_value)
                ),
            )

            # then merge df_value and df_raw back into one df
            df = pd.concat([df_raw, df_value], axis=0)

        # then, for the rest of the code to work, set the "by" variables to _flux
        by = "_flux"

        # skip rows where 'by' is nan
        df = df[df[by].notna()]

        # filter out anything that has _flux_units == "ct" because we can't convert that
        try:
            # this is a test case to see if we can convert ct -> flux_unit
            convert_flux(
                [1 * u.nm, 2 * u.nm], 1 * u.ct, u.Unit(flux_unit), area=1 * u.m**2
            )
        except u.UnitsError:
            bad_units = df[df._flux_units == "ct"]
            if len(bad_units) > 0:
                logger.warning(
                    f"""Removing {len(bad_units)} photometry points from
                    {self.default_name} because we can't convert them from ct ->
                    {flux_unit}"""
                )
            df = df[df._flux_units != "ct"]

        # convert the ads bibcodes to a string of human readable sources here
        def mappedrefs(row):
            if isinstance(row.reference, list):
                return "<br>".join([self.srcmap[bibcode] for bibcode in row.reference])
            else:
                return self.srcmap[row.reference]

        try:
            df["human_readable_refs"] = df.apply(mappedrefs, axis=1)
        except Exception as exc:
            if source_map_warning:
                source_map_warning = False
                logger.warning(f"Unable to apply the source mapping because {exc}")

            df["human_readable_refs"] = df.reference

        # Figure out what columns are good to groupby in the photometry
        outdata = []

        if "telescope" in df:
            tele = True
            to_grp_by = ["obs_type", by + "_units", "telescope"]
        else:
            tele = False
            to_grp_by = ["obs_type", by + "_units"]

        # Do the conversion based on what we decided to group by
        for groupedby, data in df.groupby(to_grp_by, dropna=False):
            if tele:
                obstype, unit, telescope = groupedby
            else:
                obstype, unit = groupedby
                telescope = None

            # get the photometry in the right type
            unit = data[by + "_units"].unique()
            if len(unit) > 1:
                raise OtterLimitationError(
                    "Can not apply multiple units for different obs_types"
                )

            unit = unit[0]
            isvegamag = "vega" in unit.lower()
            try:
                if isvegamag:
                    astropy_units = VEGAMAG
                elif unit == "AB":
                    # In astropy "AB" is a magnitude SYSTEM not unit and while
                    # u.Unit("AB") will succeed without error, it will not produce
                    # the expected result!
                    # We can assume here that this unit really means astropy's "mag(AB)"
                    astropy_units = u.Unit("mag(AB)")
                else:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        astropy_units = u.Unit(unit)

            except ValueError:
                # this means there is something likely slightly off in the input unit
                # string. Let's try to fix it!
                # here are some common mistakes
                unit = unit.replace("ergs", "erg")
                unit = unit.replace("AB", "mag(AB)")

                astropy_units = u.Unit(unit)

            except ValueError:
                raise ValueError(
                    "Could not coerce your string into astropy unit format!"
                )

            # get the flux data and find the type
            indata = np.array(data[by].astype(float))
            err_key = by + "_err"
            if err_key in data:
                indata_err = np.array(data[by + "_err"].astype(float))
            else:
                indata_err = np.zeros(len(data))

            # convert to an astropy quantity
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore")
                q = indata * u.Unit(astropy_units)
                q_err = indata_err * u.Unit(
                    astropy_units
                )  # assume error and values have the same unit

            # get and save the effective wavelength
            # because of cleaning we did to the filter dataframe above wave_eff
            # should NEVER be nan!
            if np.any(pd.isna(data["wave_eff"])):
                raise ValueError("Flushing out the effective wavelength array failed!")

            zz = zip(data["wave_eff"], data["wave_units"])
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore")
                wave_eff = u.Quantity([vv * u.Unit(uu) for vv, uu in zz], wave_unit)
                freq_eff = wave_eff.to(freq_unit, equivalencies=u.spectral())

            data["converted_wave"] = wave_eff.value
            data["converted_wave_unit"] = wave_unit
            data["converted_freq"] = freq_eff.value
            data["converted_freq_unit"] = freq_unit

            # convert using synphot
            # stuff has to be done slightly differently for xray than for the others
            if obstype == "xray":
                if telescope is not None:
                    try:
                        area = XRAY_AREAS[telescope.lower()]
                    except KeyError:
                        raise OtterLimitationError(
                            "Did not find an area corresponding to "
                            + "this telescope, please add to util!"
                        )
                else:
                    raise OtterLimitationError(
                        "Can not convert x-ray data without a telescope"
                    )

                # we also need to make this wave_min and wave_max
                # instead of just the effective wavelength like for radio and uvoir
                zz = zip(data["wave_min"], data["wave_max"], data["wave_units"])
                with warnings.catch_warnings():
                    warnings.filterwarnings("ignore")
                    wave_eff = u.Quantity(
                        [np.array([m, M]) * u.Unit(uu) for m, M, uu in zz],
                        u.Unit(wave_unit),
                    )

            else:
                area = None

            # error propagation depends on whether the input and output are
            # magnitudes (log units) or linear fluxes
            in_is_log = isinstance(astropy_units, u.LogUnit)
            out_is_log = isinstance(u.Unit(flux_unit), u.LogUnit)

            if obstype == "xray" or isvegamag:
                # we unfortunately have to loop over the points here because
                # syncphot does not work with a 2D array of min max wavelengths
                # for converting counts to other flux units. It also can't convert
                # vega mags with a wavelength array because it interprets that as the
                # wavelengths corresponding to the SourceSpectrum.from_vega()

                flux, flux_err = [], []
                for wave, xray_point, xray_point_err in zip(wave_eff, q, q_err):
                    with warnings.catch_warnings():
                        warnings.filterwarnings("ignore")
                        f_val = convert_flux(
                            wave,
                            xray_point,
                            u.Unit(flux_unit),
                            vegaspec=_vega_spectrum(),
                            area=area,
                        ).value

                    f_err = _propagate_flux_err(
                        f_val,
                        xray_point.value,
                        xray_point_err.value,
                        in_is_log,
                        out_is_log,
                    )

                    # then we take the average of the minimum and maximum values
                    # computed by syncphot
                    flux.append(np.mean(f_val))
                    flux_err.append(np.mean(f_err))

            else:
                # this will be faster and cover most cases
                with warnings.catch_warnings():
                    warnings.filterwarnings("ignore")
                    flux = convert_flux(wave_eff, q, u.Unit(flux_unit)).value

                flux_err = _propagate_flux_err(
                    flux, q.value, q_err.value, in_is_log, out_is_log
                )

            flux = np.array(flux) * u.Unit(flux_unit)
            flux_err = np.array(flux_err) * u.Unit(flux_unit)

            data["converted_flux"] = flux.value
            data["converted_flux_err"] = flux_err.value
            outdata.append(data)

        if len(outdata) == 0:
            raise FailedQueryError()
        outdata = pd.concat(outdata)

        # copy over the flux units
        outdata["converted_flux_unit"] = flux_unit

        # make sure all the datetimes are in the same format here too!!
        times = [
            Time(d, format=f).to_value(date_unit.lower())
            for d, f in zip(outdata.date, outdata.date_format.str.lower())
        ]
        outdata["converted_date"] = times
        outdata["converted_date_unit"] = date_unit

        # compute the upperlimit value based on a 3 sigma detection
        # this is just for rows where we don't already know if it is an upperlimit
        if isinstance(u.Unit(flux_unit), u.LogUnit):
            # this uses the following formula (which is surprising because it means
            # magnitude upperlimits are independent of the actual measurement!)
            # sigma_m > (1/3) * (ln(10)/2.5)
            def is_upperlimit(row):
                if "upperlimit" in row and pd.isna(row.upperlimit):
                    return row.converted_flux_err > 2.5 / (snr_threshold * np.log(10))
                else:
                    return row.upperlimit
        else:

            def is_upperlimit(row):
                if "upperlimit" in row and pd.isna(row.upperlimit):
                    return row.converted_flux < snr_threshold * row.converted_flux_err
                else:
                    return row.upperlimit

        outdata["upperlimit"] = outdata.apply(is_upperlimit, axis=1)

        # clean up the UV/Optical/IR filter names
        if "uvoir" in outdata.obs_type.unique() and cleanup_uvoir_filternames:
            mask = outdata.obs_type == "uvoir"
            new_filter_names_telescopes = outdata.loc[mask, "filter_name"].apply(
                self._standardize_filter_names
            )

            _temp_tele_col = "_temp_new_telescope_name"
            new_filter_names, telescopes = list(
                zip(*new_filter_names_telescopes.tolist())
            )
            outdata.loc[mask, "filter_name"] = new_filter_names

            if "telescope" in outdata:
                outdata.loc[mask, _temp_tele_col] = telescopes
                outdata.loc[mask, "telescope"] = outdata.loc[mask].apply(
                    lambda row: (
                        row[_temp_tele_col] if pd.isna(row.telescope) else row.telescope
                    ),
                    axis=1,
                )
                outdata.drop(labels=_temp_tele_col, inplace=True, axis=1)
            else:
                outdata.loc[mask, "telescope"] = telescopes

        # perform some more complex deduplication of the dataset
        if deduplicate:
            outdata = deduplicate(outdata)

        # perform MW dust extinction correction
        if correct_for_mw_dust:
            try:
                outdata = self._correct_for_mw_dust(outdata)
            except ModuleNotFoundError:
                logger.warning(
                    "MW Dust correction was requested but can not be"
                    + "performed because dustmaps is not installed. "
                    + "The requested photometry MAY OR MAY NOT be extinction "
                    + "corrected. We suggest checking the photometry or "
                    + "installing dustmaps."
                )

        # get rid of unsubtracted or unclear subtraction data
        if "corr_host" in outdata and drop_no_host_subtract:
            outdata = outdata[outdata.corr_host.fillna(True)]
        elif "corr_host" not in outdata and drop_no_host_subtract:
            logger.warning("Can't drop no host subtract because no corr_host column!")

        if "corr_host" in outdata and drop_unclear_host_subtract:
            outdata = outdata[~pd.isna(outdata.corr_host)]
        elif "corr_host" not in outdata and drop_unclear_host_subtract:
            logger.warning(
                "Can't drop unclear host subtract because no corr_host column"
            )

        # remove photometry tagged as "ignored"
        if "ignore" not in outdata:
            outdata["ignore"] = False
        outdata["ignore"] = outdata.ignore.fillna(False).astype(bool)

        if use_ignore_flag:
            outdata = outdata[~outdata.ignore]

        # throw a warning if the output dataframe has UV/Optical/IR or Radio data
        # where we don't know if the dataset has been host corrected or not
        if ("corr_host" not in outdata) or (
            len(outdata[pd.isna(outdata.corr_host) * (outdata.obs_type != "xray")]) >= 0
        ):
            logger.warning(
                f"{self.default_name} has at least one photometry point where it is "
                + "unclear if a host subtraction was performed. This can be especially "
                + "detrimental for UV data. Please consider filtering out UV/Optical/IR"
                + " or radio rows where the corr_host column is null/None/NaN."
            )

        # rearrange the columns so it's more clear
        firstcols = [
            "converted_flux",
            "converted_flux_err",
            "converted_date",
            "converted_wave",
            "converted_freq",
            "converted_flux_unit",
            "converted_date_unit",
            "converted_wave_unit",
            "converted_freq_unit",
            "reference",
            "human_readable_refs",
            "filter_name",
            "obs_type",
            "upperlimit",
        ]

        if "upperlimit" not in outdata:
            outdata["upperlimit"] = False

        othercols = set(outdata.columns) - set(firstcols)
        cols_in_order = firstcols + list(othercols)

        logger.removeFilter(warn_filt)
        return outdata[cols_in_order]

    def clean_spectra(
        self,
        wave_unit: u.Unit = "Angstrom",
        date_unit: str = "MJD",
        rest_frame: bool = False,
        regime: str = None,
        use_ignore_flag: bool = True,
    ) -> pd.DataFrame:
        """
        Ensure the spectra associated with this transient are all in the same
        wavelength units, and annotate each one with its phase.

        This deliberately returns ONE ROW PER SPECTRUM rather than one row per
        datapoint, which is how `clean_photometry` works. A spectrum is a
        thousand-ish point array that only means anything as a unit, and
        exploding it would both lose that grouping and produce enormous tables
        (ASASSN-14li alone has 69 spectra of ~1152 points). The `wavelength`,
        `flux` and `fluxerr` columns therefore each hold a numpy array.

        Flux is deliberately NOT converted. Spectra arrive in f_lambda, f_nu,
        counts, or normalized-to-continuum, and converting between them needs
        information (the calibration, the normalization) that is not stored.
        `flux_units` is passed through verbatim so a caller can decide.

        Args:
            wave_unit (astropy.unit.Unit): The unit to convert all wavelength
                                           arrays to. Must have a base unit of
                                           length. Default is Angstrom.
            date_unit (str): Valid astropy time format for the output dates,
                             for example "mjd", "jd", or "iso". See the astropy
                             Time docs for the full list of formats.
            rest_frame (bool): If True, divide wavelengths by (1+z) to put them
                               in the rest frame. Requires a known redshift;
                               spectra are skipped with a warning if there isn't
                               one. Default is False, i.e. return the
                               wavelengths as observed.
            regime (str): If given, only return spectra whose
                          `wavelength_regime` matches ("uv", "opt", or "ir").
            use_ignore_flag (bool): If True (the default) drop spectra tagged
                                    with "ignore=true" in the database.

        Returns:
            A pandas DataFrame with one row per spectrum, including a `phase`
            column in days relative to the discovery date. `phase` is NaN when
            the discovery date or the spectrum date is unknown.

        Raises:
            FailedQueryError: If this transient has no spectra at all, or none
                              left after filtering.
        """
        if "spectra" not in self or len(self["spectra"]) == 0:
            raise FailedQueryError("No spectra for this object!")

        wave_unit = u.Unit(wave_unit)
        if not wave_unit.is_equivalent(u.Angstrom):
            raise IOError(f"{wave_unit} is not a wavelength unit!")

        # get_redshift raises KeyError when there is no distance key at all,
        # unlike get_discovery_date which returns None. Plenty of transients
        # have no redshift, and we only need it for the rest frame, so treat a
        # missing one as simply unknown.
        try:
            redshift = self.get_redshift()
        except KeyError:
            redshift = None

        if rest_frame and redshift is None:
            logger.warning(
                f"{self.default_name} has no redshift, so its spectra can not be"
                + " moved to the rest frame. Returning observed wavelengths."
            )

        # The discovery date is the zero point for the phase. It may legitimately
        # be missing, in which case every phase is NaN rather than an error.
        # get_discovery_date builds its Time outside its own try/except, so a
        # malformed stored date raises rather than returning None.
        try:
            discovery = self.get_discovery_date()
        except (KeyError, ValueError) as exc:
            logger.warning(
                f"Could not read the discovery date for {self.default_name}"
                + f" because {exc}, so spectrum phases will be NaN."
            )
            discovery = None

        if discovery is None:
            logger.warning(
                f"{self.default_name} has no discovery date, so spectrum phases"
                + " can not be computed."
            )

        rows = []
        for spectrum in self["spectra"]:
            if use_ignore_flag and spectrum.get("ignore"):
                continue

            if regime is not None and spectrum.get("wavelength_regime") != regime:
                continue

            row = {
                key: value
                for key, value in spectrum.items()
                if key not in {"wavelength", "flux", "fluxerr"}
            }

            # convert the wavelength array into the requested unit
            raw_unit = u.Unit(spectrum["wavelength_units"])
            wave = (np.asarray(spectrum["wavelength"], dtype=float) * raw_unit).to(
                wave_unit, equivalencies=u.spectral()
            )

            in_rest_frame = bool(rest_frame and redshift is not None)
            if in_rest_frame:
                wave = wave / (1.0 + redshift)

            row["wavelength"] = wave.value
            row["flux"] = np.asarray(spectrum["flux"], dtype=float)
            row["fluxerr"] = (
                np.asarray(spectrum["fluxerr"], dtype=float)
                if spectrum.get("fluxerr") is not None
                else None
            )

            row["converted_wave_unit"] = str(wave_unit)
            row["rest_frame"] = in_rest_frame
            row["min_wave"] = float(np.min(wave.value))
            row["max_wave"] = float(np.max(wave.value))
            row["npoints"] = len(wave.value)

            # the observation date, plus the phase relative to discovery
            date, phase = self._spectrum_date_and_phase(
                spectrum, discovery, date_unit, redshift, in_rest_frame
            )
            row["converted_date"] = date
            row["converted_date_unit"] = date_unit
            row["phase"] = phase

            row["human_readable_refs"] = self._human_readable_refs(
                spectrum.get("reference")
            )

            rows.append(row)

        if len(rows) == 0:
            raise FailedQueryError(
                "No spectra left for this object after filtering!"
                + " Try regime=None or use_ignore_flag=False."
            )

        out = pd.DataFrame(rows)
        out["name"] = [self.default_name] * len(out)

        firstcols = [
            "name",
            "converted_date",
            "phase",
            "wavelength",
            "flux",
            "fluxerr",
            "converted_wave_unit",
            "flux_units",
            "rest_frame",
            "min_wave",
            "max_wave",
            "npoints",
            "telescope",
            "instrument",
            "reference",
            "human_readable_refs",
        ]

        present = [col for col in firstcols if col in out.columns]
        othercols = [col for col in out.columns if col not in present]

        return out[present + othercols]

    def _spectrum_date_and_phase(
        self, spectrum, discovery, date_unit, redshift, in_rest_frame
    ):
        """
        Convert one spectrum's date into `date_unit` and work out its phase in
        days relative to `discovery`.

        The phase is time-dilated by (1+z) only when the wavelengths were also
        moved to the rest frame, so that a row is internally consistent: it
        makes no sense to report a rest frame phase next to observed
        wavelengths.

        Returns a tuple of (converted_date, phase), either of which may be NaN.
        """
        raw_date = spectrum.get("date")

        if raw_date is None or str(raw_date).strip() == "":
            return np.nan, np.nan

        fmt = spectrum.get("date_format", "mjd")

        try:
            obs_time = Time(str(raw_date).strip(), format=fmt)
        except Exception as exc:
            logger.warning(
                f"Could not parse the spectrum date {raw_date!r}"
                + f" with format {fmt!r} because {exc}"
            )
            return np.nan, np.nan

        # matches how clean_photometry converts dates, so the two agree
        try:
            converted_date = obs_time.to_value(date_unit.lower())
        except (AttributeError, ValueError) as exc:
            raise IOError(f"{date_unit} is not a valid astropy time format!") from exc

        if discovery is None:
            return converted_date, np.nan

        phase = (obs_time.mjd - discovery.mjd) * u.day

        if in_rest_frame:
            phase = phase / (1.0 + redshift)

        return converted_date, phase.to_value(u.day)

    def _human_readable_refs(self, reference):
        """
        Map an ADS bibcode (or list of them) onto the human readable source
        names in `reference_alias`, falling back to the bibcode itself.
        """
        if reference is None:
            return None

        refs = reference if isinstance(reference, (list, np.ndarray)) else [reference]

        try:
            return "<br>".join([self.srcmap[bibcode] for bibcode in refs])
        except KeyError:
            return "<br>".join([str(ref) for ref in refs])

    def get_ebv(self):
        """
        Get the E(B-V) for this transient from SFD.

        Returns:
            The SFD E(B-V) for the MW along this line of sight to the transient.
        """
        try:
            from dustmaps.sfd import SFDQuery
        except ModuleNotFoundError as exc:
            raise ModuleNotFoundError(
                "Please install dustmaps to use this method!"
            ) from exc

        skycoord = self.get_skycoord()
        sfd = SFDQuery()
        return sfd(skycoord)

    def _correct_for_mw_dust(
        self, outdata: pd.DataFrame, dust_model=None, rv: float = 3.1
    ) -> pd.DataFrame:
        if dust_model is None:
            from dust_extinction.parameter_averages import G23

            dust_model = G23

        extmod = dust_model(Rv=rv)
        ebv = self.get_ebv()
        wave_unit = u.Unit(outdata.converted_wave_unit.values[0])
        waves = outdata.converted_wave.values * wave_unit
        is_log_flux_unit = isinstance(
            u.Unit(outdata.converted_flux_unit.values[0]), u.LogUnit
        )

        # compute the wavelength range where the dust model is valid
        minwav = 1 / max(dust_model.x_range) * u.um
        maxwav = 1 / min(dust_model.x_range) * u.um
        where_wav = np.where((waves > minwav) * (waves < maxwav))[0]
        df_idx = outdata.iloc[where_wav].index

        # assign a "subset" variable to only the part of the dataframe where
        # the dust model is valid
        subset = outdata.loc[df_idx]

        # first we need to redden any previously corrected photometry values
        # to make sure things are done consistently
        if (
            "val_av" in subset
            and "corr_av" in subset
            and np.all(~pd.isna(subset.val_av))
        ):
            # if the val_av column is provided and the data is corrected, we should
            # redden it before proceeding
            for val_av, grp in subset[subset.corr_av == True].groupby("val_av"):
                outdata = self._redden(
                    extmod, grp, outdata, wave_unit, is_log_flux_unit, av=val_av
                )

        elif "corr_av" in subset:
            # if the Av value is not provided but the data *is already extinction
            # corrected* then we can assume the ebv that we will later apply
            outdata = self._redden(
                extmod,
                subset[subset.corr_av == True],
                outdata,
                wave_unit,
                is_log_flux_unit,
                ebv=ebv,
            )

        # recompute the subset variable in case we have made changes to the outdata
        # dataframe flux column in the if/elif block above
        subset = outdata.loc[df_idx]

        # then we need to de-redden all of the data (in the correct wavelength range,
        # which is why we pass in the "subset" dataframe here)
        outdata = self._deredden(
            extmod, subset, outdata, wave_unit, is_log_flux_unit, ebv=ebv
        )

        return outdata

    @classmethod
    def _compute_mw_dust_corr(cls, extmod, inwav, ebv=None, av=None):
        if ebv:
            return extmod.extinguish(inwav, Ebv=ebv)
        elif av:
            return extmod.extinguish(inwav, Av=av)
        else:
            raise ValueError("Must pass either ebv or av value!")

    @classmethod
    def _redden(
        cls,
        extmod,
        indf: u.Quantity,
        outdata: pd.DataFrame,
        wave_unit: u.Unit,
        is_log_flux_unit: bool,
        **kwargs,
    ):
        corr = cls._compute_mw_dust_corr(
            extmod,
            indf.converted_wave.values * wave_unit,
            **kwargs,  # this should be either ebv or av
        )
        if is_log_flux_unit:
            outdata.loc[indf.index, "converted_flux"] = (
                indf.converted_flux - 2.5 * np.log10(corr)
            )
        else:
            outdata.loc[indf.index, "converted_flux"] = indf.converted_flux * corr

        outdata.loc[indf.index, "corr_av"] = False

        return outdata

    @classmethod
    def _deredden(
        cls,
        extmod,
        indf: pd.DataFrame,
        outdata: pd.DataFrame,
        wave_unit: u.Unit,
        is_log_flux_unit: bool,
        **kwargs,
    ):
        corr = cls._compute_mw_dust_corr(
            extmod,
            indf.converted_wave.values * wave_unit,
            **kwargs,  # this should be either ebv or av
        )
        if is_log_flux_unit:
            outdata.loc[indf.index, "converted_flux"] = (
                indf.converted_flux + 2.5 * np.log10(corr)
            )
        else:
            outdata.loc[indf.index, "converted_flux"] = indf.converted_flux / corr

        outdata.loc[indf.index, "corr_av"] = True

        return outdata

    @classmethod
    def _standardize_filter_names(
        cls, filt: str, delimiters: list[str] = [".", "-", " "]
    ) -> list[str]:
        """
        This (private) method is used to clean up the filter names. As an example,
        we want "r.ztf" = "r.ZTF" = "ztf.r" = "r" but NOT EQUAL to "R" (since capital
        filter names mean something different!). But here's another fun one,
        we want "UVM2.uvot" = "uvm2.uvot" = "uvm2.UVOT" = "UVM2". That one is tricky
        since the sdss and johnson-counsins filters *are* different capitalizations
        but these aren't.
        """
        uppercase_filters = {
            "uvw1",
            "uvw2",
            "uvm2",
            "w1",
            "w2",
            "w3",
            "w4",
        }  # these lowercase filters should be converted to upper case

        _telescope_names = {
            "ztf",
            "ps",
        }  # these are some telescope names that may be in the filter names

        newfilt = filt
        tele = None
        for delim in delimiters:
            newfilt_test = newfilt.split(delim)
            if len(newfilt_test) != 2:
                continue  # this delimiter was not found, so we don't do anything

            newfilt_option1, newfilt_option2 = newfilt_test
            if newfilt_option1.lower() in _telescope_names:
                newfilt = newfilt_option2
                tele = newfilt_option1
            else:
                newfilt = newfilt_option1
                if newfilt_option2 in _telescope_names:
                    tele = newfilt_option2

        # some additional cleaning
        newfilt = newfilt.strip()
        if newfilt in uppercase_filters:
            newfilt = newfilt.upper()

        return newfilt, tele

    @classmethod
    def deduplicate_photometry(cls, phot: pd.DataFrame, date_tol: int | float = 1):
        """
        This deduplicates a pandas dataframe of photometry that could potentially
        have rows/datasets that are the result of different reductions of the same
        data. This is especially relevant for X-ray and UV observations where different
        reductions can produce different flux values from the same observation.

        The algorithm used here first finds duplicates by normalizing the telescope
        names, then  grouping the dataframe by transient name, norm telescope name,
        filter_key, and the obs_type. It then assumes that data from the same
        reference will not produce duplicated data. Finally, it finds the overlapping
        regions within date +/- date_tol (or between date_min and date_max for binned
        data), and uses any data within that region as duplicated. From there, it
        first tries to choose the reduction that is host subtracted (if only one is
        host subtracted), then if neither or more than one of the datasets are host
        subtracted then it just takes the most recent reduction.

        Args:
            phot (pd.DataFrame): A pandas dataframe of the photometry with keys defined
                                 by the OTTER schema
            date_tol (int|float): The default tolerance (or "uncertainty") to use on the
                                  dates in the "date" column of phot. In days. Defaults
                                  to 1 day.
        """
        # we need to reset the index to keep track of things appropriately
        phot = phot.reset_index(drop=True)

        if "telescope" not in phot:
            phot["telescope"] = np.nan

        # we first have to standardize some columns given some basic assumptions
        phot["_ref_str"] = phot.reference.astype(str)

        # normalize the telescope name so we can group by it
        phot["_norm_tele_name"] = phot.telescope.apply(cls._normalize_tele_name)

        # now find the duplicated data
        dups = []
        phot["_standard_filter_name"] = phot.filter_key
        if "uvoir" in phot.obs_type.unique():
            mask = phot.obs_type == "uvoir"
            _standard_filter_names = phot.loc[mask, "filter_key"].apply(
                cls._standardize_filter_names
            )
            phot.loc[mask, "_standard_filter_name"] = list(
                zip(*_standard_filter_names)
            )[0]

        phot_grpby = phot.groupby(
            ["_norm_tele_name", "_standard_filter_name", "obs_type"], dropna=False
        )
        for (tele, filter_key, obs_type), grp in phot_grpby:
            # by definition, there can only be dups if the name, telescope, and filter
            # are the same

            # if there is only one reference in this group of data, there's no way
            # there are duplicate reductions of the same dataset
            if len(grp._ref_str.unique()) <= 1:
                continue

            # the next trick is that the dates don't need to be the same, but need to
            # fall inside the same range
            grp["_mean_dates"] = grp.apply(cls._convert_dates, axis=1)

            if "date_min" in grp:
                grp.date_min = grp.date_min.replace("null", np.nan)
                grp.date_max = grp.date_max.replace("null", np.nan)

            if "date_min" in grp and not np.all(pd.isna(grp.date_min)):
                # then do the conversion
                grp["min_dates"] = grp.apply(
                    lambda row: cls._convert_dates(row, date_key="date_min"), axis=1
                ).astype(float)
                grp["max_dates"] = grp.apply(
                    lambda row: cls._convert_dates(row, date_key="date_max"), axis=1
                ).astype(float)

                # in case any of the min_date and max_date in the grp are nan
                grp.fillna(
                    {
                        "min_dates": grp._mean_dates - date_tol,
                        "max_dates": grp._mean_dates + date_tol,
                    },
                    inplace=True,
                )

            elif "date_err" in grp and not np.any(pd.isna(grp.date_err)):
                grp["min_dates"] = (grp._mean_dates - grp.date_err).astype(float)
                grp["max_dates"] = (grp._mean_dates + grp.date_err).astype(float)
            else:
                # then assume some uncertainty on the date
                grp["min_dates"] = (grp._mean_dates - date_tol).astype(float)
                grp["max_dates"] = (grp._mean_dates + date_tol).astype(float)

            ref_ranges = [
                (subgrp.min_dates.min(), subgrp.max_dates.max())
                for _, subgrp in grp.groupby("_ref_str")
            ]

            overlaps = cls._find_overlapping_regions(ref_ranges)

            if len(overlaps) == 0:
                continue  # then there are no dups

            for min_overlap, max_overlap in overlaps:
                dup_data = grp[
                    (grp.min_dates >= min_overlap) * (grp.max_dates <= max_overlap)
                ]

                if len(dup_data) == 0:
                    continue  # no data falls in this range!

                dups.append(dup_data)

        # now that we've found the duplicated datasets, we can iterate through them
        # and choose the "default"
        phot_res = deepcopy(phot)
        undupd = []
        for dup in dups:
            try:
                phot_res = phot_res.drop(dup.index)  # we'll append back in the non dup
            except KeyError:
                continue  # we already deleted these ones

            # first, check if only one of the dup reductions host subtracted
            if "corr_host" in dup:
                dup_host_corr = dup[dup.corr_host.astype(bool)]
                host_corr_refs = dup_host_corr._ref_str.unique()
                if len(host_corr_refs) == 1:
                    # then one of the reductions is host corrected and the other isn't!
                    undupd.append(dup[dup._ref_str == host_corr_refs[0]])
                    continue

            bibcodes_sorted_by_year = sorted(dup._ref_str.unique(), key=cls._find_year)
            dataset_to_use = dup[dup._ref_str == bibcodes_sorted_by_year[0]]
            undupd.append(dataset_to_use)

        # then return the full photometry dataset but with the dups removed!
        return pd.concat([phot_res] + undupd).reset_index()

    @staticmethod
    def _normalize_tele_name(tele_name):
        if pd.isna(tele_name):
            return tele_name

        common_delims = ["-", "/", " ", "."]
        for delim in common_delims:
            tele_name = tele_name.replace(delim, ":*:")

        # this assumes that the telescope name will almost always be first,
        # before other delimiters
        return tele_name.split(":*:")[0].lower()

    @staticmethod
    def _convert_dates(row, date_key="date"):
        """Make sure the dates are in MJD"""
        if pd.isna(row[date_key]):
            return row[date_key]

        return Time(row[date_key], format=row.date_format.lower()).mjd

    @staticmethod
    def _find_overlapping_regions(intervals):
        """Find the overlaps in a list of tuples of mins and maxs. This is relatively
        inefficient but the len(intervals) should be < 10 so it should be fine"""
        overlap_ranges = []
        for ii, (start_ii, end_ii) in enumerate(intervals):
            for jj, (start_jj, end_jj) in enumerate(intervals):
                if ii <= jj:
                    continue

                if start_ii > start_jj:
                    start = start_ii
                else:
                    start = start_jj

                if end_ii > end_jj:
                    end = end_jj
                else:
                    end = end_ii

                if start < end:
                    # then there is an overlap!
                    overlap_ranges.append((start, end))

        return overlap_ranges

    @staticmethod
    def _find_year(s):
        match = re.search(r"\d{4}", s)
        return int(match.group()) if match else float("inf")

    def _merge_names(t1, t2, out):  # noqa: N805
        """
        Private method to merge the name data in t1 and t2 and put it in out
        """
        key = "name"
        out[key] = {}

        # first deal with the default_name key
        # we are gonna need to use some regex magic to choose a preferred default_name
        if t1[key]["default_name"] == t2[key]["default_name"]:
            out[key]["default_name"] = t1[key]["default_name"]
        else:
            # we need to decide which default_name is better
            # it should be the one that matches the TNS style
            # let's use regex
            n1 = t1[key]["default_name"]
            n2 = t2[key]["default_name"]

            # write some discriminating regex expressions
            # exp1: starts with a number, this is preferred because it is TNS style
            exp1 = "^[0-9]"
            # exp2: starts with any character, also preferred because it is TNS style
            exp2 = ".$"
            # exp3: checks if first four characters are a number, like a year :),
            # this is pretty strict though
            exp3 = "^[0-9]{3}"
            # exp4: # checks if it starts with AT like TNS names
            exp4 = "^AT"

            # combine all the regex expressions, this makes it easier to add more later
            exps = [exp1, exp2, exp3, exp4]

            # score each default_name based on this
            score1 = 0
            score2 = 0
            for e in exps:
                re1 = re.findall(e, n1)
                re2 = re.findall(e, n2)
                if re1:
                    score1 += 1
                if re2:
                    score2 += 1

            # assign a default_name based on the score
            if score1 > score2:
                out[key]["default_name"] = t1[key]["default_name"]
            elif score2 > score1:
                out[key]["default_name"] = t2[key]["default_name"]
            else:
                logger.warning(
                    "Names have the same score! Just using the existing default_name"
                )
                out[key]["default_name"] = t1[key]["default_name"]

        # now deal with aliases
        # create a reference mapping for each
        t1map = {}
        for val in t1[key]["alias"]:
            ref = val["reference"]
            if isinstance(ref, str):
                t1map[val["value"]] = [ref] if isinstance(ref, str) else list(ref)
            else:
                t1map[val["value"]] = [ref] if isinstance(ref, str) else list(ref)

        t2map = {}
        for val in t2[key]["alias"]:
            ref = val["reference"]
            if isinstance(ref, str):
                t2map[val["value"]] = [ref] if isinstance(ref, str) else list(ref)
            else:
                t2map[val["value"]] = [ref] if isinstance(ref, str) else list(ref)

        # figure out which ones we need to be careful with references in
        inboth = list(
            t1map.keys() & t2map.keys()
        )  # in both so we'll have to merge the reference key
        int1 = list(t1map.keys() - t2map.keys())  # only in t1
        int2 = list(t2map.keys() - t1map.keys())  # only in t2

        # add ones that are not in both first, these are easy
        line1 = [{"value": k, "reference": t1map[k]} for k in int1]
        line2 = [{"value": k, "reference": t2map[k]} for k in int2]
        bothlines = [{"value": k, "reference": t1map[k] + t2map[k]} for k in inboth]

        # carry over any provenance on the aliases
        t1prov = {v["value"]: v.get("provenance") for v in t1[key]["alias"]}
        t2prov = {v["value"]: v.get("provenance") for v in t2[key]["alias"]}
        for line in line1 + line2 + bothlines:
            prov = _merge_provenance(
                t1prov.get(line["value"]), t2prov.get(line["value"])
            )
            if prov is not None:
                line["provenance"] = prov

        out[key]["alias"] = line2 + line1 + bothlines

    def _merge_filter_alias(t1, t2, out):  # noqa: N805
        """
        Combine the filter alias lists across the transient objects
        """

        key = "filter_alias"

        out[key] = deepcopy(t1[key])
        keys1 = {filt["filter_key"] for filt in t1[key]}
        for filt in t2[key]:
            if filt["filter_key"] not in keys1:
                out[key].append(filt)

    def _merge_schema_version(t1, t2, out):  # noqa: N805
        """
        Just keep whichever schema version is greater
        """
        key = "schema_version/value"
        if "comment" not in t1["schema_version"]:
            t1["schema_version/comment"] = ""

        if "comment" not in t2["schema_version"]:
            t2["schema_version/comment"] = ""

        if key in t1 and key in t2 and int(t1[key]) > int(t2[key]):
            out["schema_version"] = deepcopy(t1["schema_version"])
        else:
            out["schema_version"] = deepcopy(t2["schema_version"])

        out["schema_version"]["comment"] = (
            t1["schema_version/comment"] + ";" + t2["schema_version/comment"]
        )

    def _merge_photometry(t1, t2, out):  # noqa: N805
        """
        Combine photometry sources

        A dataset in t2 is merged row-by-row into the dataset in t1 that has the
        same reference, obs_type, and telescope. Rows that are already present are
        not duplicated. Datasets without a match are appended.
        """

        key = "photometry"

        out[key] = deepcopy(t1[key])
        keys = [_phot_dataset_key(ds) for ds in out[key]]

        for val in t2[key]:
            k = _phot_dataset_key(val)
            if k not in keys:
                out[key].append(deepcopy(val))
                keys.append(k)
            else:
                i1 = keys.index(k)
                out[key][i1] = _merge_phot_datasets(out[key][i1], val)

    def _merge_spectra(t1, t2, out):  # noqa: N805
        """
        Combine spectra from two transients.

        Spectra are deliberately NOT merged through `_merge_arbitrary`. That
        method stringifies every cell and uses it as a pandas groupby key, which
        would be both extremely slow and meaningless for the long wavelength and
        flux arrays a spectrum carries.

        Instead we treat each spectrum as an indivisible record and deduplicate
        on identity: a spectrum is "the same" if it shares a reference, a date,
        and a wavelength range with one we already have. Matching spectra have
        their references unioned; everything else is appended.
        """

        key = "spectra"

        def _identity(spec):
            # the wavelength range is rounded so that float noise in a
            # re-reduced file doesn't make an identical spectrum look new
            wave = spec.get("wavelength") or []
            wave_range = (
                (round(min(wave), 4), round(max(wave), 4)) if len(wave) > 0 else ()
            )
            return (
                str(spec.get("date")),
                str(spec.get("telescope")),
                str(spec.get("instrument")),
                len(wave),
                wave_range,
            )

        out[key] = deepcopy(t1[key])

        existing = {}
        for i, spec in enumerate(out[key]):
            existing.setdefault(_identity(spec), i)

        for spec in deepcopy(t2[key]):
            idx = existing.get(_identity(spec))

            if idx is None:
                # we've never seen this spectrum, so just add it
                existing[_identity(spec)] = len(out[key])
                out[key].append(spec)
                continue

            # this is the same spectrum from another source, so union the
            # references and keep the copy we already had
            refs = out[key][idx].get("reference")
            refs = list(refs) if isinstance(refs, (list, np.ndarray)) else [refs]

            newrefs = spec.get("reference")
            newrefs = (
                list(newrefs) if isinstance(newrefs, (list, np.ndarray)) else [newrefs]
            )

            for ref in newrefs:
                if ref not in refs:
                    refs.append(ref)

            out[key][idx]["reference"] = refs

    def _merge_class(t1, t2, out):  # noqa: N805
        """
        Combine the classification attribute
        """
        key = "classification"
        subkey = "value"
        out[key] = deepcopy(t1[key])
        classes = np.array([item["object_class"] for item in out[key][subkey]])

        for item in t2[key][subkey]:
            if item["object_class"] in classes:
                i = np.where(item["object_class"] == classes)[0][0]
                if int(item["confidence"]) > int(out[key][subkey][i]["confidence"]):
                    out[key][subkey][i]["confidence"] = item[
                        "confidence"
                    ]  # we are now more confident

                if not isinstance(out[key][subkey][i]["reference"], list):
                    out[key][subkey][i]["reference"] = [
                        out[key][subkey][i]["reference"]
                    ]

                if not isinstance(item["reference"], list):
                    item["reference"] = [item["reference"]]

                newdata = list(
                    np.unique(out[key][subkey][i]["reference"] + item["reference"])
                )
                out[key][subkey][i]["reference"] = newdata

                prov = _merge_provenance(
                    out[key][subkey][i].get("provenance"), item.get("provenance")
                )
                if prov is not None:
                    out[key][subkey][i]["provenance"] = prov

            else:
                out[key][subkey].append(item)

        # now that we have all of them we need to figure out which one is the default
        maxconf = max(out[key][subkey], key=lambda d: d["confidence"])
        for item in out[key][subkey]:
            if item == maxconf:
                item["default"] = True
            else:
                item["default"] = False

        # then rederive the classification flags
        out = Transient._derive_classification_flags(out)

    @classmethod
    def _derive_classification_flags(cls, out):
        """
        Derive the classification flags based on the confidence flags. This will find
        - spec_classed
        - unambiguous

        See the paper for a detailed description of how this algorithm makes its
        choices
        """

        if "classification" not in out or "value" not in out["classification"]:
            # this means that the transient doesn't have any classifications
            # just return itself without any changes
            return out

        # get the confidences of all of the classifications of this transient
        confs = np.array(
            [item["confidence"] for item in out["classification"]["value"]]
        ).astype(float)

        all_class_roots = np.array(
            [
                _fuzzy_class_root(item["object_class"])
                for item in out["classification"]["value"]
            ]
        )

        if np.any(confs >= 3):
            unambiguous = len(np.unique(all_class_roots)) == 1
            if np.any(confs == 3) or np.any(confs == 3.3):
                # this is a "gold spectrum"
                spec_classed = 3
            elif np.any(confs == 3.2):
                # this is a silver spectrum
                spec_classed = 2
            elif np.any(confs == 3.1):
                # this is a bronze spectrum
                spec_classed = 1
            else:
                raise ValueError("Not prepared for this confidence flag!")

        elif np.any(confs == 2):
            # these always have spec_classed = True, by definition
            # They also have unambiguous = False by definition because they don't
            # have a peer reviewed citation for their classification
            spec_classed = 1
            unambiguous = False

        elif np.any(confs == 1):
            spec_classed = 0  # by definition
            unambiguous = len(np.unique(all_class_roots)) == 1

        else:
            spec_classed = 0
            unambiguous = False

        # finally, set these keys in the classification dict
        out["classification"]["spec_classed"] = spec_classed
        out["classification"]["unambiguous"] = unambiguous

        return out

    @staticmethod
    def _merge_arbitrary(key, t1, t2, out, merge_subkeys=None, groupby_key=None):
        """
        Merge two arbitrary datasets inside the json file using pandas

        The datasets in t1 and t2 in "key" must be able to be forced into
        a NxM pandas dataframe!
        """

        if key == "name":
            t1._merge_names(t2, out)
        elif key == "filter_alias":
            t1._merge_filter_alias(t2, out)
        elif key == "schema_version":
            t1._merge_schema_version(t2, out)
        elif key == "photometry":
            t1._merge_photometry(t2, out)
        elif key == "spectra":
            t1._merge_spectra(t2, out)
        elif key == "classification":
            t1._merge_class(t2, out)
        else:
            # this is where we can standardize some of the merging
            df1 = pd.DataFrame(t1[key])
            df2 = pd.DataFrame(t2[key])

            merged_with_dups = pd.concat([df1, df2]).reset_index(drop=True)

            # have to get the indexes to drop using a string rep of the df
            # this is cause we have lists in some cells
            # We also need to deal with merging the lists of references across rows
            # that we deem to be duplicates. This solution to do this quickly is from
            # https://stackoverflow.com/questions/36271413/ \
            # pandas-merge-nearly-duplicate-rows-based-on-column-value
            # provenance is combined across duplicates, not used to find them
            prov = None
            if "provenance" in merged_with_dups:
                prov = merged_with_dups.pop("provenance").tolist()

            if merge_subkeys is None:
                merge_subkeys = merged_with_dups.columns.tolist()
                merge_subkeys.remove("reference")
            else:
                merge_subkeys = [k for k in merge_subkeys if k in merged_with_dups]

            merged_with_dups["_row"] = range(len(merged_with_dups))
            grouped = merged_with_dups.astype(str).groupby(merge_subkeys, dropna=False)
            merged = grouped["reference"].apply(lambda x: x.sum()).reset_index()

            if prov is not None:
                rows = grouped["_row"].apply(list).tolist()
                merged["provenance"] = [
                    _merge_provenance_many([prov[int(i)] for i in r]) for r in rows
                ]

            # then we have to turn the merged reference strings into a string list
            merged["reference"] = merged.reference.str.replace("][", ",")

            # then eval the string of a list to get back an actual list of sources
            merged["reference"] = merged.reference.apply(
                lambda v: np.unique(eval(v)).tolist()
            )

            # decide on default values
            if groupby_key is None:
                iterate_through = [(0, merged)]
            else:
                iterate_through = merged.groupby(groupby_key)

            # we will make whichever value has more references the default
            outdict = []
            for data_type, df in iterate_through:
                lengths = df.reference.map(len)
                max_idx_arr = np.argmax(lengths)

                if isinstance(max_idx_arr, np.int64):
                    max_idx = max_idx_arr
                elif len(max_idx_arr) == 0:
                    raise ValueError("Something went wrong with deciding the default")
                else:
                    max_idx = max_idx_arr[0]  # arbitrarily choose the first

                defaults = np.full(len(df), False, dtype=bool)
                defaults[max_idx] = True

                df["default"] = defaults
                outdict.append(df)
            outdict = pd.concat(outdict)

            # from https://stackoverflow.com/questions/52504972/ \
            # converting-a-pandas-df-to-json-without-nan
            outdict = outdict.replace("nan", np.nan)
            outdict_cleaned = [{**x[i]} for i, x in outdict.stack().groupby(level=0)]

            out[key] = outdict_cleaned


def _as_tuple(v):
    """
    Normalize a scalar-or-list dataset value into a sorted tuple of unique values
    """
    if v is None:
        return ()
    if not isinstance(v, (list, tuple, np.ndarray)):
        v = [v]
    return tuple(sorted({str(x) for x in v if x is not None}))


def _phot_dataset_key(ds):
    """
    The key used to decide if two photometry datasets describe the same data
    """
    return (
        _as_tuple(ds.get("reference")),
        _as_tuple(ds.get("obs_type")),
        _as_tuple(ds.get("telescope")),
    )


def _is_row_field(v, n):
    if isinstance(v, (list, np.ndarray)):
        return len(v) == n
    if isinstance(v, dict):
        return len(v) > 0 and all(
            isinstance(x, (list, np.ndarray)) and len(x) == n for x in v.values()
        )
    return False


def _merge_phot_datasets(ds1, ds2):
    """
    Merge two photometry datasets row-by-row, keeping rows in ds1 order and then
    appending rows from ds2 that are not already in ds1.

    Dataset-level fields (e.g. a scalar raw_units) that agree stay scalar; ones
    that disagree are expanded into per-row lists. "provenance" is combined
    as the union of both datasets' provenance entries.
    """

    n1, n2 = len(ds1["raw"]), len(ds2["raw"])
    special = {"reference", "provenance"}
    allkeys = [k for k in dict.fromkeys(list(ds1) + list(ds2)) if k not in special]

    scalar, perrow = {}, []
    for k in allkeys:
        v1, v2 = ds1.get(k), ds2.get(k)
        if not _is_row_field(v1, n1) and not _is_row_field(v2, n2) and v1 == v2:
            scalar[k] = deepcopy(v1)
        else:
            perrow.append(k)

    def _rows(ds, n):
        rows = []
        for i in range(n):
            row = {}
            for k in perrow:
                v = ds.get(k)
                if isinstance(v, dict) and _is_row_field(v, n):
                    row[k] = {sk: sv[i] for sk, sv in v.items()}
                elif _is_row_field(v, n):
                    row[k] = v[i]
                else:
                    row[k] = deepcopy(v)
            rows.append(row)
        return rows

    def _hash(row):
        return json.dumps(row, sort_keys=True, default=str)

    rows = _rows(ds1, n1)
    seen = {_hash(r) for r in rows}
    for r in _rows(ds2, n2):
        h = _hash(r)
        if h not in seen:
            rows.append(r)
            seen.add(h)

    merged = {"reference": deepcopy(ds1["reference"])}
    for k in allkeys:
        if k in scalar:
            if scalar[k] is not None or k in ds1:
                merged[k] = scalar[k]
            continue
        vals = [r[k] for r in rows]
        if any(isinstance(v, dict) for v in vals):
            subkeys = dict.fromkeys(sk for v in vals if v for sk in v)
            merged[k] = {sk: [(v or {}).get(sk) for v in vals] for sk in subkeys}
        else:
            merged[k] = vals

    prov = _merge_provenance(ds1.get("provenance"), ds2.get("provenance"))
    if prov is not None:
        merged["provenance"] = prov

    return merged


def _merge_provenance_many(provs):
    """
    Union a list of provenance lists (entries may be missing/NaN); NaN if all empty
    """
    out = None
    for p in provs:
        if isinstance(p, list):
            out = _merge_provenance(out, p)
    return out if out is not None else np.nan


def _merge_provenance(p1, p2):
    """
    Union two provenance lists, dropping exact duplicates and keeping order
    """

    if p1 is None and p2 is None:
        return None
    out, seen = [], set()
    for entry in (p1 or []) + (p2 or []):
        h = json.dumps(entry, sort_keys=True, default=str)
        if h not in seen:
            out.append(deepcopy(entry))
            seen.add(h)
    return out


def _fuzzy_class_root(s):
    """
    Extract the fuzzy classification root name from the string s
    """
    s = s.upper()
    # first split the class s using regex
    for root in _KNOWN_CLASS_ROOTS:
        if s.startswith(root):
            remaining = s[len(root) :]
            if remaining and root == "SN":
                # we want to be able to distinguish between SN Ia and SN II
                # we will use SN Ia to indicate thoes and SN to indicate CCSN
                if "IA" in remaining or "1A" in remaining:
                    return "SN Ia"
            return root
    return s
