"""
This is the primary class for user interaction with the catalog
"""

from __future__ import annotations
from ast import literal_eval
from typing import Optional
import os
import json
import glob
from copy import deepcopy
import logging

from pyArango.connection import Connection
from pyArango.database import Database
from pyArango.document import Document

import pandas as pd
import numpy as np

from astropy.coordinates import SkyCoord, search_around_sky
from astropy.table import Table
from astropy import units as u

from .transient import Transient
from .spectrum_reader import _spectra_from_manifest
from ..exceptions import FailedQueryError, OtterLimitationError, TransientMergeError
from ..util import bibcode_to_hrn, freq_to_obstype, freq_to_band, _DuplicateFilter
from ..schema import OtterSchema

import warnings

warnings.simplefilter("once", RuntimeWarning)
warnings.simplefilter("once", UserWarning)
warnings.simplefilter("once", u.UnitsWarning)

logger = logging.getLogger(__name__)


def _np_encoder(object):
    """
    Numpy data type encoder for json.dump
    """
    if isinstance(object, (np.generic, np.ndarray)):
        return object.item()


class Otter(Database):
    """
    This is the primary class for users to access the otter backend database

    Args:
        url (str): The url where the database api endpoints are located
        username (str): The username to log into the database with
        password (str): The password to log into the database with
        gen_summary (bool): Generate a local summary table, this should generally be
                            left as False!
        datadir (str): Path to the data directory with the otter data. If not provided
                       will default to a ".otter" directory in the CWD where you call
                       this class from.
        debug (bool): If we should just debug and not do anything serious.

    Returns:
        An Otter object that is connected to the otter database
    """

    def __init__(
        self,
        url: str = "https://otter.idies.jhu.edu/api",
        username: str = os.environ.get("ARANGO_USER_USERNAME", "user-guest"),
        password: str = os.environ.get("ARANGO_USER_PASSWORD", "test"),
        gen_summary: bool = False,
        datadir: str = None,
        debug: bool = False,
        **kwargs,
    ) -> None:
        print(f"Attempting to login to {url} with the following credentials:")
        print(f"username: {username}")
        print(f"password: {password}")

        # save inputs
        if datadir is None:
            self.CWD = os.path.dirname(os.path.abspath("__FILE__"))
            self.DATADIR = os.path.join(self.CWD, ".otter")
        else:
            self.CWD = os.path.dirname(datadir)
            self.DATADIR = datadir

        self.debug = debug

        # make sure the data directory exists
        if not os.path.exists(self.DATADIR):
            try:
                os.makedirs(self.DATADIR)
            except FileExistsError:
                logger.warning(
                    "Directory was created between the if statement and trying "
                    + "to create the directory!"
                )
                pass

        if gen_summary:
            self.generate_summary_table(save=True)

        connection = Connection(username=username, password=password, arangoURL=url)
        super().__init__(connection, "otter", **kwargs)

    def get_meta(self, **kwargs) -> Table:
        """
        Get the metadata of the objects matching the arguments

        Args:
            **kwargs : Arguments to pass to Otter.query(). See that documentation with
                       `help(otter.Otter.query)`.
        Return:
           The metadata for the transients that match the arguments. Will be an astropy
           Table by default, if raw=True will be a dictionary.
        """
        metakeys = [
            "name",
            "coordinate",
            "date_reference",
            "distance",
            "classification",
            "reference_alias",
        ]

        return [t[metakeys] for t in self.query(**kwargs)]

    def cone_search(
        self, coords: SkyCoord, radius: float = 5, raw: bool = False
    ) -> Table:
        """
        Performs a cone search of the catalog over the given coords and radius.

        Args:
            coords (SkyCoord): An astropy SkyCoord object with coordinates to match to
            radius (float): The radius of the cone in arcseconds, default is 0.05"
            raw (bool): If False (the default) return an astropy table of the metadata
                        for matching objects. Otherwise, return the raw json dicts

        Return:
            The metadata for the transients in coords+radius. Will return an astropy
            Table if raw is False, otherwise a dict.
        """

        transients = self.query(coords=coords, radius=radius, raw=raw)

        return transients

    def get_phot(
        self,
        flux_unit="mag(AB)",
        date_unit="MJD",
        return_type="astropy",
        obs_type=None,
        keep_raw=False,
        wave_unit="nm",
        freq_unit="GHz",
        deduplicate=None,
        clean_photometry_kwargs={},
        **kwargs,
    ) -> Table:
        """
        Get the photometry of the objects matching the arguments. This will do the
        unit conversion for you!

        Args:
            flux_unit (astropy.unit.Unit): Either a valid string to convert
                                           or an astropy.unit.Unit, this can be either
                                           flux, flux density, or magnitude unit. This
                                           supports any base units supported by
                                           synphot (https://synphot.readthedocs.io/en/latest/synphot/units.html#flux-units).
            date_unit (astropy.unit.Unit): Either a valid string to convert to a date
                                            or an astropy.unit.Unit. For supported
                                            formats see
                                            https://docs.astropy.org/en/stable/time/index.html#time-format
            return_type (str): Either 'astropy' or 'pandas'. If astropy, returns an
                               astropy Table. If pandas, returns a pandas DataFrame.
                               Default is 'astropy'.
            obs_type (str): Either 'radio', 'uvoir', or 'xray'. Will only return that
                            type of photometry if not None. Default is None and will
                            return any type of photometry.
            keep_raw (bool): If True, keep the raw flux/date/freq/wave associated with
                             the dataset. Else, just keep the converted data. Default
                             is False.
            wave_unit (str): The astropy wavelength unit to return with. Must have
                             base units of length.
            freq_unit (str): The astropy frequency unit to return with. Must have base
                             units of 1/time.
            deduplicate (Callable|None|False): if we should deduplicate the dataset
                                               using the deduplicate Callable. Set to
                                               False if you don't want this to happen.
                                               None defaults to
                                               Transient.deduplicate_photometry
            clean_photometry_kwargs (dict) : Other keyword arguments to be passed to
                                             Transient.clean_photometry
            **kwargs : Arguments to pass to Otter.query(). Can be::

                       names (list[str]): A list of names to get the metadata for
                       coords (SkyCoord): An astropy SkyCoord object with coordinates
                                          to match to
                       radius (float): The radius in arcseconds for a cone search,
                                       default is 0.05"
                       minZ (float): The minimum redshift to search for
                       maxZ (float): The maximum redshift to search for
                       refs (list[str]): A list of ads bibcodes to match to. Will only
                                         return metadata for transients that have this
                                         as a reference.
                       hasSpec (bool): if True, only return events that have spectra.

        Return:
            The photometry for the requested transients that match the arguments.
            Will be an astropy Table sorted by transient default name.

        Raises:
            FailedQueryError: When the query returns no results
            IOError: if one of your inputs is incorrect
        """
        warn_filt = _DuplicateFilter()
        logger.addFilter(warn_filt)

        queryres = self.query(hasphot=True, **kwargs)

        dicts = []
        for transient in queryres:
            # clean the photometry
            default_name = transient["name/default_name"]

            try:
                phot = transient.clean_photometry(
                    flux_unit=flux_unit,
                    date_unit=date_unit,
                    wave_unit=wave_unit,
                    freq_unit=freq_unit,
                    obs_type=obs_type,
                    deduplicate=deduplicate,
                    **clean_photometry_kwargs,
                )

                phot["name"] = [default_name] * len(phot)

                dicts.append(phot)

            except FailedQueryError:
                # This is fine, it just means that there is no data associated
                # with this one transient. We'll check and make sure there is data
                # associated with at least one of the transients later!
                pass

        if len(dicts) == 0:
            raise FailedQueryError()
        fullphot = pd.concat(dicts)

        # remove some possibly confusing keys
        keys_to_keep = [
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
            "filter_name",
            "obs_type",
            "upperlimit",
            "reference",
            "human_readable_refs",
        ]

        if not keep_raw:
            if "telescope" in fullphot:
                fullphot = fullphot[keys_to_keep + ["telescope"]]
            else:
                fullphot = fullphot[keys_to_keep]

        logger.removeFilter(warn_filt)
        if return_type == "astropy":
            return Table.from_pandas(fullphot)
        elif return_type == "pandas":
            return fullphot
        else:
            raise IOError("return_type can only be pandas or astropy")

    def get_spec(
        self,
        wave_unit="Angstrom",
        date_unit="MJD",
        return_type="pandas",
        rest_frame=False,
        regime=None,
        clean_spectra_kwargs={},
        **kwargs,
    ):
        """
        Get the spectra of the objects matching the arguments, with all
        wavelengths converted to the same unit.

        Note the default `return_type` is "pandas", unlike `get_phot`. Each row
        holds whole `wavelength`, `flux` and `fluxerr` arrays rather than single
        values, and astropy Tables are awkward with variable-length array cells
        (`Table.from_pandas` will raise on ragged object columns). Request
        "astropy" only if every spectrum in the result has the same number of
        points.

        Flux is NOT converted between unit systems, since f_lambda, f_nu, counts
        and normalized spectra can not be interconverted from what is stored.
        Use the `flux_units` column to see what you have.

        Args:
            wave_unit (astropy.unit.Unit): The unit to convert all wavelengths
                                           to. Default is Angstrom.
            date_unit (str): Valid astropy time format for the output dates.
            return_type (str): "pandas" (the default) or "astropy".
            rest_frame (bool): If True, de-redshift the wavelengths using each
                               transient's redshift. Default is False, which
                               returns the wavelengths as observed.
            regime (str): If given, only return spectra whose
                          `wavelength_regime` matches ("uv", "opt", or "ir").
            clean_spectra_kwargs (dict): Other keyword arguments to pass to
                                         Transient.clean_spectra.
            **kwargs: Arguments to pass to Otter.query(), the same ones
                      `get_phot` accepts (names, coords, radius, minz, maxz,
                      refs, and so on).

        Returns:
            One row per spectrum, sorted by transient name then phase.

        Raises:
            FailedQueryError: When no spectra match the query.
            IOError: If one of your inputs is incorrect.
        """
        warn_filt = _DuplicateFilter()
        logger.addFilter(warn_filt)

        try:
            queryres = self.query(hasspec=True, **kwargs)

            dfs = []
            for transient in queryres:
                try:
                    spec = transient.clean_spectra(
                        wave_unit=wave_unit,
                        date_unit=date_unit,
                        rest_frame=rest_frame,
                        regime=regime,
                        **clean_spectra_kwargs,
                    )
                    dfs.append(spec)
                except FailedQueryError:
                    # fine, this transient just has no spectra that survived
                    # filtering. We check below that at least one object did.
                    pass

            if len(dfs) == 0:
                raise FailedQueryError("No spectra found for this query!")

            fullspec = pd.concat(dfs, ignore_index=True)

            sortby = [c for c in ["name", "phase"] if c in fullspec.columns]
            if len(sortby) > 0:
                fullspec = fullspec.sort_values(sortby).reset_index(drop=True)
        finally:
            logger.removeFilter(warn_filt)

        if return_type == "pandas":
            return fullspec
        elif return_type == "astropy":
            npoints = set(fullspec.npoints)
            if len(npoints) > 1:
                raise IOError(
                    "Can not build an astropy Table from spectra of differing"
                    + f" lengths (found {sorted(npoints)} points)."
                    + " Please use return_type='pandas' instead."
                )
            return Table.from_pandas(fullspec)
        else:
            raise IOError("return_type can only be pandas or astropy")

    def load_file(self, filename: str) -> dict:
        """
        Loads an otter JSON file

        Args:
            filename (str): The path to the OTTER JSON file to load

        Returns:
            dictionary with the otter JSON file contents
        """

        # read in files from summary
        with open(filename, "r") as f:
            to_ret = Transient(json.load(f))

        return to_ret

    def query(
        self,
        names: list[str] = None,
        coords: SkyCoord = None,
        radius: float = 5,
        minz: float = None,
        maxz: float = None,
        mindec: float = -90,
        maxdec: float = 90,
        refs: list[str] = None,
        hasphot: bool = False,
        has_radio_phot: bool = False,
        has_uvoir_phot: bool = False,
        has_xray_phot: bool = False,
        hasspec: bool = False,
        spec_classed: bool = False,
        unambiguous: bool = False,
        classification: str = None,
        class_confidence_threshold: float = 0,
        has_det: bool = False,
        wave_det: str = None,
        query_private=False,
        **kwargs,
    ) -> dict:
        """
        Searches the arango database table and reads relevant JSON files

        WARNING! This does not do any conversions for you!
        This is how it differs from the `get_meta` method. Users should prefer to use
        `get_meta`, and `get_phot` independently because it is a better
        workflow and can return the data in an astropy table with everything in the
        same units.

        Args:
            names (str or list[str]): Match aliases without regard to case.
                A single string also allows partial matches in the public catalog.
            coords (SkyCoord): An astropy SkyCoord object with coordinates to match to
            radius (float): The radius in arcseconds for a cone search, default is 0.05"
            minz (float): The minimum redshift to search for
            maxz (float): The maximum redshift to search for
            mindec (float): The minimum declination in degrees
            maxdec (float): The maximum declination in degrees
            refs (list[str]): A list of ads bibcodes to match to. Will only return
                              metadata for transients that have this as a reference.
            hasphot (bool): if True, only returns transients which have photometry.
            has_radio_phot (bool): if True, only returns transients with radio phot.
            has_uvoir_phot (bool): if True, only returns transients with uvoir phot.
            has_xray_phot (bool): if True, only returns transients with X-ray phot.
            hasspec (bool): if True, only returns transients which have spectra.
            spec_classed (bool): If True, only returns transients that have been
                                 specotroscopically classified/confirmed
            unambiguous (bool): If True, only returns transients that only have a single
                                published classification in OTTER. If classifications
                                disagree for a transient, it will be filtered out.
            classification (str): A classification string to search for
            class_confidence_threshold (float): classification confidence cutoff.
                                                Default is 0. Any classifications with a
                                                confiedence less than
                                                this value will be ignored. In general,
                                                (1) C = 0 means this classification is
                                                unverified, (2) C = 1 means this
                                                classification is based only on
                                                photometry, (3) C = 2 means this
                                                classification is based on a TNS (not
                                                peer-reviewed) spectrum, (4) C >= 3
                                                means this classification is based on
                                                at least one peer-reviewed optical
                                                spectrum. Setting this flag to 3 should
                                                produce the most pure sample, but might
                                                miss some events that are very
                                                confidently classified based on
                                                photometry (e.g., X-ray observations).
            has_det (bool): This can be set to true to only search for transients that
                            have a detection in their photometry. It can be used in
                            conjunction with e.g., `has_radio_phot=True` to search for
                            transients that have a radio detection. Default is False.
            wave_det (str): Set this to the wavelength regime that you want to check for
                            detections in. Either "uvoir", "radio", "xray". Default is
                            None, which doesn't filter on the wavelength regime before
                            checking for detections.
            query_private (bool): Set to True if you would like to also query the
                                  dataset located at whatever you set datadir to
            **kwargs : Other keyword arguments passed to self.AQLQuery. Note that the
                       default batch size it 5000 transients, if your query returns
                       anything more than that it will take significantly longer and
                       you should consider additional passing additional filters. If you
                       really need all of the data, a batch size of 5000 should allow
                       you to get all of it, just slightly slower.
        Return:
           Get all of the raw (unconverted!) data for objects that match the criteria.
        """
        # catch a numpy array and convert to a list if it is passed in
        if isinstance(names, np.ndarray):
            names = names.tolist()

        # write some AQL filters based on the inputs
        query_filters = ""

        if hasphot or has_radio_phot or has_xray_phot or has_uvoir_phot:
            query_filters += "FILTER 'photometry' IN ATTRIBUTES(transient)\n"

        if has_radio_phot:
            query_filters += "FILTER 'radio' IN transient.photometry[*].obs_type\n"

        if has_uvoir_phot:
            query_filters += "FILTER 'uvoir' IN transient.photometry[*].obs_type\n"

        if has_xray_phot:
            query_filters += "FILTER 'xray' IN transient.photometry[*].obs_type\n"

        if coords is not None:
            ra = coords.ra.deg
            dec = coords.dec.deg
            sep = radius / 3600  # convert to degrees
            query_filters += f"""
            FILTER (
              ABS(((transient._ra - {ra} + 180) % 360) - 180) *
              COS(RADIANS({dec})) <= {sep} AND
              ABS(transient._dec - {dec}) <= {sep}
            )
            FILTER ASTRO::CONE_SEARCH(transient._ra, transient._dec, {ra}, {dec}, {sep})
            """

        if mindec > -90:
            query_filters += f"""
            FILTER transient._dec >= {mindec}
            """

        if maxdec < 90:
            query_filters += f"""
            FILTER transient._dec <= {maxdec}
            """

        if has_det:
            if wave_det is None:
                query_filters += """
                FILTER FLATTEN(transient.photometry[*].upperlimit) ANY == false\n
                """
            else:
                query_filters += f"""
                FILTER "photometry" IN ATTRIBUTES(transient)
                LET phot = (
                  FOR p IN transient.photometry
                  FILTER p.obs_type == "{wave_det}"
                  RETURN p
                )
                FILTER FLATTEN(phot[*].upperlimit) ANY == false
                """

        if hasspec is True:
            query_filters += "FILTER 'spectra' IN ATTRIBUTES(transient)\n"

        if spec_classed:
            query_filters += "FILTER transient.classification.spec_classed >= 1"

        if unambiguous:
            query_filters += "FILTER transient.classification.unambiguous"

        if classification is not None:
            query_filters += f"""
            FILTER HAS(transient, 'classification')
            FOR subdoc IN transient.classification.value
                FILTER subdoc.confidence > TO_NUMBER({class_confidence_threshold})
                FILTER subdoc.object_class LIKE '%{classification}%'
            """

        if minz is not None:
            sfilt = f"""
            FILTER 'redshift' IN transient.distance[*].distance_type
            LET redshifts1 = (
                FOR val IN transient.distance
                FILTER val.distance_type == 'redshift'
                FILTER TO_NUMBER(val.value) >= {minz}
                RETURN val
            )
            FILTER COUNT(redshifts1) > 0
            """
            query_filters += sfilt
        if maxz is not None:
            sfilt = f"""
            FILTER 'redshift' IN transient.distance[*].distance_type
            LET redshifts2 = (
                FOR val IN transient.distance
                FILTER val.distance_type == 'redshift'
                FILTER TO_NUMBER(val.value) <= {maxz}
                RETURN val
            )
            FILTER COUNT(redshifts2) > 0
            """
            query_filters += sfilt

        if names is not None:
            bind_vars = dict(kwargs.get("bindVars") or {})
            kwargs["bindVars"] = bind_vars
            if isinstance(names, str):
                bind_vars["namePattern"] = f"%{names}%"
                query_filters += """
            FILTER UPPER(transient.name) LIKE UPPER(@namePattern)
                """
            elif isinstance(names, list):
                # Test membership once per transient, even if several aliases match.
                bind_vars["aliases"] = [name.upper() for name in names]
                query_filters += """
            FILTER @aliases ANY IN transient.name.alias[* RETURN UPPER(CURRENT.value)]
                """
            else:
                raise Exception("Names must be either a string or list")

        if refs is not None:
            if isinstance(refs, str):  # this is just a single bibcode
                query_filters += f"FILTER {refs} IN transient.reference_alias[*].name"
            elif isinstance(refs, list):
                query_filters += f"""
                FOR ref IN {refs}
                    FILTER ref IN transient.reference_alias[*].name
                """
            else:
                raise Exception("reference list must be either a string or a list")

        # define the query
        query = f"""
        FOR transient IN transients
            {query_filters}
            RETURN transient
        """
        logger.info(f"Executing\n{query}")
        # set batch size to 100 million (for now at least)

        raw_results = True
        if "rawResults" in kwargs:
            raw_results = kwargs.pop("rawResults")

        batch_size = 5_000
        if "batchSize" in kwargs:
            batch_size = kwargs.pop("batchSize")

        ttl = 60  # one minute for the cursor's time to live
        if "ttl" in kwargs:
            ttl = kwargs.pop("ttl")

        result = self.AQLQuery(
            query, rawResults=raw_results, batchSize=batch_size, ttl=ttl, **kwargs
        )
        arango_query_results = [Transient(res) for res in result]

        if not query_private:
            return arango_query_results

        logger.info("Now checking local data, as requested...")
        private_results = self._query_datadir(
            names=names,
            coords=coords,
            radius=radius,
            minz=minz,
            maxz=maxz,
            refs=refs,
            hasphot=hasphot,
            hasspec=hasspec,
        )

        logger.info("Merging local and remote datasets, this can be time consuming...")
        partially_merged = deepcopy(arango_query_results)
        new_transients = []
        for jj, t_private in enumerate(private_results):
            for ii, t_public in enumerate(arango_query_results):
                try:
                    partially_merged[ii] += t_private
                    break
                except TransientMergeError:
                    continue
            else:
                new_transients.append(t_private)

        return partially_merged + new_transients

    def _query_datadir(
        self,
        names: list[str] = None,
        coords: SkyCoord = None,
        radius: float = 5,
        minz: float = None,
        maxz: float = None,
        refs: list[str] = None,
        hasphot: bool = False,
        hasspec: bool = False,
        raw: bool = False,
    ) -> dict:
        """
        This is a private method and is here just for the pipeline!!!
        This should not be used by end users!

        Searches the summary.csv table and reads relevant JSON files

        WARNING! This does not do any conversions for you!
        This is how it differs from the `get_meta` method. Users should prefer to use
        `get_meta`, `getPhot`, and `getSpec` independently because it is a better
        workflow and can return the data in an astropy table with everything in the
        same units.

        Args:
            names (list[str]): A list of names to get the metadata for
            coords (SkyCoord): An astropy SkyCoord object with coordinates to match to
            radius (float): The radius in arcseconds for a cone search, default is 0.05"
            minz (float): The minimum redshift to search for
            maxz (float): The maximum redshift to search for
            refs (list[str]): A list of ads bibcodes to match to. Will only return
                              metadata for transients that have this as a reference.
            hasphot (bool): if True, only returns transients which have photometry.
            hasspec (bool): if True, only return transients that have spectra.

        Return:
           Get all of the raw (unconverted!) data for objects that match the criteria.
        """
        if (
            all(arg is None for arg in [names, coords, maxz, minz, refs])
            and not hasphot
            and not hasspec
        ):
            # there's nothing to query!
            # read in the metdata from all json files
            # this could be dangerous later on!!
            allfiles = glob.glob(os.path.join(self.DATADIR, "*.json"))
            jsondata = [self.load_file(jsonfile) for jsonfile in allfiles]

            return jsondata

        # check if the summary table exists, if it doen't create it
        summary_table = os.path.join(self.DATADIR, "summary.csv")
        if not os.path.exists(summary_table):
            self.generate_summary_table(save=True)

        # then read and query the summary table
        summary = pd.read_csv(summary_table)
        if len(summary) == 0:
            return []

        # coordinate search first
        if coords is not None:
            if not isinstance(coords, SkyCoord):
                raise ValueError("Input coordinate must be an astropy SkyCoord!")
            summary_coords = SkyCoord(
                summary.ra.tolist(), summary.dec.tolist(), unit=(u.deg, u.deg)
            )

            try:
                summary_idx, _, _, _ = search_around_sky(
                    summary_coords, coords, seplimit=radius * u.arcsec
                )
            except ValueError:
                summary_idx, _, _, _ = search_around_sky(
                    summary_coords,
                    SkyCoord([coords]),
                    seplimit=radius * u.arcsec,
                )

            summary = summary.iloc[summary_idx]

        # redshift
        if minz is not None:
            summary = summary[summary.z.astype(float) >= minz]

        if maxz is not None:
            summary = summary[summary.z.astype(float) <= maxz]

        # check photometry and spectra
        if hasphot:
            summary = summary[summary.hasPhot == True]

        if hasspec:
            summary = summary[summary.hasSpec == True]

        # check names
        if names is not None:
            requested = [names] if isinstance(names, str) else names
            wanted = {name.upper() for name in requested}
            checknames = [
                any(alias.upper() in wanted for alias in literal_eval(row))
                for row in summary.alias
            ]
            summary = summary.loc[checknames]

        # check references
        if refs is not None:
            checkrefs = []

            if isinstance(refs, str):
                n = {refs}
            else:
                n = set(refs)

            for ref_row in summary.refs:
                rs = set(eval(ref_row))
                intersection = list(n & rs)
                checkrefs.append(len(intersection) > 0)

            summary = summary[checkrefs]

        outdata = [self.load_file(path) for path in summary.json_path]

        return outdata

    def upload(self, json_data, collection="vetting", testing=False) -> Document:
        """
        Upload json_data to collection WITHOUT deduplication!

        Args:
            json_data [dict] : A dictionary of the json data to upload to Otter
            collection [str] : The collection to upload to
            testing [bool] : Default is False

        Returns:
            The pyArango document that was uplaoded
        """
        # add/update some special keys to make cone searching fast
        if not isinstance(json_data, Transient):
            json_data = Transient(json_data)
        coord = json_data.get_skycoord()
        json_data["_ra"] = coord.ra.deg
        json_data["_dec"] = coord.dec.deg

        # validate the input data
        OtterSchema.model_validate(json_data, extra="ignore")

        # now add the document
        doc = self[collection].createDocument(json_data)
        if not testing:
            doc.save()
        return doc

    def upload_private(self, collection="vetting", testing=False) -> None:
        """
        Upload the local/private data stored in self.DATADIR to the vetting collection
        (like a SQL table) in the central arangodb document database.

        WARNING! This will make any data in self.DATADIR public! Please double check
        before using this method!

        Args:
            collection (str) : The collection to add the documents to. Default is
                               "vetting" where the documents will then be vetted by
                               our team.
            testing (bool) : True if don't actually upload, False is default

        Returns:
            If testing is false (the default), returns the arangodb upload result. If
            testing is true, returns the list of merged dictionaries that would get
            uploaded.

        Raises:
            OtterLimitationError: If some objects in OTTER are within 5" we can't figure
                                  out which ones to merge with which ones.

        """

        if not self.hasCollection(collection):
            raise ValueError(f"{collection} not in {self}!")

        local_data = self._query_datadir()
        docs = []
        for t in local_data:
            res = self.query(coords=t.get_skycoord())

            if len(res) > 1:
                raise OtterLimitationError("Some objects in Otter are too close!")

            elif len(res) == 1 and collection != "vetting":
                # if the collection is the vetting collection we don't want to do the
                # merging yet, even if the object already exists in OTTER

                # this object exists in otter already, let's grab the transient data and
                # merge the files
                merged = t + res[0]

                # copy over the special arangodb keys
                merged["_key"] = res[0]["_key"]
                merged["_id"] = res[0]["_id"]

            else:
                # this means the object doesn't exist in otter already
                merged = t

            docs.append(self.upload(merged, collection=collection, testing=testing))

        return docs

    def save(self, schema: list[dict], testing=False) -> None:
        """
        Upload all the data in the given list of schemas.

        Args:
            schema (list[dict]): A list of json dictionaries
            testing (bool): Should we just enter test mode? Default is False

        Raises:
            OtterLimitationError: If some objects in OTTER are within 5" we can't figure
                                  out which ones to merge with which ones.
        """

        if not isinstance(schema, list):
            schema = [schema]

        for transient in schema:
            # convert the json to a Transient
            if not isinstance(transient, Transient):
                transient = Transient(transient)

            print(transient["name/default_name"])

            coord = transient.get_skycoord()
            res = self._query_datadir(coords=coord)

            if len(res) == 0:
                # This is a new object to upload
                print("Adding this as a new object...")
                self._save_document(dict(transient), test_mode=testing)

            else:
                # We must merge this with existing data
                print("Found this object in the database already, merging the data...")
                if len(res) == 1:
                    # we can just add these to merge them!
                    combined = res[0] + transient
                    self._save_document(combined, test_mode=testing)
                else:
                    # for now throw an error
                    # this is a limitation we can come back to fix if it is causing
                    # problems though!
                    raise OtterLimitationError("Some objects in Otter are too close!")

        # update the summary table appropriately
        self.generate_summary_table(save=True)

    def _save_document(self, schema, test_mode=False):
        """
        Save a json file in the correct format to the OTTER data directory
        """
        # check if this documents key is in the database already
        # and if so remove it!
        jsonpath = os.path.join(self.DATADIR, "*.json")
        aliases = {item["value"].replace(" ", "-") for item in schema["name"]["alias"]}
        filenames = {
            os.path.basename(fname).split(".")[0] for fname in glob.glob(jsonpath)
        }
        todel = list(aliases & filenames)

        # now save this data
        # create a new file in self.DATADIR with this
        if len(todel) > 0:
            outfilepath = os.path.join(self.DATADIR, todel[0] + ".json")
            if test_mode:
                print("Renaming the following file for backups: ", outfilepath)
        else:
            if test_mode:
                print("Don't need to mess with the files at all!")
            fname = schema["name"]["default_name"] + ".json"
            fname = fname.replace(" ", "-")  # replace spaces in the filename
            outfilepath = os.path.join(self.DATADIR, fname)

        # format as a json
        if isinstance(schema, Transient):
            schema = dict(schema)

        out = json.dumps(schema, indent=4, default=_np_encoder)
        # out = '[' + out
        # out += ']'

        if not test_mode:
            with open(outfilepath, "w") as f:
                f.write(out)
        else:
            print(f"Would write to {outfilepath}")
            # print(out)

    def generate_summary_table(self, save=False) -> pd.DataFrame:
        """
        Generate a summary table for the JSON files in self.DATADIR

        args:
            save (bool): if True, save the summary file to "summary.csv"
                         in self.DATADIR. Default is False and is just returned.

        returns:
            pandas.DataFrame of the summary meta information of the transients
        """
        allfiles = glob.glob(os.path.join(self.DATADIR, "*.json"))

        # read the data from all the json files and convert to Transients
        rows = []
        for jsonfile in allfiles:
            with open(jsonfile, "r") as j:
                t = Transient(json.load(j))
                skycoord = t.get_skycoord()

                row = {
                    "name": t.default_name,
                    "alias": [alias["value"] for alias in t["name"]["alias"]],
                    "ra": skycoord.ra,
                    "dec": skycoord.dec,
                    "refs": [ref["name"] for ref in t["reference_alias"]],
                }

                if "date_reference" in t:
                    date_types = {d["date_type"] for d in t["date_reference"]}
                    if "discovery" in date_types:
                        row["discovery_date"] = t.get_discovery_date()

                if "distance" in t:
                    dist_types = {d["distance_type"] for d in t["distance"]}
                    if "redshift" in dist_types:
                        row["z"] = t.get_redshift()

                row["hasPhot"] = "photometry" in t
                row["hasSpec"] = "spectra" in t

                row["json_path"] = os.path.abspath(jsonfile)

                rows.append(row)

        alljsons = pd.DataFrame(rows)
        if save:
            alljsons.to_csv(os.path.join(self.DATADIR, "summary.csv"))

        return alljsons

    @staticmethod
    def from_csvs(
        metafile: str,
        photfile: str = None,
        specfile: str = None,
        local_outpath: Optional[str] = os.path.join(os.getcwd(), "private-data"),
        db: Otter = None,
    ) -> Otter:
        """
        Converts private metadata, photometry, and spectra csvs to an Otter object
        stored *locally* so you don't need to worry about accidentally uploading them
        to the real Otter database.

        Args:
            metafile (str) : String filepath or string io csv object of the csv metadata
            photfile (str) : String filepath or string io csv object of the csv
                                          photometry
            specfile (str) : String filepath or string io csv object of a csv
                             *manifest* of spectrum files. Unlike the photometry
                             file, this does not contain the data itself; each row
                             points at a FITS or ASCII spectrum on disk which is
                             read with `otter.read_spectrum_file`. See
                             `otter.io.spectrum_reader._spectra_from_manifest`
                             for the recognized columns.
            local_outpath (str) : The outpath to write the OTTER json files to
            db (Otter) : An Otter instance to add the local_outpath to for querying.
                         This keyword can be useful if you have special permission for
                         the otter database and want to upload your private data

        Returns:
            An Otter object where the json files are stored locally
        """
        # read in the metadata and photometry file
        meta = pd.read_csv(metafile)
        meta.columns = meta.columns.str.strip()  # clean up the col names
        phot = None

        required_phot_cols = [
            "name",
            "date",
            "date_format",
            "filter",
            "filter_eff",
            "filter_eff_units",
            "flux",
            "flux_err",
            "flux_unit",
        ]

        if photfile is not None:
            phot_unclean = pd.read_csv(photfile)
            phot_unclean.columns = phot_unclean.columns.str.strip()  # cleanup colnames

            phot = phot_unclean.dropna(subset=required_phot_cols)
            if len(phot) != len(phot_unclean):
                logger.warning("""
                Filtered out rows with nan in the photometry file! Make sure you
                expect this behaviour!
                """)

            if "bibcode" not in phot:
                phot["bibcode"] = "private"
                logger.warning("""
                Setting the bibcode column to the special keyword 'private'!
                """)

            # we need to generate columns of wave_eff and freq_eff
            wave_eff = []
            freq_eff = []
            wave_eff_unit = u.nm
            freq_eff_unit = u.GHz
            for val, unit in zip(phot.filter_eff, phot.filter_eff_units):
                wave_eff.append(
                    (u.Quantity(val, u.Unit(unit)))
                    .to(wave_eff_unit, equivalencies=u.spectral())
                    .value
                )
                freq_eff.append(
                    u.Quantity(val, u.Unit(unit))
                    .to(freq_eff_unit, equivalencies=u.spectral())
                    .value
                )

            phot["band_eff_wave"] = wave_eff
            phot["band_eff_wave_unit"] = str(wave_eff_unit)
            phot["band_eff_freq"] = freq_eff
            phot["band_eff_freq_unit"] = str(freq_eff_unit)

        # read the spectra, if a manifest was given. This deliberately does NOT
        # get merged into `data` below: a spectrum is a ~1000 element array, and
        # putting it in a dataframe column that then goes through pd.merge would
        # duplicate every array once per photometry row. Instead keep a mapping
        # of name -> list of spectrum dicts and attach it inside the groupby.
        spectra_by_name = {}
        if specfile is not None:
            spectra_by_name = _spectra_from_manifest(specfile)

            # the json is emitted by grouping over the metadata, so a spectrum
            # whose name has no metadata row would be dropped on the floor
            # without ever saying so. Be loud about it instead.
            orphans = set(spectra_by_name) - set(meta.name.astype(str).str.strip())
            if len(orphans) > 0:
                logger.warning(
                    f"""
                These names appear in the spectra manifest but not in the
                metadata file, so their spectra will NOT be written: {orphans}.
                Add a metadata row for each one.
                """
                )

        if not os.path.exists(local_outpath):
            os.makedirs(local_outpath)

        # drop duplicated names in meta and keep the first
        meta = meta.drop_duplicates(subset="name", keep="first")

        # merge the meta and phot data
        if phot is not None:
            data = pd.merge(phot, meta, on="name", how="outer")
        else:
            data = meta

        # perform some data checks
        assert (
            len(data[pd.isna(data.ra)].name.unique()) == 0
        ), "Missing some RA and Decs, please check the input files!"
        # if phot is not None:
        #    for name in meta.name:
        #        assert len(data[data.name == name]) == len(
        #            phot[phot.name == name]
        #        ), f"failed on {name}"

        # actually do the data conversion to OTTER
        all_jsons = []
        for name, tde in data.groupby("name"):
            json = {}
            tde = tde.reset_index()

            # name first
            json["name"] = dict(
                default_name=name,
                alias=[dict(value=name, reference=[tde.coord_bibcode[0]])],
            )
            _add_provenance(json["name"]["alias"][0], tde, "name_provenance")

            # coordinates
            json["coordinate"] = [
                dict(
                    ra=tde.ra[0],
                    dec=tde.dec[0],
                    ra_units=tde.ra_unit[0],
                    dec_units=tde.dec_unit[0],
                    reference=[tde.coord_bibcode[0]],
                    coordinate_type="equatorial",
                )
            ]
            _add_provenance(json["coordinate"][0], tde, "coord_provenance")

            ### distance info
            json["distance"] = []

            # redshift
            if "redshift" in tde and not np.any(pd.isna(tde["redshift"])):
                json["distance"].append(
                    dict(
                        value=tde.redshift[0],
                        reference=[tde.redshift_bibcode[0]],
                        computed=False,
                        distance_type="redshift",
                    )
                )
                _add_provenance(json["distance"][-1], tde, "redshift_provenance")

            # luminosity distance
            if "luminosity_distance" in tde and not np.any(
                pd.isna(tde["luminosity_distance"])
            ):
                json["distance"].append(
                    dict(
                        value=tde.luminosity_distance[0],
                        reference=[tde.luminosity_distance_bibcode[0]],
                        unit=tde.luminosity_distance_unit[0],
                        computed=False,
                        distance_type="luminosity",
                    )
                )
                _add_provenance(
                    json["distance"][-1], tde, "luminosity_distance_provenance"
                )

            # comoving distance
            if "comoving_distance" in tde and not np.any(
                pd.isna(tde["comoving_distance"])
            ):
                json["distance"].append(
                    dict(
                        value=tde.comoving_distance[0],
                        reference=[tde.comoving_distance_bibcode[0]],
                        unit=tde.comoving_distance_unit[0],
                        computed=False,
                        distance_type="comoving",
                    )
                )
                _add_provenance(
                    json["distance"][-1], tde, "comoving_distance_provenance"
                )

            # remove the distance list if it is empty still
            if len(json["distance"]) == 0:
                del json["distance"]

            ### Classification information that is in the csvs
            # classification
            if "classification" in tde:
                class_flag = 0
                if "classification_flag" in tde:
                    class_flag = tde.classification_flag[0]
                json["classification"] = dict(
                    value=[
                        dict(
                            object_class=tde.classification[0],
                            confidence=class_flag,
                            reference=[tde.classification_bibcode[0]],
                        )
                    ]
                )
                _add_provenance(
                    json["classification"]["value"][0], tde, "classification_provenance"
                )

            # discovery date
            # print(tde)
            if "discovery_date" in tde and not np.any(pd.isna(tde.discovery_date)):
                json["date_reference"] = [
                    dict(
                        value=str(tde.discovery_date.tolist()[0]).strip(),
                        date_format=tde.discovery_date_format.tolist()[0].lower(),
                        reference=tde.discovery_date_bibcode.tolist(),
                        computed=False,
                        date_type="discovery",
                    )
                ]
                _add_provenance(
                    json["date_reference"][0], tde, "discovery_date_provenance"
                )

            # host information
            if "host_ref" in tde and not np.any(pd.isna(tde.host_ref)):
                host_info = dict(
                    host_name=tde.host_name.tolist()[0].strip(),
                    host_ra=tde.host_ra.tolist()[0],
                    host_dec=tde.host_dec.tolist()[0],
                    host_ra_units=tde.host_ra_unit.tolist()[0],
                    host_dec_units=tde.host_dec_unit.tolist()[0],
                    reference=[tde.host_ref.tolist()[0]],
                )

                if not pd.isna(tde.host_redshift.tolist()[0]):
                    host_info["host_z"] = tde.host_redshift.tolist()[0]
                _add_provenance(host_info, tde, "host_provenance")

                if "host" in json:
                    json["host"].append(host_info)
                else:
                    json["host"] = [host_info]

            # comments
            if "comment" in tde and not np.any(pd.isna(tde.comment)):
                if "schema_version" not in json:
                    json["schema_version"] = {}
                json["schema_version"]["comment"] = tde.comment.tolist()[0]

            # skip the photometry code if there is no photometry file
            # if there is a photometry file then we want to convert it below
            phot_sources = []
            if phot is not None and not np.all(pd.isna(tde["flux"])):
                tde["obs_type"] = [
                    freq_to_obstype(vv * u.Unit(uu))
                    for vv, uu in zip(
                        tde.band_eff_freq.values,
                        tde.band_eff_freq_unit.values,
                    )
                ]

                unique_filter_keys = []
                index_for_match = []
                json["photometry"] = []

                if "telescope" in tde:
                    to_grpby = ["bibcode", "telescope", "obs_type"]
                else:
                    to_grpby = ["bibcode", "obs_type"]

                for grp_keys, p in tde.groupby(to_grpby, dropna=False):
                    if len(grp_keys) == 3:
                        src, tele, obstype = grp_keys
                    else:
                        src, obstype = grp_keys
                        tele = None

                    if src not in phot_sources:
                        phot_sources.append(src)

                    # add a column to phot with the unique filter key
                    if obstype == "radio":
                        filter_uq_key = (
                            p.band_eff_freq.astype(str)
                            + p.band_eff_freq_unit.astype(str)
                        ).tolist()

                    elif obstype in ("uvoir", "xray"):
                        filter_uq_key = p["filter"].astype(str).tolist()

                    else:
                        raise ValueError("not prepared for this obstype!")

                    unique_filter_keys += filter_uq_key
                    index_for_match += p.index.tolist()

                    if "upperlimit" not in p:
                        p["upperlimit"] = False

                    if "raw" in p.columns and "flux" in p.columns:
                        if len(np.unique(p.raw_unit)) == 1:
                            raw_units = p.raw_unit.tolist()[0]
                        else:
                            raw_units = p.raw_unit.tolist()

                        if len(np.unique(p.flux_unit)) == 1:
                            val_units = p.flux_unit.tolist()[0]
                        else:
                            val_units = p.flux_unit.tolist()

                        # treat "raw" as the "raw" keyword and "flux" as the "value"
                        json_phot = dict(
                            reference=src,
                            raw=p.raw.astype(float).tolist(),
                            raw_err=p.raw_err.astype(float).tolist(),
                            raw_units=raw_units,
                            value=p.flux.astype(float).tolist(),
                            value_err=p.flux_err.astype(float).tolist(),
                            value_units=val_units,
                            date=p.date.tolist(),
                            date_format=p.date_format.tolist(),
                            upperlimit=p.upperlimit.tolist(),
                            filter_key=filter_uq_key,
                            obs_type=obstype,
                        )

                    elif "flux" in p.columns and "raw" not in p.columns:
                        if len(np.unique(p.flux_unit)) == 1:
                            raw_units = p.flux_unit.tolist()[0]
                        else:
                            raw_units = p.flux_unit.tolist()

                        # treat "flux" as the "raw" keyword
                        json_phot = dict(
                            reference=src,
                            raw=p.flux.astype(float).tolist(),
                            raw_err=p.flux_err.astype(float).tolist(),
                            raw_units=raw_units,
                            date=p.date.tolist(),
                            date_format=p.date_format.tolist(),
                            upperlimit=p.upperlimit.tolist(),
                            filter_key=filter_uq_key,
                            obs_type=obstype,
                        )

                    elif "raw" in p.columns and "flux" not in p.columns:
                        if len(np.unique(p.raw_unit)) == 1:
                            raw_units = p.raw_unit.tolist()[0]
                        else:
                            raw_units = p.raw_unit.tolist()

                        # treat "raw" as the "raw" keyword
                        json_phot = dict(
                            reference=src,
                            raw=p.raw.astype(float).tolist(),
                            raw_err=p.raw_err.astype(float).tolist(),
                            raw_units=raw_units,
                            date=p.date.tolist(),
                            date_format=p.date_format.tolist(),
                            upperlimit=p.upperlimit.tolist(),
                            filter_key=filter_uq_key,
                            obs_type=obstype,
                        )

                    else:
                        raise ValueError("`raw` and/or `flux` key(s) must be provided!")

                    if not pd.isna(tele):
                        json_phot["telescope"] = tele

                    if pd.isna(tele) and obstype == "xray":
                        raise ValueError("The telescope is required for X-ray data!")

                    # check the minimum and maximum filter values
                    if obstype == "xray" and (
                        "filter_min" not in p or "filter_max" not in p
                    ):
                        raise ValueError(
                            "Minimum and maximum filters required for X-ray data!"
                        )

                    if ("date_min" in p and "date_max" not in p) or (
                        "date_min" not in p and "date_max" in p
                    ):
                        raise ValueError(
                            "If date_min/date_max is provided, the other must be too!"
                        )

                    # check optional keys
                    optional_keys = [
                        "date_err",
                        "sigma",
                        "instrument",
                        "phot_type",
                        "exptime",
                        "aperature",
                        "observer",
                        "reducer",
                        "pipeline",
                        "date_min",
                        "date_max",
                    ]
                    for k in optional_keys:
                        if k in p:
                            # fill the nan values
                            # this is to match with the official json format
                            # and works with arangodb document structure
                            p[k] = p[k].fillna("null")

                            json_phot[k] = p[k].tolist()

                    # handle more detailed uncertainty information
                    raw_err_detail = {}
                    for key in [
                        "statistical_err",
                        "systematic_err",
                        "iss_err",
                        "upper_err",
                        "lower_err",
                    ]:
                        if key in p and not np.all(pd.isna(p[key])):
                            k = key.split("_")[0]

                            # fill the nan values
                            # this is to match with the official json format
                            # and works with arangodb document structure
                            p[key].fillna(0, inplace=True)

                            raw_err_detail[k] = p[key].tolist()

                    if len(raw_err_detail) > 0:
                        json_phot["raw_err_detail"] = raw_err_detail

                    # check the possible corrections
                    corrs = ["val_k", "val_s", "val_host", "val_av", "val_hostav"]
                    for c in corrs:
                        bool_v_key = c.replace("val", "corr")
                        json_phot[c] = False

                        if c in p:
                            # fill the nan values
                            # this is to match with the official json format
                            # and works with arangodb document structure
                            p[c] = p[c].fillna("null")
                            json_phot[c] = p[c].tolist()
                            json_phot[bool_v_key] = [v != "null" for v in json_phot[c]]

                        # an explicit corr_* column overrides the flag implied by
                        # val_*; empty cells mean we don't know ("null")
                        if bool_v_key in p:
                            json_phot[bool_v_key] = [
                                _parse_flag(v) for v in p[bool_v_key]
                            ]

                    # dataset-level provenance, the union over the rows
                    _add_provenance(json_phot, p, "provenance")

                    # deal with the xray model
                    if "xray_model_name" not in p and obstype == "xray":
                        raise ValueError(
                            "You must provide the xray model for xray data!"
                        )
                    if obstype == "xray" and "xray_model_name" in p:
                        # get various sets of keywords
                        model_val_cols = list(
                            p.columns[p.columns.str.contains("xray_model_param_value")]
                        )
                        model_up_err_cols = list(
                            p.columns[p.columns.str.contains("xray_model_param_up_err")]
                        )
                        model_lo_err_cols = list(
                            p.columns[p.columns.str.contains("xray_model_param_lo_err")]
                        )
                        model_val_units_cols = list(
                            p.columns[p.columns.str.contains("xray_model_param_unit")]
                        )
                        model_uplim_cols = list(
                            p.columns[
                                p.columns.str.contains("xray_model_param_upperlimit")
                            ]
                        )

                        param_names = [v.split("::")[-1] for v in model_val_cols]

                        xray_model_info = p[
                            model_val_cols
                            + model_up_err_cols
                            + model_lo_err_cols
                            + model_val_units_cols
                            + model_uplim_cols
                            + [
                                "xray_model_name",
                                "xray_model_reference",
                                "filter_min",
                                "filter_max",
                                "filter_eff_units",
                            ]
                        ]

                        if len(model_uplim_cols) == 0:
                            # assume they are all false
                            for param_name in param_names:
                                colname = f"xray_model_param_upperlimit::{param_name}"
                                xray_model_info[colname] = False
                                model_uplim_cols.append(colname)

                        if not all(
                            len(model_val_cols) == len(p)
                            for p in [
                                model_up_err_cols,
                                model_lo_err_cols,
                                model_val_units_cols,
                                model_uplim_cols,
                            ]
                        ):
                            raise ValueError(
                                "Missing a column for one of the X-ray parameters!"
                            )

                        xray_models = []
                        for _, row in xray_model_info.iterrows():
                            energy1 = (
                                (row["filter_min"] * u.Unit(row["filter_eff_units"]))
                                .to("keV", equivalencies=u.spectral())
                                .value
                            )
                            energy2 = (
                                (row["filter_max"] * u.Unit(row["filter_eff_units"]))
                                .to("keV", equivalencies=u.spectral())
                                .value
                            )

                            if energy1 > energy2:
                                min_energy = energy2
                                max_energy = energy1
                            else:
                                min_energy = energy1
                                max_energy = energy2

                            param_names_not_na = []
                            for n in param_names:
                                if not pd.isna(row[f"xray_model_param_value::{n}"]):
                                    param_names_not_na.append(n)

                            _fillna = lambda val: "null" if pd.isna(val) else val  # noqa
                            xray_models.append(
                                {
                                    "model_name": row.xray_model_name,
                                    "param_names": [n for n in param_names_not_na],
                                    "param_values": [
                                        _fillna(row[f"xray_model_param_value::{n}"])
                                        for n in param_names_not_na
                                    ],
                                    "param_value_upper_err": [
                                        _fillna(row[f"xray_model_param_up_err::{n}"])
                                        for n in param_names_not_na
                                    ],
                                    "param_value_lower_err": [
                                        _fillna(row[f"xray_model_param_lo_err::{n}"])
                                        for n in param_names_not_na
                                    ],
                                    "param_upperlimit": [
                                        _fillna(
                                            row[f"xray_model_param_upperlimit::{n}"]
                                        )
                                        for n in param_names_not_na
                                    ],
                                    "param_units": [
                                        _fillna(row[f"xray_model_param_unit::{n}"])
                                        for n in param_names_not_na
                                    ],
                                    "model_reference": _fillna(
                                        row["xray_model_reference"]
                                    ),
                                    "min_energy": min_energy,
                                    "max_energy": max_energy,
                                    "energy_units": "keV",
                                }
                            )

                        json_phot["xray_model"] = xray_models

                    json["photometry"].append(json_phot)

                tde["filter_uq_key"] = pd.Series(
                    unique_filter_keys, index=index_for_match
                )

                # filter alias
                # radio filters first
                filter_keys1 = [
                    "filter_uq_key",
                    "band_eff_wave",
                    "band_eff_wave_unit",
                    "filter_eff_units",
                ]
                if "filter_min" in tde:
                    filter_keys1.append("filter_min")
                if "filter_max" in tde:
                    filter_keys1.append("filter_max")

                filt_info = tde[filter_keys1]
                filter_map = filt_info.drop_duplicates().set_index(
                    "filter_uq_key"
                )  # .to_dict(orient='index')
                try:
                    filter_map_radio = filter_map.to_dict(orient="index")
                except Exception:
                    print(filter_map)
                    print(name)
                    raise Exception

                json["filter_alias"] = []
                for filt, val in filter_map_radio.items():
                    obs_type = freq_to_obstype(
                        float(val["band_eff_wave"]) * u.Unit(val["band_eff_wave_unit"])
                    )
                    if obs_type == "radio":
                        filter_name = freq_to_band(
                            (
                                float(val["band_eff_wave"])
                                * u.Unit(val["band_eff_wave_unit"])
                            ).to(u.GHz, equivalencies=u.spectral())
                        )
                    else:
                        filter_name = filt

                    filter_alias_dict = dict(
                        filter_key=filt,
                        filter_name=filter_name,
                        wave_eff=float(val["band_eff_wave"]),
                        wave_units=val["band_eff_wave_unit"],
                    )

                    if "filter_min" in val and not pd.isna(val["filter_min"]):
                        filter_alias_dict["wave_min"] = (
                            (val["filter_min"] * u.Unit(val["filter_eff_units"]))
                            .to(
                                u.Unit(val["band_eff_wave_unit"]),
                                equivalencies=u.spectral(),
                            )
                            .value
                        )

                    if "filter_max" in val and not pd.isna(val["filter_max"]):
                        filter_alias_dict["wave_max"] = (
                            (val["filter_max"] * u.Unit(val["filter_eff_units"]))
                            .to(
                                u.Unit(val["band_eff_wave_unit"]),
                                equivalencies=u.spectral(),
                            )
                            .value
                        )

                    json["filter_alias"].append(filter_alias_dict)

            # spectra, read from the manifest further up. These are already in
            # the schema's shape, so all that is left is to attach them and
            # collect their references.
            spec_sources = []
            these_spectra = spectra_by_name.get(name, [])
            if len(these_spectra) > 0:
                json["spectra"] = these_spectra
                for spectrum in these_spectra:
                    refs = spectrum.get("reference", [])
                    if isinstance(refs, str):
                        refs = [refs]
                    for ref in refs:
                        if ref not in spec_sources:
                            spec_sources.append(ref)

            # reference alias
            # gather all the bibcodes
            all_bibcodes = [tde.coord_bibcode[0]] + phot_sources
            for src in spec_sources:
                if src not in all_bibcodes:
                    all_bibcodes.append(src)
            if (
                "redshift_bibcode" in tde
                and tde.redshift_bibcode[0] not in all_bibcodes
                and not np.any(pd.isna(tde.redshift))
            ):
                all_bibcodes.append(tde.redshift_bibcode[0])

            if (
                "luminosity_distance_bibcode" in tde
                and tde.luminosity_distance_bibcode[0] not in all_bibcodes
                and not np.any(pd.isna(tde.luminosity_distance))
            ):
                all_bibcodes.append(tde.luminosity_distance_bibcode[0])

            if (
                "comoving_distance_bibcode" in tde
                and tde.comoving_distance_bibcode[0] not in all_bibcodes
                and not np.any(pd.isna(tde.comoving_distance))
            ):
                all_bibcodes.append(tde.comoving_distance_bibcode[0])

            if (
                "discovery_date_bibcode" in tde
                and tde.discovery_date_bibcode[0] not in all_bibcodes
                and not np.any(pd.isna(tde.discovery_date))
            ):
                all_bibcodes.append(tde.discovery_date_bibcode[0])

            if (
                "classification_bibcode" in tde
                and tde.classification_bibcode[0] not in all_bibcodes
                and not np.any(pd.isna(tde.classification))
            ):
                all_bibcodes.append(tde.classification_bibcode[0])

            if (
                "host_bibcode" in tde
                and tde.host_bibcode not in all_bibcodes
                and not np.any(pd.isna(tde.host_bibcode))
            ):
                all_bibcodes.append(tde.host_bibcode[0])

            # find the hrn's for all of these bibcodes
            uq_bibcodes, all_hrns = bibcode_to_hrn(all_bibcodes)

            # package these into the reference alias
            json["reference_alias"] = [
                dict(name=name, human_readable_name=hrn)
                for name, hrn in zip(uq_bibcodes, all_hrns)
            ]

            all_jsons.append(Transient(json))

        if db is None:
            db = Otter(datadir=local_outpath, gen_summary=True)
        else:
            db.DATADIR = local_outpath

        # always save this document as a new one
        db.save(all_jsons)
        db.generate_summary_table(save=True)
        return db


def _parse_provenance(val) -> list | None:
    """
    Parse a provenance cell from a from_csvs input file. The cell holds a JSON
    list of provenance entries (or a single entry); empty cells give None.
    """
    if not isinstance(val, str):
        if val is None or pd.isna(val):
            return None
        raise ValueError(f"Provenance must be a JSON string, not {val!r}")
    if val.strip() == "":
        return None
    out = json.loads(val)
    if isinstance(out, dict):
        out = [out]
    if not isinstance(out, list) or not all(isinstance(x, dict) for x in out):
        raise ValueError(f"Provenance must be a JSON list of objects, not {val!r}")
    return out


def _add_provenance(entry: dict, df: pd.DataFrame, col: str) -> None:
    """
    Add the union of the provenance in df[col] to entry, if there is any
    """
    if col not in df:
        return
    prov = []
    for val in df[col]:
        for p in _parse_provenance(val) or []:
            if p not in prov:
                prov.append(p)
    if len(prov) > 0:
        entry["provenance"] = prov


def _parse_flag(val) -> bool | str:
    """
    Parse a corr_* cell from a from_csvs input file into True, False, or "null"
    (unknown)
    """
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    if val is None or (not isinstance(val, str) and pd.isna(val)):
        return "null"
    sval = str(val).strip().lower()
    if sval in ("true", "1", "1.0", "yes"):
        return True
    if sval in ("false", "0", "0.0", "no"):
        return False
    if sval in ("", "null", "none", "nan", "unknown"):
        return "null"
    raise ValueError(f"Can not interpret {val!r} as a correction flag!")
