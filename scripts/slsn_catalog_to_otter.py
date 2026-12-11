"""
Convert the vetted SLSN-I catalog (Gomez et al. 2024, MNRAS 535, 471) into OTTER JSON
files, one per object.

Inputs (in CATALOG_DIR):
    sne_data.txt              one row per SLSN-I: Name, RA_deg, DEC_deg, Redshift,
                              Method, EBV, Explosion, Peak, Quality, Survey
    photometry/<Name>.txt     one file per object: MJD, Mag, Raw, MagErr, Telescope,
                              Instrument, Filter, UL, System, Ignore, Source
    filter_reference.txt      the catalog's filter table (Filter, Telescope,
    generic_reference.txt     Instrument, System, Cenwave [A], Zeropoint [Jy]),
                              copied from github.com/gmzsebastian/SLSNe
                              (slsne/ref_data); same lookup as
                              slsne.utils.define_filters

Output: OUTPUT_DIR/<default_name>.json, e.g. SN2018lfe.json

Every file is a complete OTTER record built only from the catalog. Nothing is merged
with what is already in OTTER here; replace_in_otter.py does that step.

What goes in each record:
    name            default name (SN prefix added to bare years, e.g. 2018lfe ->
                    SN2018lfe), cited to the catalog
    coordinate      RA_deg, DEC_deg in degrees, cited to the catalog
    distance        Redshift, cited to the catalog
    classification  SLSN-I, confidence from QUALITY_TO_CONFIDENCE and
                    CONFIDENCE_OVERRIDES, cited to the catalog;
                    spec_classed/unambiguous derived the same way OTTER does
                    it (Transient._derive_classification_flags). Only
                    INCLUDE_QUALITIES are converted (Bronze is left out by
                    default).
    date_reference  Explosion and Peak (MJD, from the MOSFiT fits), marked
                    computed, cited to the catalog
    photometry      OTTER stores data NOT corrected for MW extinction whenever
                    possible: the Raw column is used (corr_av = False); only rows
                    without a Raw value fall back to Mag (corr_av = True). MagErr,
                    UL, MJD; one block per (Source, Telescope, Instrument).
                    corr_host from HOST_NOT_SUBTRACTED; Ignore -> IGNORED_ROWS.
                    Detections with no MagErr or MagErr <= 0 get their own block
                    with no raw_err and ignore = True.
    filter_alias    one entry per filter used, from the catalog's filter tables
    reference_alias every reference used (Source column, mapped by
                    SOURCE_TO_BIBCODE), with names from REFERENCE_NAMES

Run it from anywhere:  python slsn_catalog_to_otter.py
"""

import os
import re
import json
from collections import OrderedDict

import pandas as pd
from otter.schema import OtterSchema
from otter.io.transient import Transient

# ----------------------------------------------------------------------------------
# Settings: edit these
# ----------------------------------------------------------------------------------

# Paths are relative to this script's folder (otter/scripts), so it runs from anywhere
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))  # .../astro-otter

# Folder with sne_data.txt and photometry/
CATALOG_DIR = os.path.join(ROOT, "otterdb/unprocessed-data/slsn-catalog")

# Where the OTTER JSON files are written (created if missing)
OUTPUT_DIR = os.path.join(ROOT, "slsn-otter-json")

# Which objects to convert, by their Name in sne_data.txt. None = all of them.
NAMES = [
    "1991D",
    "1999as",
    "1999bz",
    "2002gh",
    "2005ap",
    "2006oz",
    "2007bi",
    "2009cb",
    "2009jh",
    "2010gx",
    "2010hy",
    "2010kd",
    "2010md",
    "2011ep",
    "2011ke",
    "2011kf",
    "2011kg",
    "2011kl",
    "2012aa",
    "2012il",
    "2013dg",
    "2013hy",
    "2014bl",
    "2015bn",
    "2016aj",
    "2016ard",
    "2016eay",
    "2016els",
    "2016inl",
    "2016wi",
    "2017beq",
    "2017dwh",
    "2017egm",
    "2017ens",
    "2017gci",
    "2017hbx",
    "2017jan",
    "2018avk",
    "2018beh",
    "2018bgv",
    "2018bsz",
    "2018bym",
    "2018cxa",
    "2018don",
    "2018fcg",
    "2018fd",
    "2018ffj",
    "2018ffs",
    "2018gbw",
    "2018gft",
    "2018gkz",
    "2018hpq",
    "2018hsf",
    "2018hti",
    "2018ibb",
    "2018jfo",
    "2018kyt",
    "2018lfd",
    "2018lfe",
    "2018lzv",
    "2018lzw",
    "2018lzx",
    "2019aamp",
    "2019aamq",
    "2019aamr",
    "2019aams",
    "2019aamt",
    "2019aamu",
    "2019aamv",
    "2019aamw",
    "2019aamx",
    "2019bgu",
    "2019cca",
    "2019cdt",
    "2019cwu",
    "2019dgr",
    "2019dlr",
    "2019dwa",
    "2019enz",
    "2019eot",
    "2019gam",
    "2019gfm",
    "2019gqi",
    "2019hge",
    "2019hno",
    "2019ieh",
    "2019itq",
    "2019J",
    "2019kcy",
    "2019kwq",
    "2019kws",
    "2019kwt",
    "2019kwu",
    "2019lsq",
    "2019neq",
    "2019nhs",
    "2019obk",
    "2019otl",
    "2019pud",
    "2019pvs",
    "2019qgk",
    "2019sgg",
    "2019sgh",
    "2019szu",
    "2019ujb",
    "2019unb",
    "2019une",
    "2019vvc",
    "2019xaq",
    "2019xdy",
    "2019zbv",
    "2019zeu",
    "2020abjc",
    "2020abjx",
    "2020adkm",
    "2020aewh",
    "2020afag",
    "2020afah",
    "2020ank",
    "2020aup",
    "2020auv",
    "2020dlb",
    "2020exj",
    "2020fvm",
    "2020fyq",
    "2020htd",
    "2020iyj",
    "2020jii",
    "2020kox",
    "2020myh",
    "2020onb",
    "2020qef",
    "2020qlb",
    "2020rmv",
    "2020tcw",
    "2020uew",
    "2020vpg",
    "2020wfh",
    "2020wnt",
    "2020xga",
    "2020xgd",
    "2020xkv",
    "2020zbf",
    "2020znr",
    "2020zzb",
    "2021bnw",
    "2021een",
    "2021ejo",
    "2021ek",
    "2021fpl",
    "2021gtr",
    "2021hpc",
    "2021hpx",
    "2021kty",
    "2021lwz",
    "2021mkr",
    "2021nxq",
    "2021rwz",
    "2021txk",
    "2021uvy",
    "2021vuw",
    "2021xfu",
    "2021ybf",
    "2021ynn",
    "2021yrp",
    "2021zcl",
    "2022aawb",
    "2022abdu",
    "2022acsx",
    "2022ful",
    "2022gyv",
    "2022le",
    "2022ljr",
    "2022lxd",
    "2022npq",
    "2022ojm",
    "2022pjq",
    "2022ued",
    "2023cmx",
    "2023wwx",
    "ASASSN15no",
    "CSS140925",
    "CSS160710",
    "DES14C1fi",
    "DES14C1rhg",
    "DES14E2slp",
    "DES14S2qri",
    "DES14X2byo",
    "DES14X3taz",
    "DES15C3hav",
    "DES15E2mlf",
    "DES15S1nog",
    "DES15X1noe",
    "DES15X3hm",
    "DES16C2aix",
    "DES16C2nm",
    "DES16C3cv",
    "DES16C3dmp",
    "DES16C3ggu",
    "DES17C3gyp",
    "DES17X1amf",
    "DES17X1blv",
    "iPTF13ajg",
    "iPTF13bdl",
    "iPTF13bjz",
    "iPTF13cjq",
    "iPTF13dcc",
    "iPTF13ehe",
    "iPTF15eov",
    "iPTF16asu",
    "iPTF16bad",
    "iPTF16eh",
    "LSQ12dlf",
    "LSQ14an",
    "LSQ14bdq",
    "LSQ14fxj",
    "LSQ14mo",
    "MLS121104",
    "OGLE15qz",
    "OGLE15sd",
    "OGLE15xl",
    "OGLE15xx",
    "OGLE16dmu",
    "PS15cjz",
    "PS110ahf",
    "PS110awh",
    "PS110bzj",
    "PS110ky",
    "PS110pm",
    "PS111afv",
    "PS111aib",
    "PS111ap",
    "PS111bam",
    "PS111bdn",
    "PS111tt",
    "PS112bmy",
    "PS112bqf",
    "PS112cil",
    "PS112zn",
    "PS113gt",
    "PS113or",
    "PS114bj",
    "PSNJ000123",
    "PTF09atu",
    "PTF09cnd",
    "PTF10aagc",
    "PTF10bfz",
    "PTF10bjp",
    "PTF10iam",
    "PTF10nmn",
    "PTF10uhf",
    "PTF10vqv",
    "PTF12dam",
    "PTF12gty",
    "PTF12hni",
    "PTF12mxx",
    "SCP06F6",
    "SDSS17789",
    "SN1000",
    "SN2213",
    "SNLS06D4eu",
    "SNLS07D2bv",
    "SNLS07D3bs",
    "SSS120810",
]

# The catalog paper: cited for names, coordinates, redshift, class, dates
CATALOG_BIBCODE = "2024MNRAS.535..471G"
CATALOG_HUMAN_NAME = "Gomez et al. (2024)"

# Catalog Quality -> OTTER classification confidence.
# OTTER (Franz+26): C >= 3 = classified from a spectrum in a refereed paper, and the
# decimal grades the quality of that spectroscopic classification: 3.3 gold, 3.2
# silver, 3.1 bronze. The catalog's Quality is broader: many Silver objects are
# Silver only because of their light curve (one band, no data before/after peak),
# which says nothing about the spectrum. So Silver defaults to 3.3 here, and the
# objects that are Silver because of the spectrum, the redshift or the SLSN/SN Ic
# boundary get 3.2 through CONFIDENCE_OVERRIDES (reasons from the Gomez+24 Appendix).
QUALITY_TO_CONFIDENCE = {"Gold": 3.3, "Silver": 3.3, "Bronze": 3.1}

_LSN = "SLSN-like luminous SN (LSN, Gomez+22)"
CONFIDENCE_OVERRIDES = {
    # Silver: luminous SNe between SLSNe and SNe Ic
    "2019unb": (3.2, _LSN),
    "2019hge": (3.2, _LSN),
    "2019gam": (3.2, _LSN),
    "PTF12gty": (3.2, _LSN),
    "1991D": (3.2, _LSN),
    "2009cb": (3.2, _LSN),
    "2011kl": (3.2, _LSN),
    "2012aa": (3.2, _LSN),
    "2013hy": (3.2, _LSN),
    "2018beh": (3.2, _LSN),
    "2018don": (3.2, _LSN),
    "2019J": (3.2, _LSN),
    "2019dwa": (3.2, _LSN),
    "2019ieh": (3.2, _LSN),
    "2019obk": (3.2, _LSN),
    "2019pvs": (3.2, _LSN),
    "2021lwz": (3.2, _LSN),
    "DES14C1rhg": (3.2, _LSN),
    "DES15C3hav": (3.2, _LSN),
    "OGLE15xl": (3.2, _LSN),
    "PTF10iam": (3.2, _LSN),
    "PTF12hni": (3.2, _LSN),
    "iPTF16asu": (3.2, _LSN),
    "2020fyq": (3.2, "LSN-like peak magnitude, spectrum consistent with SN Ic"),
    # Silver: spectrum quality or spectral uncertainty
    "PTF10aagc": (3.2, "spectral uncertainties (H and He)"),
    "2020abjx": (3.2, "single noisy spectrum"),
    "2021rwz": (3.2, "single very noisy spectrum"),
    "2022aawb": (3.2, "very low S/N spectrum"),
    "2019aamw": (3.2, "very noisy spectra"),
    "PS111tt": (3.2, "single low S/N spectrum"),
    "SNLS07D3bs": (3.2, "only late-time spectra, not public"),
    "2020onb": (3.2, "spectra possibly reddened by host extinction"),
    # Silver: redshift uncertainty (SLSN classification depends on luminosity)
    "2017hbx": (3.2, "redshift uncertain by ~0.02"),
    "2022gyv": (3.2, "redshift uncertain (z = 0.38-0.40)"),
    # Silver: classified as "silver" SLSNe-I by Angus+19 (spectroscopic grade)
    "DES14C1fi": (3.2, "Angus+19 silver"),
    "DES14E2slp": (3.2, "Angus+19 silver"),
    "DES15S1nog": (3.2, "Angus+19 silver"),
    "DES17C3gyp": (3.2, "Angus+19 silver"),
}

# Which catalog Quality labels are converted. Bronze is left out by default: in
# Gomez+24 it includes objects with no public spectrum and objects most consistent
# with a SN Ic, which should not be labelled SLSN-I in OTTER.
INCLUDE_QUALITIES = ("Gold", "Silver")

# What to do with rows that have Ignore == True. In the catalog, Ignore marks points
# left out of the MOSFiT fits (early/late bumps, precursors, noisy data), not
# necessarily bad data.
#   "flag": keep them, with OTTER's ignore = True (OTTER hides them by default;
#           get_phot(..., use_ignore_flag=False) shows them)
#   "keep": keep them as normal points
#   "drop": leave them out
# Sebastian (2026-12-09): keep them as normal points; Ignore was mostly for bumps
# that MOSFiT can't model, and they are real data.
IGNORED_ROWS = "keep"

# Host subtraction (OTTER's corr_host). Gomez+24: most photometry is from difference
# imaging; the exceptions below are the ones its Appendix says were NOT
# host-subtracted (host judged negligible). Keyed by catalog Name; each entry is a
# list of (Telescope, Source) pairs as written in the photometry files, "*" = any.
# Everything not listed gets corr_host = HOST_SUBTRACTED_DEFAULT.
HOST_SUBTRACTED_DEFAULT = True
HOST_NOT_SUBTRACTED = {
    "2011ep": [("CRTS", "*")],
    "2011kf": [("*", "*")],
    "2012il": [("*", "*")],
    "2016aj": [("Swift", "*")],
    "2018bsz": [("Swift", "*")],
    "2018fd": [("CRTS", "*")],
    "2018ffj": [("LCO", "*"), ("P48", "*")],
    "2018kyt": [("Gaia", "*")],
    "2019itq": [("FLWO", "*"), ("P48", "ThisWork")],
    "2019otl": [("Magellan", "*")],
    "2019szu": [("Gaia", "*")],
    "2019ujb": [("FLWO", "*")],
    "2019xaq": [("FLWO", "*"), ("MMT", "*")],
    "2019zbv": [("FLWO", "*")],
    "2019zeu": [("FLWO", "*"), ("P48", "ThisWork")],
    "iPTF13ehe": [("*", "*")],
}

# Detections with no MagErr (NaN) or MagErr <= 0 (Sebastian, 2026-12-09): they go
# in, but in a separate block of their (Source, Telescope, Instrument) with no
# raw_err (optional in OTTER) and ignore = True on every point, so OTTER hides them
# by default (get_phot(..., use_ignore_flag=False) shows them). Upper limits are not
# affected: they keep raw_err = UPPER_LIMIT_ERR.

# MagErr given to upper limits (the input files use -1 for them; OTTER's raw_err
# must be a number, so limits get this value and upperlimit = True)
UPPER_LIMIT_ERR = 0.0

# Filter-key suffix for rows whose telescope and instrument are both unknown ("--"
# in the catalog), e.g. g.unknown. Those blocks get no telescope/instrument field.
UNKNOWN_FILTER_SUFFIX = "unknown"

# Source column values that are not bibcodes -> the reference OTTER stores (a
# bibcode or a URL). Sources not listed here that are not a bibcode or URL stop that
# object so they can be added.
SOURCE_TO_BIBCODE = {
    "ThisWork": CATALOG_BIBCODE,  # photometry first presented in the catalog paper
    "ZTF": "2019PASP..131a8002B",  # public ZTF photometry (ALeRCE): Bellm+19
    "Gaia": "2016pas..conf...65W",  # Gaia Science Alerts: Wyrzykowski 2016
    "CPCS": "2019CoSka..49..125Z",  # CPCS: Zielinski+19
    "MDS": "2020ApJ...905...94V",  # PS1 Medium Deep Survey: Villar+20
    "TNS": "https://www.wis-tns.org",  # photometry reported to the TNS
}

# Names shown on the OTTER page for each reference (from the catalog's references.bib).
# A reference not listed is shown as itself (reported as a warning, not an error).
REFERENCE_NAMES = {
    CATALOG_BIBCODE: CATALOG_HUMAN_NAME,
    "2023arXiv230403791H": "Hart et al. (2023)",
    "2023ApJ...943...41C": "Chen et al. (2023)",
    "2023A&A...670A...7W": "West et al. (2023)",
    "2022MNRAS.517.2056G": "Gutiérrez et al. (2022)",
    "2022MNRAS.514.2627C": "Cartier et al. (2022)",
    "2022MNRAS.513.4057S": "Sun et al. (2022)",
    "2022MNRAS.513.2965H": "Hueichapan et al. (2022)",
    "2022MNRAS.512.4484F": "Fiore et al. (2022)",
    "2022ApJ...931...32Y": "Yin et al. (2022)",
    "2021MNRAS.502.2120F": "Fiore et al. (2021)",
    "2021ApJ...921...64B": "Blanchard et al. (2021)",
    "2020MNRAS.497..318L": "Lin et al. (2020)",
    "2020ApJ...905...94V": "Villar et al. (2020)",
    "2020ApJ...901...61L": "Lunnan et al. (2020)",
    "2020ApJ...892...28K": "Kumar et al. (2020)",
    "2020AN....341..651L": "Lee (2020)",
    "2019PASP..131a8002B": "Bellm et al. (2019)",
    "2019MNRAS.487.2215A": "Angus et al. (2019)",
    "2019CoSka..49..125Z": "Zieliński et al. (2019)",
    "2019ApJ...872...90B": "Blanchard et al. (2019)",
    "2019ATel12604....1C": "Chen et al. (2019)",
    "2019A&A...621A..71T": "Taddia et al. (2019)",
    "2018PASP..130f4505T": "Tonry et al. (2018)",
    "2018PASP..130f4002S": "Sako et al. (2018)",
    "2018NatAs...2..887L": "Lunnan et al. (2018)",
    "2018MNRAS.476..261B": "Benetti et al. (2018)",
    "2018ApJ...867L..31C": "Chen et al. (2018)",
    "2018ApJ...866L..24N": "Nicholl et al. (2018)",
    "2018ApJ...865....9B": "Blanchard et al. (2018)",
    "2018ApJ...860..100D": "De Cia et al. (2018)",
    "2018ApJ...852...81L": "Lunnan et al. (2018)",
    "2018ATel12344....1G": "Garcia-Zamora et al. (2018)",
    "2018A&A...620A..67A": "Anderson et al. (2018)",
    "2017PASP..129j4502K": "Kochanek et al. (2017)",
    "2017MNRAS.468.4642I": "Inserra et al. (2017)",
    "2017MNRAS.464.3568P": "Prajs et al. (2017)",
    "2017ApJ...851..107W": "Whitesides et al. (2017)",
    "2017ApJ...848....6Y": "Yan et al. (2017)",
    "2017ApJ...845L...8N": "Nicholl et al. (2017)",
    "2017ApJ...835L...8N": "Nicholl et al. (2017)",
    "2017ApJ...835...58V": "Vreeswijk et al. (2017)",
    "2017A&A...602A...9C": "Chen et al. (2017)",
    "2016pas..conf...65W": "Wyrzykowski (2016)",
    "2016ApJ...831..144L": "Lunnan et al. (2016)",
    "2016ApJ...828L..18N": "Nicholl et al. (2016)",
    "2016ApJ...826...39N": "Nicholl et al. (2016)",
    "2016ApJ...819...35A": "Arcavi et al. (2016)",
    "2016A&A...596A..67R": "Roy et al. (2016)",
    "2015Natur.523..189G": "Greiner et al. (2015)",
    "2015MNRAS.452.1567C": "Chen et al. (2015)",
    "2015MNRAS.449.1215P": "Papadopoulos et al. (2015)",
    "2015MNRAS.448.1206M": "McCrum et al. (2015)",
    "2015ApJ...814..108Y": "Yan et al. (2015)",
    "2015ApJ...807L..18N": "Nicholl et al. (2015)",
    "2015ATel.8314....1K": "Kostrzewa-Rutkowska et al. (2015)",
    "2015ATel.7153....1H": "Huber et al. (2015)",
    "2014MNRAS.444.2096N": "Nicholl et al. (2014)",
    "2014MNRAS.437..656M": "McCrum et al. (2014)",
    "2014ApJ...797...24V": "Vreeswijk et al. (2014)",
    "2014Ap&SS.354...89B": "Brown et al. (2014)",
    "2014AcA....64..197W": "Wyrzykowski et al. (2014)",
    "2014ATel.6739....1S": "Smith et al. (2014)",
    "2013Natur.502..346N": "Nicholl et al. (2013)",
    "2013ApJ...779...98H": "Howell et al. (2013)",
    "2013ApJ...778..168K": "Kostrzewa-Rutkowska et al. (2013)",
    "2013ApJ...770..128I": "Inserra et al. (2013)",
    "2012PhDT.......317R": "Roy (2012)",
    "2012Natur.491..228C": "Cooke et al. (2012)",
    "2012A&A...541A.129L": "Leloudas et al. (2012)",
    "2011Natur.474..487Q": "Quimby et al. (2011)",
    "2011ApJ...743..114C": "Chomiuk et al. (2011)",
    "2010ApJ...724L..16P": "Pastorello et al. (2010)",
    "2010ATel.2492....1Q": "Quimby et al. (2010)",
    "2010A&A...512A..70Y": "Young et al. (2010)",
    "2009Natur.462..624G": "Gal-Yam et al. (2009)",
    "2009ApJ...696..870D": "Drake et al. (2009)",
    "2009ApJ...690.1358B": "Barbary et al. (2009)",
    "2007ApJ...668L..99Q": "Quimby et al. (2007)",
    "2007AIPC..924..297G": "Gal-Yam et al. (2007)",
    "2004PhDT.........3K": "Kasen (2004)",
    "2002MNRAS.336...91B": "Benetti et al. (2002)",
    "1999IAUC.7157....4P": "Pearce et al. (1999)",
    "https://www.wis-tns.org": "Transient Name Server",
}

# Filter tables (the catalog's own, same lookup as slsne.utils.define_filters)
FILTER_REFERENCE = os.path.join(CATALOG_DIR, "filter_reference.txt")
GENERIC_REFERENCE = os.path.join(CATALOG_DIR, "generic_reference.txt")

# Magnitude system in the files -> OTTER raw_units
SYSTEM_TO_UNITS = {"AB": "mag(AB)", "Vega": "mag(Vega)"}

# ----------------------------------------------------------------------------------


def default_name(name):
    """2018lfe -> SN2018lfe, 1991D -> SN1991D, PS110ahf -> PS1-10ahf (the catalog
    drops the hyphen of PS1 Medium Deep names); other survey names unchanged."""
    if name[:4].isdigit() and len(name) <= 8:
        return "SN" + name
    if re.fullmatch(r"PS1\d{2}[a-z]+", name):
        return "PS1-" + name[3:]
    return name


def read_catalog():
    cat = pd.read_csv(
        os.path.join(CATALOG_DIR, "sne_data.txt"), sep=r"\s+", dtype={"Name": str}
    )
    if NAMES is not None:
        missing = sorted(set(NAMES) - set(cat.Name))
        if missing:
            raise SystemExit(f"Not in sne_data.txt: {missing}")
        cat = cat[cat.Name.isin(NAMES)]
    return cat.reset_index(drop=True)


def read_filter_tables():
    """(Filter, Telescope, Instrument, System) -> (Cenwave [A], Zeropoint [Jy]),
    with "Generic" entries filled from generic_reference.txt like the slsne code."""
    gen = pd.read_csv(GENERIC_REFERENCE, sep=r"\s+", dtype=str)
    generic = {
        (r.Filter, r.System): (float(r.Cenwave), float(r.Zeropoint))
        for r in gen.itertuples()
    }
    ref = pd.read_csv(FILTER_REFERENCE, sep=r"\s+", dtype=str)
    table = {}
    for r in ref.itertuples():
        g = generic.get((r.Filter, r.System))
        cen = g[0] if r.Cenwave == "Generic" and g else r.Cenwave
        zp = g[1] if r.Zeropoint == "Generic" and g else r.Zeropoint
        if cen == "Generic" or zp == "Generic":
            continue
        table[(r.Filter, r.Telescope, r.Instrument, r.System)] = (float(cen), float(zp))
    return table, generic


def known(s):
    """The catalog writes "--" for an unknown telescope or instrument."""
    return s not in ("--", "", None) and not (isinstance(s, float) and pd.isna(s))


def filter_definition(filt, tel, inst, system, table, generic, used):
    """Return the OTTER filter_alias entry for one catalog filter, or None."""
    vals = table.get((filt, tel, inst, system)) or generic.get((filt, system))
    if vals is None:
        return None
    cen, zp = vals
    if known(inst):
        suffix = inst
    elif known(tel):
        suffix = tel
    else:
        suffix = UNKNOWN_FILTER_SUFFIX
    key = f"{filt}.{suffix.lower()}"
    if system == "Vega":
        key += ".vega"
    fdef = {
        "filter_key": key,
        "filter_name": filt,
        "wave_eff": round(cen / 10.0, 3),
        "wave_units": "nm",
        "zp": zp,
        "zp_units": "Jy",
        "zp_system": system,
    }
    # same key but a different filter (e.g. two telescopes, same instrument name)
    if key in used and used[key] != fdef:
        tel_part = tel.lower() if known(tel) else UNKNOWN_FILTER_SUFFIX
        fdef["filter_key"] = f"{filt}.{tel_part}.{suffix.lower()}" + (
            ".vega" if system == "Vega" else ""
        )
    return fdef


def host_subtracted(name, tel, source):
    for t, s in HOST_NOT_SUBTRACTED.get(name, []):
        if t in ("*", tel) and s in ("*", source):
            return False
    return HOST_SUBTRACTED_DEFAULT


def is_reference(s):
    """A bibcode (19 characters, starting with the year) or a URL."""
    return (len(s) == 19 and s[:4].isdigit()) or s.startswith(("http://", "https://"))


def read_photometry(name):
    path = os.path.join(CATALOG_DIR, "photometry", f"{name}.txt")
    if not os.path.exists(path):
        return None
    phot = pd.read_csv(
        path, sep=r"\s+", dtype={"Instrument": str, "Filter": str, "Source": str}
    )
    for col in ("UL", "Ignore"):
        phot[col] = phot[col].astype(str).str.strip().str.lower() == "true"
    if IGNORED_ROWS == "drop":
        phot = phot[~phot.Ignore]
    return phot.reset_index(drop=True)


def photometry_block(cols, rows, with_err, bib, tel, inst, corr_host):
    """One OTTER photometry block from the given row positions of one
    (Source, Telescope, Instrument) group. with_err=False leaves raw_err out (it is
    optional in OTTER) and sets ignore = True on every point."""
    units = [cols["units"][i] for i in rows]
    corr_av = [cols["corr_av"][i] for i in rows]
    block = OrderedDict(
        reference=[bib],
        raw=[cols["values"][i] for i in rows],
    )
    if with_err:
        block["raw_err"] = [cols["err"][i] for i in rows]
    block.update(
        raw_units=units if len(set(units)) > 1 else units[0],
        filter_key=[cols["keys"][i] for i in rows],
        obs_type="uvoir",
        date=[cols["dates"][i] for i in rows],
        date_format="mjd",
        upperlimit=[cols["ul"][i] for i in rows],
        corr_k=False,
        corr_s=False,
        corr_av=corr_av if any(corr_av) else False,
        corr_host=corr_host,
        corr_hostav=False,
    )
    if known(tel):
        block["telescope"] = tel
    if known(inst):
        block["instrument"] = inst
    if not with_err:
        block["ignore"] = [True] * len(rows)
    elif IGNORED_ROWS == "flag":
        ign = [cols["ignore"][i] for i in rows]
        if any(ign):
            block["ignore"] = ign
    return block


def build_record(row, phot, filter_tables):
    """Return (record dict, list of problems, list of warnings). Problems stop the
    write; warnings are only printed."""
    problems, warnings = [], []
    table, generic = filter_tables
    name = default_name(row.Name)
    cat_ref = [CATALOG_BIBCODE]
    refs_used = [CATALOG_BIBCODE]

    rec = OrderedDict()
    rec["schema_version"] = {
        "value": "0",
        "comment": f"SLSN-I catalog ({CATALOG_BIBCODE}) via slsn_catalog_to_otter.py",
    }
    rec["name"] = {
        "default_name": name,
        "alias": [{"value": name, "reference": cat_ref}]
        # PS1-MDS objects also keep the catalog's hyphenless name
        + ([{"value": row.Name, "reference": cat_ref}] if "-" in name else []),
    }
    rec["coordinate"] = [
        {
            "ra": float(row.RA_deg),
            "dec": float(row.DEC_deg),
            "ra_units": "deg",
            "dec_units": "deg",
            "coordinate_type": "equatorial",
            "reference": cat_ref,
            "computed": False,
            "default": True,
        }
    ]
    rec["distance"] = [
        {
            "value": float(row.Redshift),
            "distance_type": "redshift",
            "reference": cat_ref,
            "computed": False,
            "default": True,
        }
    ]

    if row.Quality not in QUALITY_TO_CONFIDENCE:
        problems.append(f"Quality '{row.Quality}' not in QUALITY_TO_CONFIDENCE")
    confidence = QUALITY_TO_CONFIDENCE.get(row.Quality, 2)
    if row.Name in CONFIDENCE_OVERRIDES:
        confidence = CONFIDENCE_OVERRIDES[row.Name][0]
    rec["classification"] = {
        "value": [
            {
                "object_class": "SLSN-I",
                "confidence": confidence,
                "reference": cat_ref,
                "default": True,
            }
        ]
    }

    rec["date_reference"] = []
    for col, dtype in (("Explosion", "explosion"), ("Peak", "peak")):
        val = row[col]
        if pd.notna(val):
            rec["date_reference"].append(
                {
                    "value": float(val),
                    "date_format": "mjd",
                    "date_type": dtype,
                    "reference": cat_ref,
                    "computed": True,
                    "default": True,
                }
            )

    if phot is not None and len(phot) > 0:
        rec["photometry"] = []
        filters_used = OrderedDict()
        for (source, tel, inst), grp in phot.groupby(
            ["Source", "Telescope", "Instrument"], sort=False
        ):
            bib = SOURCE_TO_BIBCODE.get(source, source)
            if not is_reference(bib):
                problems.append(
                    f"Source {source!r} needs an entry in SOURCE_TO_BIBCODE"
                )

            keys = []
            for filt, system in zip(grp.Filter, grp.System):
                fdef = filter_definition(
                    filt, tel, inst, system, table, generic, filters_used
                )
                if fdef is None:
                    problems.append(
                        f"no filter table entry for {filt!r} {tel!r} {inst!r} {system}"
                    )
                    keys.append(None)
                    continue
                keys.append(fdef["filter_key"])
                filters_used[fdef["filter_key"]] = fdef

            bad = set(grp.System) - set(SYSTEM_TO_UNITS)
            if bad:
                problems.append(f"unknown System {bad} for {source}/{tel}")
            units = [SYSTEM_TO_UNITS.get(s, "mag(AB)") for s in grp.System]

            # Raw (not MW-corrected) wherever it exists; otherwise Mag
            raw_vals = pd.to_numeric(grp.Raw, errors="coerce")
            mag_vals = pd.to_numeric(grp.Mag, errors="coerce")
            use_raw = raw_vals.notna().tolist()
            values = [
                float(r) if ok else float(m)
                for r, m, ok in zip(raw_vals, mag_vals, use_raw)
            ]
            corr_av = [not ok for ok in use_raw]

            ul = grp.UL.tolist()
            mag_err = pd.to_numeric(grp.MagErr, errors="coerce").tolist()
            # Detections with no usable error (NaN, or <= 0) go into their own block
            # with no raw_err and ignore = True (see the settings above).
            no_err = [
                (not u) and not (pd.notna(e) and e > 0) for e, u in zip(mag_err, ul)
            ]
            err = [UPPER_LIMIT_ERR if is_ul else e for e, is_ul in zip(mag_err, ul)]
            common = dict(
                bib=bib,
                tel=tel,
                inst=inst,
                corr_host=host_subtracted(row.Name, tel, source),
            )
            cols = dict(
                values=values,
                err=err,
                units=units,
                keys=keys,
                dates=[float(x) for x in grp.MJD],
                ul=ul,
                corr_av=corr_av,
                ignore=grp.Ignore.tolist(),
            )
            good = [i for i, b in enumerate(no_err) if not b]
            no_err_rows = [i for i, b in enumerate(no_err) if b]
            if good:
                rec["photometry"].append(
                    photometry_block(cols, good, with_err=True, **common)
                )
            if no_err_rows:
                rec["photometry"].append(
                    photometry_block(cols, no_err_rows, with_err=False, **common)
                )
                warnings.append(
                    f"{len(no_err_rows)} detections with no MagErr or MagErr <= 0 in "
                    f"{source}/{tel}: separate block, no raw_err, ignore = True"
                )
            if bib not in refs_used:
                refs_used.append(bib)
            if any(corr_av):
                warnings.append(
                    f"{sum(corr_av)} rows in {source}/{tel} have no Raw; used Mag"
                )
        rec["filter_alias"] = list(filters_used.values())

    unnamed = [r for r in refs_used if r not in REFERENCE_NAMES]
    if unnamed:
        warnings.append(f"no REFERENCE_NAMES entry (bibcode shown instead): {unnamed}")
    rec["reference_alias"] = [
        {"name": r, "human_readable_name": REFERENCE_NAMES.get(r, r)} for r in refs_used
    ]

    # same spec_classed / unambiguous logic OTTER uses everywhere else
    rec = dict(Transient._derive_classification_flags(Transient(dict(rec))))
    return rec, problems, warnings


def extra_checks(rec):
    """Checks the OTTER schema doesn't do itself."""
    problems = []
    fkeys = {f["filter_key"] for f in rec.get("filter_alias", [])}
    refs = {r["name"] for r in rec["reference_alias"]}
    for i, p in enumerate(rec.get("photometry", [])):
        n = len(p["raw"])
        for k in ("raw_err", "filter_key", "date", "upperlimit"):
            v = p.get(k)
            if isinstance(v, list) and len(v) != n:
                problems.append(
                    f"photometry[{i}].{k} has {len(v)} entries, raw has {n}"
                )
        for k in set(
            p["filter_key"] if isinstance(p["filter_key"], list) else [p["filter_key"]]
        ):
            if k not in fkeys:
                problems.append(
                    f"photometry[{i}] uses filter_key {k!r} with no filter_alias"
                )
        for r in p["reference"]:
            if r not in refs:
                problems.append(f"photometry[{i}] reference {r} not in reference_alias")
    return problems


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    cat = read_catalog()
    filter_tables = read_filter_tables()
    n_ok = n_skipped = 0
    for _, row in cat.iterrows():
        name = default_name(row.Name)
        if row.Quality not in INCLUDE_QUALITIES:
            print(f"not converted {name}: Quality {row.Quality}")
            continue
        phot = read_photometry(row.Name)
        rec, problems, warnings = build_record(row, phot, filter_tables)
        try:
            OtterSchema.model_validate(rec)
        except Exception as e:  # pydantic ValidationError
            problems.append(f"OTTER schema: {e}")
        problems += extra_checks(rec)

        if problems:
            print(f"SKIPPED {name}:")
            for p in dict.fromkeys(problems):
                print(f"    - {p}")
            n_skipped += 1
            continue

        outpath = os.path.join(OUTPUT_DIR, f"{name}.json")
        with open(outpath, "w") as f:
            json.dump(rec, f, indent=2, allow_nan=False)
        blocks = rec.get("photometry", [])
        n_phot = sum(len(p["raw"]) for p in blocks)
        n_ul = sum(sum(p["upperlimit"]) for p in blocks)
        n_ign = sum(sum(p.get("ignore", [])) for p in blocks)
        print(
            f"wrote {outpath}  ({len(blocks)} photometry blocks, {n_phot} points, "
            f"{n_ul} upper limits, {n_ign} flagged ignore)"
        )
        for w in warnings:
            print(f"    note: {w}")
        n_ok += 1
    print(
        f"\n{n_ok} written, {n_skipped} skipped (of {len(cat)} selected) "
        f"-> {OUTPUT_DIR}"
    )


if __name__ == "__main__":
    main()
