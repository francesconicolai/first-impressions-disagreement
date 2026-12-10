"""Central config for the MF-Learning WRDS download: paths, date window, column sets.
Francesco Nicolai & Simona Risteska
"""
import os
import pathlib

_DATA_ENV = os.environ.get("MF_DATA_ROOT", "").strip()
DATA = pathlib.Path(_DATA_ENV) if _DATA_ENV else pathlib.Path("/path/to/MF_Learning")

# Sample window. Holdings (s12/s34) start 1980Q1 on WRDS; pull characteristics a
# few years earlier so lagged firm/returns variables are available at 1980 holdings.
HOLDINGS_START = 1980
CRSP_START = "1978-01-01"      # monthly stock returns (lags for momentum etc.)
COMP_START = "1975-01-01"      # annual fundamentals (lagged book equity etc.)
YEAR_END = 2025                 # inclusive; WRDS s12/s34 reach 2025-12

# ---- Compustat funda: targeted characteristic subset (from the 949-col table) ----
FUNDA_COLS = [
    # identifiers / filters
    "gvkey", "datadate", "fyear", "fyr", "tic", "cusip", "conm",
    "indfmt", "datafmt", "popsrc", "consol", "curcd", "sich", "naicsh", "cik",
    # size / balance sheet
    "at", "lt", "seq", "ceq", "txditc", "pstkl", "pstkrv", "pstk", "mib",
    "che", "act", "lct", "ppent", "ppegt", "invt", "rect", "ap", "dltt", "dlc",
    "intan", "gdwl",
    # flows / income
    "sale", "revt", "cogs", "xsga", "gp", "oiadp", "oibdp", "ebit", "ebitda",
    "ni", "ib", "dp", "txt", "xint", "capx", "xrd", "dvc", "dv", "re",
    # per-share / market
    "csho", "ajex", "prcc_f", "emp",
]

# ---- CRSP monthly stock file: subset ----
MSF_COLS = ["permno", "permco", "date", "ret", "retx", "prc", "vol", "shrout",
            "cfacpr", "cfacshr", "altprc", "hexcd", "hsiccd", "cusip"]

# ---- CRSP stocknames (clean identifier history) ----
STOCKNAMES_COLS = ["permno", "namedt", "nameenddt", "shrcd", "exchcd", "siccd",
                   "ncusip", "ticker", "comnam", "shrcls", "permco", "hexcd", "cusip"]

# CRSP delisting record: dlret is compounded into the delisting month by b03;
# the reorganization identifiers are pulled with the standard delisting fields.
MSEDELIST_COLS = ["permno", "dlstdt", "dlstcd", "dlret", "dlretx",
                  "nwperm", "nwcomp"]

# ---- Thomson s12 (mutual-fund holdings) ----
S12_COLS = ["fdate", "rdate", "fundno", "fundname", "mgrcoab", "country",
            "cusip", "ticker", "stkname", "shares", "change", "prc",
            "shrout1", "shrout2", "assets", "ioc", "indcode"]

# ---- Thomson s34 (13F institutional holdings) ----
S34_COLS = ["fdate", "rdate", "mgrno", "mgrname", "typecode", "country",
            "cusip", "ticker", "stkname", "shares", "change", "prc",
            "sole", "shared", "no", "shrout1", "shrout2"]

# ---- IBES summary tables (external signals) ----
PTGSUM_COLS = ["ticker", "cusip", "oftic", "statpers", "numest",
               "meanptg", "medptg", "stdev", "ptghigh", "ptglow", "curr"]
STATSUM_COLS = ["ticker", "cusip", "oftic", "statpers", "measure", "fiscalp",
                "fpi", "numest", "numup", "numdown", "medest", "meanest",
                "stdev", "highest", "lowest", "fpedats"]
RECDSUM_COLS = ["ticker", "cusip", "oftic", "statpers", "meanrec", "medrec",
                "numrec", "numup", "numdown", "buypct", "sellpct", "holdpct"]
# ---- IBES actuals (reported EPS, for the earnings surprise) ----
ACTU_COLS = ["ticker", "cusip", "oftic", "pends", "pdicity", "anndats", "value"]

# WRDS account username (set WRDS_USER env var; password via ~/.pgpass, see README)
WRDS_USER = os.environ.get("WRDS_USER", "YOUR_WRDS_USERNAME")
