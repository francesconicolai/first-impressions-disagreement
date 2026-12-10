"""IBES external signals (the manager's 'external data sources'):
 - ptgsumu : analyst price-target consensus  -> implied expected return signal
 - statsumu_epsus : EPS forecast consensus    -> level + dispersion (disagreement)
 - recdsum : recommendation consensus         -> buy/sell tilt
 - ibcrsphist : IBES ticker <-> CRSP permno link
All 'unadjusted' (u) summary files to avoid split-adjustment artefacts.
Francesco Nicolai & Simona Risteska
"""
import config as C
import pull

D = C.DATA / "ibes"

pull.pull_whole(
    "ibes.ptgsumu",
    "select " + ", ".join(C.PTGSUM_COLS) +
    " from ibes.ptgsumu order by ticker, statpers",
    D / "ptgsumu.parquet",
)

# EPS consensus: keep annual + long-term-growth horizons, US firms
pull.pull_whole(
    "ibes.statsumu_epsus",
    "select " + ", ".join(C.STATSUM_COLS) +
    " from ibes.statsumu_epsus where measure='EPS' "
    "order by ticker, statpers, fpi",
    D / "statsumu_epsus.parquet",
)

pull.pull_whole(
    "ibes.recdsum",
    "select " + ", ".join(C.RECDSUM_COLS) +
    " from ibes.recdsum order by ticker, statpers",
    D / "recdsum.parquet",
)

pull.pull_whole(
    "ibes.ibcrsphist",
    "select ticker, permno, ncusip, sdate, edate, score "
    "from wrdsapps_link_crsp_ibes.ibcrsphist order by permno, sdate",
    D / "ibcrsphist.parquet",
)

print("ibes DONE")
