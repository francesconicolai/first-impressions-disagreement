"""IBES reported quarterly EPS actuals, for the earnings-surprise (fundamental
news) measure used in the non-informational-disagreement test. Unadjusted EPS,
quarterly periodicity, with an announcement date. Matched to the fpi=6 quarterly
consensus (already in statsumu_epsus.parquet) in build/h02_earnings_surprise.py.

Francesco Nicolai & Simona Risteska
"""
import config as C
import pull

D = C.DATA / "ibes"

pull.pull_whole(
    "ibes.actu_epsus",
    "select " + ", ".join(C.ACTU_COLS) +
    " from ibes.actu_epsus where measure='EPS' and pdicity='QTR' "
    "and anndats is not null and value is not null order by ticker, pends",
    D / "actu_epsus.parquet",
)

print("ibes actuals DONE")
