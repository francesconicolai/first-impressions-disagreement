"""Thomson Reuters s12 mutual-fund holdings (the core holdings panel) + fund names.
Pulled one year at a time (1980-2025) into tr_s12/s12_YYYY.parquet.
Francesco Nicolai & Simona Risteska
"""
import config as C
import pull

D = C.DATA / "tr_s12"

# fund name / id history (small)
pull.pull_whole("tr.s12names",
                "select * from tr_mutualfunds.s12names order by fundno",
                D / "s12names.parquet")

# fund-level type1 (assets, rdate/fdate mapping) (small-ish)
pull.pull_whole("tr.s12type1",
                "select * from tr_mutualfunds.s12type1 order by fundno, fdate",
                D / "s12type1.parquet")

# the holdings panel (large) -- by year
pull.pull_by_year("tr.s12", "tr_mutualfunds", "s12", "fdate", C.S12_COLS,
                  D / "holdings", "s12", C.HOLDINGS_START, C.YEAR_END)

print("tr_s12 DONE")
