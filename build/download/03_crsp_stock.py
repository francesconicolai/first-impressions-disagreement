"""CRSP stock data: monthly stock file (returns/prices/shares), clean identifier
history (stocknames), delisting returns, and the monthly market index.
Francesco Nicolai & Simona Risteska
"""
import config as C
import pull

D = C.DATA / "crsp_stock"

# monthly stock file -- ~5M rows; pull by year for restartability
pull.pull_by_year("crsp.msf", "crsp_a_stock", "msf", "date", C.MSF_COLS,
                  D / "msf", "msf", int(C.CRSP_START[:4]), 2024)

# identifier history (small)
pull.pull_whole("crsp.stocknames",
                "select " + ", ".join(C.STOCKNAMES_COLS) +
                " from crsp_a_stock.stocknames order by permno, namedt",
                D / "stocknames.parquet")

# delisting returns (small)
pull.pull_whole("crsp.msedelist",
                "select " + ", ".join(C.MSEDELIST_COLS) +
                " from crsp_a_stock.msedelist order by permno, dlstdt",
                D / "msedelist.parquet")

# monthly market index (vwretd/ewretd, sprtrn) -- small, for benchmark
pull.pull_whole("crsp.msi",
                "select date, vwretd, vwretx, ewretd, ewretx, sprtrn, totval, totcnt "
                "from crsp_a_stock.msi order by date",
                D / "msi.parquet")

print("crsp_stock DONE")
