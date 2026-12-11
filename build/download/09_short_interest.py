"""Compustat short interest (sec_shortint), for the short-sale-constraint proxy
in the conditional-Miller robustness. Semimonthly split-adjusted short interest by
gvkey. Output: compustat/sec_shortint.parquet.
Francesco Nicolai & Simona Risteska
"""
import config as C
import pull

pull.pull_whole(
    "comp.sec_shortint",
    "select gvkey, iid, datadate, shortint, shortintadj, splitadjdate from comp.sec_shortint "
    "where shortint is not null or shortintadj is not null order by gvkey, iid, datadate",
    C.DATA / "compustat" / "sec_shortint.parquet",
)
print("short interest DONE")
