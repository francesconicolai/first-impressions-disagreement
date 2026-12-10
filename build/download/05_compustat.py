"""Compustat annual fundamentals (targeted characteristic subset) + company header.
Francesco Nicolai & Simona Risteska
"""
import config as C
import pull

D = C.DATA / "compustat"
cols = ", ".join(C.FUNDA_COLS)

pull.pull_whole(
    "comp.funda",
    f"select {cols} from comp.funda "
    f"where indfmt='INDL' and datafmt='STD' and popsrc='D' and consol='C' "
    f"and datadate >= '{C.COMP_START}' order by gvkey, datadate",
    D / "funda.parquet",
)

pull.pull_whole(
    "comp.company",
    "select gvkey, conm, cik, sic, naics, gsector, ggroup, gind, gsubind, "
    "incorp, loc, ipodate, dldte, fic, costat from comp.company",
    D / "company.parquet",
)

print("compustat DONE")
