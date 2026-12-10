"""CRSP-Compustat link (CCM) + Fama-French / Pastor-Stambaugh factor series.
Francesco Nicolai & Simona Risteska
"""
import config as C
import pull

# CRSP-Compustat Merged link history (gvkey <-> permno)
pull.pull_whole(
    "ccm.ccmxpf_lnkhist",
    "select gvkey, lpermno, lpermco, linktype, linkprim, liid, linkdt, linkenddt "
    "from crsp_a_ccm.ccmxpf_lnkhist "
    "where linktype in ('LU','LC','LD','LF','LN','LO','LS','LX') "
    "order by gvkey, linkdt",
    C.DATA / "ccm" / "ccmxpf_lnkhist.parquet",
)

# Fama-French 3-factor + momentum (monthly) and 5-factor (monthly)
pull.pull_whole("ff.factors_monthly",
                "select * from ff.factors_monthly order by date",
                C.DATA / "ff" / "factors_monthly.parquet")
pull.pull_whole("ff.fivefactors_monthly",
                "select * from ff.fivefactors_monthly order by date",
                C.DATA / "ff" / "fivefactors_monthly.parquet")
# Pastor-Stambaugh liquidity factor (monthly)
pull.pull_whole("ff.liq_ps",
                "select * from ff.liq_ps order by date",
                C.DATA / "ff" / "liq_ps.parquet")

print("ccm_ff DONE")
