"""CRSP Mutual Fund database: headers, style, fees, monthly TNA/return/NAV,
summary (asset composition), and the fundno<->portno map.
Francesco Nicolai & Simona Risteska
"""
import config as C
import pull

D = C.DATA / "crsp_mf"

pull.pull_whole("crsp_mf.fund_hdr",
                "select * from crsp_q_mutualfunds.fund_hdr",
                D / "fund_hdr.parquet")

pull.pull_whole("crsp_mf.fund_style",
                "select * from crsp_q_mutualfunds.fund_style",
                D / "fund_style.parquet")

pull.pull_whole("crsp_mf.fund_fees",
                "select * from crsp_q_mutualfunds.fund_fees",
                D / "fund_fees.parquet")

pull.pull_whole("crsp_mf.monthly_tna_ret_nav",
                "select crsp_fundno, caldt, mtna, mret, mnav "
                "from crsp_q_mutualfunds.monthly_tna_ret_nav order by crsp_fundno, caldt",
                D / "monthly_tna_ret_nav.parquet")

pull.pull_whole("crsp_mf.fund_summary",
                "select * from crsp_q_mutualfunds.fund_summary",
                D / "fund_summary.parquet")

pull.pull_whole("crsp_mf.portnomap",
                "select * from crsp_q_mutualfunds.portnomap",
                D / "portnomap.parquet")

pull.pull_whole("crsp_mf.crsp_portno_map",
                "select * from crsp_q_mutualfunds.crsp_portno_map",
                D / "crsp_portno_map.parquet")

print("crsp_mf DONE")
