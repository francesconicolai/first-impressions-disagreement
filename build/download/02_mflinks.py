"""MFLINKS: WFICN crosswalks. mfl.mflink1 (WFICN <-> Thomson fundno),
mfl.mflink2 (WFICN <-> CRSP crsp_fundno), mfl.mflink3 (combined).
Francesco Nicolai & Simona Risteska
"""
import config as C
import pull
import wrds_io as w

for tab in ("mflink1", "mflink2", "mflink3"):
    pull.pull_whole(f"mfl.{tab}", f"select * from mfl.{tab}",
                    C.DATA / "mflinks" / f"{tab}.parquet")

# quick peek at columns recovered
for tab in ("mflink1", "mflink2"):
    print(tab, "cols:", ", ".join(w.describe("mfl", tab)["column_name"]))
print("mflinks DONE")
