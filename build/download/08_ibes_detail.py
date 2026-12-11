"""One-session download of the IBES analyst-level detail files (single DUO push).

 - ibes.det_epsus : (a) analyst-firm coverage span, aggregated on the server over
                    every forecast horizon (first and last forecast date per
                    ticker-analyst), and (b) the FY1 (fpi = '1') forecast detail
 - ibes.ptgdet    : price-target detail (1999 onward)
 - ibes.recddet   : recommendation detail (1993 onward)

Exactly ONE psycopg2 connection is opened, to a single resolved address, with a
connect timeout. On any error the script logs the error, closes, and exits; it
never reconnects, so at most one DUO push is ever sent. Credentials come from
the pgpass file and are never printed or logged. Results stream to parquet in
chunks. Output: <DATA>/ibes/{analyst_firm_span,det_epsus_fy1,ptgdet,recddet}.parquet

Francesco Nicolai & Simona Risteska
"""
import os
import sys
import json
import time
import socket
import pathlib
import datetime as dt
from decimal import Decimal

import psycopg2
import pyarrow as pa
import pyarrow.parquet as pq

HOME = pathlib.Path(os.path.expanduser("~"))
os.environ.setdefault("PGPASSFILE", str(HOME / ".pgpass"))
USER = os.environ.get("WRDS_USER", "").strip()
if not USER:
    raise RuntimeError("WRDS_USER is not set. Set WRDS_USER to your WRDS username (see replication/build/README.md).")
HOST, PORT, DB = "wrds-pgdata.wharton.upenn.edu", 9737, "wrds"
_DATA_ENV = os.environ.get("MF_DATA_ROOT", "").strip()
if not _DATA_ENV:
    raise RuntimeError("MF_DATA_ROOT is not set. Set MF_DATA_ROOT to your local data directory.")
DATA = pathlib.Path(_DATA_ENV)
OUT = DATA / "ibes"
OUT.mkdir(parents=True, exist_ok=True)
MANIFEST = DATA / "_manifest.jsonl"
LOG = pathlib.Path(__file__).with_name("07c_ibes_detail.log")
CHUNK = 250_000
T0 = time.time()


def log(msg):
    line = f"[{time.time() - T0:7.1f}s] {msg}"
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def manifest(rec):
    rec["ts"] = dt.datetime.now().isoformat(timespec="seconds")
    with open(MANIFEST, "a") as f:
        f.write(json.dumps(rec, default=str) + "\n")


def connect_once():
    addrs = sorted({a[4][0] for a in socket.getaddrinfo(HOST, PORT, socket.AF_INET)})
    hostaddr = addrs[0]
    log(f"opening the single connection to {HOST} ({hostaddr}) as {USER}; one DUO push expected now")
    conn = psycopg2.connect(host=HOST, hostaddr=hostaddr, port=PORT, dbname=DB, user=USER,
                            sslmode="require", connect_timeout=150,
                            application_name="mf_learning_ibes_detail")
    conn.set_session(readonly=True, autocommit=False)
    log("connected")
    return conn


def describe(conn, lib, tab):
    with conn.cursor() as c:
        c.execute("select column_name, data_type from information_schema.columns "
                  "where table_schema = %s and table_name = %s order by ordinal_position", (lib, tab))
        rows = c.fetchall()
    conn.rollback()
    return {r[0]: r[1] for r in rows}


PG2PA = {
    "numeric": pa.float64(), "double precision": pa.float64(), "real": pa.float64(),
    "integer": pa.int64(), "bigint": pa.int64(), "smallint": pa.int64(),
    "date": pa.date32(), "timestamp without time zone": pa.timestamp("us"),
    "time without time zone": pa.string(),
}


def arrow_schema(names, types):
    return pa.schema([(n, PG2PA.get(types.get(n, "text"), pa.string())) for n in names])


def to_column(values, typ):
    if typ == pa.float64():
        return pa.array([float(v) if isinstance(v, Decimal) else v for v in values], type=typ)
    if typ == pa.string():
        return pa.array([None if v is None else str(v) for v in values], type=typ)
    return pa.array(values, type=typ)


def stream(conn, name, sql, outpath, types):
    outpath = pathlib.Path(outpath)
    t0 = time.time()
    log(f"[pull] {name} -> {outpath.name}")
    writer, n, schema = None, 0, None
    with conn.cursor(name=f"c_{name}") as cur:
        cur.itersize = CHUNK
        cur.execute(sql)
        while True:
            rows = cur.fetchmany(CHUNK)
            if not rows:
                break
            if schema is None:
                names = [d[0] for d in cur.description]
                schema = arrow_schema(names, types)
                writer = pq.ParquetWriter(outpath, schema, compression="snappy")
            cols = list(zip(*rows))
            tbl = pa.table({f.name: to_column(list(cols[i]), f.type) for i, f in enumerate(schema)}, schema=schema)
            writer.write_table(tbl)
            n += len(rows)
            if n % (CHUNK * 8) == 0:
                log(f"  {name}: {n:,} rows ({time.time() - t0:.0f}s)")
    conn.rollback()
    if writer is not None:
        writer.close()
    log(f"[done] {name}: {n:,} rows in {time.time() - t0:.0f}s")
    manifest({"name": f"ibes.{name}", "rows": n, "out": str(outpath), "secs": round(time.time() - t0, 1)})
    return n


def pick(available, wanted):
    return [c for c in wanted if c in available]


def main():
    try:
        conn = connect_once()
    except Exception as e:
        log(f"CONNECTION FAILED, not retrying: {type(e).__name__}: {str(e).strip()}")
        return 2
    try:
        det = describe(conn, "ibes", "det_epsus")
        ptg = describe(conn, "ibes", "ptgdet")
        rec = describe(conn, "ibes", "recddet")
        log(f"det_epsus columns: {', '.join(det)}")
        log(f"ptgdet columns: {', '.join(ptg)}")
        log(f"recddet columns: {', '.join(rec)}")

        # (1) analyst-firm coverage span over every horizon, aggregated on the server
        span_types = {"ticker": "text", "analys": "numeric", "first_ann": "date", "last_ann": "date",
                      "first_ann_fy1": "date", "n_fcst": "bigint", "n_fy1": "bigint"}
        stream(conn, "analyst_firm_span",
               "select ticker, analys, min(anndats) as first_ann, max(anndats) as last_ann, "
               "min(case when fpi = '1' then anndats end) as first_ann_fy1, "
               "count(*) as n_fcst, sum(case when fpi = '1' then 1 else 0 end) as n_fy1 "
               "from ibes.det_epsus where anndats >= '1976-01-01' and analys is not null "
               "group by ticker, analys", OUT / "analyst_firm_span.parquet", span_types)

        # (2) recommendation detail
        rc = pick(rec, ["ticker", "cusip", "oftic", "estimid", "analys", "ereccd", "etext", "emaskcd",
                        "ireccd", "itext", "amaskcd", "anndats", "anntims", "actdats", "revdats", "usfirm"])
        stream(conn, "recddet", f"select {', '.join(rc)} from ibes.recddet where anndats >= '1993-01-01'",
               OUT / "recddet.parquet", rec)

        # (3) price-target detail
        pc = pick(ptg, ["ticker", "cusip", "oftic", "estimid", "analys", "horizon", "value", "curr", "estcur",
                        "anndats", "anntims", "actdats", "usfirm", "amaskcd"])
        stream(conn, "ptgdet", f"select {', '.join(pc)} from ibes.ptgdet where anndats >= '1999-01-01'",
               OUT / "ptgdet.parquet", ptg)

        # (4) FY1 EPS forecast detail
        dc = pick(det, ["ticker", "cusip", "oftic", "estimator", "analys", "pdf", "fpi", "measure", "value",
                        "fpedats", "revdats", "anndats", "anntims", "actual", "anndats_act", "curr_act", "usfirm"])
        stream(conn, "det_epsus_fy1",
               f"select {', '.join(dc)} from ibes.det_epsus where fpi = '1' and anndats >= '1980-01-01'",
               OUT / "det_epsus_fy1.parquet", det)
    except Exception as e:
        log(f"QUERY FAILED, stopping without reconnecting: {type(e).__name__}: {str(e).strip()}")
        try:
            conn.close()
        except Exception:
            pass
        return 3
    conn.close()
    log("session closed; ALL DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
