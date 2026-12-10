"""Non-interactive WRDS connection + IO helpers.

Connects directly to the WRDS Postgres server via SQLAlchemy/psycopg2 using the
pgpass file (no interactive username/password prompts). Provides:
  - get_engine()                : cached SQLAlchemy engine
  - q(sql, **params)            : run SQL -> DataFrame
  - q_iter(sql, chunksize)      : stream SQL -> DataFrame chunks
  - list_tables(library)        : tables in a schema
  - describe(library, table)    : column names + types
  - save_parquet(df, path)      : write parquet (snappy)
  - DATA                        : root of the project data store

Francesco Nicolai & Simona Risteska
"""
import os
import pathlib
import sqlalchemy as sa
import pandas as pd

# Point libpq at the existing pgpass (covers both Win and Unix locations).
_HOME = pathlib.Path(os.path.expanduser("~"))
for _cand in (_HOME / ".pgpass",
              pathlib.Path(os.environ.get("APPDATA", "")) / "postgresql" / "pgpass.conf"):
    if _cand.exists():
        os.environ.setdefault("PGPASSFILE", str(_cand))
        break

from config import WRDS_USER
WRDS_HOST = "wrds-pgdata.wharton.upenn.edu"
WRDS_PORT = 9737
WRDS_DB = "wrds"

from config import DATA  # single source of truth for the download root

_engine = None


def get_engine():
    global _engine
    if _engine is None:
        url = sa.URL.create(
            "postgresql+psycopg2",
            username=WRDS_USER,
            host=WRDS_HOST,
            port=WRDS_PORT,
            database=WRDS_DB,
        )
        _engine = sa.create_engine(
            url,
            connect_args={"sslmode": "require"},
            pool_pre_ping=True,
        )
    return _engine


def q(sql, **params):
    with get_engine().connect() as c:
        return pd.read_sql_query(sa.text(sql), c, params=params or None)


def q_iter(sql, chunksize=500_000, **params):
    with get_engine().connect().execution_options(stream_results=True) as c:
        for chunk in pd.read_sql_query(sa.text(sql), c, params=params or None,
                                       chunksize=chunksize):
            yield chunk


def list_tables(library):
    sql = ("select table_name from information_schema.tables "
           "where table_schema = :lib order by table_name")
    return q(sql, lib=library)["table_name"].tolist()


def describe(library, table):
    sql = ("select column_name, data_type from information_schema.columns "
           "where table_schema = :lib and table_name = :tab order by ordinal_position")
    return q(sql, lib=library, tab=table)


def save_parquet(df, path):
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(path, engine="pyarrow", compression="snappy", index=False)
    return path


if __name__ == "__main__":
    print("PGPASSFILE =", os.environ.get("PGPASSFILE"))
    print("SELECT 1 ->", q("select 1 as ok").iloc[0, 0])
    print("crsp_a_stock.msf sample:")
    print(q("select cusip, permno, date, ret, prc, shrout from crsp_a_stock.msf "
            "where permno = 14593 order by date desc limit 3"))
    print("\nConnection OK")
