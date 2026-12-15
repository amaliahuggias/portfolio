# Requires flights.csv from nycflights13, pandas, polars, numpy
import pandas as pd
import polars as pl
from pandas.testing import assert_frame_equal
from statistics import median
from timeit import repeat

def polars_summary(frame):
    return (frame.select("carrier", "arr_delay").drop_nulls(subset=["arr_delay"])
            .with_columns((pl.col("arr_delay") > 15).alias("late"))
            .group_by("carrier").agg(pl.len().alias("n"), pl.col("arr_delay").mean().alias("mean_delay"), pl.col("arr_delay").std().alias("sd_delay"), (pl.col("late").mean()*100).alias("late_pct")).sort("carrier"))
def pandas_run():
    d=pd.read_csv("flights.csv",usecols=["carrier","arr_delay"]).dropna(subset=["arr_delay"])
    d["late"]=(d.arr_delay>15)*100
    return d.groupby("carrier",as_index=False).agg(n=("arr_delay","size"),mean_delay=("arr_delay","mean"),sd_delay=("arr_delay","std"),late_pct=("late","mean")).sort_values("carrier").reset_index(drop=True)
def eager_run():
    return polars_summary(pl.read_csv("flights.csv",columns=["carrier","arr_delay"]))
def lazy_run():
    return polars_summary(pl.scan_csv("flights.csv")).collect()
if __name__ == "__main__":
    expected=pandas_run()
    for run in (eager_run,lazy_run):
        assert_frame_equal(expected,pd.DataFrame(run().to_dict(as_series=False)),check_dtype=False,rtol=1e-8,atol=1e-8)
    for run in (pandas_run,eager_run,lazy_run):
        print(run.__name__,median(repeat(run,number=1,repeat=5)))
