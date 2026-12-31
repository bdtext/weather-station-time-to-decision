"""Exploratory: the three ordinary stations that the paper names as examples. Daily means of the difference from the learned reference,
by day and by night, and the change of the mean difference from every other station of the location against the year before.
Data: the files of the second test.
  python cases.py KEEP_CLOSED_*.zip
"""
import argparse, sys, warnings
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from common import files, t2

first = t2.first
warnings.filterwarnings("ignore")
p = argparse.ArgumentParser(); p.add_argument("zips", nargs="+"); a = p.parse_args()
zips = files(a.zips); S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json")
DATA = first.Data(zips, F, 2021); CLOCK, KINDS = t2.Clock(DATA.hours), t2.kinds(zips)


def differences(loc, station, year):
    """Hourly difference of the station from its learned reference in the judged year, and the other stations of the location."""
    v = DATA.locations[loc]; others = [s for s in sorted(set(v["targets"]) | set(v["neighbours"])) if s != station]
    years = next(tuple(y) for y in S["years"][f"{KINDS[loc]}_locations"] if y[2] == year)
    ids, _ = t2.neighbours(DATA, {"station": station, "years": years, "offered": others}, S, F)
    return pd.Series(t2.Comparison(DATA, CLOCK, station, ids, years, S, F).now[0][0], index=DATA.hours[DATA.year == year]), others


def change(station, other, a, b):
    """Mean difference between two stations in period b minus the same in period a."""
    d = pd.Series(DATA.T[station] - DATA.T[other], index=DATA.hours); return float(d[b[0]:b[1]].mean() - d[a[0]:a[1]].mean())


def show(name, loc, station, a, b, lon):
    e, others = differences(loc, station, int(a[:4])); d = e[a:b].resample("D").mean(); h = (e.index.hour + lon / 15) % 24; night = (h >= 20) | (h < 8); q = e[a:b]
    print(f"\n{name}, {a} to {b}: daily means {d.min():.1f} to {d.max():.1f} C; mean by day {q[~night[e.index.isin(q.index)]].mean():.1f}, by night {q[night[e.index.isin(q.index)]].mean():.1f}")
    one, lead = pd.Timedelta(days=1), pd.Timedelta(days=5)
    print("  five days before:", e[pd.Timestamp(a) - lead:pd.Timestamp(a) - pd.Timedelta(hours=1)].resample("D").mean().round(1).tolist(), "| five days after:", e[pd.Timestamp(b) + one:pd.Timestamp(b) + lead + one - pd.Timedelta(hours=1)].resample("D").mean().round(1).tolist()); return others


show("Cape Canaveral", "FL_Titusville_7_E", "USW00012868", "2023-06-09", "2023-06-28", -80.57)
show("Camilla", "Newton", "USI0000KCXU", "2023-03-19", "2023-03-24", -84.24)
o = show("Charlottesville", "VA_Charlottesville_2_SSE", "USW00093736", "2024-06-22", "2024-12-31", -78.46); s = "USW00093736"
print("  change against the other stations, July to December 2023 to 2024:", {k: round(change(s, k, ("2023-07", "2023-12"), ("2024-07", "2024-12")), 2) for k in o}); print("  January to May 2023 to 2024:", {k: round(change(s, k, ("2023-01", "2023-05"), ("2024-01", "2024-05")), 2) for k in o})
e, _ = differences("VA_Charlottesville_2_SSE", s, 2024); print("  mean difference from the reference, 1 to 21 June: %.2f, 22 June to 31 December: %.2f" % (e["2024-06-01":"2024-06-21"].mean(), e["2024-06-22":].mean()))
