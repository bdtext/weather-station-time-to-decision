"""Exploratory: where in the day and in the year the uncertainty of the 14-day mean arises, for the median and for the learned reference.

Past check year of every station-year of the second test. For each class of three hours (solar time) and each complete 14-day window,
the mean difference from the reference is taken over the hours of this class; the uncertainty is the root mean square over the windows.
The same is done for night and day hours in winter and summer, and for all hours by the month in which the middle of the window lies.
Stations are grouped by their height above their trusted neighbors.
Data: the files of the second test.
  python night_and_season.py KEEP_CLOSED_*.zip
"""
import argparse, sys, warnings
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from common import NEW, files, parallel, t2, table

first, KEY, H = t2.first, t2.KEY, 336                                             # hours in 14 days
SEASONS = (("winter", (12, 1, 2)), ("summer", (6, 7, 8)))
rms = lambda v: float(np.sqrt(np.mean(np.square(v[np.isfinite(v)])))) if np.isfinite(v).any() else np.nan


def one(job):
    unit, ids = job; rows, me = [], {k: unit[k] for k in KEY}
    y = np.flatnonzero(DATA.year == unit["years"][1]); solar = (DATA.hours.hour.values[y] + DATA.meta[unit["station"]]["lon"] / 15) % 24
    c = t2.Comparison(DATA, CLOCK, unit["station"], ids, unit["years"], S, F); r = first.Reference(DATA, unit["station"], ids, unit["years"], F)
    past = {"learned": (*c.past[0], c.before(14)[0][:, 0]), "median": (r.d2, ~np.isnan(r.d2), r.y2.windows(14)[0])}
    for name, (e, there, full) in past.items():
        x = np.where(there, e, np.nan); m = min(len(x) // H, len(full)); X, T, ok = x[:m * H].reshape(m, H), solar[:m * H].reshape(m, H), np.isfinite(full[:m])
        month = DATA.hours.month.values[y][np.arange(m) * H + H // 2]
        mean = lambda pick: np.where(ok, np.nanmean(np.where(pick, X, np.nan), 1), np.nan)
        row = me | {"reference": name, "all": rms(full[:m])} | {f"h{h:02d}": rms(mean((T >= h) & (T < h + 3))) for h in range(0, 24, 3)}
        dark = (T >= 20) | (T < 8)
        for part, pick in (("night", dark), ("day", ~dark)):
            v = mean(pick); row[part] = rms(v)
            for s, k in SEASONS: row[f"{s}_{part}"] = rms(np.where(np.isin(month, k), v, np.nan))
        rows.append(row | {f"month{k:02d}": np.nanmean(np.where(month == k, full[:m] ** 2, np.nan)) for k in range(1, 13)})          # mean squares, see below
    return rows


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="+"); p.add_argument("--results"); p.add_argument("--out", default=NEW); a = p.parse_args()
    zips = files(a.zips); S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json"); ST = table("stations", a.results)
    DATA = first.Data(zips, F, 2021); CLOCK = t2.Clock(DATA.hours)
    JOBS = [(u, i) for u in t2.units(DATA, S, t2.kinds(zips)) for i in [t2.neighbours(DATA, u, S, F)[0]] if len(i) >= 3]
    q = pd.DataFrame([r for v in parallel(one, JOBS) for r in v])
    q = q.merge(ST[KEY + ["height_above_neighbours_m", "u14", "u14_first_method"]], on=KEY); out = Path(a.out); out.mkdir(exist_ok=True); q.to_csv(out / "night_and_season.csv", index=False)
    cols = [k for k in q if k in ("all", "night", "day") or k[0] == "h" and k[1:].isdigit() or "_" in k and k.split("_")[0] in ("winter", "summer")]
    print("largest difference from the published u14:", max((q[q.reference == "learned"]["all"] - q[q.reference == "learned"].u14).abs().max(), (q[q.reference == "median"]["all"] - q[q.reference == "median"].u14_first_method).abs().max()))
    g = q.groupby(["reference", "location"])[cols + ["height_above_neighbours_m"]].mean(); high = g.height_above_neighbours_m >= S["high_station_m"]; T = []
    for ref in ("median", "learned"):
        for name, pick in (("high", high), ("other", ~high)):
            v = g[pick].loc[ref]; T.append({"reference": ref, "stations": name, "locations": len(v)} | {k: "%.2f (%.2f-%.2f)" % tuple(t2.interval(v[k].dropna(), S)) for k in cols})
    T = pd.DataFrame(T).set_index(["reference", "stations"]).T; print(T.to_string())
    for ref in ("median", "learned"):
        for name, pick in (("high", high), ("other", ~high)):
            v = g[pick].loc[ref]; print(ref, name, "night over day: %.2f (%.2f-%.2f)" % tuple(np.exp(t2.interval(np.log(v.night / v.day), S))), "| winter over summer, night: %.2f (%.2f-%.2f), day: %.2f (%.2f-%.2f)" % (*np.exp(t2.interval(np.log(v.winter_night / v.summer_night).dropna(), S)), *np.exp(t2.interval(np.log(v.winter_day / v.summer_day).dropna(), S))))
    M = [f"month{k:02d}" for k in range(1, 13)]; r = np.sqrt(q.groupby(["reference", "location"])[M].mean()); R = []              # squares averaged over the years of a location, then the root
    for ref in ("median", "learned"):
        for name, pick in (("high", high), ("other", ~high)):
            for k, c in enumerate(M, 1): R.append({"reference": ref, "stations": name, "month": k} | dict(zip(("mean", "low", "high"), t2.interval(r[pick].loc[ref][c].dropna(), S))))
    R = pd.DataFrame(R); R.to_csv(out / "by_month.csv", index=False); print(R.pivot(index=["reference", "stations"], columns="month", values="mean").round(2).to_string())
