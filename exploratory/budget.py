"""Exploratory: uncertainty budget of the 14-day mean difference, and how the uncertainty falls with the comparison time (Table 6, Sections 6.1 and 6.2).

1. From the official tables: the past windows of every station-year are divided into their mean, an annual wave, and the scatter that
   remains. The exponent of u(N) is fitted at every location.
2. From the data files, for the judged windows, with nothing else changed:
     rounding  all neighbors are rounded once more to 1 F and then to 0.1 C; change of D, root mean square
     time      all neighbors are moved by 15 minutes in the judged year; change of D, root mean square
     sensors   sensitivity coefficient of every neighbor (change of D if this neighbor alone reads 1 C higher in the judged year)
Data: the files of the second test.
  python budget.py KEEP_CLOSED_*.zip
"""
import argparse, sys, warnings
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from common import NEW, files, parallel, t2, table

first, KEY = t2.first, t2.KEY


def one(job):
    unit, ids = job; keep = {s: DATA.T[s].copy() for s in ids}; judged = DATA.year == unit["years"][2]
    compare = lambda: t2.Comparison(DATA, CLOCK, unit["station"], ids, unit["years"], S, F)
    rms = lambda d: float(np.sqrt(np.nanmean(d ** 2)))
    c = compare(); D = c.judged(14)[:, 0]; w = np.array([np.nanmean(c.effect[0][j]) for j in range(len(ids))])
    row = {k: unit[k] for k in KEY} | {"neighbors": len(ids), "coefficients_root_sum_square": float(np.sqrt((w ** 2).sum())), "coefficients_sum": float(-w.sum())}
    for s in ids: DATA.T[s] = np.round((np.round(keep[s] * 9 / 5 + 32) - 32) * 5 / 9, 1)
    row["rounding"] = rms(compare().judged(14)[:, 0] - D)
    for s in ids:
        v, before = keep[s].copy(), np.append(np.nan, keep[s][:-1]); DATA.T[s] = np.where(judged & np.isfinite(before), v + (before - v) * .25, v)
    row["time"] = rms(compare().judged(14)[:, 0] - D)
    for s in ids: DATA.T[s] = keep[s]
    return row


def parts_of_the_past(windows):
    """Mean squares of the past 14-day windows: change from year to year, annual wave, scatter that remains, and all together."""
    rows, w = [], windows[(windows.N == 14) & (windows.part == "past")]
    for key, q in w.groupby(KEY):
        q = q.dropna(subset=["D"]); x = 2 * np.pi * (q.window.values + .5) * 14 / 365.25; X = np.column_stack([np.ones(len(q)), np.cos(x), np.sin(x)])
        b = np.linalg.lstsq(X, q.D.values, rcond=None)[0]; wave, rest = X[:, 1:] @ b[1:], q.D.values - X @ b
        rows.append(dict(zip(KEY, key)) | {"change": b[0] ** 2, "season": np.mean(wave ** 2) + 2 * b[0] * np.mean(wave), "scatter": np.mean(rest ** 2), "all": np.mean(q.D ** 2)})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="+"); p.add_argument("--results"); p.add_argument("--out", default=NEW); a = p.parse_args()
    zips = files(a.zips); S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json"); DATA = first.Data(zips, F, 2021); CLOCK = t2.Clock(DATA.hours)
    q = pd.DataFrame(parallel(one, [(u, i) for u in t2.units(DATA, S, t2.kinds(zips)) for i in [t2.neighbours(DATA, u, S, F)[0]] if len(i) >= 3]))
    q = q.merge(parts_of_the_past(table("windows", a.results)), on=KEY); out = Path(a.out); out.mkdir(exist_ok=True); q.to_csv(out / "budget.csv", index=False)
    ST = table("stations", a.results); ok = ST[ST.supported]; g = q.groupby("location").mean(numeric_only=True)
    print(f"{len(q)} station-years at {len(g)} locations\n\nTable 6: 14 days, C            median location   root mean square")
    for name, k in (("Change from year to year", "change"), ("Season", "season"), ("Weather and noise, scatter", "scatter"), ("Combined, u(14)", "all")): print(f"{name:30s}{np.sqrt(g[k].median()):10.2f}{np.sqrt(g[k].mean()):19.2f}")
    sq = lambda k, f=1.: (q[k] ** 2).groupby(q.location).mean() * f
    for name, v in (("Rounding of the neighbors", sq("rounding")), ("Time difference of 15 minutes", sq("time")), ("Sensors, 0.1 C in each", sq("coefficients_root_sum_square", .01))): print(f"{name:30s}{np.sqrt(v.median()):10.3f}{np.sqrt(v.mean()):19.3f}")
    k = ["change", "season", "scatter"]; m, r = 100 * g[k].div(g["all"], axis=0).mean(), 100 * g[k].mean() / g[k].mean().sum()
    print("\nshares of the variance, mean of the shares of all locations:", m.round(0).to_dict()); print("shares of the variance, from the root mean squares:", r.round(0).to_dict())
    print("sensitivity coefficients: root sum of squares %.2f (median location), sum %.2f (mean)" % (np.sqrt(sq("coefficients_root_sum_square").median()), g.coefficients_sum.mean()))
    N = S["windows_days"]; u = ok.groupby("location")[[f"u{n}" for n in N]].mean(); e = np.array([np.polyfit(np.log(N), np.log(x), 1)[0] for x in u.values])
    print("u(N) follows N to the power %.2f (median location; quartiles %.2f and %.2f): twice the days lower it by %.0f%%, independent days would by %.0f%%" % (np.median(e), *np.percentile(e, [25, 75]), 100 * (1 - 2 ** np.median(e)), 100 * (1 - 2 ** -.5)))
