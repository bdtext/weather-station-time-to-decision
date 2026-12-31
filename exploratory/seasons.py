"""Exploratory: wrong decisions by season (Section 5.2). 14 days, 1 C. For every judged window: is the station accepted or rejected when it is
healthy, just inside the tolerance, just outside it, or wrong by 2 C (mean of both directions)? The season is that of the middle of the window.
Data: the files of the second test.
  python seasons.py KEEP_CLOSED_*.zip
"""
import argparse, sys, warnings
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from common import NEW, files, parallel, t2

first, KEY, N = t2.first, t2.KEY, 14
CASES = (("healthy", 0), ("inside", .999), ("outside", 1.001), ("twice", 2))
SEASON = dict(zip(range(1, 13), ["winter"] * 2 + ["spring"] * 3 + ["summer"] * 3 + ["autumn"] * 3 + ["winter"]))


def one(job):
    unit, ids = job; c = t2.Comparison(DATA, CLOCK, unit["station"], ids, unit["years"], S, F); W, g, rows = c.judged(N), c.guard(N), []
    month = DATA.hours[DATA.year == unit["years"][2]][(np.arange(len(W)) * N + N // 2) * 24].month
    for case, b in CASES:
        v = [c.decide(W, N, 1., g, s * b) for s in ((1, -1) if b else (1,))]
        rows += [{k: unit[k] for k in KEY} | dict(window=w, season=SEASON[month[w]], case=case, accept=np.mean([x[0][w] for x in v]), reject=np.mean([x[1][w] for x in v])) for w in range(len(W)) if v[0][2][w]]
    return rows


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="+"); p.add_argument("--out", default=NEW); a = p.parse_args()
    zips = files(a.zips); S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json"); DATA = first.Data(zips, F, 2021); CLOCK = t2.Clock(DATA.hours)
    q = pd.DataFrame([r for v in parallel(one, [(u, i) for u in t2.units(DATA, S, t2.kinds(zips)) for i in [t2.neighbours(DATA, u, S, F)[0]] if len(i) >= 3]) for r in v])
    out = Path(a.out); out.mkdir(exist_ok=True); q.to_csv(out / "decisions_by_window.csv", index=False)
    print("% of the judged windows, mean over the locations"); T = {}
    for case, column in (("inside", "reject"), ("outside", "accept"), ("healthy", "accept"), ("twice", "reject")):
        T[f"{case}: {column}"] = (100 * q[q.case == case].groupby(["season", *KEY])[column].mean().groupby(["season", "location"]).mean().groupby("season").mean()).round(1)
    print(pd.DataFrame(T).T[["winter", "spring", "summer", "autumn"]].to_string())
