"""Exploratory: how much the results of the second test change with the settings (Table S7). One setting is changed at a time; 14 days, 1 C.
Data: the files of the second test.
  python sensitivity.py KEEP_CLOSED_*.zip
"""
import argparse, copy, sys, warnings
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from common import NEW, files, parallel, t2

first, KEY = t2.first, t2.KEY
CASES = (("healthy", 0), ("inside", .999), ("outside", 1.001), ("twice", 2))
VARIANTS = [("published settings", {})]                     # name, {part of the settings: {setting: value}}; "first" are the rules of the first test
VARIANTS += [(f"penalty {x}", {"reference": {"penalty": x}}) for x in (5, 500)]
VARIANTS += [(f"suspicious above {x} u", {"neighbours": {"suspicious_above_u": x}}) for x in (.75, 1.25, 1.5, 2.)]
VARIANTS += [(f"trusted up to a change of {x} C", {"first": {"stability_max_median_same_month_change_C": x}}) for x in (.35, .75, 9.)]
VARIANTS += [("neighbours up to 100 km", {"first": {"max_distance_km": 100}}), ("at least 4 trusted", {"neighbours": {"minimum_trusted": 4}}), ("window worth 1", {"guard_band": {"one_window_is_worth": 1.}})]


def variant(job):
    name, change = job; s, f, rows = copy.deepcopy(S), copy.deepcopy(F), []
    for part, values in change.items(): (f["neighbours"] if part == "first" else s[part]).update(values)
    for unit in UNITS:
        ids, _ = t2.neighbours(DATA, unit, s, f)
        if len(ids) < s["neighbours"]["minimum_trusted"]: continue
        c = t2.Comparison(DATA, CLOCK, unit["station"], ids, unit["years"], s, f); W, g = c.judged(14), c.guard(14); r = {k: unit[k] for k in KEY}
        for case, b in CASES: r[case + "_accept"], r[case + "_reject"], r["judged"] = c.shares(W, 14, 1., b, g)
        rows.append(r)
    q = pd.DataFrame(rows); q["wrong_inside"], q["wrong_outside"] = q.inside_reject / q.judged, q.outside_accept / q.judged
    v = lambda column, waiting: 100 * np.array(t2.interval(t2.by_location(BASE, q, column, waiting), S)); a, r, i, o = v("healthy_accept", True), v("twice_reject", True), v("wrong_inside", False), v("wrong_outside", False)
    return dict(name=name, station_years=len(q), accepted=a[0], found=r[0], inside=i[0], inside_high=i[2], outside=o[0], outside_high=o[2])


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="+"); p.add_argument("--out", default=NEW); a = p.parse_args()
    zips = files(a.zips); S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json"); DATA = first.Data(zips, F, 2021); CLOCK = t2.Clock(DATA.hours)
    UNITS = list(t2.units(DATA, S, t2.kinds(zips))); BASE = pd.DataFrame([{k: u[k] for k in KEY} for u in UNITS])
    q = pd.DataFrame(parallel(variant, VARIANTS)); out = Path(a.out); out.mkdir(exist_ok=True); q.to_csv(out / "sensitivity.csv", index=False)
    print("% of the windows, mean over the locations; high: upper end of the 95% interval"); print(q.round(1).to_string(index=False))
