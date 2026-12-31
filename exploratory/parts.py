"""Exploratory: what each part of the method contributes (table "Contribution of each part, and simpler rules" of the paper).

Second test, 14 days, 1 C. For every variant: healthy accepted, 2 C rejected, wrong decisions just inside and just outside the
tolerance, and the same wrong decisions when one neighbor reads 1.5 C too high or too low in the judged year.
Data: the files of the second test.
  python parts.py KEEP_CLOSED_*.zip
"""
import argparse, sys, warnings
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from scipy.stats import t as student
from common import NEW, files, parallel, t2, table

first, KEY, Published, N = t2.first, t2.KEY, t2.Reference, 14
CASES = (("accepted", 0.0), ("inside", 0.999), ("outside", 1.001), ("rejected", 2.0))


class NoRange(Published):                               # without the daily range
    def _terms(self, E, for_range, rows): return super()._terms(E, for_range, rows)[:, :-5]


class NeighborsOnly(Published):                         # without hour, season and daily range
    def _terms(self, E, for_range, rows):
        X, K = super()._terms(E, for_range, rows), E.shape[1]
        return np.column_stack([X[:, :1], X[:, 11:11 + K + 1]])


class EqualWeights(Published):                          # hour, season and daily range, but the same weight for all neighbors
    def _terms(self, E, for_range, rows):
        X, K = super()._terms(E, for_range, rows), E.shape[1]
        return np.column_stack([X[:, :11], X[:, 11 + K + 1:]])


def plain(D, g):
    """Shares of all windows without the check of the neighbors; D: window means, g: guard band (number or one per window)."""
    ok, v = np.isfinite(D).mean(), {}
    for name, b in CASES:
        a, r = np.mean([[(np.abs(D + s * b) <= 1 - g).mean(), (np.abs(D + s * b) >= 1 + g).mean()] for s in ((1, -1) if b else (1,))], 0)
        v[name] = a if name == "accepted" else r if name == "rejected" else (r if name == "inside" else a) / ok if ok else np.nan
    return v


def checked(c, W, g):
    v = {}
    for name, b in CASES:
        a, r, ok = c.shares(W, N, 1.0, b, g)
        v[name] = a if name == "accepted" else r if name == "rejected" else (r if name == "inside" else a) / ok if ok else np.nan
    return v


def one(job):
    unit, ids = job; me, rows, e0 = {k: unit[k] for k in KEY}, [], S["wrong_neighbour_C"]

    def add(name, f, W, E):
        """f: window means -> shares. E: effect of every neighbor on the window means."""
        v = [f(W + e * x) for x in E for e in (e0, -e0)]
        rows.append(me | {"variant": name} | f(W) | {f"wrong_{k}": np.nanmean([x[k] for x in v]) for k in ("accepted", "inside", "outside")})

    for name, R in (("full", Published), ("no daily range", NoRange), ("neighbors only", NeighborsOnly), ("equal weights", EqualWeights)):
        t2.Reference = R; c = t2.Comparison(DATA, CLOCK, unit["station"], ids, unit["years"], S, F); W, u, g, E = c.judged(N), c.before(N)[1], c.guard(N), c.effects(N)
        add(name, lambda X: checked(c, X, g), W, E)
        if name == "full":
            five = student.ppf(.95, 5) * u
            add("full, factor 2.0", lambda X: checked(c, X, five), W, E); add("no check", lambda X: plain(X[:, 0], g[0]), W, E)
            add("no check, factor 2.0", lambda X: plain(X[:, 0], five[0]), W, E); add("no check, 1.3 times wider", lambda X: plain(X[:, 0], 1.3 * g[0]), W, E)
            add("one guard band for all", lambda X: checked(c, X, np.full(len(g), POOLED)), W, E)
    t2.Reference = Published
    J = [(first.Reference(DATA, unit["station"], ids, unit["years"], F, fault=x), x) for x in [None] + [(i, e) for i in ids for e in (e0, -e0)]]
    for name in ("median, same guard band", "median, guard band of the first test"):
        v = []
        for r, x in J:
            j = r.judge(N); k = j["k"] if "first" in name else student.ppf(.95, max(.7 * j["n2"] - 1, 1)); v.append(plain(j["x"], k * j["used"]))
        rows.append(me | {"variant": name} | v[0] | {f"wrong_{k}": np.nanmean([x[k] for x in v[1:]]) for k in ("accepted", "inside", "outside")})
    return rows


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="+"); p.add_argument("--results"); p.add_argument("--out", default=NEW); a = p.parse_args()
    zips = files(a.zips); S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json"); ST = table("stations", a.results)
    DATA = first.Data(zips, F, 2021); CLOCK = t2.Clock(DATA.hours)
    JOBS = [(u, i) for u in t2.units(DATA, S, t2.kinds(zips)) for i in [t2.neighbours(DATA, u, S, F)[0]] if len(i) >= 3]
    POOLED = student.ppf(.95, np.inf) * np.sqrt((ST[ST.supported].u14 ** 2).groupby(ST.location).mean().mean())          # as in the published code
    q = pd.DataFrame([r for v in parallel(one, JOBS) for r in v])
    out = Path(a.out); out.mkdir(exist_ok=True); q.to_csv(out / "parts.csv", index=False); print("one guard band for all:", round(POOLED, 2)); T = {}
    for name, v in q.groupby("variant", sort=False):
        f = lambda c, wait: "%.1f (%.1f-%.1f)" % tuple(100 * x for x in t2.interval(t2.by_location(ST, v, c, wait), S))
        T[name] = {"healthy accepted": f("accepted", True), "2 C rejected": f("rejected", True), "wrong inside": f("inside", False), "wrong outside": f("outside", False),
                   "one wrong neighbor: accepted": f("wrong_accepted", True), "inside": f("wrong_inside", False), "outside": f("wrong_outside", False)}
    print(pd.DataFrame(T).T.to_string())
