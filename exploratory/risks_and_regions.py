"""Exploratory: calculations made after one more critical reading of the paper. The published code and all official results stay unchanged.

From the official tables, without data files:
  O  the pass marks if whole regions or states are drawn for the intervals instead of single locations; acceptance after 30 days by region
  P  predicted chance: locations without support counted as a chance of zero; error by size of the prediction; the first test after 14 days alone
  Q  guard band by comparison time: windows in one past year, factor, mean guard band
  R  the check of the neighbors: how often a neighbor is suspicious, station-years with three neighbors, u(14) needed for a predicted chance of 80%
With the data files of the second test:
  S  other stated risks than 5%, with and without the check of the neighbors
  T  ordinary stations: what the method answered where the plain comparison shows a change, but the method did not reject
  U  neighbors that report whole degrees C, and what this rounding changes
  V  Camilla, the neighbor that failed at Newton, day by day

The correction of the missing hours is not here but one folder up (correction_second_test.py).

  python risks_and_regions.py
  python risks_and_regions.py KEEP_CLOSED_*.zip
"""
from common import NEW, ROOT, files, t2, table           # first, because it sets one thread per process
import argparse, json, os, pickle, sys, tempfile, warnings, zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
import airport_stations as ordinary
from textbook_and_advice import alone, complete, published

first, KEY, S, F = t2.first, t2.KEY, t2.read_json("second_settings.json"), t2.read_json("settings.json")
HERE, OUT, NEWTON, CAMILLA = Path(__file__).resolve().parent, {}, "Newton", "USI0000KCXU"
RISKS = (.01, .025, .05, .10, .20)
# nine groups of neighboring states, the climate regions of NOAA
REGIONS = {"Northeast": "CT DE MA MD ME NH NJ NY PA RI VT", "Southeast": "AL FL GA NC SC VA", "Ohio Valley": "IL IN KY MO OH TN WV", "Upper Midwest": "IA MI MN WI",
           "South": "AR KS LA MS OK TX", "Northern Rockies and Plains": "MT ND NE SD WY", "Southwest": "AZ CO NM UT", "Northwest": "ID OR WA", "West": "CA NV"}
REGION = {s: r for r, v in REGIONS.items() for s in v.split()}


def note(name, value):
    """Prints a result and keeps it for the check of the paper."""
    OUT[name] = value
    print(f"  {name}: {value}", flush=True)


def ci(v, digits=1):
    """Mean over the locations with its 95% interval, in %."""
    return [round(100 * x, digits) for x in t2.interval(v, S)]


# ------------------------------------------------------------------------------------------------ from the official tables
def from_the_tables():
    T = {k: table(k) for k in ("stations", "shares", "told", "windows", "wrong_neighbour")}; ST, told, WI = T["stations"], T["told"], T["windows"]; OK = ST[ST.supported]
    state = ST.groupby("location").station.first().str[:2]
    share = lambda b, c, w, N=14, method="new": t2.by_location(ST, t2.pick(T, S, method, N, None, b), c, w)

    print("O  intervals from random draws of locations, states and regions")
    fault, median = T["wrong_neighbour"].query("N == 14"), "first, same guard band"
    marks = {"main 1, just inside": share(.999, "wrong", False), "main 1, just outside": share(1.001, "wrong", False),
             "main 2, healthy accepted": share(0, "accept", True) - share(0, "accept", True, method=median), "main 2, 2 C rejected": share(2, "reject", True) - share(2, "reject", True, method=median),
             "3, just inside": t2.by_location(ST, fault, "inside", False), "3, just outside": t2.by_location(ST, fault, "outside", False),
             "4, healthy accepted": share(0, "accept", True, 30), "4, 2 C rejected": share(2, "reject", True, 30),
             "5": t2.by_location(ST, told[told.N == 14].assign(e=lambda q: (q.told_accept - q.seen_accept).abs()), "e", False)}
    for name, v in marks.items():
        row = {"locations": ci(v)}
        for kind, group in (("states", state), ("regions", state.map(REGION))):
            g = v.groupby(group.reindex(v.index)).agg(["sum", "size"]); i = np.random.default_rng(S["intervals"]["seed"]).integers(len(g), size=(S["intervals"]["resamples"], len(g)))
            row[f"{len(g)} {kind}"] = [round(100 * float(x), 1) for x in np.percentile(g["sum"].values[i].sum(1) / g["size"].values[i].sum(1), [2.5, 97.5])]
        note(f"O mark {name}", row)
    v = marks["4, healthy accepted"]; g = v.groupby(state.map(REGION)).agg(["mean", "size"]).sort_values("mean")
    note("O healthy accepted after 30 days by region: %, locations", {k: [round(100 * float(a)), int(n)] for k, a, n in g.itertuples()})

    print("P  predicted chance")
    Ns = S["told_chance"]["windows_days"]; q = ST[KEY].merge(pd.DataFrame({"N": Ns}), how="cross").merge(told[KEY + ["N", "told_accept", "told_reject_2T"]], on=[*KEY, "N"], how="left")
    for name, z in (("station-years without support left out", q.dropna(subset=["told_accept"])), ("counted as a chance of zero", q.fillna({"told_accept": 0, "told_reject_2T": 0}))):
        m = z.groupby(["location", "N"])[["told_accept", "told_reject_2T"]].mean().reset_index(); reach = lambda c, x, N: int((m[m[c] >= x].groupby("location").N.min() <= N).sum())
        note(f"P {name}: days, locations with a predicted chance of 50 and 80% to accept, 50 and 80% to reject", [[N, reach("told_accept", .5, N), reach("told_accept", .8, N), reach("told_reject_2T", .5, N), reach("told_reject_2T", .8, N)] for N in Ns])
    t = told[told.N == 14].dropna(subset=["seen_accept"]); e = (t.told_accept - t.seen_accept).abs()
    for a, b in ((0, .05), (.05, .2), (.2, .8), (.8, 1.01)):
        i = (t.told_accept >= a) & (t.told_accept < b); note(f"P 14 d, predicted chance from {a:.0%} to {min(b, 1):.0%}: station-years, mean error in points, share with more than 20 points (%)", [int(i.sum()), round(100 * float(e[i].mean()), 1), round(100 * float((e[i] > .2).mean()))])
    with zipfile.ZipFile(ROOT / "results-first-test" / "tables.zip") as z:
        r = pd.read_csv(z.open("rates.csv"))
    r = r[(r.reference == "median") & (r.rule == "final") & (r["T"] == 1) & (r.m == 0)]; r = r.assign(e=(r.predicted - r.accept).abs()).groupby(["location", "N"]).e.mean().reset_index()
    note("P first test: error of the predicted chance in points, mean over all lengths", ci(r.groupby("location").e.mean())); note("P first test: the same after 14 days alone", ci(r[r.N == 14].set_index("location").e))

    print("Q  guard band by comparison time")
    for N in (7, 14, 21, 30, 45):
        n = 365 // N; note(f"Q {N} d: windows in one past year, factor, mean guard band over the locations (C)", [n, round(float(published(n)), 2), round(float((OK[f"u{N}"] * published(n)).groupby(OK.location).mean().mean()), 2)])

    print("R  the check of the neighbors, 14 days")
    w = WI[(WI.N == 14) & (WI.part == "judged") & WI.D.notna()]; per = lambda v: v.groupby([w[k] for k in KEY]).mean().groupby("location").mean()
    note("R windows with at least one suspicious neighbor", ci(per(w.suspicious > 0)))
    k = OK.set_index(KEY).trusted; note("R share of the neighbors that are suspicious", ci(per(w.suspicious / k.reindex(pd.MultiIndex.from_frame(w[KEY])).values)))
    note("R station-years with a result, of these with exactly three trusted neighbors", [len(OK), int((OK.trusted == 3).sum())])
    x = OK[KEY + ["u14"]].merge(told[told.N == 14], on=KEY).sort_values("u14"); sure = (x.told_accept >= .8).values; miss = [(sure[:i] == 0).sum() + sure[i:].sum() for i in range(len(x) + 1)]; i = int(np.argmin(miss))
    note("R u(14) that best separates a predicted chance above and below 80%; largest u(14) with at least 80%", [round(float(x.u14.values[i - 1:i + 1].mean()), 2), round(float(x.u14[sure].max()), 2)])
    note("R station-years with a predicted chance of at least 80%, of all: below this u(14), above it", [[int(sure[:i].sum()), i], [int(sure[i:].sum()), len(x) - i]])


# ------------------------------------------------------------------------------------------------ from the data files
def ready(name):
    """Every process reads the data from one temporary file."""
    global DATA, CLOCK
    warnings.filterwarnings("ignore")
    with open(name, "rb") as f:
        DATA = pickle.load(f)
    CLOCK = t2.Clock(DATA.hours)


def one(unit):
    """One tested station in one judged year: S other stated risks, U rounding to whole degrees C."""
    ids, _ = t2.neighbours(DATA, unit, S, F); me, rows = {k: unit[k] for k in KEY}, []
    if len(ids) < S["neighbours"]["minimum_trusted"]:
        return rows, None
    compare = lambda: t2.Comparison(DATA, CLOCK, unit["station"], ids, unit["years"], S, F); c = compare()
    for N in (7, 14, 30):
        W = c.judged(N)
        for p in RISKS:
            g = c.guard(N, p)
            for name, v in (("full method", complete(c, W, N, g)), ("guard band alone", alone(W[:, 0], g[0]))):
                rows.append(me | {"N": N, "stated risk": p, "variant": name} | v)
    D, keep = c.judged(14)[:, 0], {s: DATA.T[s].copy() for s in ids}
    for s in ids: DATA.T[s] = np.round(keep[s])
    change = float(np.sqrt(np.nanmean((compare().judged(14)[:, 0] - D) ** 2)))
    for s in ids: DATA.T[s] = keep[s]
    return rows, me | {"neighbors": " ".join(ids), "change of D": change}


def answers(job):
    """T: one ordinary station in one judged year, all windows that can be judged (the plain comparison as in airport_stations.py)."""
    loc, kind, s, years, group, offered = job; unit = {"location": loc, "kind": kind, "station": s, "year": years[2], "years": years, "offered": offered}
    ids, _ = t2.neighbours(DATA, unit, S, F); c = t2.Comparison(DATA, CLOCK, s, ids, years, S, F); W = c.judged(14); a, r, ok = c.decide(W, 14, 1.0, c.guard(14))
    n = dict.fromkeys(("judged", "accepted", "rejected", "change shown, rejected", "change shown, accepted", "change shown, wait"), 0)
    for w in np.flatnonzero(ok):
        v, sign = ordinary.plain_check(DATA, s, group, years, w), np.sign(W[w, 0]); m = np.median(v) if len(v) else np.nan
        n["judged"] += 1; n["accepted"] += int(a[w]); n["rejected"] += int(r[w])
        if np.sign(m) == sign and abs(m) >= 1 and np.mean(np.sign(v) == sign) >= .75:
            n["change shown, " + ("rejected" if r[w] else "accepted" if a[w] else "wait")] += 1
    return {k: unit[k] for k in KEY} | n


def camilla(data, U):
    """V: daily mean difference of Camilla from the median of the tested station and the other trusted neighbors at Newton, 2023."""
    unit = next(u for u in U if u["location"] == NEWTON and u["year"] == 2023); ids, _ = t2.neighbours(data, unit, S, F); i = data.year == 2023
    others = first.median_of(np.column_stack([data.T[s][i] for s in [unit["station"], *(s for s in ids if s != CAMILLA)]]), 2)
    d = pd.Series(data.T[CAMILLA][i] - others, index=pd.DatetimeIndex(data.hours[i])); day = d.resample("D").agg(["mean", "min"]); low = day[day["mean"] < -5]
    note("V Camilla 2023: days with a daily mean more than 5 C too low", len(low)); note("V first and last of these days", [str(low.index[0].date()), str(low.index[-1].date())]); note("V of these from 5 March to 22 April", len(low["2023-03-05":"2023-04-22"]))
    note("V days with a daily mean more than 30 C too low: first, last, number, range of the daily means", (lambda z: [str(z.index[0].date()), str(z.index[-1].date()), len(z), round(float(z["mean"].min()), 1), round(float(z["mean"].max()), 1)])(day[day["mean"] < -30]))
    note("V daily means more than 5 C too low", {str(k.date()): round(float(v), 1) for k, v in low["mean"].items()})


def from_the_data(zips, out):
    data, kinds, ST = first.Data(files(zips), F, 2021), t2.kinds(files(zips)), table("stations"); U = list(t2.units(data, S, kinds))
    known = {tuple(k) for k in (lambda q: q[q.u14.notna()])(pd.read_csv(HERE / "results" / "airport_stations.csv"))[KEY].values}
    ordinary.DATA, ordinary.KINDS, ordinary.S = data, kinds, S; J = [j for j in ordinary.jobs() if (j[0], j[2], j[3][2]) in known]
    with tempfile.TemporaryDirectory() as folder:
        name = Path(folder) / "data.pickle"
        with open(name, "wb") as f:
            pickle.dump(data, f, protocol=5)
        with ProcessPoolExecutor(min(6, os.cpu_count() or 1), initializer=ready, initargs=(name,)) as ex:
            V, A = list(ex.map(one, U, chunksize=4)), pd.DataFrame(ex.map(answers, J, chunksize=8))

    print("S  other stated risks")
    q = pd.DataFrame([r for v, _ in V for r in v]); q.to_csv(out / "stated_risks.csv", index=False)
    for (N, variant, p), v in q.groupby(["N", "variant", "stated risk"]):
        note(f"S {N} d, {variant}, stated risk {100 * p:g}%", {c: ci(t2.by_location(ST, v, c, c in ("accepted", "rejected"))) for c in ("accepted", "rejected", "inside", "outside")})

    print("T  ordinary stations, 14-day windows")
    A.to_csv(out / "plain_comparison_answers.csv", index=False); n = A.drop(columns=KEY).sum().astype(int); shown = int(n["change shown, accepted"] + n["change shown, wait"])
    note("T windows", {k: int(x) for k, x in n.items()}); note("T not rejected, of these with a change shown, %", [int(n.judged - n.rejected), shown, round(float(100 * shown / (n.judged - n.rejected)), 1)])
    note("T accepted windows in which the plain comparison shows a change, %", round(float(100 * n["change shown, accepted"] / n.accepted), 1))

    print("U  whole degrees C")
    q = pd.DataFrame([x for _, x in V if x]); used = sorted({s for v in q.neighbors for s in v.split()}); whole = lambda v: np.isclose(v[np.isfinite(v)], np.round(v[np.isfinite(v)]), atol=.011).mean()
    note("U trusted neighbors, of these with whole degrees C in more than 90% of their readings", [len(used), sum(bool(whole(data.T[s]) > .9) for s in used)])
    g = (q["change of D"] ** 2).groupby(q.location).mean(); note("U all neighbors rounded to whole degrees C, 14 d: change of D, median location and root mean square (C)", [round(float(np.sqrt(g.median())), 3), round(float(np.sqrt(g.mean())), 3)])

    print("V  Camilla"); camilla(data, U)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="*"); p.add_argument("--out", default=NEW); a = p.parse_args(); folder = Path(a.out); folder.mkdir(exist_ok=True)
    from_the_tables()
    if a.zips:
        from_the_data(a.zips, folder)
    (folder / "risks_and_regions.json").write_text(json.dumps(OUT, indent=1))
