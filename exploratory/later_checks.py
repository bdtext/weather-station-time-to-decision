"""Exploratory: checks made after a last critical reading of the paper. The published code and all official results stay unchanged.

From the official tables, without data files:
  A  why the guard band alone does not hold 5%: the change of the mean difference from one year to the next
  B  wrong decisions by season, at locations at least 100 m above their neighbors and at the others
  C  predicted and observed chance of rejecting an error of 2 C
  D  new locations by judged year; correlation of neighboring windows for every window length
With the data files of the second test:
  E  part A with all complete neighbors instead of the trusted ones
  F  a whole year of 14-day comparisons: wrong at least once, and how soon an error of 2 C is found
  G  the median reference without the extra widening of its guard band
  H  one trusted neighbor as the only reference
  I  the window at Newton in which a neighbor failed
  J  ordinary stations: how often the plain comparison shows a change where the method did not reject

"Without Newton": at this location a neighbor failed in the judged year (part I). One window of about 10 C would hide everything else.

  python later_checks.py
  python later_checks.py KEEP_CLOSED_*.zip
"""
from common import NEW, files, t2, table                 # first, because it sets one thread per process
import argparse, json, os, pickle, sys, tempfile, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from scipy.stats import t as student
import airport_stations as ordinary
from budget import parts_of_the_past

first, KEY, Published = t2.first, t2.KEY, t2.Reference
S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json")
HERE, FAILED, CAMILLA = Path(__file__).resolve().parent, "Newton", "USI0000KCXU"
SEASONS = ("winter", "spring", "summer", "autumn")
OUT = {}


def note(name, value):
    """Prints a result and keeps it for the check of the paper."""
    OUT[name] = value
    print(f"  {name}: {value}", flush=True)


def ci(v, digits=1):
    """Mean over the locations with its 95% interval, in %."""
    return [round(100 * x, digits) for x in t2.interval(v, S)]


def factor(n):
    """Student's t of the published guard band for n past windows."""
    return student.ppf(1 - S["guard_band"]["one_sided_level"], max(S["guard_band"]["one_window_is_worth"] * n - 1, 1))


def beyond(D, g):
    """Healthy windows: accepted and, with 2 C added, rejected; wrong just inside and just outside the tolerance. Guard band g, no check of the neighbors."""
    f = lambda b, accept: np.mean([(np.abs(D + s * b) <= 1 - g).mean() if accept else (np.abs(D + s * b) >= 1 + g).mean() for s in (1, -1)])
    return {"accepted": f(0, True), "rejected": f(2, False), "inside": f(0.999, False), "outside": f(1.001, True)}


def years_against_each_other(q, name):
    """q: one row per station-year with mean (m) and variance (s2) of the windows of the past (2) and of the judged year (3)."""
    g = q[q.location != FAILED].assign(m2=lambda x: x.m2 ** 2, m3=lambda x: x.m3 ** 2).groupby("location")[["m2", "m3", "v2", "v3"]].mean()
    i = np.random.default_rng(S["intervals"]["seed"]).integers(len(g), size=(S["intervals"]["resamples"], len(g)))
    draws = {k: g[k].values[i].mean(1) for k in g}
    root = lambda k: round(float(np.sqrt(g[k].mean())), 3)
    ratio = lambda a, b: [round(float(x), 2) for x in (np.sqrt(g[a].mean() / g[b].mean()), *np.percentile(np.sqrt(draws[a] / draws[b]), [2.5, 97.5]))]
    note(f"{name}: root mean square of the yearly mean of D (C), past years, judged years, ratio", [root("m2"), root("m3"), ratio("m3", "m2")])
    note(f"{name}: scatter of D within the year (C), past years, judged years, ratio", [root("v2"), root("v3"), ratio("v3", "v2")])


# ------------------------------------------------------------------------------------------------ parts A to D, from the official tables
def from_the_tables():
    ST, SH, TOLD, WI = (table(n) for n in ("stations", "shares", "told", "windows"))
    X = {(N, *k): v.sort_values("window").D.values for (N, *k), v in WI[WI.N.isin([7, 14, 30])].groupby(["N", *KEY, "part"])}
    units = [tuple(k) for k in ST[ST.supported][KEY].values]
    whole = lambda N, k, part: X[(N, *k, part)][np.isfinite(X[(N, *k, part)])]

    print("A  the change from one year to the next (without Newton)")
    for N in (14, 30):
        P, W = ({k: whole(N, k, part) for k in units} for part in ("past", "judged"))
        years_against_each_other(pd.DataFrame([dict(location=k[0], m2=P[k].mean(), m3=W[k].mean(), v2=P[k].var(), v3=W[k].var()) for k in units]), f"A {N} d, trusted neighbors")
    b = parts_of_the_past(WI[WI.part == "judged"].assign(part="past")).groupby("location").change.mean()
    note("A first row of the uncertainty budget in the judged years (C), root mean square, all locations", round(float(np.sqrt(b.mean())), 3))
    for N in (14, 30):
        rng, M, r = np.random.default_rng(7), 1500, S["told_chance"]["correlation_of_windows"]
        J = [k for k in units if k[0] != FAILED]; P, W = ([whole(N, k, part) for k in J] for part in ("past", "judged")); where = [k[0] for k in J]
        average = lambda v: float(pd.Series(v).groupby(where).mean().mean())
        a2, a3 = (np.sqrt(average([x.mean() ** 2 for x in V])) for V in (P, W))
        note(f"A {N} d, guard band alone, healthy windows beyond it on one side (mean of both sides), observed", round(100 * average([(np.abs(w) > factor(len(p)) * np.sqrt(np.mean(p ** 2))).mean() / 2 for p, w in zip(P, W)]), 1))
        for name, s2, s3 in (("small sample only, no change from year to year", 0, 0), ("same change in both years", a2, a2), ("change of the judged years as measured", a2, a3)):
            v = []
            for p, w in zip(P, W):
                x, y = (t2.chained(rng.standard_normal((M, n)), r) * p.std() + rng.standard_normal((M, 1)) * s for n, s in ((len(p), s2), (len(w), s3)))
                v.append((np.abs(y) > factor(len(p)) * np.sqrt((x ** 2).mean(1))[:, None]).mean() / 2)
            note(f"A {N} d, the same in a simulation with the measured scatter of every location, {name}", round(100 * average(v), 1))
    for N in (7, 14, 30):
        P, W = ({k: whole(N, k, part) for k in units} for part in ("past", "judged"))
        m2 = pd.Series({k: P[k].mean() ** 2 for k in units}).groupby(level=0).mean()
        for name, u in (("own past year (Eq. 5)", lambda k: np.sqrt(np.mean(P[k] ** 2))), ("change from year to year taken from the other locations", lambda k: np.sqrt(P[k].var() + m2.drop(k[0]).mean()))):
            q = pd.DataFrame([dict(zip(KEY, k)) | {c: v * np.isfinite(X[(N, *k, "judged")]).mean() if c in ("accepted", "rejected") else v for c, v in beyond(W[k], factor(len(P[k])) * u(k)).items()} for k in units])
            note(f"A {N} d, guard band alone, {name}", {c: ci(t2.by_location(ST, q, c, c in ("accepted", "rejected"))) for c in ("accepted", "rejected", "inside", "outside")})

    print("B  wrong decisions by season and height, 14 days")
    w = pd.read_csv(HERE / "results" / "decisions_by_window.csv"); height = ST[ST.supported].groupby("location").height_above_neighbours_m.mean(); high = set(height.index[height >= 100])
    for name, q in (("at least 100 m above the neighbors", w[w.location.isin(high)]), ("others", w[~w.location.isin(high)])):
        for case, column in (("inside", "reject"), ("outside", "accept")):
            g = q[q.case == case].groupby(["season", *KEY])[column].mean().groupby(["season", "location"]).mean()
            note(f"B {name} ({q.location.nunique()}), wrong just {case}", {s: ci(g[s]) for s in SEASONS})

    print("C  chance of rejecting an error of 2 C")
    a = SH[(SH.method == "new") & (SH["T"] == 1) & (SH.bias == 2) & (SH.judged > 0)].assign(seen=lambda x: x.reject / x.judged)
    for N in (7, 14, 30):
        q = TOLD[TOLD.N == N].merge(a[a.N == N][KEY + ["seen"]], on=KEY); m = q.groupby("location").seen.mean(); q["others"] = [m.drop(l).mean() for l in q.location]
        note(f"C {N} d, average error in points: prediction, mean of the other locations", [ci((q[c] - q.seen).abs().groupby(q.location).mean()) for c in ("told_reject_2T", "others")])

    print("D  judged years, and correlation of neighboring windows")
    q = SH[(SH.method == "new") & (SH["T"] == 1) & (SH.bias == 0) & (SH.N == 14)].merge(ST[ST.supported & (ST.kind == "new")][KEY], on=KEY)
    note("D new locations with a result, healthy accepted after 14 d, by judged year", {int(y): [round(100 * float(v.accept.mean()), 1), len(v)] for y, v in q.groupby("year")})
    R = {}
    for (N, *k), v in WI[WI.part == "past"].groupby(["N", *KEY]):
        x = v.sort_values("window").D.values; a, b = x[:-1], x[1:]; ok = np.isfinite(a) & np.isfinite(b); R.setdefault(int(N), {}).setdefault(k[0], []).append(np.mean(a[ok] * b[ok]) / np.mean(np.r_[a[ok], b[ok]] ** 2))
    note("D correlation of neighboring past windows by window length (d), mean over the locations", {N: round(float(np.mean([np.mean(v) for v in d.values()])), 2) for N, d in R.items()})


# ------------------------------------------------------------------------------------------------ parts E to J, from the data files
class Quick(Published):
    """The published reference without the effect of a wrong neighbor, which is not needed here. This saves about half of the time."""
    def expected(self, A, rows, change=None):
        return super().expected(A, rows) if change is None else (np.zeros(len(A)), None)


def ready(name):
    """Every process reads the data from one temporary file."""
    global DATA, KINDS, CLOCK
    warnings.filterwarnings("ignore")
    with open(name, "rb") as f:
        DATA, KINDS = pickle.load(f)
    CLOCK, t2.Reference = t2.Clock(DATA.hours), Quick
    ordinary.DATA, ordinary.KINDS, ordinary.S, ordinary.F = DATA, KINDS, S, F


def means(y, A, a, b, Ns):
    """Learned in the hours a, applied to the hours b: window means that can be judged."""
    L = t2.Reference(y[a], A[a], CLOCK, a, S["reference"]); e, there = L.expected(A[b], b); d = y[b] - e
    return {N: (lambda w: w[np.isfinite(w)])(first.Days(d, d[:, None], there, F).windows(N)[0]) for N in Ns}


def one(unit):
    """One tested station in one judged year."""
    t, x, me, q = unit["station"], DATA.T[unit["station"]], {k: unit[k] for k in KEY}, F["neighbours"]
    (ids, copies), (y1, y2, y3), out = t2.neighbours(DATA, unit, S, F), (np.flatnonzero(DATA.year == y) for y in unit["years"]), {}
    out["single"] = []
    for s in ids:                                                                       # H, also where fewer than three neighbors are trusted
        P, W = (means(x, DATA.T[s][:, None], a, b, (7, 14, 30)) for a, b in ((y1, y2), (y2, y3))); row = me | {"neighbor": s}
        for N, k in ((7, 2.0), (14, 2.0), (30, 2.2)):
            u = np.sqrt(np.mean(P[N] ** 2)) if len(P[N]) > 3 else np.nan
            for name, f in ((f"published {N}", factor(len(P[N]))), (f"recommended {N}", k)): row[name] = (np.abs(W[N]) >= f * u).mean() / 2 if len(W[N]) and np.isfinite(u) else np.nan
        out["single"].append(row)
    if len(ids) < S["neighbours"]["minimum_trusted"]:
        return out
    every = [s for s in unit["offered"] if s not in copies and DATA.km(t, s) <= q["max_distance_km"] and min(DATA.cover(s, y) for y in unit["years"]) >= F["data_rules"]["neighbour_min_share_of_hours_each_year"]]
    A = np.column_stack([DATA.T[s] for s in every]); P, W = means(x, A, y1, y2, (14, 30)), means(x, A, y2, y3, (14, 30))
    out["all"] = [me | dict(N=N, m2=P[N].mean(), m3=W[N].mean(), v2=P[N].var(), v3=W[N].var()) for N in (14, 30)]      # E
    c = t2.Comparison(DATA, CLOCK, t, ids, unit["years"], S, F); W, g = c.judged(14), c.guard(14); reject = lambda b: c.decide(W, 14, 1.0, g, b)[1]
    soon = lambda v, k: np.mean([v[i:i + k].any() for i in range(len(v) - k + 1)])       # F, over all possible first windows
    out["year"] = me | {"healthy": reject(0).any(), "inside": np.mean([reject(b).any() for b in (.999, -.999)]), "outside": np.mean([c.decide(W, 14, 1.0, g, b)[0].any() for b in (1.001, -1.001)]),
                        **{f"found within {2 * k} weeks": np.mean([soon(reject(b), k) for b in (2, -2)]) for k in (2, 4)}, **{f"found within {2 * k} weeks from 1 January": np.mean([reject(b)[:k].any() for b in (2, -2)]) for k in (2, 4)}}
    out["median"] = []
    for N in (14, 30):                                                                  # G
        j = first.Reference(DATA, t, ids, unit["years"], F).judge(N); ok, D, k = j["ok"], j["x"][j["ok"]], factor(j["n2"])
        for name, u in (("as tested", j["used"][ok]), ("without the widening", j["u"])):
            v = beyond(D, k * u); out["median"].append(me | {"N": N, "guard band": name, "accepted": v["accepted"] * ok.mean(), "rejected": v["rejected"] * ok.mean(), "widened": np.mean(j["used"][ok] > j["u"])})
    if unit["location"] == FAILED:                                                      # I
        w, j, u = int(np.nanargmax(np.abs(W[:, 0]))), ids.index(CAMILLA), c.before(14)[1][0]; a, r, _ = c.decide(W, 14, 1.0, g)
        out["failed"] = {"station": t, "first day": str((pd.Timestamp(unit["year"], 1, 1) + pd.Timedelta(days=14 * w)).date()), "D": round(float(W[w, 0]), 2), "u": round(float(u), 2), "D without Camilla": round(float(W[w, 1 + j]), 2),
                         "guard band alone": "reject" if abs(W[w, 0]) >= 1 + g[0] else "accept" if abs(W[w, 0]) <= 1 - g[0] else "wait", "full method": "reject" if r[w] else "accept" if a[w] else "wait"}
    return out


def plain(job):
    """J: one ordinary station in one judged year, all windows that can be judged."""
    loc, kind, s, years, group, offered = job; unit = {"location": loc, "kind": kind, "station": s, "year": years[2], "years": years, "offered": offered}
    ids, _ = t2.neighbours(DATA, unit, S, F); c = t2.Comparison(DATA, CLOCK, s, ids, years, S, F); W = c.judged(14); _, r, ok = c.decide(W, 14, 1.0, c.guard(14)); n = dict.fromkeys(("judged", "rejected", "shown_rejected", "shown_others"), 0)
    for w in np.flatnonzero(ok):
        v, sign = ordinary.plain_check(DATA, s, group, years, w), np.sign(W[w, 0]); m = np.median(v) if len(v) else np.nan
        shown = np.sign(m) == sign and abs(m) >= 1 and np.mean(np.sign(v) == sign) >= .75
        n["judged"] += 1; n["rejected"] += int(r[w]); n["shown_rejected"] += int(shown and r[w]); n["shown_others"] += int(shown and not r[w])
    return {k: unit[k] for k in KEY} | n


def from_the_data(zips, out):
    ST = table("stations"); data = first.Data(files(zips), F, 2021); kinds = t2.kinds(files(zips))
    known = {tuple(k) for k in (lambda q: q[q.u14.notna()])(pd.read_csv(HERE / "results" / "airport_stations.csv"))[KEY].values}
    ordinary.DATA, ordinary.KINDS, ordinary.S = data, kinds, S; J = [j for j in ordinary.jobs() if (j[0], j[2], j[3][2]) in known]
    with tempfile.TemporaryDirectory() as folder:
        name = Path(folder) / "data.pickle"
        with open(name, "wb") as f:
            pickle.dump((data, kinds), f, protocol=5)
        with ProcessPoolExecutor(min(6, os.cpu_count() or 1), initializer=ready, initargs=(name,)) as ex:
            V, O = list(ex.map(one, list(t2.units(data, S, kinds)), chunksize=4)), pd.DataFrame(ex.map(plain, J, chunksize=8))
    collect = lambda k: pd.DataFrame([r for v in V for r in v.get(k, [])])

    print("E  the change from year to year with all complete neighbors (without Newton)")
    q = collect("all")
    for N in (14, 30): years_against_each_other(q[q.N == N], f"E {N} d, all complete neighbors")

    print("F  one year of 14-day comparisons, station-years with a result")
    q = pd.DataFrame([v["year"] for v in V if "year" in v]); note("F station-years, of these with a rejected healthy window", [len(q), int(q.healthy.sum())])
    for k, name in (("healthy", "healthy station rejected at least once"), ("inside", "station just inside the tolerance rejected at least once"), ("outside", "station just outside accepted at least once")): note(f"F {name}", ci(q.groupby("location")[k].mean()))
    for k in [k for k in q if k.startswith("found")]: note(f"F error of 2 C {k}", ci(q.groupby("location")[k].mean()))

    print("G  gain over the median reference, with and without the extra widening of its guard band")
    q, SH = collect("median"), table("shares")
    for N in (14, 30):
        new = SH[(SH.method == "new") & (SH["T"] == 1) & (SH.N == N)]
        for name in ("as tested", "without the widening"):
            m = q[(q.N == N) & (q["guard band"] == name)]
            note(f"G {N} d, {name}, gain in points: healthy accepted, 2 C rejected", [ci(t2.by_location(ST, new[new.bias == b], c, True) - t2.by_location(ST, m, d, True)) for b, c, d in ((0, "accept", "accepted"), (2, "reject", "rejected"))])
        note(f"G {N} d, windows with a widened guard band", ci(t2.by_location(ST, m, "widened", False)))

    print("H  one trusted neighbor as the only reference: wrong decisions at the limit, mean of both sides")
    q = collect("single"); q.to_csv(out / "single_neighbor.csv", index=False); note("H pairs of a station-year and a neighbor, locations", [len(q), int(q.location.nunique())])
    for N, k in ((7, 2.0), (14, 2.0), (30, 2.2)):
        note(f"H {N} d, published factor", ci(q.groupby("location")[f"published {N}"].mean())); note(f"H {N} d, factor {k}", ci(q.groupby("location")[f"recommended {N}"].mean()))

    print("I  the window at Newton in which a neighbor (Camilla) failed")
    for v in V:
        if "failed" in v: note("I " + v["failed"].pop("station"), v["failed"])

    print("J  ordinary stations, 14-day windows")
    O.to_csv(out / "plain_comparison.csv", index=False); n = O[["judged", "rejected", "shown_rejected", "shown_others"]].sum().astype(int)
    note("J judged, rejected, rejected and shown by the plain comparison", [int(n.judged), int(n.rejected), int(n.shown_rejected)])
    note("J not rejected, of these shown by the plain comparison, in %", [int(n.judged - n.rejected), int(n.shown_others), round(float(100 * n.shown_others / (n.judged - n.rejected)), 1)])


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="*"); p.add_argument("--out", default=NEW); a = p.parse_args(); folder = Path(a.out); folder.mkdir(exist_ok=True)
    from_the_tables()
    if a.zips:
        from_the_data(a.zips, folder)
    (folder / "later_checks.json").write_text(json.dumps(OUT, indent=1))
