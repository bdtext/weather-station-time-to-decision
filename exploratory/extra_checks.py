"""Exploratory: checks made after the second test. The published code and all official results stay unchanged.

  A  what holds the risk: guard band alone, wider guard bands, degrees of freedom of one past year
  B  old and new locations in the same judged year
  C  locations with many wrong decisions, and how many chance alone would give
  D  the three nearest against the three farthest neighbors
  E  neighbors chosen from the two past years only (judged years 2024 to 2026)
  F  the predicted chance against counting the decisions of the past year
  G  night, day and season; what the difficult places have in common
  H  gradient boosting instead of the regression
Data: the files of the second test. Needs scikit-learn for H.
  python extra_checks.py KEEP_CLOSED_*.zip
"""
import argparse, json, sys, warnings
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import mannwhitneyu, norm, t as student
from common import NEW, files, parallel, t2, table

first, KEY = t2.first, t2.KEY
CASES = (("accepted", 0.0), ("inside", 0.999), ("outside", 1.001), ("rejected", 2.0))          # added error, in C
OUT = {}


def note(name, value):
    """Prints a result and keeps it for the check of the paper."""
    OUT[name] = value
    print(f"  {name}: {value}", flush=True)


def ci(v, digits=1, percent=True):
    m, lo, hi = (100 * x if percent else x for x in t2.interval(v, S))
    return [round(float(x), digits) for x in (m, lo, hi)]


def by_loc(q, col, waiting=False):
    return t2.by_location(ST, q, col, waiting)


def rates(W, g, c, N, check=True):
    """Healthy accepted, 2 C rejected, wrong just inside, wrong just outside; check=False leaves out the check of the neighbors."""
    v = {}
    for name, b in CASES:
        if check:
            a, r, ok = c.shares(W, N, 1.0, b, g)
        else:
            D = W[:, 0]; ok = np.isfinite(D).mean()
            a, r = np.mean([[(np.abs(D + s * b) <= 1 - g[0]).mean(), (np.abs(D + s * b) >= 1 + g[0]).mean()] for s in ((1, -1) if b else (1,))], 0)
        v[name] = a if name == "accepted" else r if name == "rejected" else (r if name == "inside" else a) / ok if ok else np.nan
    return v


def supported():
    for unit in UNITS:
        ids, _ = t2.neighbours(DATA, unit, S, F)
        if len(ids) >= S["neighbours"]["minimum_trusted"]:
            yield unit, ids


# ------------------------------------------------------------------------------------------------ everything that needs the comparison
def one(job):
    unit, ids = job
    c, me, R = t2.Comparison(DATA, CLOCK, unit["station"], ids, unit["years"], S, F), {k: unit[k] for k in KEY}, []
    for N in (14, 30):
        W, (P, u, n), g = c.judged(N), c.before(N), c.guard(N); five = student.ppf(.95, 5) * u; E = c.effects(N) if N == 14 else None
        for name, G, check in (("full", g, True), ("alone", g, False), ("alone, 5 dof", five, False), ("alone, 1.3 g", 1.3 * g, False)):
            row = me | {"N": N, "rule": name} | rates(W, G, c, N, check)
            if N == 14:
                v = [rates(W + e * E[i], G, c, N, check) for i in range(c.K) for e in (S["wrong_neighbour_C"], -S["wrong_neighbour_C"])]
                row |= {f"wrong_{k}": np.nanmean([x[k] for x in v]) for k in v[0]}
            R.append(row)
    D, L = {}, {}
    for N in (7, 14, 30):
        W, (P, u, n), g = c.judged(N), c.before(N), c.guard(N)
        D[N] = dict(z=W[:, 0] / u[0], n=int(n[0]), u=float(u[0]))
        a, _, ok = c.decide(P, N, 1.0, g); D[N]["counted"] = a.sum() / max(ok.sum(), 1); D[N]["formula"] = max(0.0, 2 * norm.cdf(1 / u[0] - student.ppf(.95, max(.7 * n[0] - 1, 1))) - 1)
    # night (20 to 8 h) and day hours, solar time, and seasons, past check year, 14-day means
    y = np.flatnonzero(DATA.year == unit["years"][1]); e, there = c.past[0]; h = DATA.hours; solar = (h.hour.values[y] + DATA.meta[unit["station"]]["lon"] / 15) % 24
    x = np.where(there, e, np.nan); full = c.before(14)[0][:, 0]; m = min(len(x) // 336, len(full)); X, A = x[:m * 336].reshape(m, -1), ((solar >= 20) | (solar < 8))[:m * 336].reshape(m, -1); ok = np.isfinite(full[:m])
    rms = lambda v: float(np.sqrt(np.mean(np.square(v)))) if len(v) else np.nan
    nm, dm, mon = np.nanmean(np.where(A, X, np.nan), 1), np.nanmean(np.where(~A, X, np.nan), 1), h.month.values[y][np.arange(m) * 336 + 168]
    L = me | dict(night=rms(nm[ok]), day=rms(dm[ok]), **{s: rms(full[:m][ok & np.isin(mon, k)]) for s, k in (("winter", (12, 1, 2)), ("summer", (6, 7, 8)))})
    # nearest and farthest neighbors with known height
    near, k = [], [s for s in ids if DATA.meta[s]["elev"] is not None]
    if len(k) >= 5:
        km = {s: DATA.km(unit["station"], s) for s in k}; o = sorted(k, key=km.get)
        for name, G in (("near", o[:3]), ("far", o[-3:])):
            q = t2.Comparison(DATA, CLOCK, unit["station"], G, unit["years"], S, F)
            for N in (14, 45): near.append(me | {"group": name, "N": N, "u": q.before(N)[1][0], "accepted": q.shares(q.judged(N), N, 1.0, 0)[0], "km": np.mean([km[s] for s in G])})
    return R, me | {"d": D}, L, near


def boost(job):
    """Same inputs, years and guard band; gradient boosting (scikit-learn, fixed settings, no tuning) instead of the regression."""
    from sklearn.ensemble import HistGradientBoostingRegressor
    unit, ids = job; x, A = DATA.T[unit["station"]], np.column_stack([DATA.T[j] for j in ids]); y1, y2, y3 = (np.flatnonzero(DATA.year == y) for y in unit["years"])

    def go(a, b):
        R = t2.Reference(x[a], A[a], CLOCK, a, S["reference"]); e, there = R.expected(A[b], b)

        def inputs(rows):
            E, ok = R._filled(A[rows]); m = E.mean(1); v = np.nan_to_num(t2.daily_range(m, CLOCK.day[rows], S["reference"]["daily_range_min_hours"]) - R.range)
            return np.column_stack([CLOCK.terms[rows][:, 1:7], E - m[:, None], m, v]), m, ok
        X, m, ok = inputs(a); ok = ok & np.isfinite(x[a]) & np.isfinite(X).all(1); Y, k, _ = inputs(b); good = np.isfinite(Y).all(1); p = np.full(len(b), np.nan)
        M = HistGradientBoostingRegressor(max_iter=300, learning_rate=.05, max_leaf_nodes=15, min_samples_leaf=100, l2_regularization=1.0, random_state=0).fit(X[ok], (x[a] - m)[ok])
        p[good] = k[good] + M.predict(Y[good]); return {"regression": np.where(there, x[b] - e, np.nan), "boosting": np.where(there, x[b] - p, np.nan)}, there
    (r2, h2), (r3, h3), rows = go(y1, y2), go(y2, y3), []
    for name in r2:
        for N in (14, 30):
            P, W = (first.Days(e, e[:, None], h, F).windows(N, None)[0].ravel() for e, h in ((r2[name], h2), (r3[name], h3))); n = np.isfinite(P).sum(); u = np.sqrt(np.nanmean(P ** 2)); g = u * student.ppf(.95, max(.7 * n - 1, 1))
            rows.append({k: unit[k] for k in KEY} | {"model": name, "N": N, "u": u, "accepted": np.mean(np.abs(W) <= 1 - g)})
    return rows


def past_only(unit):
    """The published rules for neighbors, but completeness counts only in the two past years."""
    t, Y, q = unit["station"], unit["years"], S["neighbours"]; past = np.isin(DATA.year, Y[:2])
    def copy(s): d = np.abs(DATA.T[t] - DATA.T[s])[past]; d = d[~np.isnan(d)]; return len(d) > 0 and np.mean(d < q["copy_same_within_C"]) > q["copy_share_of_common_hours"]
    g = [s for s in unit["offered"] if not copy(s) and DATA.km(t, s) <= F["neighbours"]["max_distance_km"] and min(DATA.cover(s, y) for y in Y[:2]) >= F["data_rules"]["neighbour_min_share_of_hours_each_year"]]
    return first.trusted(DATA, t, g, Y[0], Y[1], F) if g else []


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="+"); p.add_argument("--results"); p.add_argument("--out", default=NEW); a = p.parse_args()
    zips = files(a.zips); S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json")
    DATA = first.Data(zips, F, 2021); CLOCK = t2.Clock(DATA.hours); UNITS = list(t2.units(DATA, S, t2.kinds(zips)))
    ST, SH, TOLD = (table(n, a.results) for n in ("stations", "shares", "told")); KIND = ST.groupby("location").kind.first(); JOBS = list(supported()); out = Path(a.out); out.mkdir(exist_ok=True)
    V = parallel(one, JOBS); BO = pd.DataFrame([r for v in parallel(boost, JOBS) for r in v])
    RU = pd.DataFrame([r for v in V for r in v[0]]); RU.to_csv(out / "risk.csv", index=False)

    print("A  what holds the risk")
    for N in (14, 30):
        for name, q in RU[RU.N == N].groupby("rule", sort=False):
            note(f"A {N} d, {name}", {k: ci(by_loc(q, k, k in ("accepted", "rejected"))) for k in [x for x, _ in CASES] + ([f"wrong_{x}" for x, _ in CASES] if N == 14 else [])})
    rng = np.random.default_rng(1)
    for N in (7, 14, 30):
        z = {}
        for v in V: d = v[1]["d"][N]["z"]; z.setdefault(v[1]["location"], []).append(d[np.isfinite(d)])
        L = [np.concatenate(v) for v in z.values()]

        def fit(ix):
            x = np.concatenate([L[i] for i in ix]); w = np.concatenate([np.full(len(L[i]), 1 / len(L[i])) for i in ix]); o = np.argsort(np.abs(x))
            nu = np.exp(minimize_scalar(lambda q: -(w * student.logpdf(x, np.exp(q))).sum(), bounds=(np.log(1.2), np.log(200)), method="bounded").x)
            return nu, np.abs(x)[o][np.searchsorted(np.cumsum(w[o]) / w.sum(), .90)]
        b, m = np.array([fit(rng.integers(len(L), size=len(L))) for _ in range(1000)]), fit(range(len(L))); nu = np.median([.7 * v[1]["d"][N]["n"] - 1 for v in V])
        note(f"A {N} d, degrees of freedom used, factor used", [round(float(nu), 1), round(float(student.ppf(.95, nu)), 2)])
        note(f"A {N} d, degrees of freedom that fit the judged years", [round(float(x), 1) for x in (m[0], *np.percentile(b[:, 0], [2.5, 97.5]))])
        note(f"A {N} d, factor that holds 5% on each side", [round(float(x), 2) for x in (m[1], *np.percentile(b[:, 1], [2.5, 97.5]))])
    note("A factor for 5 degrees of freedom", round(float(student.ppf(.95, 5)), 2))

    print("B  old and new locations")
    q = SH[(SH.method == "new") & (SH["T"] == 1) & (SH.year == 2023) & (SH.bias == 0)]
    for N in (14, 30):
        for k in ("old", "new"): v = q[(q.N == N) & (q.location.map(KIND) == k)].groupby("location").accept.mean(); note(f"B judged 2023, {N} d, {k} locations with a result ({len(v)}), healthy accepted", ci(v))
    r = ST[ST.supported].assign(r=lambda x: x.u14 / x.u14_first_method).groupby("location").r.mean(); x, y = r[KIND[r.index] == "old"], r[KIND[r.index] == "new"]; d = [np.median(rng.choice(y, len(y))) - np.median(rng.choice(x, len(x))) for _ in range(10000)]
    note("B u(14) of the learned reference over u(14) of the median, median old, new", [round(float(x.median()), 2), round(float(y.median()), 2)]); note("B difference new minus old, 95% interval, p (rank test)", [round(float(v), 2) for v in (*np.percentile(d, [2.5, 97.5]), mannwhitneyu(x, y).pvalue)])

    print("C  locations with many wrong decisions just inside")
    w = by_loc(RU[(RU.N == 14) & (RU.rule == "full")], "inside"); note("C locations above 5%, above 10%, highest", [int((w > .05).sum()), int((w > .10).sum()), round(100 * float(w.max()), 1)])
    n = {tuple(v[1][k] for k in KEY): int(np.isfinite(v[1]["d"][14]["z"]).sum()) for v in V}; z, rho, c5, c10 = norm.isf(w.mean()), S["told_chance"]["correlation_of_windows"], [], []
    for _ in range(4000):
        s = []
        for (l, *_), k in n.items(): v = t2.chained(rng.standard_normal((1, k)), rho)[0]; s.append((l, ((v > z).sum() + (v < -z).sum()) / (2 * k)))
        s = pd.DataFrame(s, columns=["l", "w"]).groupby("l").w.mean(); c5.append((s > .05).sum()); c10.append((s > .10).sum())
    note("C expected by chance above 5%, with 95% range", [round(float(np.mean(c5)), 1), *map(float, np.percentile(c5, [2.5, 97.5]))]); note("C expected by chance above 10%, with 95% range", [round(float(np.mean(c10)), 1), *map(float, np.percentile(c10, [2.5, 97.5]))])

    print("D  nearest and farthest three neighbors")
    q = pd.DataFrame([r for v in V for r in v[3]]); q.to_csv(out / "near_and_far.csv", index=False); g = q.groupby(["N", "group", "location"])[["u", "accepted", "km"]].mean(); note("D locations", int(q.location.nunique()))
    for N in (14, 45):
        for k in ("near", "far"): v = g.loc[N, k]; note(f"D {N} d, {k}: mean km, mean u, healthy accepted", [round(float(v.km.mean())), round(float(v.u.mean()), 2), ci(v.accepted)])
    d = np.log(g.loc[14, "near"].u / g.loc[14, "far"].u); note("D 14 d, u near over far", [round(float(np.exp(v)), 2) for v in t2.interval(d, S)]); note("D near after 14 d minus far after 45 d, points", ci(g.loc[14, "near"].accepted - g.loc[45, "far"].accepted))

    print("E  neighbors from the past years only")
    rows, changed, tried = [], 0, 0
    for unit in UNITS:
        if unit["year"] < 2024: continue
        A, B = t2.neighbours(DATA, unit, S, F)[0], past_only(unit); tried += 1; changed += A != B
        for name, ids in (("as published", A), ("past years only", B)):
            row = {k: unit[k] for k in KEY} | {"choice": name}
            if len(ids) >= 3:
                c = t2.Comparison(DATA, CLOCK, unit["station"], ids, unit["years"], S, F); W = c.judged(14); h, _, ok = c.shares(W, 14, 1.0, 0); row |= rates(W, c.guard(14), c, 14); row["error"] = abs(c.told(14, 1.0, ok * len(W))[0] - h / ok) if ok else np.nan
            rows.append(row)
    q = pd.DataFrame(rows); q.to_csv(out / "past_years_only.csv", index=False); sub = q[KEY].drop_duplicates(); note("E station-years, locations, with other neighbors", [tried, int(sub.location.nunique()), int(changed)])
    for name, v in q.groupby("choice"):
        f = lambda k, wait: t2.by_location(sub, v[KEY + [k]], k, wait); note(f"E {name}: with a result, accepted, 2 C rejected, wrong inside, wrong outside, error of the prediction", [int(v.accepted.notna().sum())] + [ci(f(k, k in ("accepted", "rejected"))) for k in ("accepted", "rejected", "inside", "outside", "error")])

    print("F  predicted chance and counting")
    for N in (7, 14, 30):
        q = pd.DataFrame([{k: v[1][k] for k in KEY} | {"counted": v[1]["d"][N]["counted"], "formula": v[1]["d"][N]["formula"]} for v in V]).merge(TOLD[TOLD.N == N], on=KEY).dropna(subset=["seen_accept"]); m = q.groupby("location").seen_accept.mean(); q["others"] = [m.drop(l).mean() for l in q.location]
        e = {k: (q[c] - q.seen_accept).abs().groupby(q.location).mean() for k, c in (("random windows", "told_accept"), ("counting", "counted"), ("formula", "formula"), ("mean of the others", "others"))}
        note(f"F {N} d, average error in points", {k: ci(v) for k, v in e.items()}); note(f"F {N} d, counting minus random windows", ci(e["counting"] - e["random windows"]))
    q = TOLD[(TOLD.N == 14) & TOLD.seen_accept.notna()].groupby("location")[["told_accept", "seen_accept"]].mean(); lo, so = q.told_accept < .5, q.seen_accept < .5; note("F predicted below 50%, of these seen below 50%; others, of these seen at least 50%", [int(lo.sum()), int((lo & so).sum()), int((~lo).sum()), int((~lo & ~so).sum())])

    print("G  night, day, season, distance and height")
    q = ST[ST.supported].merge(pd.DataFrame([v[2] for v in V]), on=KEY).groupby("location")[["night", "day", "winter", "summer", "u14", "mean_km", "height_above_neighbours_m"]].mean(); hi = q.height_above_neighbours_m >= 100; note("G locations at least 100 m above their neighbors, others", [int(hi.sum()), int((~hi).sum())])
    for k in ("night", "day", "winter", "summer", "u14"): note(f"G {k}: high places, others (C)", [round(float(q[hi][k].mean()), 2), round(float(q[~hi][k].mean()), 2)])
    d = TOLD[TOLD.N == 14].groupby("location").told_accept.mean().reindex(q.index) < .5; far = q.mean_km >= 60; note("G difficult places, of these at least 60 km or 100 m; others, of these", [int(d.sum()), int((d & (far | hi)).sum()), int((~d).sum()), int((~d & (far | hi)).sum())])
    note("G median distance (km) and height (m): difficult, others", [round(float(v)) for v in (q[d].mean_km.median(), q[d].height_above_neighbours_m.median(), q[~d].mean_km.median(), q[~d].height_above_neighbours_m.median())])

    print("H  gradient boosting")
    BO.to_csv(out / "boosting.csv", index=False)
    for N in (14, 30):
        g = BO[BO.N == N].pivot_table(index="location", columns="model", values="u"); d = np.log(g.boosting / g.regression); note(f"H {N} d, u of boosting over regression", [round(float(np.exp(v)), 3) for v in t2.interval(d, S)])
        for m, v in BO[BO.N == N].groupby("model"): note(f"H {N} d, {m}, guard band alone, healthy accepted", ci(by_loc(v, "accepted", True)))
    (out / "extra_checks.json").write_text(json.dumps(OUT, indent=1))
