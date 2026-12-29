"""Second test: how long must a weather station be compared before it can be judged?

The new method (learned reference, neighbour check, told chance) next to the first method, which runs unchanged.
All values come from second_settings.json. Reading the files, trusting neighbours and cutting windows is done by
run_test.py, the frozen code of the first test.

  python second_test.py check-files DATA.zip [DATA.zip ...]
        Checks every file against closed_files.csv and reports completeness. No station is compared with another.

  python second_test.py run DATA.zip [DATA.zip ...] --out RESULTS
        The second test. It stops unless the settings are frozen and every file is the published one.

  python second_test.py open-data DATA.zip [DATA.zip ...] --out RESULTS
        The same calculation on the data of the first test, with 2026 and 2024 as judged years.

Needs Python 3.11 or later with numpy, pandas and scipy. Keep run_test.py and settings.json in the same folder.
"""
import argparse
import csv
import datetime as dt
import glob
import hashlib
import io
import json
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student

import run_test as first                                # frozen code of the first test, used unchanged

HERE = Path(__file__).resolve().parent
KEY = ["location", "station", "year"]                   # one station in one judged year


# ---------------------------------------------------------------- 1. stations, years and neighbours
def read_json(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"))


def kinds(zips):
    """Old or new location, from the log of the download."""
    out = {}
    for z in zips:
        with zipfile.ZipFile(z) as f:
            for n in f.namelist():
                if n.endswith("locations_log.csv"):
                    out.update({r["location"]: r["kind"] for r in csv.DictReader(io.StringIO(f.read(n).decode("utf-8")))})
    return out


def units(data, S, kind=None, orders=None):
    """Every tested station with every judged year for which the station itself has enough hours."""
    for loc, v in data.locations.items():
        k = kind[loc] if kind else "old"
        for t in sorted(v["targets"]):
            for years in orders or S["years"][f"{k}_locations"]:
                if min(data.cover(t, y) for y in years) >= S["years"]["station_min_share_of_hours_each_year"]:
                    yield {"location": loc, "kind": k, "station": t, "year": years[2], "years": tuple(years), "offered": v["neighbours"]}


def neighbours(data, unit, S, F):
    """Trusted neighbours by the rules of the first test, after leaving out copies of the tested station."""
    t, years, q = unit["station"], unit["years"], S["neighbours"]
    past = np.isin(data.year, years[:2])

    def copy(s):
        d = np.abs(data.T[t] - data.T[s])[past]
        d = d[~np.isnan(d)]
        return len(d) > 0 and np.mean(d < q["copy_same_within_C"]) > q["copy_share_of_common_hours"]

    copies = [s for s in unit["offered"] if copy(s)]
    group = [s for s in unit["offered"] if s not in copies and data.km(t, s) <= F["neighbours"]["max_distance_km"]
             and min(data.cover(s, y) for y in years) >= F["data_rules"]["neighbour_min_share_of_hours_each_year"]]
    return (first.trusted(data, t, group, years[0], years[1], F) if group else []), copies


# ---------------------------------------------------------------- 2. the learned reference
class Clock:
    """Hour and season of every hour of the data, as smooth curves, and the number of the day (UTC)."""

    def __init__(self, hours):
        h, a = 2 * np.pi * hours.hour.values / 24, 2 * np.pi * hours.dayofyear.values / 365.25
        ch, sh, ca, sa = np.cos(h), np.sin(h), np.cos(a), np.sin(a)
        self.terms = np.column_stack([np.ones(len(h)), ch, sh, np.cos(2 * h), np.sin(2 * h), ca, sa, ch * ca, ch * sa, sh * ca, sh * sa])
        self.with_range = np.column_stack([np.ones(len(h)), ch, sh, ca, sa])
        self.day = (hours.normalize() - hours[0].normalize()).days.values


def daily_range(m, day, least):
    """Highest minus lowest value of the day, for every hour of that day; missing if the day has too few hours."""
    g = pd.Series(m).groupby(day)
    return np.where(g.transform("count") >= least, g.transform("max") - g.transform("min"), np.nan)


class Reference:
    """y(t) expected from the readings A(t) of some neighbours. Least squares with a small penalty.
    Terms: hour and season, each neighbour against the mean of the neighbours, that mean, and its daily range."""

    def __init__(self, y, A, clock, rows, q):
        self.clock, self.q = clock, q
        self.offset = np.nanmean(y[:, None] - A, 0)
        E, there = self._filled(A)
        m = E.mean(1)
        self.level, self.range = np.nanmean(m), np.nanmean(daily_range(m, clock.day[rows], q["daily_range_min_hours"]))
        X, z = self._terms(E, m, rows), y - m
        ok = there & np.isfinite(z) & np.isfinite(X).all(1)
        P = q["penalty"] * np.eye(X.shape[1])
        P[0, 0] = 0                                     # no penalty on the constant
        self.weights = np.linalg.solve(X[ok].T @ X[ok] + P, X[ok].T @ z[ok])

    def _filled(self, A):
        """Readings moved to the level of y. A missing reading becomes the mean of the others in that hour."""
        E, k = A + self.offset, A.shape[1]
        need = max(2, int(np.ceil(k / 2))) if k > 1 else 1
        return np.where(np.isnan(E), np.nanmean(E, axis=1)[:, None], E), (~np.isnan(A)).sum(1) >= need

    def _terms(self, E, for_range, rows):
        m = E.mean(1)
        v = np.nan_to_num(daily_range(for_range, self.clock.day[rows], self.q["daily_range_min_hours"]) - self.range)
        return np.column_stack([self.clock.terms[rows], E - m[:, None], m - self.level, self.clock.with_range[rows] * v[:, None]])

    def expected(self, A, rows, change=0.0):
        """Expected y, and whether enough neighbours report. change: added to the readings, but not to the daily range."""
        E, there = self._filled(A)
        up = self._filled(A + change)[0]
        return np.where(there, up.mean(1) + np.nan_to_num(self._terms(up, E.mean(1), rows)) @ self.weights, np.nan), there


class Comparison:
    """One station, its trusted neighbours and one judged year, as hourly differences.
    Column 0: station against all neighbours. Columns 1..K: against all but one. Columns K+1..2K: each neighbour against the others."""

    def __init__(self, data, clock, station, ids, years, S, F):
        self.S, self.F, self.K = S, F, len(ids)
        x, A = data.T[station], np.column_stack([data.T[j] for j in ids])
        y1, y2, y3 = (np.flatnonzero(data.year == y) for y in years)
        rest = [[i for i in range(self.K) if i != j] for j in range(self.K)]
        jobs = [(x, list(range(self.K)))] + [(x, c) for c in rest] + [(A[:, j], rest[j]) for j in range(self.K)]
        self.past, self.now, self.effect = [], [], []
        for n, (y, c) in enumerate(jobs):
            learned = Reference(y[y1], A[np.ix_(y1, c)], clock, y1, S["reference"])         # learned in year 1, checked in year 2
            e, there = learned.expected(A[np.ix_(y2, c)], y2)
            self.past.append((y[y2] - e, there))
            learned = Reference(y[y2], A[np.ix_(y2, c)], clock, y2, S["reference"])         # learned again in year 2, used in year 3
            B = A[np.ix_(y3, c)]
            e, there = learned.expected(B, y3)
            self.now.append((y[y3] - e, there))
            effect = []                                 # change of the difference if neighbour j reads 1 C too warm
            for j in range(self.K):
                if n == self.K + 1 + j:
                    effect.append(np.ones(len(y3)))     # the neighbour that is checked itself
                elif j in c:
                    effect.append(e - learned.expected(B, y3, change=np.eye(len(c))[c.index(j)])[0])
                else:
                    effect.append(np.zeros(len(y3)))
            self.effect.append(effect)
        self.known = {}

    def means(self, e, there, N, starts=None):
        """Window means with the completeness rules of the first test."""
        return first.Days(e, e[:, None], there, self.F).windows(N, starts)[0]

    def before(self, N):
        """Everything known before the judged year: window means of the past year, u and number of windows of every column."""
        if N not in self.known:
            W = np.column_stack([self.means(e, there, N) for e, there in self.past])
            n = np.isfinite(W).sum(0)
            self.known[N] = W, np.where(n > 1, np.sqrt(np.nanmean(W ** 2, 0)), np.nan), n
        return self.known[N]

    def guard(self, N, level=None):
        """Guard band of every column: u times the one-sided value of Student's t."""
        q, (_, u, n) = self.S["guard_band"], self.before(N)
        return u * student.ppf(1 - (level or q["one_sided_level"]), np.maximum(q["one_window_is_worth"] * n - 1, 1))

    def judged(self, N, starts=None):
        return np.column_stack([self.means(e, there, N, starts) for e, there in self.now])

    def effects(self, N):
        """Effect of neighbour j on the window means: neighbour, window, column."""
        return np.array([np.column_stack([self.means(np.where(np.isfinite(e), f[j], np.nan), there, N)
                                          for (e, there), f in zip(self.now, self.effect)]) for j in range(self.K)])

    def decide(self, W, N, T, g, bias=0.0):
        """Accept, reject (neither: wait) and whether the window can be judged. W: window means, g: guard bands."""
        K, u = self.K, self.before(N)[1]
        D, L, g0, G = W[:, 0] + bias, W[:, 1:K + 1] + bias, g[0], g[1:K + 1]
        odd = np.nan_to_num(np.abs(W[:, K + 1:]) / u[K + 1:]) > self.S["neighbours"]["suspicious_above_u"]
        ok = np.isfinite(D) & (~odd | np.isfinite(L)).all(1)
        same = lambda a, b: a & (~odd | b).all(1)       # the answer stays the same without each suspicious neighbour
        accept = same(np.abs(D) <= T - g0, np.abs(L) <= T - G)
        reject = same(D >= T + g0, L >= T + G) | same(D <= -T - g0, L <= -T - G)
        return accept & ok, reject & ok, ok

    def shares(self, W, N, T, bias, g=None):
        """Share of all windows accepted, rejected and judged; average of both signs of the bias."""
        g = self.guard(N) if g is None else g
        return np.mean([[v.mean() for v in self.decide(W, N, T, g, s * bias)] for s in ((1, -1) if bias else (1,))], 0)

    def told(self, N, T, judged_windows):
        """Chance of accepting a healthy station and of rejecting an error of 2 T, before the judged year,
        and the range in which the share of one year should lie. Random windows have the spread and the relations of the past windows."""
        q, (W, _, _) = self.S["told_chance"], self.before(N)
        W = W[np.isfinite(W).all(1)]
        rng, m, root = np.random.default_rng(q["seed"]), len(W), np.sqrt(len(W))
        X = rng.standard_normal((q["windows_drawn"], m)) @ W / root
        accept, reject = self.shares(X, N, T, 0)[0], self.shares(X, N, T, 2 * T)[1]
        n2 = max(int(round(judged_windows)), 1)
        r, years = q["correlation_of_windows"], q["years_drawn"]
        true = 1 / np.sqrt((chained(rng.standard_normal((years, m)), r) ** 2).mean(1))       # true spread over measured spread
        V = (chained(rng.standard_normal((years, n2, m)), r) @ W / root * true[:, None, None]).reshape(years * n2, -1)
        share = self.decide(V, N, T, self.guard(N))[0].reshape(years, n2).mean(1)
        return accept, reject, *np.percentile(share, q["range_percent"])


def chained(e, r):
    """Neighbouring windows (axis 1) get the correlation r."""
    x = e.copy()
    for i in range(1, e.shape[1]):
        x[:, i] = r * x[:, i - 1] + np.sqrt(1 - r ** 2) * e[:, i]
    return x


# ---------------------------------------------------------------- 3. everything for one station and one judged year
def study(data, clock, unit, S, F):
    ids, copies = neighbours(data, unit, S, F)
    t, T0, IN, OUT = unit["station"], S["limit_C"], 0.999, 1.001
    me = {k: unit[k] for k in KEY}
    height = [data.meta[t]["elev"] - data.meta[s]["elev"] for s in ids if None not in (data.meta[s]["elev"], data.meta[t]["elev"])]
    info = {**me, "kind": unit["kind"], "offered": len(unit["offered"]), "copies": " ".join(copies), "trusted": len(ids), "trusted_ids": " ".join(ids),
            "supported": len(ids) >= S["neighbours"]["minimum_trusted"], "mean_km": np.mean([data.km(t, s) for s in ids]) if ids else np.nan,
            "height_above_neighbours_m": np.mean(height) if height else np.nan}
    out = {"stations": [info], "shares": [], "told": [], "wrong_neighbour": [], "looks": [], "belgian": belgian(data, unit, copies, S, F), "windows": []}
    if not info["supported"]:
        return out
    c, old = Comparison(data, clock, t, ids, unit["years"], S, F), first.Reference(data, t, ids, unit["years"], F)
    q = S["guard_band"]
    for N in S["windows_days"]:
        W, (P, u, n), j = c.judged(N), c.before(N), old.judge(N)
        info[f"u{N}"], info[f"u{N}_first_method"] = u[0], j["u"]
        same = student.ppf(1 - q["one_sided_level"], max(q["one_window_is_worth"] * j["n2"] - 1, 1))
        for T in S["reported_limits_C"]:
            for m in S["bias_times_limit"]:
                a, b, ok = c.shares(W, N, T, m * T)
                out["shares"].append({**me, "method": "new", "N": N, "T": T, "bias": m, "accept": a, "reject": b, "judged": ok})
                for name, k in (("first, own guard band", j["k"]), ("first, same guard band", same)):
                    g, x = k * j["used"], j["x"]
                    z = [((np.abs(x + s * m * T) <= T - g) & j["ok"], (np.abs(x + s * m * T) >= T + g) & j["ok"]) for s in (1, -1)]
                    out["shares"].append({**me, "method": name, "N": N, "T": T, "bias": m, "accept": np.mean([v[0].mean() for v in z]),
                                          "reject": np.mean([v[1].mean() for v in z]), "judged": j["ok"].mean()})
        if N in S["told_chance"]["windows_days"]:
            accepted, _, ok = c.shares(W, N, T0, 0)
            told = c.told(N, T0, ok * len(W))
            out["told"].append({**me, "N": N, "told_accept": told[0], "told_reject_2T": told[1], "range_low": told[2], "range_high": told[3],
                                "seen_accept": accepted / ok if ok else np.nan})
        if N in (S["main_days"], S["useful_days"]):
            E, v = c.effects(N), []
            for i in range(c.K):
                for e in (S["wrong_neighbour_C"], -S["wrong_neighbour_C"]):
                    X = W + e * E[i]
                    a, r, (h, _, ok) = c.shares(X, N, T0, IN * T0), c.shares(X, N, T0, OUT * T0), c.shares(X, N, T0, 0)
                    v.append((h, a[1] / a[2] if a[2] else np.nan, r[0] / r[2] if r[2] else np.nan))
            out["wrong_neighbour"].append({**me, "N": N, **dict(zip(("accept", "inside", "outside"), np.nanmean(v, 0)))})
        for part, X in (("past", P), ("judged", W)):
            out["windows"] += [{**me, "N": N, "part": part, "window": w, "D": X[w, 0], "u": u[0], "suspicious": int((np.abs(X[w, c.K + 1:]) > u[c.K + 1:]).sum())}
                               for w in range(len(X))]
    out["looks"] = looks(c, S, me)
    c.effect = None                                     # only needed above; saves memory
    out["comparison"] = c
    return out


def looks(c, S, me):
    """Several looks at the same comparison: the first look that allows a decision counts."""
    T, rows, days = S["limit_C"], [], len(c.now[0][0]) // 24
    starts = np.arange(0, days - max(S["windows_days"]) + 1, S["looks"]["first_day_every_days"])
    W = {}
    for name, p in S["looks"]["plans"].items():
        Ns = range(p["days"][0], p["days"][1] + 1) if p.get("every_day") else p["days"]
        for N in Ns:
            if N not in W:
                W[N] = c.judged(N, starts)
        for case, m in (("healthy", 0), ("inside", 0.999), ("outside", 1.001), ("twice", 2)):
            for s in (1, -1) if m else (1,):
                said, when, seen = np.zeros(len(starts)), np.full(len(starts), np.nan), np.zeros(len(starts), bool)
                for N in Ns:
                    a, r, ok = c.decide(W[N], N, T, c.guard(N, p["one_sided_level"]), s * m * T)
                    new = (said == 0) & (a | r)
                    said[new], when[new] = np.where(a, 1, -1)[new], N
                    seen |= ok
                rows.append({**me, "plan": name, "case": case, "accept": np.mean(said == 1), "reject": np.mean(said == -1), "judged": seen.mean(),
                             "day": np.nanmean(when) if np.isfinite(when).any() else np.nan})
    return rows


def belgian(data, unit, copies, S, F):
    """Published rule: mean absolute hourly difference from the median of the neighbours, all moved to the height of the station."""
    q, t, y = S["belgian_rule"], unit["station"], unit["year"]
    h = lambda s: data.meta[s]["elev"]
    ids = [s for s in unit["offered"] if s not in copies and None not in (h(s), h(t)) and data.km(t, s) <= F["neighbours"]["max_distance_km"]
           and data.cover(s, y) >= F["data_rules"]["neighbour_min_share_of_hours_each_year"]]
    ids = sorted(ids, key=lambda s: data.km(t, s))[:q["most_neighbours"]]
    if len(ids) < S["neighbours"]["minimum_trusted"]:
        return []
    i = data.year == y
    e = data.T[t][i] - first.median_of(np.column_stack([data.T[s][i] + q["height_C_per_m"] * (h(s) - h(t)) for s in ids]), 2)
    rows = []
    for N, limit in q["limit_C"].items():
        for b in (0, 1, 1.5, 2):
            v = [first.Days(np.abs(e + s * b), e[:, None], np.isfinite(e), F).windows(int(N))[0] for s in ((1, -1) if b else (1,))]
            rows.append({k: unit[k] for k in KEY} | {"N": int(N), "bias_C": b, "flagged": np.mean([np.mean(w[np.isfinite(w)] >= limit) if np.isfinite(w).any() else np.nan for w in v])})
    return rows


# ---------------------------------------------------------------- 4. averages, intervals and pass marks
def by_location(stations, table, column, waiting):
    """One value per location: the mean over its stations and judged years.
    waiting: stations without a result count as 0 (True) or are left out (False)."""
    v = stations[KEY].merge(table[KEY + [column]], on=KEY, how="left")
    return (v.fillna({column: 0.0}) if waiting else v.dropna(subset=[column])).groupby("location")[column].mean()


def interval(v, S):
    """Mean over the locations with its 95% interval."""
    v, q = np.asarray(v, float), S["intervals"]
    if not len(v):
        return [float("nan")] * 3
    i = np.random.default_rng(q["seed"]).integers(len(v), size=(q["resamples"], len(v)))
    return [float(v.mean()), *map(float, np.percentile(v[i].mean(1), [2.5, 97.5]))]


def pick(T, S, method="new", N=None, limit=None, bias=0):
    a = T["shares"]
    a = a[(a.method == method) & (a.N == (N or S["main_days"])) & (a["T"] == (limit or S["limit_C"])) & (a.bias == bias)].copy()
    a["wrong"] = np.where(a.judged > 0, (a.reject if bias < 1 else a.accept) / a.judged.where(a.judged > 0), np.nan)
    return a


def numbers(T, S, st, method="new", N=None, limit=None):
    """The main results of one method: means and intervals over the locations of the station table st."""
    g = lambda b, col, w: interval(by_location(st, pick(T, S, method, N, limit, b), col, w), S)
    return {"healthy accepted": g(0, "accept", True), "error of 1.5 limits rejected": g(1.5, "reject", True), "error of 2 limits rejected": g(2, "reject", True),
            "wrong just inside": g(0.999, "wrong", False), "wrong just outside": g(1.001, "wrong", False), "healthy rejected": g(0, "reject", False)}


def marks(T, S, st=None):
    """The five pass marks, for all locations or for a part of them."""
    st = T["stations"] if st is None else st
    N, n30, L = S["main_days"], S["useful_days"], S["pass_limits"]
    a, b = numbers(T, S, st), numbers(T, S, st, N=n30)
    gain = {k: interval(by_location(st, pick(T, S, bias=m), c, True) - by_location(st, pick(T, S, "first, same guard band", bias=m), c, True), S)
            for k, m, c in (("healthy accepted", 0, "accept"), ("error of 2 limits rejected", 2, "reject"))}
    f = T["wrong_neighbour"]
    fault = {k: interval(by_location(st, f[f.N == N], k, False), S) for k in ("inside", "outside")}
    t = T["told"][T["told"].N == N].assign(error=lambda q: (q.told_accept - q.seen_accept).abs())
    told = interval(by_location(st, t, "error", False), S)
    out = {"Main 1": {"values": {k: a[k] for k in ("wrong just inside", "wrong just outside")}},
           "Main 2": {"values": gain}, "3": {"values": fault},
           "4": {"values": {k: b[k] for k in ("healthy accepted", "error of 2 limits rejected")}}, "5": {"values": {"average error": told}}}
    low, high = lambda k: min(v[1] for v in out[k]["values"].values()), lambda k: max(v[2] for v in out[k]["values"].values())
    met = {"Main 1": high("Main 1") <= L["wrong"], "Main 2": low("Main 2") > 0, "3": high("3") <= L["wrong"], "4": low("4") > L["useful"], "5": high("5") <= L["told_error"]}
    for k in out:
        out[k]["met"] = bool(met[k])
    return out


def fixed_limits(T, S, st):
    """The station's own uncertainty against one limit for all stations. Both give 5% false alarms in the past year."""
    rows, w = [], T["windows"].dropna(subset=["D"]).merge(st[KEY], on=KEY)
    for N in (7, S["main_days"], S["useful_days"]):
        p, j = (w[(w.N == N) & (w.part == y)] for y in ("past", "judged"))
        for name, own in (("own uncertainty", True), ("one limit for all", False)):
            size = lambda q, b=0: (q.D + b).abs() / (q.u if own else 1)
            share = lambda q, L, b=0: q.assign(f=size(q, b) > L).groupby("location").f.mean()
            lo, hi = 0.0, 50.0
            for _ in range(50):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if share(p, mid).mean() > 0.05 else (lo, mid)
            f = share(j, hi)
            rows.append({"N": N, "rule": name, "limit": hi, "false alarms": f.mean(), "highest at one location": f.max(),
                         **{f"found {b} C": np.mean([share(j, hi, s * b).mean() for s in (1, -1)]) for b in (1, 1.5, 2)}})
    return pd.DataFrame(rows)


def common_guard(T, S, st, C):
    """The station's own guard band against one for all stations: from the pooled uncertainty, or with the same average risk.
    The risk is shown for quiet and for noisy locations (u up to half the limit, and above it). u is known before the judged year."""
    rows, T0 = [], S["limit_C"]
    own = {k: c for k, c in C.items() if k[0] in set(st.location)}
    for N in (S["main_days"], S["useful_days"]):
        W = {k: c.judged(N) for k, c in own.items()}

        def run(G):
            v = []
            for k, c in own.items():
                g = c.guard(N) if G is None else np.full(2 * c.K + 1, G)
                h, i, o = c.shares(W[k], N, T0, 0, g), c.shares(W[k], N, T0, 0.999 * T0, g), c.shares(W[k], N, T0, 1.001 * T0, g)
                v.append(dict(zip(KEY, k)) | {"accept": h[0], "inside": i[1] / i[2] if i[2] else np.nan, "outside": o[0] / o[2] if o[2] else np.nan})
            return pd.DataFrame(v)

        base = run(None)
        risk = lambda q: q.groupby("location").inside.mean()
        u2 = pd.Series({k: c.before(N)[1][0] ** 2 for k, c in own.items()}).groupby(level=0).mean()
        noisy = u2.index[np.sqrt(u2) > T0 / 2]
        lo, hi = 0.0, 3.0
        for _ in range(25):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if risk(run(mid)).mean() > risk(base).mean() else (lo, mid)
        pooled = student.ppf(1 - S["guard_band"]["one_sided_level"], np.inf) * np.sqrt(u2.mean())
        for name, q in (("own guard band", base), (f"one for all, same average risk ({hi:.2f} C)", run(hi)), (f"one for all, pooled uncertainty ({pooled:.2f} C)", run(pooled))):
            r = risk(q).dropna()
            r_noisy, r_quiet = r[r.index.isin(noisy)], r[~r.index.isin(noisy)]
            rows.append({"N": N, "guard band": name, "healthy accepted": by_location(st, q, "accept", True).mean(), "wrong just inside": r.mean(),
                         f"wrong at the {len(r_quiet)} quiet locations": r_quiet.mean(), f"wrong at the {len(r_noisy)} noisy locations": r_noisy.mean()})
    return rows


# ---------------------------------------------------------------- 5. files, safety and report
def sha256(b):
    return hashlib.sha256(b).hexdigest()


def closed_files(zips):
    """Compare every data file with the published list. Returns the problems."""
    want = {r["file"]: r["sha256"] for r in csv.DictReader(io.StringIO((HERE / "closed_files.csv").read_text(encoding="utf-8"))) if r["file"]}
    seen, bad = set(), []
    for z in zips:
        with zipfile.ZipFile(z) as f:
            for n in f.namelist():
                if n.startswith(("uscrn/", "ghcnh/")):
                    seen.add(n)
                    if want.get(n) != sha256(f.read(n)):
                        bad.append(f"{Path(z).name}: {n} is not the published file")
    return bad + [f"missing: {n}" for n in want if n not in seen]


def not_ready(S):
    """Reasons why the test may not be run yet."""
    why = [] if S["status"].startswith("FROZEN") else ["the settings are still a draft"]
    why += [f"public record: {k} is empty" for k, v in S["public_record"].items() if not v]
    for name, want in S["checksums_sha256"].items():
        p = HERE / name
        if not want or not p.exists() or sha256(p.read_bytes()) != want:
            why.append(f"{name} is missing or not the published version")
    return why


def calculate(data, S, F, kind=None, orders=None, tell=True):
    """All tables of the test."""
    clock, start, todo = Clock(data.hours), time.time(), list(units(data, S, kind, orders))
    out, C = {}, {}
    for i, u in enumerate(todo, 1):
        r = study(data, clock, u, S, F)
        if "comparison" in r:
            C[tuple(u[k] for k in KEY)] = r.pop("comparison")
        for k, v in r.items():
            out.setdefault(k, []).extend(v)
        if tell and (i % 10 == 0 or i == len(todo)):
            print(f"  {i} of {len(todo)} station-years ({(time.time() - start) / 60:.1f} min)", flush=True)
    return {k: pd.DataFrame(v) for k, v in out.items()}, C


def percent(v):
    return "no result" if not np.isfinite(v[0]) else f"{100 * v[0]:.1f}% ({100 * v[1]:.1f} to {100 * v[2]:.1f})"


def table(q, digits=1):
    """Markdown table; shares in percent."""
    show = lambda c, v: v if isinstance(v, str) else f"{v:.2f}" if c in ("limit",) else str(int(v)) if c == "N" else f"{100 * v:.{digits}f}%"
    return "\n".join(["| " + " | ".join(q.columns) + " |", "|" + " --- |" * len(q.columns)] + ["| " + " | ".join(show(c, v) for c, v in zip(q.columns, r)) + " |" for r in q.values])


def report(T, S, C, title):
    st, L = T["stations"], [f"# {title}", ""]
    m = marks(T, S)
    L += [f"Stations and judged years: {len(st)}. Locations: {st.location.nunique()}. Locations without a result: {st.groupby('location').supported.any().eq(False).sum()}.", "",
          "| Mark | Question | Result | Met |", "| --- | --- | --- | --- |"]
    for q in S["pass_marks"]:
        r = m[q["id"]]
        L.append(f"| {q['id']} | {q['question']} ({q['days']} days) | " + "; ".join(f"{k} {percent(v)}" for k, v in r["values"].items()) + f" | {'yes' if r['met'] else 'NO'} |")
    L += ["", "Mean over the locations with its 95% interval. Limit " + f"{S['limit_C']} C.", "", "## By length of the comparison", "",
          "| Days | Healthy accepted | First method, same guard band | Error of 2 C rejected | First method, same guard band | Wrong just inside | Wrong just outside |", "|" + " --- |" * 7]
    for N in S["windows_days"]:
        a, b = numbers(T, S, st, N=N), numbers(T, S, st, "first, same guard band", N)
        L.append(f"| {N} | " + " | ".join(percent(v) for v in (a["healthy accepted"], b["healthy accepted"], a["error of 2 limits rejected"], b["error of 2 limits rejected"], a["wrong just inside"], a["wrong just outside"])) + " |")
    L += ["", "## By limit", "", "| Limit | Days | Healthy accepted | Error of 2 limits rejected | Wrong just inside | Wrong just outside |", "|" + " --- |" * 6]
    for lim in S["reported_limits_C"]:
        for N in (S["main_days"], S["useful_days"]):
            a = numbers(T, S, st, N=N, limit=lim)
            L.append(f"| {lim} C | {N} | " + " | ".join(percent(a[k]) for k in ("healthy accepted", "error of 2 limits rejected", "wrong just inside", "wrong just outside")) + " |")
    L += ["", "## By size of the error", "", "Error as a multiple of the limit, both signs. The rest of the windows waits.", "", "| Error | " + " | ".join(f"Accepted, {N} days | Rejected, {N} days" for N in (S["main_days"], S["useful_days"])) + " |", "|" + " --- |" * 5]
    for e in S["bias_times_limit"]:
        L.append(f"| {e:g} | " + " | ".join(f"{100 * by_location(st, pick(T, S, N=N, bias=e), c, True).mean():.1f}%" for N in (S["main_days"], S["useful_days"]) for c in ("accept", "reject")) + " |")
    L += ["", "## By group of locations and by judged year", "", "| Group | Locations | " + " | ".join(q["id"] for q in S["pass_marks"]) + " |", "|" + " --- |" * (2 + len(S["pass_marks"]))]
    groups = [(f"{k} locations", st[st.kind == k]) for k in ("old", "new")] + [(f"judged {y}", st[st.year == y]) for y in sorted(st.year.unique())]
    for name, q in groups:
        if len(q):
            z = marks(T, S, q)
            L.append(f"| {name} | {q.location.nunique()} | " + " | ".join("; ".join(percent(v) for v in z[p["id"]]["values"].values()) for p in S["pass_marks"]) + " |")
    L += ["", "## Height above the neighbours", "", f"High: the station stands at least {S['high_station_m']} m above the mean of its trusted neighbours.", "",
          f"| Group | Locations with a result | Mean u, {S['main_days']} days | Healthy accepted, {S['main_days']} days | {S['useful_days']} days | Told chance of 80% within {S['useful_days']} days |", "|" + " --- |" * 6]
    ok = st[st.supported]
    up = ok.groupby("location").height_above_neighbours_m.mean() >= S["high_station_m"]
    sure = T["told"][T["told"].N <= S["useful_days"]].assign(c=lambda q: q[["told_accept", "told_reject_2T"]].min(axis=1)).groupby(["location", "N"]).c.mean().groupby("location").max() >= 0.8
    for name, places in (("high", up.index[up]), ("other", up.index[~up])):
        q = ok[ok.location.isin(places)]
        if len(q):
            L.append(f"| {name} | {len(places)} | {q.groupby('location')['u' + str(S['main_days'])].mean().mean():.2f} C | "
                     + " | ".join(percent(numbers(T, S, q, N=N)["healthy accepted"]) for N in (S["main_days"], S["useful_days"])) + f" | {int(sure.reindex(places).sum())} |")
    f = numbers(T, S, st, "first, own guard band")
    L += ["", "## First method with its own guard band, 14 days", "", "; ".join(f"{k} {percent(v)}" for k, v in f.items())]
    t = T["told"].dropna(subset=["seen_accept"]).copy()
    t["held"] = (t.seen_accept >= t.range_low - 1e-9) & (t.seen_accept <= t.range_high + 1e-9)
    t["error"] = (t.told_accept - t.seen_accept).abs()
    q = t[t.N.isin([7, 14, 30])].groupby(["location", "year", "N"])[["told_accept", "seen_accept"]].mean()
    q["group"] = pd.cut(q.told_accept, np.linspace(0, 1, 11), include_lowest=True).astype(str)
    q = q.groupby("group").agg(told=("told_accept", "mean"), seen=("seen_accept", "mean"), cases=("told_accept", "size")).reset_index(drop=True)
    L += ["", "## Told chance and what then happened", "", "| Days | Average error | Seen share inside the told range |", "| --- | --- | --- |"]
    L += [f"| {N} | {percent(interval(v.groupby('location').error.mean(), S))} | {percent(interval(v.groupby('location').held.mean(), S))} |" for N, v in t.groupby("N") if N in (7, 14, 30)]
    L += ["", "| Told | Seen | Cases |", "| --- | --- | --- |"] + [f"| {100 * a:.0f}% | {100 * b:.0f}% | {int(n)} |" for a, b, n in q.values]
    k = T["looks"]
    L += ["", "## Several looks at the same comparison", "", "| Plan | Healthy accepted | Error of 2 C rejected | Wrong just inside | Wrong just outside | Mean day, healthy | Mean day, 2 C |", "|" + " --- |" * 7]
    for p in S["looks"]["plans"]:
        z = {c: k[(k.plan == p) & (k.case == c)].groupby(KEY)[["accept", "reject", "judged", "day"]].mean().reset_index() for c in ("healthy", "inside", "outside", "twice")}
        w = lambda c, col: interval(by_location(st, z[c].assign(w=z[c][col] / z[c].judged.where(z[c].judged > 0)), "w", False), S)
        d = lambda c: by_location(st, z[c], "day", False).mean()
        L.append(f"| {p} | {percent(interval(by_location(st, z['healthy'], 'accept', True), S))} | {percent(interval(by_location(st, z['twice'], 'reject', True), S))} | {percent(w('inside', 'reject'))} | {percent(w('outside', 'accept'))} | {d('healthy'):.0f} | {d('twice'):.0f} |")
    L += ["", "## Own uncertainty against one limit for all stations", "", "Both rules give 5% false alarms in the past year.", "", table(fixed_limits(T, S, st)), "",
          "## Own guard band against one guard band for all stations", "", f"Quiet: u up to {S['limit_C'] / 2} C. Noisy: u above it. u is known before the judged year.", ""]
    rows = common_guard(T, S, st, C)
    for N in dict.fromkeys(r["N"] for r in rows):
        L += [table(pd.DataFrame([r for r in rows if r["N"] == N])), ""]
    L += ["## Belgian rule", ""]
    b = T["belgian"]
    if len(b):
        b = b.groupby(["location", "N", "bias_C"]).flagged.mean().groupby(["N", "bias_C"]).mean().unstack("bias_C").reset_index()
        b.columns = ["N"] + ["healthy flagged" if c == 0 else f"{c:g} C found" for c in b.columns[1:]]
        L.append(table(b))
    bad = st[~st.supported]
    L += ["", "## Stations without enough trusted neighbours", "", ", ".join(f"{r.station} ({r.year})" for r in bad.itertuples()) or "none", "", "## Copies of tested stations that were left out", "",
          ", ".join(sorted({f"{r.station}: {r.copies}" for r in st.itertuples() if r.copies})) or "none"]
    return "\n".join(L) + "\n", m


def save(folder, T, S, C, title):
    folder.mkdir(parents=True, exist_ok=False)
    for k, v in T.items():
        v.to_csv(folder / f"{k}.csv", index=False, float_format="%.6g")
    text, m = report(T, S, C, title)
    (folder / "report.md").write_text(text, encoding="utf-8")
    (folder / "marks.json").write_text(json.dumps(m, indent=1), encoding="utf-8")
    return text


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("what", choices=["check-files", "run", "open-data"])
    p.add_argument("zips", nargs="+", type=Path)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    a.zips = [Path(q) for z in a.zips for q in (sorted(glob.glob(str(z))) or [str(z)])]      # Windows does not expand *.zip itself
    S, F = read_json("second_settings.json"), read_json("settings.json")
    if a.what != "check-files" and (a.out is None or a.out.exists()):
        sys.exit("Give a new folder with --out. Results are never overwritten.")
    if a.what == "open-data":
        data = first.Data(a.zips, F)
        for name, years in (("judged 2026", (2024, 2025, 2026)), ("judged 2024", (2026, 2025, 2024))):
            print(name)
            T, C = calculate(data, S, F, orders=[years])
            print(save(a.out / name.replace(" ", "_"), T, S, C, f"Open data, {name} (development, not a test)").split("\n## ")[0])
        return
    problems = closed_files(a.zips)
    kind = kinds(a.zips)
    if a.what == "check-files":
        data = first.Data(a.zips, F, S["years"]["first_year"])
        for loc, v in data.locations.items():
            for t in sorted(v["targets"]):
                years = [y for y in range(S["years"]["first_year"], 2027) if data.cover(t, y) > 0]
                print(f"{kind.get(loc, '?'):4s} {loc}: {t}, {len(v['neighbours'])} neighbours; hours in % " + ", ".join(f"{y}: {100 * data.cover(t, y):.0f}" for y in years))
        print("\n".join(problems) or f"All files are the published ones. Locations: {len(data.locations)}.")
        return
    why = not_ready(S) + problems
    if why:
        sys.exit("The test was not started:\n  " + "\n  ".join(why[:20]))
    with open(HERE / "run-log-second-test.txt", "a", encoding="utf-8") as f:
        f.write(f"{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M} UTC  run started, {len(a.zips)} zip files, results in {a.out.name}\n")
    T, C = calculate(first.Data(a.zips, F, S["years"]["first_year"]), S, F, kind)
    print(save(a.out, T, S, C, "Second test").split("\n## ")[0])


if __name__ == "__main__":
    main()
