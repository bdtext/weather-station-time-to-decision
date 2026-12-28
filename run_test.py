"""How long must a weather station be compared before it can be judged?

Final test code. All values come from settings.json.

  python run_test.py check-files DATA.zip [DATA.zip ...]
        Reads every file and reports completeness only. No station is compared with another.

  python run_test.py run DATA.zip [DATA.zip ...] --out RESULTS
        Runs the study. For any station outside Oklahoma it stops unless the settings file is frozen:
        status "FROZEN", public address and date filled in, and all checksums correct.

Needs Python 3.11 or later with numpy, pandas and scipy.
"""
import argparse
import datetime as dt
import hashlib
import io
import json
import re
import sys
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta, norm, rankdata
from scipy.stats import t as student

warnings.filterwarnings("ignore", message="All-NaN|Mean of empty|Degrees of freedom")
warnings.filterwarnings("ignore", category=RuntimeWarning)
HERE = Path(__file__).resolve().parent
SEASON = {12: "winter", 1: "winter", 2: "winter", 3: "spring", 4: "spring", 5: "spring",
          6: "summer", 7: "summer", 8: "summer", 9: "autumn", 10: "autumn", 11: "autumn"}


# ---------------------------------------------------------------- 1. reading the files
class Data:
    """All stations of one or more zip files as hourly temperatures (UTC)."""

    def __init__(self, zips, S, first_year=None):
        self.S, q = S, S["data_rules"]
        self.bad, self.lo, self.hi = q["quality_codes_removed"], q["temperature_min_C"], q["temperature_max_C"]
        first = first_year or S["years"]["first_offset"]
        self.hours = pd.date_range(f"{first}-01-01 00:00", S["years"]["last_hour"], freq="h")
        self.year, self.month = self.hours.year.values, self.hours.month.values
        self.T, self.meta, self.locations, self.notes = {}, {}, {}, []
        tables = {}                                     # one station table can cover several zip files
        for z in map(Path, zips):
            with zipfile.ZipFile(z) as f:
                names = f.namelist()
                tab = [n for n in names if n.endswith("stations_chosen.csv")]
                if len(tab) != 1:
                    raise SystemExit(f"{z.name}: expected one stations_chosen.csv, found {len(tab)}")
                key = f.read(tab[0])
                files = tables.setdefault(key, {})
                for n in names:
                    if re.search(r"(CRNH0203|GHCNh_).*\.(txt|psv)$", n):
                        files[Path(n).name] = f.read(n)
        for key, files in tables.items():
            self._read_set(pd.read_csv(io.BytesIO(key), dtype=str, encoding="utf-8"), files)

    def _read_set(self, tab, files):
        crn, air = {}, {}
        for n in sorted(files):
            m = re.match(r"CRNH0203-(\d{4})-(.+)\.txt$", n)
            g = re.match(r"GHCNh_(.{11})_(\d{4})\.(?:txt|psv)$", n)
            if m:
                crn.setdefault(m[2], []).append(files[n])
            elif g:
                air.setdefault(g[1], []).append(files[n])
        plain = lambda s: re.sub(r"[^a-z0-9]+", "_", str(s).lower()).strip("_")
        row = {r.station_id: r for r in tab.itertuples(index=False)}
        areas = list(dict.fromkeys(tab.area))
        for t in crn:                                   # which location does each target belong to?
            hit = [a for a in areas if plain(a) == plain(t)] or [a for a in areas if plain(a) in plain(t)]
            if len(hit) != 1:
                raise SystemExit(f"target {t}: cannot find its location in the station table ({hit})")
            loc = self.locations.setdefault(hit[0], {"targets": [], "neighbours": []})
            loc["targets"].append(t)
            self._uscrn(t, crn[t], row.get(t))
        for a in areas:
            for s in tab[(tab.area == a) & (tab["name"] != "USCRN")].station_id:
                if s not in air:
                    raise SystemExit(f"{a}: no files for neighbour {s}")
                self.locations[a]["neighbours"].append(s)
                self._ghcnh(s, air[s], row[s])

    def _meta(self, s, r, lat=None, lon=None, elev=None):
        def num(v):
            try:
                v = float(v)
                return v if np.isfinite(v) and v > -900 else None
            except (TypeError, ValueError):
                return None
        self.meta[s] = {"lat": num(getattr(r, "lat", None)) or num(lat), "lon": num(getattr(r, "lon", None)) or num(lon),
                        "elev": next((v for v in (num(getattr(r, "elevation_m", None)), num(elev), num(self.S.get("elevations_m", {}).get(s))) if v is not None), None),
                        "km": num(getattr(r, "km_to_uscrn", None))}

    def _uscrn(self, s, blobs, r):
        """T_CALC, from NOAA's original layout or from the shortened files of the wide test."""
        t, v, pos = [], [], (None, None)
        for b in blobs:
            lines = b.decode("latin-1").splitlines()
            short = lines[0].startswith("UTC_DATE|")
            for x in lines[1:] if short else lines:
                p = x.split("|") if short else x.split()
                if "\0" in x or len(p) < (4 if short else 10):
                    continue                            # damaged line
                t.append(p[0] + p[1] if short else p[1] + p[2])
                v.append(float(p[2] if short else p[8]))
                if not short:
                    pos = (p[7], p[6])
        x = pd.Series(v, index=pd.to_datetime(t, format="%Y%m%d%H%M")).replace(-9999.0, np.nan)
        x = x[~x.index.duplicated()]
        self.T[s] = x.where(x.between(self.lo, self.hi)).reindex(self.hours).values
        self._meta(s, r, *pos)

    def _ghcnh(self, s, blobs, r):
        """Nearest accepted report to each hour, at most 15 minutes away."""
        parts, elev, lost = [], None, 0
        for b in blobs:
            head = b.split(b"\n", 1)[0].decode("utf-8", "replace").strip().split("|")
            use = [c for c in ("DATE", "ELEVATION", "temperature", "temperature_Quality_Code") if c in head]
            a = pd.read_csv(io.BytesIO(b.replace(b"\0", b"")), sep="|", usecols=use, dtype=str, quoting=3, encoding_errors="replace")
            if "ELEVATION" in a and len(a):
                elev = a.ELEVATION.iloc[0]
            a = a.dropna(subset=["temperature"])
            y = pd.to_numeric(a.temperature, errors="coerce")
            lost += int(y.isna().sum())
            ok = ~a.temperature_Quality_Code.isin(self.bad) & y.between(self.lo, self.hi)
            parts.append(pd.Series(y[ok].values, index=pd.to_datetime(a.DATE[ok])))
        x = pd.concat(parts)
        x = x[~x.index.duplicated()].sort_index()
        near = pd.Timedelta(minutes=self.S["time"]["hourly_match_max_minutes"])
        self.T[s] = x.reindex(self.hours, method="nearest", tolerance=near).values
        self._meta(s, r, elev=elev)
        if lost:
            self.notes.append(f"{s}: {lost} unreadable temperatures")

    def cover(self, s, year):
        return float(np.mean(~np.isnan(self.T[s][self.year == year])))

    def km(self, a, b):
        p, q = self.meta[a], self.meta[b]
        if None in (p["lat"], p["lon"], q["lat"], q["lon"]):
            return q["km"]                              # distance from the station table
        f, g = np.radians(p["lat"]), np.radians(q["lat"])
        h = np.sin((g - f) / 2) ** 2 + np.cos(f) * np.cos(g) * np.sin(np.radians(q["lon"] - p["lon"]) / 2) ** 2
        return float(12742 * np.arcsin(np.sqrt(h)))


# ---------------------------------------------------------------- 2. the method
def median_of(D, need):
    m = np.nanmedian(D, axis=1)
    m[(~np.isnan(D)).sum(1) < need] = np.nan
    return m


def trusted(data, target, group, y1, y2, S):
    """Neighbours whose same-month difference from the others in the group did not change from y1 to y2."""
    q, ids, keep = S["neighbours"], [*group, target], []
    ym = data.year * 100 + data.month
    rows = {(y, m): np.where(ym == y * 100 + m)[0] for y in (y1, y2) for m in range(1, 13)}
    for a in group:
        change = []
        for b in ids:
            if b == a:
                continue
            d, e = data.T[a] - data.T[b], []
            for m in range(1, 13):
                u, v = d[rows[y1, m]], d[rows[y2, m]]
                if min(np.mean(~np.isnan(u)), np.mean(~np.isnan(v))) >= q["stability_min_share_of_hours_in_month"]:
                    e.append(np.nanmean(v) - np.nanmean(u))
            if len(e) >= q["stability_min_shared_months"]:
                change.append(np.median(e))
        if change and abs(np.median(change)) <= q["stability_max_median_same_month_change_C"]:
            keep.append(a)
    return keep


class Days:
    """One year of hourly differences, added up by day (UTC). hours_a_day is 24, or 8 for the daytime check."""

    def __init__(self, d, D, present, S, hours_a_day=24):
        self.S, self.h = S, hours_a_day
        self.n = n = len(d) // 24
        cut = lambda a: a[:n * 24].reshape(n, 24, *a.shape[1:])
        there = cut(present)
        run = longest = np.zeros(n, int)
        for i in range(24):
            run = np.where(there[:, i], 0, run + 1)
            longest = np.maximum(longest, run)
        q = S["complete_day"]
        self.good = ((~there).sum(1) <= q["max_missing_hours"]) & (longest <= q["max_missing_hours_in_a_row"])
        self.there = there.sum(1)
        self.sum, self.cnt = np.nansum(cut(d), 1), (~np.isnan(cut(d))).sum(1)
        self.Sum, self.Cnt = np.nansum(cut(D), 1), (~np.isnan(cut(D))).sum(1)

    def windows(self, N, starts=None):
        """Mean difference, whether the window can be judged, and the mean difference from each neighbour."""
        q = self.S["window"]
        starts = np.arange(self.n // N) * N if starts is None else starts
        i = starts[:, None] + np.arange(N)
        g = self.good[i]
        ok = (self.there[i].sum(1) / (24 * N) >= q["min_share_of_hours"]) & (g.mean(1) >= q["min_share_of_complete_days"])
        c = (self.cnt[i] * g).sum(1)
        x = np.where(ok & (c > 0), (self.sum[i] * g).sum(1) / np.maximum(c, 1), np.nan)
        C = self.Cnt[i].sum(1)
        W = np.where(ok[:, None] & (C / (self.h * N) >= q["min_share_of_hours"]), self.Sum[i].sum(1) / np.maximum(C, 1), np.nan)
        return x, W


class Reference:
    """Everything known before the judged year, and the differences in that year."""

    def __init__(self, data, target, ids, years, S, fault=None, hours=None):
        self.S, self.k = S, len(ids)
        A = np.column_stack([data.T[target] - data.T[j] for j in ids])
        a1, a2, a3 = (A[data.year == y].copy() for y in years)
        self.when = data.hours[data.year == years[2]]
        if fault:                                       # this neighbour reads fault[1] too warm in the judged year
            a3[:, ids.index(fault[0])] -= fault[1]
        need = max(2, int(np.ceil(self.k / 2))) if self.k > 1 else 1
        there2, there3 = ~np.isnan(median_of(a2, need)), ~np.isnan(median_of(a3, need))
        if hours is not None:                           # daytime check: only these hours count
            for a, y in ((a1, years[0]), (a2, years[1]), (a3, years[2])):
                a[~hours[data.year == y]] = np.nan
        self.h = 24 if hours is None else 8
        o1, o2 = np.nanmean(a1, 0), np.nanmean(a2, 0)
        self.offset = np.nanmean(median_of(a2 - o2, need))
        self.D3, self.there3 = a3 - o2, there3
        self.d2, self.d3 = median_of(a2 - o1, need), median_of(a3 - o2, need) - self.offset
        self.y2 = Days(self.d2, a2 - o1, there2, S, self.h)
        self.y3 = Days(self.d3, self.D3, there3, S, self.h)
        self.known = {}

    def spread(self, W):
        n = (~np.isnan(W)).sum(1)
        s = np.nanstd(W, axis=1, ddof=1) if self.k > 1 else np.full(len(W), np.nan)
        return np.where(n >= 2, self.S["decision"]["spread_factor"] * s / np.sqrt(np.maximum(n, 1)), np.nan)

    def before(self, N):
        """u(N), k and the limit for the spread, all from the calibration year."""
        if N not in self.known:
            x, W = self.y2.windows(N)
            n = int(np.isfinite(x).sum())
            s = self.spread(W)
            q = self.S["decision"]
            self.known[N] = (np.sqrt(np.nanmean(x ** 2)) if n > 1 else np.nan,
                             student.ppf(norm.cdf(q["k_coverage_in_standard_deviations"]), n - 1) if n > 1 else np.nan,
                             np.nanpercentile(s, q["spread_percentile"]) if np.isfinite(s).any() else np.nan, n)
        return self.known[N]

    def judge(self, N, starts=None, add=None):
        """Windows of the judged year: D, u after the disagreement check, u, k. add = hourly error put on the target."""
        u, k, limit, n = self.before(N)
        x, W = self.y3.windows(N, starts)
        if add is not None:
            x, _ = Days(self.d3 + add, self.D3, self.there3, self.S, self.h).windows(N, starts)
        s = self.spread(W)
        used = np.where(s > limit, np.fmax(u, s), u)
        if not np.isfinite(u):
            x = np.full(len(x), np.nan)
        return {"x": x, "ok": np.isfinite(x), "used": used, "u": u, "k": k, "n2": n, "flag": s > limit}


def decide(rule, x, T, j, S):
    """Two arrays: accept, reject. Neither means wait."""
    a, B = np.abs(x), S["baselines"]
    if rule == "simple":
        return a < T, a >= T
    if rule == "lorenc_hammon":                         # healthy N(0, u2) against a fault spread evenly over +-R
        q = B["lorenc_hammon"]
        f = q["prior_fault"] / (2 * q["fault_spread_C"])
        p = f / (f + (1 - q["prior_fault"]) * norm.pdf(x, 0, j["u"]))
        return p <= 1 - q["certainty"], p >= q["certainty"]
    g = {"final": j["k"] * j["used"], "2u": B["numbers"]["two_u_k"] * j["u"], "1.645u": B["numbers"]["risk_optimal_k"] * j["u"]}[rule]
    return a <= T - g, a >= T + g


def rates(rule, j, bias, T, S, windows=None):
    """Share of judged windows accepted and rejected, average of both signs of the bias."""
    ok = j["ok"] if windows is None else j["ok"] & windows
    if not ok.any():
        return np.nan, np.nan
    r = [[v[ok].mean() for v in decide(rule, j["x"] + s * bias, T, j, S)] for s in (1, -1)]
    return tuple(np.mean(r, 0))


# ---------------------------------------------------------------- 3. everything for one target station
def study(data, unit, S):
    """unit: location, target, neighbours, years, partner (or None), fault (or None). Returns tables for this station."""
    loc, t, years = unit["location"], unit["target"], unit["years"]
    q, B, F = S["neighbours"], S["baselines"], S["faults"]
    out = {k: [] for k in ("station", "rates", "windows", "share", "season", "fault", "daily", "noise")}
    cover = {s: min(data.cover(s, y) for y in years) for s in unit["neighbours"]}
    group = [s for s in unit["neighbours"] if cover[s] >= S["data_rules"]["neighbour_min_share_of_hours_each_year"]
             and data.km(t, s) <= q["max_distance_km"]]
    keep = trusted(data, t, group, years[0], years[1], S) if group else []
    me = {"location": loc, "station": t}
    high = [abs(data.meta[s]["elev"] - data.meta[t]["elev"]) for s in keep if None not in (data.meta[s]["elev"], data.meta[t]["elev"])]
    info = {**me, "offered": len(unit["neighbours"]), "complete": len(group), "trusted": len(keep), "trusted_ids": " ".join(keep),
            "mean_km": np.mean([data.km(t, s) for s in keep]) if keep else np.nan, "mean_height_difference_m": np.mean(high) if high else np.nan,
            "supported": len(keep) >= q["minimum_trusted"], "u14": np.nan, "judged14": 0, "windows14": 0}
    out["station"].append(info)
    refs = {}
    if info["supported"]:
        refs["median"] = Reference(data, t, keep, years, S, unit.get("fault"))
    if keep:
        refs["nearest"] = Reference(data, t, [min(keep, key=lambda s: data.km(t, s))], years, S)
    if unit.get("partner"):
        refs["partner"] = Reference(data, t, [unit["partner"]], years, S)
    main, T1, T2, multiples = S["window"]["main_days"], S["tolerances_C"]["main"], S["tolerances_C"]["hard_case"], F["constant_bias_times_T"]
    for name, r in refs.items():
        d2, d3 = pd.Series(r.d2 - np.nanmean(r.d2)), pd.Series(r.d3)
        out["noise"].append({**me, "reference": name, "sd_hourly_C": d2.std(), "lag1": d2.corr(d2.shift(1)), "lag24": d2.corr(d2.shift(24)),
                             "offset_change_1_C": np.nanmean(r.d2), "offset_change_2_C": np.nanmean(r.d3),
                             **{f"u{N}": r.before(N)[0] for N in S["window"]["lengths_days"]}})
        for N in S["window"]["lengths_days"]:
            j = r.judge(N)
            for T in sorted({T1, T2, *S["tolerances_C"]["reported_grid"]}):
                g = j["k"] * j["u"]
                said = {0: max(0.0, 2 * norm.cdf((T - g) / j["u"]) - 1), 2: norm.cdf((T - g) / j["u"])}
                full = T in (T1, T2)
                for rule in ("final", "simple", "2u", "1.645u", "lorenc_hammon") if name == "median" and full else ("final",):
                    if rule == "lorenc_hammon" and T != T1:     # this rule does not use a tolerance
                        continue
                    for m in multiples if full else (0, 0.999, 1.001, 2):
                        a, b = rates(rule, j, m * T, T, S)
                        out["rates"].append({**me, "reference": name, "rule": rule, "N": N, "T": T, "m": m, "windows": len(j["x"]),
                                             "judged": int(j["ok"].sum()), "accept": a, "reject": b, "predicted": said.get(m, np.nan) if rule == "final" else np.nan})
    if "median" not in refs:
        return out
    r = refs["median"]
    j = r.judge(main)
    info.update(u14=j["u"], judged14=int(j["ok"].sum()), windows14=len(j["x"]))
    mid = r.when[(np.arange(len(j["x"])) * main + main // 2) * 24]
    season = np.array([SEASON[m] for m in mid.month])
    for s in ("winter", "spring", "summer", "autumn"):
        for m in (0.999, 1.001):
            a, b = rates("final", j, m * T1, T1, S, season == s)
            out["season"].append({**me, "season": s, "m": m, "wrong": b if m < 1 else a})

    # window by window at the main length: our score and the hourly baselines, for mark 6
    n, centre = len(j["x"]), np.nanmean(r.d2)
    size2 = np.abs(r.d2 - centre)
    near, far = np.nanpercentile(size2, B["numbers"]["delaine_percentile"]), np.nanpercentile(size2, B["numbers"]["mdsva_percentile"])
    x2, x3 = (data.T[t][data.year == y] for y in years[1:])
    pub = Published(x2, x3, data.T[t][np.where(data.year == years[2])[0][0] - 1], B)
    for b in (0, 1, -1, 1.5, -1.5, 2, -2):
        hourly = {"mdsva_median": np.abs(r.d3 + b) > far, "delaine": np.abs(r.d3 + b) <= near}
        hourly = {k: np.where(np.isnan(r.d3), np.nan, v) for k, v in hourly.items()}
        hourly["mdsva_published"] = pub.flags(b)
        for N in map(int, B["mdsva_neighbour_median"]["max_flagged_share"]):
            jj = r.judge(N)
            sh = {k: Days(v.astype(float), r.D3[:, :0], r.there3, S).windows(N)[0] for k, v in hourly.items()}
            ok = jj["ok"]
            lim, low = B["mdsva_neighbour_median"]["max_flagged_share"][str(N)], B["delaine"]["min_compatible_share"][str(N)]
            if ok.any():
                out["share"].append({**me, "N": N, "bias": b, "mdsva_tuned": np.mean(sh["mdsva_median"][ok] > lim), "delaine_tuned": np.mean(sh["delaine"][ok] < low),
                                     "delaine_published": np.mean(sh["delaine"][ok] < B["delaine"]["published_share_also_reported"]),
                                     "mdsva_published_hours": np.nanmean(hourly["mdsva_published"])})
            if N == main:
                for w in np.where(ok)[0]:
                    out["windows"].append({**me, "bias": b, "window": int(w), "first_day": str(r.when[w * main * 24])[:10], "season": season[w],
                                           "D": jj["x"][w] + b, "u_used": jj["used"][w], "guard": jj["k"] * jj["used"][w], "score": abs(jj["x"][w] + b) / jj["used"][w],
                                           "mdsva_median": sh["mdsva_median"][w], "mdsva_published": sh["mdsva_published"][w], "delaine": sh["delaine"][w]})

    # fixed 0.5 C limit over five days, read in three ways, and CUSUM on daily means
    daily = np.where(r.y3.cnt >= S["window"]["min_share_of_hours"] * 24, r.y3.sum / np.maximum(r.y3.cnt, 1), np.nan)
    L, D5 = B["numbers"]["fixed_limit_C"], B["numbers"]["fixed_limit_days"]
    five = daily[:len(daily) // D5 * D5].reshape(-1, D5)
    five = five[np.isfinite(five).mean(1) >= S["window"]["min_share_of_complete_days"]]
    for m in (0, 0.5, 1, 1.5, 2):
        z = [five + s * m for s in (1, -1)]
        peak = [cusum(daily + s * m, B["cusum_daily"]["allowance_C"]) for s in (1, -1)]
        hit = [np.argmax(p > B["cusum_daily"]["limit_C_days"]) + 1 if (p > B["cusum_daily"]["limit_C_days"]).any() else np.nan for p in peak]
        out["daily"].append({**me, "bias": m, "five_day_mean": np.mean([(np.abs(np.nanmean(a, 1)) > L).mean() for a in z]),
                             "mean_of_daily_sizes": np.mean([(np.nanmean(np.abs(a), 1) > L).mean() for a in z]),
                             "all_five_days": np.mean([((np.abs(a) > L) | np.isnan(a)).all(1).mean() for a in z]),
                             "cusum_alarm": np.mean(np.isfinite(hit)), "cusum_days": np.nanmedian(hit) if np.isfinite(hit).any() else np.nan})

    # faults without a pass mark: slow drift, sun-driven bias, one faulty neighbour, daily checking
    hours = np.arange(len(r.when))
    for rate in F["drift_C_per_month"]:
        for s in (1, -1):
            add = s * rate * hours / 730.5
            z, true = r.judge(main, add=add), np.abs(add[(np.arange(n) * main * 24 + main * 12)])
            a, b = decide("final", z["x"], T1, z, S)
            late = np.where(b & z["ok"] & (true > T1))[0]
            out["fault"].append({**me, "fault": f"drift {s * rate:+.2f} C per month", "accept": a[z["ok"]].mean(), "reject": b[z["ok"]].mean(),
                                 "wrong": np.where(true < T1, b, a)[z["ok"]].mean(), "rejected_by_the_end": float(len(late) > 0),
                                 "days_to_first_right_rejection": (late[0] + 1) * main if len(late) else np.nan})
    q = F["sun_bias_no_pass_mark"]
    shift = int(round(data.meta[t]["lon"] / 15))
    sunny = lambda when: np.isin((when.hour.values + shift) % 24, np.arange(q["hours_local"][0], q["hours_local"][1] + 1))
    size = np.array([{"summer": q["daytime_mean_summer_C"], "winter": q["daytime_mean_winter_C"]}.get(SEASON[m], q["mean_spring_and_autumn_C"]) for m in r.when.month])
    day = Reference(data, t, keep, years, S, unit.get("fault"), hours=sunny(data.hours))
    for factor in (1, q["repeat_at_factor"]):
        add = np.where(sunny(r.when), size * factor, 0.0)
        for what, rr in (("all 24 hours", r), ("daytime hours only", day)):
            z = rr.judge(main, add=add)
            for T in (T1, T2):
                a, b = decide("final", z["x"], T, z, S)
                for s in ("all", "summer", "winter"):
                    ok = z["ok"] & ((season == s) | (s == "all"))
                    if ok.any():
                        out["fault"].append({**me, "fault": f"sun x{factor}, {what}, T {T}, {s}", "accept": a[ok].mean(), "reject": b[ok].mean()})
    size = F["one_faulty_neighbour_no_pass_mark"]["size_C"]
    if not unit.get("fault"):
        z = [Reference(data, t, keep, years, S, (s, sign * size)).judge(main) for s in keep for sign in (1, -1)]
        v = [[rates("final", a, 0.999 * T1, T1, S)[1], rates("final", a, 1.001 * T1, T1, S)[0], rates("final", a, 0, T1, S)[0], rates("final", a, 2 * T1, T1, S)[1]] for a in z]
        v = np.nanmean(v, 0)
        out["fault"].append({**me, "fault": f"one neighbour wrong by {size} C", "wrong_inside": v[0], "wrong_outside": v[1], "accept": v[2], "reject": v[3]})
    longest = max(S["window"]["lengths_days"])
    starts = np.arange(r.y3.n // longest) * longest
    z = [r.judge(N, starts) for N in range(1, longest + 1)]
    for m in (0, 0.999, 1.001, 2):
        for s in (1, -1):
            first = np.zeros(len(starts))
            days = np.full(len(starts), np.nan)
            for N, a in enumerate(z, 1):
                acc, rej = decide("final", a["x"] + s * m * T1, T1, a, S)
                new = (first == 0) & a["ok"] & (acc | rej)
                first[new], days[new] = np.where(acc, 1, -1)[new], N
            out["fault"].append({**me, "fault": f"daily checking, bias {m} T", "accept": np.mean(first == 1), "reject": np.mean(first == -1),
                                 "wrong": np.mean(first == (-1 if m < 1 else 1)), "days_to_decision": np.nanmedian(days) if np.isfinite(days).any() else np.nan})
    return out


class Published:
    """MDSVA score in its published form: temperature only, the other factors neutral."""

    def __init__(self, x2, x3, last, B):
        q = B["mdsva_published"]
        self.x, self.p, self.L = x3, np.r_[last, x3[:-1]], q["decay"]
        p2 = np.r_[np.nan, x2[:-1]]
        self.mu, self.s, self.sd = np.nanmean(x2), np.nanstd(x2, ddof=1), np.nanstd(x2 - p2, ddof=1)
        self.cut = np.nanpercentile(self.score(x2, p2), B["numbers"]["mdsva_published_cut_off_percentile"])

    def score(self, x, p):
        return np.exp(-self.L * np.abs(x - p) / self.sd) / (1 + np.exp(-(x - self.mu) / self.s))

    def flags(self, bias):
        v = self.score(self.x + bias, self.p + bias)
        return np.where(np.isnan(v), np.nan, v < self.cut)


def cusum(z, allowance):
    up = down = 0.0
    out = np.zeros(len(z))
    for i, v in enumerate(z):
        if not np.isnan(v):
            up, down = max(0.0, up + v - allowance), max(0.0, down - v - allowance)
        out[i] = max(up, down)
    return out


# ---------------------------------------------------------------- 4. results for all locations
def interval(v, S, stat=None):
    """Mean over locations with its 95% interval: resample the locations."""
    v = np.asarray(v, float)
    v = v[np.isfinite(v).all(1)] if v.ndim > 1 else v[np.isfinite(v)]
    if len(v) == 0:
        return {"value": None, "low": None, "high": None, "locations": 0}
    stat = stat or (lambda a: a.mean(1))
    i = draws(len(v), S)
    b = np.concatenate([stat(v[c]) for c in np.array_split(i, 20)])
    lo, hi = np.nanpercentile(b, [2.5, 97.5])
    return {"value": float(stat(v[None])[0]), "low": float(lo), "high": float(hi), "locations": len(v)}


def draws(n, S):
    q = S["confidence_intervals"]
    return np.random.default_rng(q["seed"]).integers(n, size=(q["resamples"], n))


def same_false_rate(win, S, score, base, exact=True):
    """Mark 6. Share of windows rejected by both scores when each rejects 5% of the healthy windows.
    Every location has the same weight, and so has every station of a location."""
    sizes, rate = S["pass_limits"]["6_biases_C"], S["pass_limits"]["6_false_rejections"]
    names = sorted(win.location.unique())
    code = {a: i for i, a in enumerate(names)}
    stations = win.groupby("location").station.nunique()
    w = win.assign(i=win.location.map(code))
    w["weight"] = 1 / w.groupby(["station", "location", "bias"]).score.transform("size") / w.location.map(stations)
    i = np.vstack([np.arange(len(names)), draws(len(names), S)])
    times = np.apply_along_axis(np.bincount, 1, i, minlength=len(names)).astype(float)    # row 0 = the data themselves

    def one(col):
        h = w[w.bias == 0].sort_values(col)
        v = h[col].values
        cum = np.cumsum(times[:, h.i.values] * h.weight.values, 1)
        cum /= cum[:, -1:]
        cut = v[np.minimum((cum < 1 - rate - 1e-12).sum(1), len(v) - 1)]
        above = lambda V, C, c, side: 1 - np.where((k := np.searchsorted(V, c, side)) > 0, C[np.arange(len(c)), np.maximum(k - 1, 0)], 0)
        over, atleast = above(v, cum, cut, "right"), above(v, cum, cut, "left")
        part = np.clip((rate - over) / np.maximum(atleast - over, 1e-12), 0, 1) if exact else np.zeros(len(cut))
        res = [cut, over + part * (atleast - over)]
        for b in sizes:
            z = w[w.bias.abs() == b].sort_values(col)
            V, C = z[col].values, np.cumsum(times[:, z.i.values] * z.weight.values, 1)
            C /= C[:, -1:]
            o, a = above(V, C, cut, "right"), above(V, C, cut, "left")
            res.append(o + part * (a - o))
        return np.array(res)

    A, M = one(score), one(base)
    out = {"cut_off": A[0, 0], "cut_off_baseline": M[0, 0], "false_rejections": A[1, 0], "false_rejections_baseline": M[1, 0], "locations": len(names)}
    for k, b in enumerate(sizes, 2):
        d = A[k] - M[k]
        out[f"{b} C"] = {"ours": A[k, 0], "baseline": M[k, 0], "value": d[0], "low": np.percentile(d[1:], 2.5), "high": np.percentile(d[1:], 97.5)}
    return json.loads(json.dumps(out, default=float))


def summarise(tables, S):
    """The seven pass marks and everything reported beside them."""
    P = {k: pd.DataFrame(v) for k, v in tables.items()}
    st, R = P["station"], P["rates"]
    every = sorted(st.location.unique())
    limit = S["pass_limits"]
    T1, T2, N = S["tolerances_C"]["main"], S["tolerances_C"]["hard_case"], S["window"]["main_days"]
    R["wrong"] = np.where(R.m < 1, R.reject, R.accept)
    where = lambda **k: R[np.logical_and.reduce([R[c] == v for c, v in k.items()])]
    place = lambda d, col: d.groupby("location")[col].mean().reindex(every)
    med = dict(reference="median", rule="final")
    M, extra = [], {}

    def zero_if_missing(d, col, fill):
        """Stations without a result count too (marks 4 and 7)."""
        v = d.set_index(["location", "station"])[col].reindex(pd.MultiIndex.from_frame(st[["location", "station"]]))
        return v.fillna(fill).groupby("location").mean().reindex(every)

    # 1 wrong decisions are rare
    w = {m: place(where(**med, T=T1, N=N, m=m), "wrong") for m in (0.999, 1.001)}
    c = {m: interval(v, S) for m, v in w.items()}
    M.append({"id": 1, "just_inside": c[0.999], "just_outside": c[1.001], "passed": all(v["high"] is not None and v["high"] <= limit["1_highest_wrong"] for v in c.values())})
    # 2 and 3 prediction
    a = where(**med, T=T1, m=0).copy()
    a["error"] = (a.predicted - a.accept).abs()
    a["guess"] = (a.N.astype(str).map(S["simple_guess_curve_T1"]) - a.accept).abs()
    a["better"] = a.error - a.guess
    a = a.dropna(subset=["accept"]).groupby(["location", "station"])[["error", "guess", "better"]].mean().groupby("location").mean()
    e, g, d = (interval(a[k], S) for k in ("error", "guess", "better"))
    M.append({"id": 2, "error": e, "passed": e["value"] is not None and e["value"] <= limit["2_highest_average_error"]})
    M.append({"id": 3, "error": e, "simple_guess": g, "difference": d, "passed": d["high"] is not None and d["high"] < 0})
    # 4 half a degree
    a = where(**med, T=T2, m=0).groupby(["location", "station"]).accept.max().reset_index()
    a["not_reached"] = np.where(a.accept >= limit["4_acceptance"], 0.0, 1.0)
    e, only = interval(zero_if_missing(a, "not_reached", 1.0), S), interval(a.groupby("location").not_reached.mean(), S)
    M.append({"id": 4, "not_reached": e, "locations_with_a_result_only": only, "passed": e["value"] > limit["4_more_than_share"]})
    # 5 simple acceptance
    c = {}
    for m in (0.999, 1.001):
        s = place(where(reference="median", rule="simple", T=T1, N=N, m=m), "wrong")
        c[m] = {**interval(w[m] - s, S), "ours": float(w[m].mean()), "simple": float(s.mean())}
    M.append({"id": 5, "just_inside": c[0.999], "just_outside": c[1.001], "passed": all(v["high"] is not None and v["high"] < 0 for v in c.values())})
    # 6 fixed-threshold MDSVA
    c = same_false_rate(P["windows"], S, "score", "mdsva_median")
    M.append({"id": 6, **c, "passed": all(c[f"{b} C"]["low"] > 0 for b in limit["6_biases_C"])})
    # 7 useful: all windows count
    c = {}
    for m, col in ((0, "accept"), (2, "reject")):
        a = where(**med, T=T1, N=N, m=m).copy()
        a["share"] = a[col].fillna(0) * a.judged / a.windows
        c[col] = {**interval(zero_if_missing(a, "share", 0.0), S), "locations_with_a_result_only": interval(place(a, "share"), S)}
    M.append({"id": 7, "healthy_accepted": c["accept"], "bias_2C_rejected": c["reject"], "passed": all(v["low"] > limit["7_lowest_share"] for v in c.values())})

    # reported without a pass mark
    extra["locations"] = {"all": len(every), "without_a_result_for_any_station": int((~st.groupby("location").supported.any()).sum()),
                          "stations_with_fewer_than_3_trusted": st[~st.supported].station.tolist(),
                          "trusted_neighbours": {str(k): int(v) for k, v in st.trusted.value_counts().sort_index().items()},
                          "share_of_windows_judged_14_days": float((st.judged14 / st.windows14.replace(0, np.nan)).mean())}
    rows = []
    for (ref, rule, T, n, m), z in R.groupby(["reference", "rule", "T", "N", "m"]):
        v = z.groupby("location")[["accept", "reject", "wrong", "predicted"]].mean()
        rows.append({"reference": ref, "rule": rule, "T": T, "N": n, "m": m, "locations": int(v.accept.notna().sum()), **v.mean().to_dict(),
                     "wrong_among_decisions": v.wrong.mean() / max(v.accept.mean() + v.reject.mean(), 1e-12)})
    grid = pd.DataFrame(rows)
    main = [z.assign(wrong_low=c["low"], wrong_high=c["high"], among_decisions_low=f["low"], among_decisions_high=f["high"])
            for key, z in grid[(grid["T"].isin([T1, T2])) & (grid.N == N)].groupby(["reference", "rule", "T", "m"])
            for v in [R[(R.reference == key[0]) & (R.rule == key[1]) & (R["T"] == key[2]) & (R.N == N) & (R.m == key[3])].groupby("location")[["wrong", "accept", "reject"]].mean()]
            for c in [interval(v.wrong, S)]
            for f in [interval(v.values, S, lambda a: a[:, :, 0].mean(1) / np.maximum(a[:, :, 1:].sum(2).mean(1), 1e-12))]]
    P["decisions_all_settings"], P["decisions_14_days"] = grid, pd.concat(main).sort_values(["reference", "T", "rule", "m"])
    s = P["season"].groupby(["season", "m", "location"]).wrong.mean().unstack()
    P["by_season"] = pd.DataFrame([{"season": k[0], "bias_times_T": k[1], **interval(v, S)} for k, v in s.iterrows()])
    # failing locations: at least 4 wrong windows in the same direction
    h = P["windows"]
    h = h[h.bias == 0]
    h = h.assign(up=h.D >= h.guard, down=h.D <= -h.guard).groupby(["location", "station"])[["up", "down"]].sum().max(axis=1) >= limit["failing_location_windows"]
    fail = h.groupby("location").any()
    x, n = int(fail.sum()), len(fail)
    extra["failing_locations"] = {"failing": x, "of": n, "share": x / n, "low": float(beta.ppf(.025, x, n - x + 1)) if x else 0.0,
                                  "high": float(beta.ppf(.975, x + 1, n - x)) if x < n else 1.0,
                                  "one_sided_95_limit": float(beta.ppf(.95, x + 1, n - x)) if x < n else 1.0, "names": fail[fail].index.tolist()}
    # question 3
    q = st[st.supported].groupby("location")[["u14", "mean_km", "mean_height_difference_m", "trusted"]].mean()

    def spearman(a):
        r = rankdata(a, axis=1)
        r = r - r.mean(1, keepdims=True)
        return (r[:, :, 0] * r[:, :, 1]).sum(1) / np.sqrt((r[:, :, 0] ** 2).sum(1) * (r[:, :, 1] ** 2).sum(1))
    extra["rank_correlation_of_u14"] = {k: interval(q[["u14", k]].values, S, spearman) for k in ("mean_km", "mean_height_difference_m", "trusted")}
    for name in ("share", "daily", "noise", "fault"):
        z = P[name]
        by = {"share": ["N", "bias"], "daily": ["bias"], "noise": ["reference"], "fault": ["fault"]}[name]
        if name == "share":
            z = z.assign(bias=z.bias.abs())
        P["mean_" + name] = z.groupby([*by, "location"]).mean(numeric_only=True).groupby(by, sort=name != "fault").mean().reset_index()
    extra["mdsva_published_same_false_rate"] = same_false_rate(P["windows"], S, "score", "mdsva_published")
    extra["mark_6_whole_windows_only"] = same_false_rate(P["windows"], S, "score", "mdsva_median", exact=False)
    return M, extra, P


def run(data, units, S):
    """The tables of all stations, joined."""
    parts = [study(data, u, S) for u in units]
    return {k: [r for p in parts for r in p[k]] for k in parts[0]}


def units_of(data, S, drop_neighbour=None, drop_target=None):
    y = S["years"]
    years = (y["first_offset"], y["uncertainty_then_new_offset"], y["decisions"])
    out = []
    for loc, v in data.locations.items():
        t = [s for s in sorted(v["targets"]) if s != drop_target]
        for i, s in enumerate(t):
            out.append({"location": loc, "target": s, "neighbours": [n for n in v["neighbours"] if n != drop_neighbour], "years": years,
                        "partner": t[1] if len(t) == 2 and i == 0 else None})      # each pair counts once
    return out


# ---------------------------------------------------------------- 5. safety, files and report
def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def frozen(S, zips):
    """Reasons why the test may not be run yet."""
    why, c = [], S["checksums_sha256"]
    if not S["status"].startswith("FROZEN"):
        why.append("the settings file is still a draft")
    if any("FILL" in str(v).upper() for v in S["public_record"].values()):
        why.append("the public address and date are not filled in")
    if c["run_test.py"] != sha256(__file__):
        why.append("the checksum of run_test.py is missing or different")
    known = {"noaa_test_data_for_chat.zip": c["noaa_test_data_for_chat.zip"], **c["wide_test_zips"]}
    given = {re.sub(r"^[0-9a-f]{8}-", "", Path(z).name): sha256(z) for z in zips}
    for n, v in known.items():
        if given.get(n) != v:
            why.append(f"{n}: missing, or its checksum is different")
    return why + [f"{n}: not in the settings file" for n in given if n not in known]


def targets_in(zips):
    found = set()
    for z in zips:
        with zipfile.ZipFile(z) as f:
            found |= {m[1] for n in f.namelist() if (m := re.search(r"CRNH0203-\d{4}-(.+)\.txt$", n))}
    return found


def check_files(data, S):
    """Completeness only. No station is compared with another."""
    y = [S["years"][k] for k in ("first_offset", "uncertainty_then_new_offset", "decisions")]
    print(f"{len(data.locations)} locations, {sum(len(v['targets']) for v in data.locations.values())} targets, "
          f"{sum(len(v['neighbours']) for v in data.locations.values())} neighbours")
    for loc, v in data.locations.items():
        for s in v["targets"] + v["neighbours"]:
            c, m, gap = [data.cover(s, k) for k in y], data.meta[s], np.isnan(data.T[s]).astype(int)
            run, worst = 0, 0
            for g in gap:
                run = (run + 1) * g
                worst = max(worst, run)
            miss = [k for k in ("lat", "lon", "elev") if m[k] is None]
            print(f"{loc:24s} {s:24s} " + " ".join(f"{a * 100:5.1f}%" for a in c) + f"  longest gap {worst / 24:5.1f} days" + (f"  no {', '.join(miss)}" if miss else ""))
    print(*data.notes, sep="\n")


def pc(v, digits=1):
    return "-" if v is None else f"{100 * v:.{digits}f}%"


def report(M, extra, P, S, title):
    ci = lambda v: f"{pc(v['value'])} ({pc(v['low'])} to {pc(v['high'])})"
    m = {x["id"]: x for x in M}
    six = lambda b: f"{pc(m[6][b]['ours'], 0)} against {pc(m[6][b]['baseline'], 0)}; difference {ci(m[6][b])}"
    text = {1: f"just inside {ci(m[1]['just_inside'])}; just outside {ci(m[1]['just_outside'])}", 2: f"average error {ci(m[2]['error'])}",
            3: f"{pc(m[3]['error']['value'])} against {pc(m[3]['simple_guess']['value'])}; difference {ci(m[3]['difference'])}",
            4: f"not reached at {ci(m[4]['not_reached'])} of locations",
            5: f"just inside {pc(m[5]['just_inside']['ours'])} against {pc(m[5]['just_inside']['simple'])}; just outside {pc(m[5]['just_outside']['ours'])} against {pc(m[5]['just_outside']['simple'])}",
            6: f"1.5 C: {six('1.5 C')}. 2 C: {six('2 C')}", 7: f"healthy accepted {ci(m[7]['healthy_accepted'])}; 2 C rejected {ci(m[7]['bias_2C_rejected'])}"}
    L = [f"# {title}", "", f"Made {dt.datetime.now():%Y-%m-%d %H:%M}. Locations: {extra['locations']['all']}. Without a result: {extra['locations']['without_a_result_for_any_station']}.", "",
         "| Mark | Question | Result (95% interval) | Pass mark met |", "| --- | --- | --- | --- |"]
    L += [f"| {q['id']} | {q['question']} | {text[q['id']]} | {'yes' if m[q['id']]['passed'] else 'NO'} |" for q in S["pass_marks"]]
    f = extra["failing_locations"]
    L += ["", f"Failing locations: {f['failing']} of {f['of']} ({pc(f['low'])} to {pc(f['high'])}).", ""]
    show = {"by_season": "Wrong decisions by season", "decisions_14_days": "All rules and references, 14 days", "mean_fault": "Drift, sun, one faulty neighbour, daily checking",
            "mean_share": "Delaine and MDSVA with the Oklahoma settings: share of windows flagged", "mean_daily": "0.5 C limit over five days, and CUSUM", "mean_noise": "Size and memory of the differences"}
    for k, v in show.items():
        z = P[k].round(4)
        if k == "decisions_14_days":                    # the csv file has every size of bias for every rule
            z = z[((z.reference == "median") & (z.rule == "final")) | z.m.isin([0, 0.999, 1.001, 2])].drop(columns="N")
            z = z.sort_values(["T", "reference", "rule", "m"], ascending=[False, True, True, True], key=lambda c: c.replace({"median": "0", "final": "0"}) if c.dtype == object or str(c.dtype) == "str" else c)
        L += [f"## {v}", "", "| " + " | ".join(map(str, z.columns)) + " |", "|" + " --- |" * len(z.columns)]
        L += ["| " + " | ".join("" if pd.isna(c) else str(c) for c in r) + " |" for r in z.itertuples(index=False)] + [""]
    return "\n".join(L)


def save(out, M, extra, P, S, title):
    out = Path(out)
    out.mkdir(parents=True)
    (out / "report.md").write_text(report(M, extra, P, S, title), encoding="utf-8")
    (out / "marks.json").write_text(json.dumps({"marks": M, "beside": extra}, indent=1, default=float), encoding="utf-8")
    for k, v in P.items():
        if isinstance(v, pd.DataFrame):
            v.to_csv(out / f"{k}.csv", index=False)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("what", choices=["check-files", "run"])
    a.add_argument("zips", nargs="+")
    a.add_argument("--settings", default=HERE / "settings.json")
    a.add_argument("--out", default="results")
    a = a.parse_args()
    S = json.loads(Path(a.settings).read_text(encoding="utf-8"))
    test = targets_in(a.zips) - set(S["locations"]["development_targets"])
    if a.what == "check-files":
        return check_files(Data(a.zips, S), S)
    if test:
        why = frozen(S, a.zips)
        if why:
            raise SystemExit("The test locations stay closed:\n- " + "\n- ".join(why))
    if Path(a.out).exists():
        raise SystemExit(f"The folder {a.out} exists already. The test is run once; earlier results are never overwritten.")
    data = Data(a.zips, S)
    if test:
        q, n = S["locations"], sum(len(v["targets"]) for v in data.locations.values())
        if (len(data.locations), n) != (q["expected"], q["targets"]):
            raise SystemExit(f"Expected {q['expected']} locations and {q['targets']} targets, found {len(data.locations)} and {n}.")
    repeats = []                                        # found by station number, before anything is calculated
    for v in S["repeated_without"].values() if test else ():
        s = v.get("neighbour") or v.get("target")
        hit = [k for k, x in data.locations.items() if s in x["neighbours"] + x["targets"]]
        if len(hit) != 1:
            raise SystemExit(f"{s} should belong to one location, found {hit}")
        repeats.append((s, v, hit))
    title = "Test on the 67 locations" if test else "Oklahoma, development data (not a test)"
    T = run(data, units_of(data, S), S)
    M, extra, P = summarise(T, S)
    save(a.out, M, extra, P, S, title)
    for what, v, hit in repeats:
        U = [u for u in units_of(data, S, v.get("neighbour"), v.get("target")) if u["location"] in hit]
        new = run(data, U, S)
        both = {k: ([r for r in T[k] if r["location"] not in hit] + new[k]) for k in T}
        save(Path(a.out) / f"without_{what}", *summarise(both, S), S, f"{title}, without {what}")
    print((Path(a.out) / "report.md").read_text(encoding="utf-8").split("## ")[0])


if __name__ == "__main__":
    main()
