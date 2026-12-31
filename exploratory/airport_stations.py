"""Exploratory: the complete method of the second test, applied to every neighbor station as if it were the tested station.

Each neighbor of a location takes the place of the tested station. All other stations of the location, including the climate
reference station, can serve as its neighbors, by the published rules. Nothing in the method is changed. A station that belongs
to two locations counts once per judged year, at the location where it has more trusted neighbors.

A rejection is then compared with a plain check that does not use the method: the mean difference from every other station of
the location, minus the same difference on the same days one year earlier. It confirms the rejection if the median of these
changes has the same sign and at least 1 C, and if at least three quarters of the stations agree in sign. The same check is
made for the rejected windows of the climate reference stations themselves (healthy, no error added), as a yardstick: these
stations have three thermometers, so what the check confirms there is a real difference in temperature and not a sensor fault.

Data: the files of the second test.
  python airport_stations.py KEEP_CLOSED_*.zip
"""
import argparse, sys, warnings
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from common import NEW, files, parallel, t2

first, KEY = t2.first, t2.KEY
CASES = (("healthy", 0.0), ("inside", 0.999), ("outside", 1.001), ("twice", 2.0))


def plain_check(data, s, group, years, w, days=14):
    """Change of the mean difference from each other station against the same days of the year before."""
    y2, y3 = (np.flatnonzero(data.year == y) for y in years[1:])
    a, b = y3[w * days * 24:(w + 1) * days * 24], y2[w * days * 24:(w + 1) * days * 24]
    v = [np.nanmean(data.T[s][a] - data.T[o][a]) - np.nanmean(data.T[s][b] - data.T[o][b]) for o in group if o != s]
    return np.array([x for x in v if np.isfinite(x)])


def one(job):
    loc, kind, s, years, group, offered = job
    unit = {"location": loc, "kind": kind, "station": s, "year": years[2], "years": years, "offered": offered}
    ids, copies = t2.neighbours(DATA, unit, S, F)
    row = {k: unit[k] for k in KEY} | {"kind": kind, "trusted": len(ids), "copies": len(copies)}
    if len(ids) < S["neighbours"]["minimum_trusted"]:
        return row, [], []
    c, rejected, windows = t2.Comparison(DATA, CLOCK, s, ids, years, S, F), [], []
    for N in (14, 30):
        W, g = c.judged(N), c.guard(N)
        row[f"u{N}"], row[f"windows{N}"] = c.before(N)[1][0], int(np.isfinite(W[:, 0]).sum())
        for case, m in CASES:
            a, r, ok = c.shares(W, N, 1.0, m, g)
            row |= {f"{case}_accept{N}": a, f"{case}_reject{N}": r, f"judged{N}": ok}
        if N == 14:
            a, r, ok = c.decide(W, N, 1.0, g)
            if r.any():                                                                # every window of a station-year with a rejection
                start = pd.Timestamp(years[2], 1, 1)
                windows = [{k: unit[k] for k in KEY} | {"start": (start + pd.Timedelta(days=N * w)).date(), "D": W[w, 0], "u": c.before(N)[1][0], "guard_band": g[0],
                            "decision": "reject" if r[w] else "accept" if a[w] else "wait" if ok[w] else "not judged"} for w in range(len(W))]
            row["judged_windows"], row["rejected_windows"] = int(ok.sum()), int(r.sum())
            for w in np.flatnonzero(r):
                v = plain_check(DATA, s, group, years, w); m = np.median(v)
                rejected.append({k: unit[k] for k in KEY} | {"window": int(w), "D": W[w, 0], "u": c.before(N)[1][0], "plain_change": m, "same_sign": np.mean(np.sign(v) == np.sign(W[w, 0])),
                                 "confirmed": bool(np.sign(m) == np.sign(W[w, 0]) and abs(m) >= 1 and np.mean(np.sign(v) == np.sign(W[w, 0])) >= .75)})
    return row, rejected, windows


def jobs():
    for loc, v in DATA.locations.items():
        group, k = sorted(set(v["targets"]) | set(v["neighbours"])), KINDS[loc]
        for s in sorted(v["neighbours"]):
            for years in S["years"][f"{k}_locations"]:
                if min(DATA.cover(s, y) for y in years) >= S["years"]["station_min_share_of_hours_each_year"]:
                    yield loc, k, s, tuple(years), group, [o for o in group if o != s]


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="+"); p.add_argument("--out", default=NEW); a = p.parse_args()
    zips = files(a.zips); S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json")
    DATA = first.Data(zips, F, 2021); CLOCK, KINDS = t2.Clock(DATA.hours), t2.kinds(zips)
    J = list(jobs()); print(len(J), "station-years to try at", len(DATA.locations), "locations", flush=True)
    R = parallel(one, J)
    q, r = pd.DataFrame([x[0] for x in R]), pd.DataFrame([y for x in R for y in x[1]])
    q["name"] = [str(DATA.meta[s].get("name", "")) for s in q.station]
    q = q.sort_values(["trusted", "location"], ascending=[False, True]).drop_duplicates(["station", "year"]).sort_values(KEY)      # each station once per judged year
    r = r.merge(q[KEY], on=KEY)
    z = pd.DataFrame([y for x in R for y in x[2]]).merge(q[KEY], on=KEY)
    out = Path(a.out); out.mkdir(exist_ok=True); q.to_csv(out / "airport_stations.csv", index=False); r.to_csv(out / "airport_rejections.csv", index=False); z.to_csv(out / "airport_windows.csv", index=False)
    C = [(u["location"], u["kind"], u["station"], u["years"], sorted(set(DATA.locations[u["location"]]["targets"]) | set(DATA.locations[u["location"]]["neighbours"])), u["offered"]) for u in t2.units(DATA, S, KINDS)]
    R = parallel(one, C)
    cq, cr = pd.DataFrame([x[0] for x in R]), pd.DataFrame([y for x in R for y in x[1]]); cr.to_csv(out / "climate_rejections.csv", index=False)
    print("climate reference stations: judged windows", int(cq.judged_windows.sum()), "rejected", int(cq.rejected_windows.sum()), "confirmed by the plain check", int(cr.confirmed.sum()))
    print("station-years", len(q), "stations", q.station.nunique(), "| with a result", int(q.u14.notna().sum()), "of", q[q.u14.notna()].station.nunique(), "stations,", int(q.judged_windows.sum()), "judged windows, rejected", int(q.rejected_windows.sum()))
    print("confirmed by the plain check:", int(r.confirmed.sum()), "of", len(r), "windows;", len(r[r.confirmed].drop_duplicates(["station", "year"])), "of", len(r.drop_duplicates(["station", "year"])), "station-years;", r.station.nunique(), "stations")
    h = q[q.u14.notna()]
    for N in (14, 30):                                                                 # each location counts once, as in the published test
        f = lambda v: "%.1f (%.1f-%.1f)" % tuple(100 * x for x in t2.interval(v.groupby(h.location).mean().dropna(), S)); ok = h[f"judged{N}"].where(h[f"judged{N}"] > 0)
        print(f"{N} days: accepted {f(h[f'healthy_accept{N}'])}, rejected {f(h[f'healthy_reject{N}'])}, 2 C added and rejected {f(h[f'twice_reject{N}'])}, wrong inside {f(h[f'inside_reject{N}'] / ok)}, wrong outside {f(h[f'outside_accept{N}'] / ok)}, median u {h.groupby('location')[f'u{N}'].mean().median():.2f}")
