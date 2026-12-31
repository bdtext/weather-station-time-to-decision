"""Independent check of the ordinary stations (Section 5.7 of the paper).

Every neighbor is judged as if it were the tested station; 14 days, 1 C. The functions that read the files and do the mathematics are those
of results-second-test/independent-check/independent_second.py. They were written from the rules and use none of the test code.
The result is compared with ../results/airport_stations.csv and ../results/airport_rejections.csv.
Data: the files of the second test.
  python independent_ordinary.py KEEP_CLOSED_*.zip
"""
import csv, glob, io, math, sys, warnings, zipfile
from datetime import datetime, timedelta
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as tdist

HOURS = pd.date_range("2021-01-01 00:00", "2026-12-21 18:00", freq="h"); POS = {h.to_pydatetime(): i for i, h in enumerate(HOURS)}; BAD = set("23467A")
YEARS, KEY, blobs = range(2021, 2027), ["location", "station", "year"], {}
warnings.filterwarnings("ignore")
for f in [q for a in sys.argv[1:] for q in (sorted(glob.glob(a)) or [a])]:
    z = zipfile.ZipFile(f)
    for n in z.namelist():
        if n == "stations_chosen.csv": TABLE = list(csv.DictReader(io.StringIO(z.read(n).decode())))
        elif n == "locations_log.csv": KIND = {r["location"]: r["kind"] for r in csv.DictReader(io.StringIO(z.read(n).decode()))}
        elif n.startswith(("uscrn/", "ghcnh/")): blobs[n.split("/")[1]] = z.read(n)


# ---------------------------------------------------------------- the same functions as in independent_second.py
def crn(name):
    v = np.full(len(HOURS), np.nan)
    for y in range(2021, 2027):
        b = blobs.get(f"CRNH0203-{y}-{name}.txt")
        if b is None: continue
        L = b.decode("latin-1").splitlines(); a, h, c = (L[0].split("|").index(k) for k in ("UTC_DATE", "UTC_TIME", "T_CALC"))
        for l in L[1:]:
            p = l.split("|"); x = float(p[c]); d = p[a]+p[h]; i = POS.get(datetime(int(d[:4]), int(d[4:6]), int(d[6:8]), int(d[8:10]), int(d[10:12])))
            if i is not None and -60 <= x <= 55 and np.isnan(v[i]): v[i] = x
    return v
def air(sid):
    best, done = {}, set()
    for y in range(2021, 2027):
        q = blobs.get(f"GHCNh_{sid}_{y}.txt")
        if q is None: continue
        L = q.replace(b"\0", b"").decode("utf-8", "replace").split("\n"); h = L[0].strip().split("|"); a, b, c = h.index("DATE"), h.index("temperature"), h.index("temperature_Quality_Code")
        for l in L[1:]:
            p = l.rstrip("\r").split("|")
            if len(p) <= max(a, b, c) or p[b] == "" or p[c] in BAD: continue
            try: x = float(p[b])
            except ValueError: continue
            if not -60 <= x <= 55: continue
            t = datetime.fromisoformat(p[a])
            if t in done: continue
            done.add(t); base = t.replace(minute=0, second=0)
            for g in (base, base+timedelta(hours=1)):
                gap = (t-g).total_seconds()/60
                if abs(gap) <= 15 and (g not in best or (abs(gap), -gap) < best[g][0]): best[g] = ((abs(gap), -gap), x)
    v = np.full(len(HOURS), np.nan)
    for g, (_, x) in best.items():
        if g in POS: v[POS[g]] = x
    return v
YEAR, MONTH, HOUR, DOY = (np.asarray(x) for x in (HOURS.year, HOURS.month, HOURS.hour, HOURS.dayofyear)); DAY = np.asarray((HOURS.normalize()-HOURS[0]).days)
def dist(a, b):
    p, q = math.radians(a[0]), math.radians(b[0]); h = math.sin((q-p)/2)**2+math.cos(p)*math.cos(q)*math.sin(math.radians(b[1]-a[1])/2)**2; return 12742*math.asin(math.sqrt(h))
def daily(m, day):
    s = pd.DataFrame({"m": m, "d": day}).groupby("d").m; g = s.agg(["max", "min", "count"]); w = (g["max"]-g["min"]).where(g["count"] >= 18); return w.reindex(day).to_numpy()
def design(E, i, level, width, range_of=None):
    m = E.mean(axis=1); h, s = 2*np.pi*HOUR[i]/24, 2*np.pi*DOY[i]/365.25; one = np.ones(len(i)); w = daily(m if range_of is None else range_of, DAY[i]); v = np.nan_to_num(w-width)
    cols = [one, np.sin(h), np.cos(h), np.sin(2*h), np.cos(2*h), np.sin(s), np.cos(s), np.sin(h)*np.sin(s), np.sin(h)*np.cos(s), np.cos(h)*np.sin(s), np.cos(h)*np.cos(s)]+[E[:, j]-m for j in range(E.shape[1])]+[m-level]+[v*f for f in (one, np.sin(h), np.cos(h), np.sin(s), np.cos(s))]
    return np.stack(cols, axis=1), m
def fill(A, off):
    E = A+off; m = np.nanmean(E, axis=1, keepdims=True); K = A.shape[1]; least = max(2, math.ceil(K/2)) if K > 1 else 1; return np.where(np.isnan(E), m, E), np.sum(~np.isnan(A), axis=1) >= least
def fit(y, A, i):
    off = np.nanmean(y[i, None]-A[i], axis=0); E, there = fill(A[i], off); m = E.mean(axis=1); level = np.nanmean(m); width = np.nanmean(daily(m, DAY[i])); X, m = design(E, i, level, width); t = y[i]-m; ok = there & np.isfinite(t) & np.isfinite(X).all(axis=1)
    P = np.sqrt(50.)*np.eye(X.shape[1])[1:]; return np.linalg.lstsq(np.vstack([X[ok], P]), np.concatenate([t[ok], np.zeros(len(P))]), rcond=None)[0], off, level, width
def rest(y, A, i, k, wrong=None):
    """Station minus expected value. wrong = (column, degrees): this neighbour reads wrong; a constant error does not change its daily range."""
    b, off, level, width = k; E, there = fill(A[i], off); r = E.mean(axis=1)
    if wrong is not None: B = A[i].copy(); B[:, wrong[0]] += wrong[1]; E = fill(B, off)[0]
    X, m = design(E, i, level, width, r); p = m+np.nan_to_num(X)@b; return np.where(there, y[i]-p, np.nan), there
def good_days(there):
    n = len(there)//24; T = there[:n*24].reshape(n, 24); g = np.zeros(n, bool)
    for d in range(n):
        s = "".join("." if a else "x" for a in T[d]); g[d] = s.count("x") <= 4 and "xxxx" not in s
    return g, T
def means(e, there, N, g=None):
    g, T = g or good_days(there); n = len(T); e = e[:n*24].reshape(n, 24); out = []
    for w in range(n//N):
        s = slice(w*N, w*N+N); v = e[s][g[s]]; v = v[np.isfinite(v)]; out.append(v.mean() if T[s].mean() >= .8 and g[s].mean() >= .8 and len(v) else np.nan)
    return np.array(out)
def steady(ids, target, T, y1, y2):
    keep = []
    for a in ids:
        ch = []
        for b in [x for x in ids if x != a]+[target]:
            d, e = T[a]-T[b], []
            for mo in range(1, 13):
                u, v = d[(YEAR == y1) & (MONTH == mo)], d[(YEAR == y2) & (MONTH == mo)]
                if np.isfinite(u).mean() >= .5 and np.isfinite(v).mean() >= .5: e.append(np.nanmean(v)-np.nanmean(u))
            if len(e) >= 6: ch.append(np.median(e))
        if ch and abs(np.median(ch)) <= .5: keep.append(a)
    return keep

# ---------------------------------------------------------------- every neighbor in the place of the tested station
def location(area):
    rows, rejected, mine = [], [], [r for r in TABLE if r["area"] == area]; pos = {r["station_id"]: (float(r["lat"]), float(r["lon"])) for r in mine}
    near = [r["station_id"] for r in mine if r["name"] != "USCRN"]; T = {r["station_id"]: crn(r["station_id"]) if r["name"] == "USCRN" else air(r["station_id"]) for r in mine}
    index = {y: np.flatnonzero(YEAR == y) for y in YEARS}; full = {(s, y): np.isfinite(T[s][index[y]]).mean() for s in T for y in YEARS}
    for s in near:
        for y1 in ((2021,) if KIND[area] == "old" else (2021, 2022, 2023, 2024)):
            y2, y3 = y1 + 1, y1 + 2; past = (YEAR == y1) | (YEAR == y2)
            if min(full[s, y] for y in (y1, y2, y3)) < .8: continue
            same = lambda o: np.nanmean(np.where(np.isfinite(T[o] - T[s]), np.abs(T[o] - T[s]) < .06, np.nan)[past])
            ids = [o for o in sorted(T) if o != s and not same(o) > .5 and dist(pos[s], pos[o]) <= 150 and min(full[o, y] for y in (y1, y2, y3)) >= .8]
            ids = steady(ids, s, T, y1, y2); K = len(ids); row = dict(location=area, station=s, year=y3, trusted=K); rows.append(row)
            if K < 3: continue
            A = np.stack([T[o] for o in ids], axis=1); sets = [list(range(K))] + [[a for a in range(K) if a != j] for j in range(K)]; jobs = [(T[s], c) for c in sets] + [(A[:, j], sets[1 + j]) for j in range(K)]
            P = [means(*rest(y, A[:, c], index[y2], fit(y, A[:, c], index[y1])), 14) for y, c in jobs]; D = np.stack([means(*rest(y, A[:, c], index[y3], fit(y, A[:, c], index[y2])), 14) for y, c in jobs], axis=1)
            u = np.array([np.sqrt(np.nanmean(x ** 2)) for x in P]); n = np.array([np.isfinite(x).sum() for x in P]); g = u * tdist.ppf(.95, .7 * n - 1); accept = reject = judged = 0
            for w in range(len(D)):
                use = [0] + [1 + j for j in range(K) if abs(D[w, 1 + K + j]) > u[1 + K + j]]; v, band = D[w, use], g[use]
                if not np.isfinite(v).all(): continue
                judged += 1; accept += (np.abs(v) <= 1 - band).all()
                if (v >= 1 + band).all() or (v <= -1 - band).all(): reject += 1; rejected.append(dict(location=area, station=s, year=y3, window=w, D=v[0]))
            row |= dict(u14=u[0], accept=accept / len(D), judged_windows=judged, rejected_windows=reject)
    return rows, rejected


if __name__ == "__main__":
    R = [location(a) for a in dict.fromkeys(r["area"] for r in TABLE)]; here = Path(__file__).resolve().parent
    q = pd.DataFrame([x for r in R for x in r[0]]).sort_values(["trusted", "location"], ascending=[False, True]).drop_duplicates(["station", "year"]).sort_values(KEY); r = pd.DataFrame([x for r in R for x in r[1]]).merge(q[KEY], on=KEY)
    q.to_csv("independent_ordinary.csv", index=False); a, b = (pd.read_csv(here.parent / "results" / f"airport_{n}.csv") for n in ("stations", "rejections"))
    m = a.merge(q, on=KEY, how="outer", suffixes=("", "_i"), indicator=True); far = lambda x, y: f"{(m[x] - m[y]).abs().max():.1g}"
    print(f"station-years: {len(a)} in the results, {len(q)} here, in both {int((m._merge == 'both').sum())}")
    print(f"largest differences: trusted neighbors {far('trusted', 'trusted_i')}, u(14) {far('u14', 'u14_i')} C, accepted share {far('healthy_accept14', 'accept')}, judged windows {far('judged_windows', 'judged_windows_i')}, rejected windows {far('rejected_windows', 'rejected_windows_i')}")
    m = b.merge(r, on=KEY + ["window"], how="outer", suffixes=("", "_i"), indicator=True); print(f"rejected windows: {len(b)} in the results, {len(r)} here, in both {int((m._merge == 'both').sum())}, largest difference of D {far('D', 'D_i')} C")
