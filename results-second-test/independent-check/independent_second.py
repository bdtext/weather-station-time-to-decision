"""Independent calculation of the second test from the closed files, written from second-test-rules.md and settings.md.
Uses none of the test code. Use: python independent_second.py KEEP_CLOSED_*.zip. Main windows of 14 and 30 days, T = 1 C. One row per station, judged year and window length."""
import csv, glob, io, math, re, sys, zipfile
from collections import defaultdict
from datetime import datetime, timedelta
import numpy as np, pandas as pd
from scipy.stats import t as tdist
HOURS = pd.date_range("2021-01-01 00:00", "2026-12-21 18:00", freq="h"); POS = {h.to_pydatetime(): i for i, h in enumerate(HOURS)}; BAD = set("23467A")
blobs, table, log = {}, None, None
for f in [q for a in sys.argv[1:] for q in (sorted(glob.glob(a)) or [a])]:
    z = zipfile.ZipFile(f)
    for n in z.namelist():
        if n == "stations_chosen.csv": table = list(csv.DictReader(io.StringIO(z.read(n).decode())))
        elif n == "locations_log.csv": log = {r["location"]: r["kind"] for r in csv.DictReader(io.StringIO(z.read(n).decode()))}
        elif n.startswith(("uscrn/", "ghcnh/")): blobs[n.split("/")[1]] = z.read(n)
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
def first_method(x, A, i1, i2, i3):
    """Median of the neighbours after removing offsets; uncertainty in year 2; spread check (settings.md)."""
    K = A.shape[1]; least = max(2, math.ceil(K/2)); D = x[:, None]-A
    def med(M):
        v = np.array([np.median(r[np.isfinite(r)]) if np.isfinite(r).sum() >= least else np.nan for r in M]); return v, np.isfinite(v)
    o1, o2 = np.nanmean(D[i1], 0), np.nanmean(D[i2], 0); d2, t2 = med(D[i2]-o1); rest2 = np.nanmean(med(D[i2]-o2)[0]); d3, t3 = med(D[i3]-o2); d3 = d3-rest2; res = {}
    def spread(M, there, N):
        """1.253 s / sqrt(n) of the single neighbours' window means."""
        g, T = good_days(there); n = len(T); M = M[:n*24].reshape(n, 24, K); out = []
        for w in range(n//N):
            s = slice(w*N, w*N+N); q = M[s].reshape(-1, K)
            if not (T[s].mean() >= .8 and g[s].mean() >= .8): out.append(np.nan); continue
            v = np.array([np.nanmean(q[:, j]) for j in range(K) if np.isfinite(q[:, j]).mean() >= .8]); out.append(1.253*v.std(ddof=1)/math.sqrt(len(v)) if len(v) >= 2 else np.nan)
        return np.array(out)
    for N in (14, 30):
        w2, w3 = means(d2, t2, N), means(d3, t3, N); n = np.isfinite(w2).sum(); u = math.sqrt(np.nanmean(w2**2)); s2, s3 = spread(D[i2]-o1, t2, N), spread(D[i3]-o2, t3, N); lim = np.nanpercentile(s2, 95)
        used = np.where(np.nan_to_num(s3) > lim, np.maximum(u, np.nan_to_num(s3)), u); g = used*tdist.ppf(.95, .7*n-1); ok = np.isfinite(w3)
        res[N] = dict(old_accept=float(np.mean((np.abs(w3) <= 1-g) & ok)), old_reject2=float(np.mean([np.mean((np.abs(w3+2*s) >= 1+g) & ok) for s in (1, -1)])))
    return res
rng = np.random.default_rng(987654); out = []; areas = list(dict.fromkeys(r["area"] for r in table))
for number, area in enumerate(areas, 1):
    mine = [r for r in table if r["area"] == area]; pos = {r["station_id"]: (float(r["lat"]), float(r["lon"])) for r in mine}; targets = sorted(r["station_id"] for r in mine if r["name"] == "USCRN"); near = [r["station_id"] for r in mine if r["name"] != "USCRN"]
    T = {t: crn(t) for t in targets} | {s: air(s) for s in near}; share = lambda s, y: np.isfinite(T[s][YEAR == y]).mean()
    for t in targets:
        for y1 in ((2021,) if log[area] == "old" else (2021, 2022, 2023, 2024)):
            ys = (y1, y1+1, y1+2)
            if min(share(t, y) for y in ys) < .8: continue
            i1, i2, i3 = [np.flatnonzero(YEAR == y) for y in ys]; past = np.isin(YEAR, ys[:2]); same = lambda s: np.nanmean(np.where(np.isfinite(T[s]-T[t]), np.abs(T[s]-T[t]) < .06, np.nan)[past])
            ids = [s for s in near if dist(pos[t], pos[s]) <= 150 and min(share(s, y) for y in ys) >= .8 and not same(s) > .5]; ids = steady(ids, t, T, *ys[:2]); K = len(ids); me = dict(location=area, station=t, year=ys[2], kind=log[area], K=K, ids=" ".join(ids))
            if K < 3: out += [dict(me, N=N) for N in (14, 30)]; continue
            A = np.stack([T[s] for s in ids], axis=1); sets = [list(range(K))]+[[a for a in range(K) if a != j] for j in range(K)]; jobs = [(T[t], c) for c in sets]+[(A[:, j], sets[1+j]) for j in range(K)]
            p = [rest(y, A[:, c], i2, fit(y, A[:, c], i1)) for y, c in jobs]; k3 = [fit(y, A[:, c], i2) for y, c in jobs]; q = [rest(y, A[:, c], i3, k) for (y, c), k in zip(jobs, k3)]; gd2, gd3 = [good_days(x[1]) for x in p], [good_days(x[1]) for x in q]; old = first_method(T[t], A, i1, i2, i3)
            wrongs = {}
            for j in range(K):
                for e in (1.5, -1.5):
                    v = []
                    for (y, c), k, base in zip(jobs, k3, q):
                        yy = y+e if y is not T[t] and np.array_equal(np.nan_to_num(y), np.nan_to_num(A[:, j])) else y; v.append(rest(yy, A[:, c], i3, k, (c.index(j), e) if j in c else None))
                    wrongs[j, e] = v
            for N in (14, 30):
                P = np.stack([means(*x, N, g) for x, g in zip(p, gd2)], axis=1); D = np.stack([means(*x, N, g) for x, g in zip(q, gd3)], axis=1); u = np.sqrt(np.nanmean(P**2, axis=0)); n = np.isfinite(P).sum(axis=0); g = u*tdist.ppf(.95, .7*n-1)
                def count(D, biases):
                    res = defaultdict(float); judged = 0
                    for w in range(len(D)):
                        odd = [j for j in range(K) if abs(D[w, 1+K+j]) > u[1+K+j]]; use = [0]+[1+j for j in odd]; v, gg = D[w, use], g[use]
                        if not np.isfinite(v).all(): continue
                        judged += 1
                        for b in biases:
                            for s in ((1, -1) if b else (1,)):
                                x = v+s*b; f = 1 if b == 0 else .5
                                if (np.abs(x) <= 1-gg).all(): res["a", b] += f
                                elif (x >= 1+gg).all() or (x <= -1-gg).all(): res["r", b] += f
                    return res, judged
                res, judged = count(D, (0, .999, 1.001, 2)); part = lambda a, b: a/b if b else np.nan
                bad = [count(np.stack([means(*x, N, gd) for x, gd in zip(v, gd3)], axis=1), (.999, 1.001)) for v in wrongs.values()]
                W = P[np.isfinite(P).all(axis=1)]; X = rng.multivariate_normal(np.zeros(W.shape[1]), W.T@W/len(W), size=20000, method="svd"); told = count(X, (0,))[0]["a", 0]/len(X)
                out.append(dict(me, N=N, u=u[0], windows=len(D), judged=judged, accept=res["a", 0]/len(D), reject2=res["r", 2]/len(D), inside=part(res["r", .999], judged), outside=part(res["a", 1.001], judged), told=told, seen=part(res["a", 0], judged),
                                fault_in=np.nanmean([part(r["r", .999], j) for r, j in bad]), fault_out=np.nanmean([part(r["a", 1.001], j) for r, j in bad]), **old[N]))
    if number % 10 == 0 or number == len(areas): print(number, "of", len(areas), "locations", flush=True)
pd.DataFrame(out).to_csv("independent_second.csv", index=False); print(len(out), "rows")
