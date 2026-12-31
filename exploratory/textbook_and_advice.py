"""Exploratory: calculations made after a further critical reading of the paper. The published code and all official results stay unchanged.

From the official tables, without data files:
  K  textbook formulas for the uncertainty of a mean in place of Eq. (4), guard band alone
  L  the advice of Section 7.1: the shortest comparison time whose predicted chance reaches a wanted chance
  M  a last step after "wait": is the mean difference larger than the tolerance? One fixed limit next to it, by size of the error
  N  direction of the error, locations in the West, and how much the prediction is too high
With the data files of the second test:
  K  the same formulas with the check of the neighbors, and with one wrong neighbor (rows of Tables 5 and S6)

The textbook formulas use the daily differences of the past year, d(1), d(2), ..., with standard deviation s:
  independent days      u(N)^2 = s^2 / N
  autoregressive        u(N)^2 = s^2 / N * [1 + 2 * sum over L = 1 ... N - 1 of (1 - L / N) * r^L], r: correlation of neighboring days
  estimated correlations  the same with the measured correlation r(L) of every lag L, up to the first one that is not clearly different from 0
  ... and yearly mean   the mean difference of the past year is added as a further part, because Eq. (4) contains it as well: u^2 + mean^2

  python textbook_and_advice.py
  python textbook_and_advice.py KEEP_CLOSED_*.zip
"""
from common import NEW, files, t2, table                 # first, because it sets one thread per process
import argparse, json, os, pickle, sys, tempfile, warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from scipy.stats import t as student

first, KEY, S, F = t2.first, t2.KEY, t2.read_json("second_settings.json"), t2.read_json("settings.json")
HERE, OUT = Path(__file__).resolve().parent, {}
FORMULAS = ("independent days", "autoregressive", "estimated correlations", "autoregressive and yearly mean", "estimated correlations and yearly mean")
CASES = (("accepted", 0.0), ("rejected", 2.0), ("inside", 0.999), ("outside", 1.001))
WEST = "AZ CA CO ID MT NM NV OR UT WA WY".split()


def note(name, value):
    """Prints a result and keeps it for the check of the paper."""
    OUT[name] = value
    print(f"  {name}: {value}", flush=True)


def ci(v, digits=1):
    """Mean over the locations with its 95% interval, in %."""
    return [round(100 * x, digits) for x in t2.interval(v, S)]


def published(n):
    """Student's t of the published guard band for n past windows."""
    q = S["guard_band"]
    return student.ppf(1 - q["one_sided_level"], np.maximum(q["one_window_is_worth"] * n - 1, 1))


def textbook(d, N, formula):
    """Uncertainty of a mean over N days and half-width of the guard band, from the daily differences d of the past year (missing days: NaN)."""
    x = d - np.nanmean(d); n = int(np.isfinite(x).sum()); s = np.sqrt(np.nansum(x ** 2) / (n - 1))
    r = np.array([np.nanmean(x[L:] * x[:-L]) for L in range(1, 46)]) / np.nanmean(x ** 2)
    if formula == "independent days":
        u, dof = s / np.sqrt(N), n - 1
    else:
        L = np.arange(1, N)
        if formula.startswith("autoregressive"):
            c = r[0] ** L
        else:
            small = np.flatnonzero(np.abs(r) <= 1.96 / np.sqrt(n)); c = np.where(L <= max(small[0] if len(small) else 45, 1), r[:N - 1], 0)
        u, dof = s * np.sqrt(max(1 + 2 * np.sum((1 - L / N) * c), .05) / N), max(n * (1 - r[0] ** 2) / (1 + r[0] ** 2) - 1, 3)
    if formula.endswith("yearly mean"):
        u = np.hypot(u, np.nanmean(d))
    return u, u * student.ppf(1 - S["guard_band"]["one_sided_level"], dof)


def alone(D, g):
    """Guard band alone: shares of all windows (accepted, rejected) or of the judged ones (wrong inside, wrong outside)."""
    ok, v = np.isfinite(D).mean(), {}
    for name, b in CASES:
        said = np.mean([(np.abs(D + s * b) <= 1 - g).mean() if name in ("accepted", "outside") else (np.abs(D + s * b) >= 1 + g).mean() for s in ((1, -1) if b else (1,))])
        v[name] = said if name in ("accepted", "rejected") else said / ok if ok else np.nan
    return v


def complete(c, W, N, g):
    """The same with the check of the neighbors, by the published code."""
    v = {}
    for name, b in CASES:
        a, r, ok = c.shares(W, N, S["limit_C"], b, g); said = a if name in ("accepted", "outside") else r
        v[name] = said if name in ("accepted", "rejected") else said / ok if ok else np.nan
    return v


def four(ST, q):
    """Table of station-years -> healthy accepted, 2 C rejected, wrong just inside and just outside."""
    return {c: ci(t2.by_location(ST, q, c, c.endswith(("accepted", "rejected")))) for c in q if c not in (*KEY, "variant", "N")}


# ------------------------------------------------------------------------------------------------ from the official tables
def from_the_tables():
    ST, SH, TOLD, WI = (table(n) for n in ("stations", "shares", "told", "windows")); OK = ST[ST.supported]
    X = {(N, *k): v.sort_values("window").D.values for (N, *k), v in WI.groupby(["N", *KEY, "part"])}; units = [tuple(k) for k in OK[KEY].values]
    new = SH[(SH.method == "new") & (SH["T"] == S["limit_C"])]
    J = {N: WI[(WI.N == N) & (WI.part == "judged") & WI.D.notna()] for N in (7, 14, 30)}
    per_location = lambda v, x: v.groupby([x[k] for k in KEY]).mean().groupby("location").mean()    # first the mean of every station-year, as in the paper
    beyond = lambda N, b, limit: np.mean([per_location((J[N].D + s * b).abs() > limit, J[N]) for s in (1, -1)], 0)

    print("K  textbook formulas in place of Eq. (4), guard band alone")
    for N in (7, 14, 30):
        for name in ("Eq. (4)", *FORMULAS):
            rows = []
            for k in units:
                p = X[(N, *k, "past")]; p = p[np.isfinite(p)]
                g = published(len(p)) * np.sqrt(np.mean(p ** 2)) if name == "Eq. (4)" else textbook(X[(1, *k, "past")], N, name)[1]
                rows.append(dict(zip(KEY, k)) | alone(X[(N, *k, "judged")], g))
            note(f"K {N} d, guard band alone, {name}", four(ST, pd.DataFrame(rows)))
    for f in FORMULAS:
        r = pd.Series({k: textbook(X[(1, *k, "past")], 14, f)[0] / np.sqrt(np.nanmean(X[(14, *k, "past")] ** 2)) for k in units}).groupby(level=0).mean()
        note(f"K 14 d, u from the formula divided by u from Eq. (4), median location, {f}", round(float(r.median()), 2))

    print("L  the shortest comparison time whose predicted chance reaches the wanted chance (7 to 45 days)")
    q = TOLD.dropna(subset=["seen_accept"]).sort_values("N")
    for b, c, name in ((.999, "reject", "inside"), (1.001, "accept", "outside"), (2, "reject", "found")):
        a = new[new.bias == b]; q = q.merge(a[KEY + ["N"]].assign(**{name: a[c] / a.judged.where(a.judged > 0)}), on=[*KEY, "N"], how="left")
    note("L cases in which the predicted chance to reject 2 C is lower than that to accept a healthy station, all cases", [int((q.told_reject_2T < q.told_accept).sum()), len(q)])
    for wanted in (.5, .8, .9):
        v = q[q.told_accept >= wanted].groupby(KEY).first().reset_index(); g = v.groupby("location")
        note(f"L wanted {wanted:.0%}", {"station-years": [len(v), len(ST)], "locations": int(v.location.nunique()), "days, median and quartiles": np.percentile(v.N, [50, 25, 75]).tolist(),
             "predicted": ci(g.told_accept.mean()), "observed": ci(g.seen_accept.mean()), "station-years that reached the wanted chance, %": round(100 * float((v.seen_accept >= wanted - 1e-9).mean())),
             "2 C rejected, predicted": ci(g.told_reject_2T.mean()), "2 C rejected, observed": ci(g.found.mean()), "wrong just inside": ci(g.inside.mean()), "wrong just outside": ci(g.outside.mean())})
    v = q[q.told_accept >= .9].groupby(KEY).first(); note("L wanted 90%: station-years with an observed chance of at least 80%, %", round(100 * float((v.seen_accept >= .8 - 1e-9).mean())))
    for N in (7, 10, 14, 21, 30, 45):
        v = q[q.N == N]; note(f"L {N} d, predicted minus observed chance of acceptance, all station-years with a result, points", ci((v.told_accept - v.seen_accept).groupby(v.location).mean()))

    print("M  a last step after \"wait\", and one fixed limit; windows that can be judged")
    limits = t2.fixed_limits({"windows": WI}, S, ST).query("rule == 'one limit for all'").set_index("N").limit
    for N in (7, 14, 30):
        note(f"M {N} d, one fixed limit with 5% false alarms in the past year (C)", round(float(limits[N]), 2))
        for b in (0, .5, .999, 1.001, 1.5, 2):
            a = new[(new.N == N) & (new.bias == b) & (new.judged > 0)]; share = lambda c: (a[c] / a.judged).groupby(a.location).mean(); y, n = share("accept"), share("reject")
            note(f"M {N} d, error of {b} C", {"accepted": ci(y), "rejected": ci(n), "wait": ci(1 - y - n), "|D| above the tolerance (rejected, or wait)": ci(beyond(N, b, 1.)), "alarm of the fixed limit": ci(beyond(N, b, limits[N]))})
    rows = []
    for k in units:                                                               # a year of 14-day comparisons: windows in a row that can both be judged
        D = X[(14, *k, "judged")]; a, b = D[:-1], D[1:]; ok = np.isfinite(a) & np.isfinite(b); row = dict(zip(KEY, k))
        for e in (0, .5, 1.5, 2):
            two = [((a + s * e > 1) & (b + s * e > 1) | (a + s * e < -1) & (b + s * e < -1))[ok] for s in ((1, -1) if e else (1,))]
            row |= {f"share {e}": np.mean([v.mean() for v in two]) if ok.any() else np.nan, f"any {e}": np.mean([v.any() for v in two])}
        rows.append(row)
    two = pd.DataFrame(rows)
    for e in (0, .5, 1.5, 2): note(f"M 14 d, two windows in a row with |D| above the tolerance in the same direction, error of {e} C: share of the pairs, station-years with at least one", [ci(two.groupby("location")[f"share {e}"].mean().dropna()), ci(two.groupby("location")[f"any {e}"].mean())])
    w = J[14].assign(over=lambda x: x.D.abs() > 1); y = w.groupby(KEY).over.agg(["any", "sum", "size"]).reset_index()
    note("M 14 d, healthy station: at least one window of the year with |D| above the tolerance", ci(y.groupby("location")["any"].mean()))
    note("M 14 d, healthy station: number of such windows in a year of 26, mean over the locations", round(float((26 * y["sum"] / y["size"]).groupby(y.location).mean().mean()), 1))
    u = OK.groupby("location").u14.mean(); noisy = set(u.index[u > .5]); e = y.assign(noisy=y.location.isin(noisy))
    for name, z in (("u(14) above 0.5 C", e[e.noisy]), ("other locations", e[~e.noisy])):
        note(f"M 14 d, healthy station, {name}: locations, share of windows with |D| above the tolerance, station-years with at least one", [int(z.location.nunique()), ci((z["sum"] / z["size"]).groupby(z.location).mean()), ci(z.groupby("location")["any"].mean())])

    print("N  direction of the error, West, new locations")
    d = pd.read_csv(HERE / "results" / "decisions_by_window.csv").merge(J[14][KEY + ["window", "D"]], on=[*KEY, "window"])
    for case, column, up in (("inside", "reject", 1), ("outside", "accept", -1)):
        z = d[d.case == case]                                                     # just inside, only D > 0 can lead to a rejection of +0.999 C; just outside, only D < 0 to an acceptance of +1.001 C
        note(f"N wrong just {case}: error upward, error downward", [ci(per_location(2 * z[column] * (z.D * sign * up > 0), z)) for sign in (1, -1)])
    z = d[(d.case == "inside") & (d.location == "AZ_Williams_35_NNW")]; note("N Williams, wrong just inside: windows, share with an error upward and downward", [len(z), *(round(100 * float((2 * z.reject * (z.D * s > 0)).mean())) for s in (1, -1))])
    state = ST.station.str[:2]
    for N in (14, 30):
        for name, v in (("11 western states", ST[state.isin(WEST)]), ("other states", ST[~state.isin(WEST)])):
            a = new[(new.N == N)]; note(f"N {N} d, {name}: locations, healthy accepted, 2 C rejected", [int(v.location.nunique()), *(ci(t2.by_location(v, a[a.bias == b], c, True)) for b, c in ((0, "accept"), (2, "reject")))])
    note("N locations by judged year, with a result", {int(k): int(v.location.nunique()) for k, v in OK.groupby("year")})


# ------------------------------------------------------------------------------------------------ from the data files
def ready(name):
    """Every process reads the data from one temporary file."""
    global DATA, CLOCK
    warnings.filterwarnings("ignore")
    with open(name, "rb") as f:
        DATA = pickle.load(f)
    CLOCK = t2.Clock(DATA.hours)


def one(unit):
    """One tested station in one judged year, 14 days: uncertainties of all columns from Eq. (4) and from the formulas."""
    ids, _ = t2.neighbours(DATA, unit, S, F); N, e0, rows = 14, S["wrong_neighbour_C"], []
    if len(ids) < S["neighbours"]["minimum_trusted"]:
        return rows
    c = t2.Comparison(DATA, CLOCK, unit["station"], ids, unit["years"], S, F); W, E, (P, measured, n) = c.judged(N), c.effects(N), c.before(N); days = c.before(1)[0]
    for name in ("Eq. (4)", *FORMULAS):
        u, g = (measured, c.guard(N)) if name == "Eq. (4)" else np.array([textbook(days[:, i], N, name) for i in range(days.shape[1])]).T
        c.known[N] = P, u, n                                                      # the limit for suspicious neighbors is one standard uncertainty, from the same formula
        for variant, f in (("guard band alone", lambda V: alone(V[:, 0], g[0])), ("with the check of the neighbors", lambda V: complete(c, V, N, g))):
            wrong = [f(W + e * x) for x in E for e in (e0, -e0)]
            rows.append({k: unit[k] for k in KEY} | {"variant": f"{variant}, {name}"} | f(W) | {f"one wrong neighbor, {k}": np.nanmean([x[k] for x in wrong]) for k in ("accepted", "inside", "outside")})
    return rows


def from_the_data(zips, out):
    data = first.Data(files(zips), F, 2021); U = list(t2.units(data, S, t2.kinds(files(zips))))
    with tempfile.TemporaryDirectory() as folder:
        name = Path(folder) / "data.pickle"
        with open(name, "wb") as f:
            pickle.dump(data, f, protocol=5)
        with ProcessPoolExecutor(min(6, os.cpu_count() or 1), initializer=ready, initargs=(name,)) as ex:
            q = pd.DataFrame([r for v in ex.map(one, U, chunksize=4) for r in v])
    q.to_csv(out / "textbook_formulas.csv", index=False); ST = table("stations")
    print("K  textbook formulas, 14 days, with the check of the neighbors and with one wrong neighbor")
    for variant, v in q.groupby("variant", sort=False):
        note(f"K 14 d, data, {variant}", four(ST, v))


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="*"); p.add_argument("--out", default=NEW); a = p.parse_args(); folder = Path(a.out); folder.mkdir(exist_ok=True)
    from_the_tables()
    if a.zips:
        from_the_data(a.zips, folder)
    (folder / "textbook_and_advice.json").write_text(json.dumps(OUT, indent=1))
