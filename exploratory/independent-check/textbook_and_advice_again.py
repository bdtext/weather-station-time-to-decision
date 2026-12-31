"""Exploratory: the numbers of textbook_and_advice.py once more, with separately written code that uses only the official tables.

It covers the guard band alone in Table S6, the advised comparison time in Table S8, and the warnings in Table S9.
The rows with the check of the neighbors need the data files and are not covered.

  python exploratory/independent-check/textbook_and_advice_again.py
"""
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student

ROOT = Path(__file__).resolve().parents[2]
UNIT = ["location", "station", "year"]
WANTED = json.loads((ROOT / "exploratory" / "results" / "textbook_and_advice.json").read_text(encoding="utf-8"))
with zipfile.ZipFile(ROOT / "results-second-test" / "tables.zip") as z:
    told, windows, shares = (pd.read_csv(io.BytesIO(z.read(n + ".csv"))) for n in ("told", "windows", "shares"))
units = pd.read_csv(ROOT / "results-second-test" / "stations.csv")[UNIT]
count = {"same": 0, "DIFFERENT": 0}


def compare(name, value, printed, digits=1):
    word = "same" if abs(value - printed) <= 0.5 * 10**-digits + 1e-6 else "DIFFERENT"
    count[word] += 1
    print(f"{word:10}{name}: {value:.3f} and {printed}")


def average(rows):
    """Mean over the station-years of a location, then over the locations, in %. rows: (location, value)."""
    v = pd.DataFrame(rows, columns=["location", "v"]).dropna()
    return 100 * v.groupby("location").v.mean().mean()


# the shortest comparison with the wanted chance
s = shares[(shares.method == "new") & (shares["T"] == 1) & (shares.judged > 0)]
for bias, column, name in ((2, "reject", "found"), (0.999, "reject", "inside"), (1.001, "accept", "outside")):
    q = s[s.bias == bias]
    told = told.merge(q[UNIT + ["N"]].assign(**{name: q[column] / q.judged}), on=UNIT + ["N"], how="left")
for wanted in (0.5, 0.8, 0.9):
    v = WANTED[f"L wanted {round(100 * wanted)}%"]
    q = told[told.N.isin([7, 10, 14, 21, 30, 45]) & (told.told_accept >= wanted)].sort_values("N").groupby(UNIT, as_index=False).first()
    compare(f"{wanted:.0%}, station-years", len(q), v["station-years"][0], 0)
    compare(f"{wanted:.0%}, locations", q.location.nunique(), v["locations"], 0)
    compare(f"{wanted:.0%}, median length", q.N.median(), v["days, median and quartiles"][0])
    compare(f"{wanted:.0%}, share that reached it", 100 * (q.seen_accept >= wanted - 1e-9).mean(), v["station-years that reached the wanted chance, %"], 0)
    for column, name in (("told_accept", "predicted"), ("seen_accept", "observed"), ("told_reject_2T", "2 C rejected, predicted"), ("found", "2 C rejected, observed"), ("inside", "wrong just inside"), ("outside", "wrong just outside")):
        compare(f"{wanted:.0%}, {name}", average(q[["location", column]].values), v[name][0])

# mean differences above the tolerance
judged = windows[windows.part == "judged"]
by_unit = {N: {k: g.sort_values("window").set_index("window").D for k, g in judged[judged.N == N].groupby(UNIT)} for N in (7, 14, 30)}
for N in (7, 14, 30):
    for error in (0, 0.5, 0.999, 1.001, 1.5, 2):
        rows = [(k[0], np.mean([(D.dropna() + x).abs().gt(1).mean() for x in (error, -error)])) for k, D in by_unit[N].items()]
        compare(f"{N} days, error of {error} C, above the tolerance", average(rows), WANTED[f"M {N} d, error of {error} C"]["|D| above the tolerance (rejected, or wait)"][0])
for error in (0, 0.5, 1.5, 2):
    rows = []
    for k, D in by_unit[14].items():
        for x in (error, -error):
            side = np.sign(D + x).where((D + x).abs() > 1, 0).where(D.notna())
            following = side.reindex(side.index + 1).values
            both = side.notna().values & ~np.isnan(following)
            rows.append((k[0], np.mean((side.values[both] != 0) & (side.values[both] == following[both]))))
    name = f"M 14 d, two windows in a row with |D| above the tolerance in the same direction, error of {error} C: share of the pairs, station-years with at least one"
    compare(f"14 days, error of {error} C, twice in a row", average(rows), WANTED[name][0][0])


# textbook formulas, guard band alone
def formula(d, N, kind):
    """Uncertainty of a mean over N days and degrees of freedom, from the daily differences d of the past year."""
    x = (d - d.mean()).reindex(range(int(d.index.max()) + 1))
    n = x.notna().sum()
    variance = (x**2).sum() / (n - 1)
    r = [1] + [(x * x.shift(lag)).mean() / (x**2).mean() for lag in range(1, N)]
    if kind == "independent days":
        return np.sqrt(variance / N), n - 1
    if kind == "autoregressive":
        used = [r[1] ** lag for lag in range(N)]
    else:
        small = [lag for lag in range(2, N) if abs(r[lag]) <= 1.96 / np.sqrt(n)]
        used = r[: small[0] if small else N]
    total = 1 + 2 * sum((1 - lag / N) * used[lag] for lag in range(1, len(used)))
    return np.sqrt(max(variance / N * total, 0)), n * (1 - r[1] ** 2) / (1 + r[1] ** 2) - 1


past = {k: g.set_index("window").D for k, g in windows[(windows.part == "past") & (windows.N == 1)].groupby(UNIT)}
for N in (7, 14, 30):
    for kind in ("independent days", "autoregressive", "estimated correlations"):
        guard = {k: formula(d, N, kind) for k, d in past.items() if k in by_unit[N]}
        for yearly_mean in (False, True):
            name = f"K {N} d, guard band alone, {kind}" + " and yearly mean" * yearly_mean
            if name not in WANTED:
                continue
            rows = {c: [] for c in ("accepted", "rejected", "inside", "outside")}
            for k in map(tuple, units.values):
                if k not in guard:  # no support: the station waits, and it has no result for the wrong decisions
                    for c in rows:
                        rows[c].append((k[0], 0.0 if c in ("accepted", "rejected") else np.nan))
                    continue
                u, freedom = guard[k]
                g = student.ppf(0.95, max(freedom, 1)) * np.hypot(u, past[k].mean() * yearly_mean)
                D = by_unit[N][k]
                both = lambda test, x, of: np.mean([test((D + e).abs()).sum() / of for e in (x, -x)])
                rows["accepted"].append((k[0], both(lambda a: a <= 1 - g, 0, len(D))))  # windows without data count as waiting
                rows["rejected"].append((k[0], both(lambda a: a >= 1 + g, 2, len(D))))
                rows["inside"].append((k[0], both(lambda a: a >= 1 + g, 0.999, D.notna().sum())))
                rows["outside"].append((k[0], both(lambda a: a <= 1 - g, 1.001, D.notna().sum())))
            for c in rows:
                compare(f"{N} days, {name.split(', ')[-1]}, {c}", average(rows[c]), WANTED[name][c][0])
print(f"\n{count['same']} numbers are the same, {count['DIFFERENT']} are different")
