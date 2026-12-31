"""Exploratory: locations that reach a chance of 50, 80 or 90% of a decision, the capability index, and one station as an example.
Everything follows from the official tables of the second test. No data files are needed.
  python counts_and_example.py

  Y  At how many locations is the predicted chance, or the observed share, at least 50, 80 or 90%? For every comparison time from 7 days on
  Z  The measurement capability index T / (2 u) of JCGM 106 at the locations (stations with a result)
  E  The four steps of the method at one station: the station and year whose u after 14 days is closest to the median of the locations
"""
from common import t2, table
import sys, warnings
import numpy as np
import pandas as pd
from scipy.stats import t as student

warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")
S, KEY = t2.read_json("second_settings.json"), t2.KEY
T = {k: table(k) for k in ("stations", "shares", "told", "windows")}
ST = T["stations"]; OK = ST[ST.supported]
DAYS, LEVELS, LIMIT = (7, 10, 14, 21, 30, 45), (.5, .8, .9), S["limit_C"]


def predicted(column):
    """Mean over the stations and years of a location, without those that have no support: rows are locations, columns are comparison times."""
    return T["told"].groupby(["location", "N"])[column].mean().unstack("N").reindex(ST.location.unique())


def observed(bias, column):
    """The same for the observed shares of the windows that can be judged, as in Section 5.4 and Fig. 5(a)."""
    share = lambda q: q.assign(share=q[column] / q.judged.where(q.judged > 0))
    return pd.DataFrame({N: t2.by_location(ST, share(t2.pick(T, S, N=N, bias=bias)), "share", False) for N in DAYS}).reindex(ST.location.unique())


def reached(q, level):
    """Locations that reach the level for this time or a shorter one (from 7 days on), as in Table 4."""
    return (q[list(DAYS)] >= level).cummax(axis=1).sum().tolist()


print(f"Y  {ST.location.nunique()} locations; number that reaches the level within {', '.join(map(str, DAYS))} days")
P = {"accept healthy": (predicted("told_accept"), observed(0, "accept")), "reject 2 C": (predicted("told_reject_2T"), observed(2, "reject"))}
for name, (p, o) in P.items():
    for level in LEVELS:
        print(f"  Y {name}, {100 * level:.0f}%: predicted {reached(p, level)}, observed {reached(o, level)}")
for N in (14, 45):
    a, b = ((q[list(DAYS)] >= .5).cummax(axis=1)[N] for q in P["accept healthy"])
    print(f"  Y accept healthy, 50% within {N} days: prediction and observation agree at {int((a == b).sum())} locations, only predicted {int((a & ~b).sum())}, only observed {int((~a & b).sum())}")

print(f"\nZ  measurement capability index T / (2 u) for a tolerance of {LIMIT:g} C, mean u of every location")
for N in (14, 30, 45):
    u = OK.groupby("location")[f"u{N}"].mean(); c = LIMIT / (2 * u)
    print(f"  Z {N} d: median u {u.median():.3f} C, index at the median location {LIMIT / (2 * u.median()):.2f}; index at least 3 at {int((c >= 3).sum())} locations, below 1 at {int((c < 1).sum())}")

middle = OK.groupby("location").u14.mean().median()
x = OK.loc[(OK.u14 - middle).abs().idxmin()]
mine = lambda q: q[(q[KEY] == x[KEY]).all(axis=1)]
print(f"\nE  example: {x.station}, judged year {x.year}; u after 14 days {x.u14:.3f} C, median of the locations {middle:.3f} C")
print(f"  E trusted neighbors {x.trusted}, mean distance {x.mean_km:.0f} km, height above them {x.height_above_neighbours_m:.0f} m")
told = mine(T["told"]).set_index("N")
for N in DAYS:
    print(f"  E {N} d: u {x[f'u{N}']:.3f} C, predicted chance to accept {100 * told.told_accept[N]:.1f}%, observed {100 * told.seen_accept[N]:.1f}%")
for level in LEVELS:
    enough = [N for N in DAYS if told.told_accept[N] >= level]
    print(f"  E required chance {100 * level:.0f}%: " + (f"shortest comparison {enough[0]} days" if enough else "no comparison time is enough"))
N = next(N for N in DAYS if told.told_accept[N] >= .8)
W = mine(T["windows"]); W = W[W.N == N]; past, now = W[W.part == "past"], W[W.part == "judged"].sort_values("window")
n = int(past.D.notna().sum()); factor = student.ppf(1 - S["guard_band"]["one_sided_level"], S["guard_band"]["one_window_is_worth"] * n - 1); g = factor * x[f"u{N}"]
print(f"  E {N} d: {n} past windows, factor {factor:.3f}, guard band {g:.3f} C, accept up to {LIMIT - g:.3f} C, reject from {LIMIT + g:.3f} C")
first = now.iloc[0]; day = pd.Timestamp(int(x.year), 1, 1) + pd.Timedelta(days=int(N * first.window))
answer = "accept" if abs(first.D) <= LIMIT - g else "reject" if abs(first.D) >= LIMIT + g else "wait"
print(f"  E first window, {day.date()} to {(day + pd.Timedelta(days=N - 1)).date()}: D {first.D:+.3f} C, suspicious neighbors {int(first.suspicious)}, answer of the guard band {answer}")
print(f"  E accepted in the whole year: {round(told.seen_accept[N] * len(now))} of {len(now)} windows; |D| within the limit for acceptance in {int((now.D.abs() <= LIMIT - g).sum())}")
