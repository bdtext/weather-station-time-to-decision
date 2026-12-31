"""Numbers of the paper that follow from the official tables of the second test but do not stand in its report (results-second-test/report.md).
Needs no data files.
  python numbers_in_the_text.py
"""
import argparse, sys, warnings
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from scipy.stats import norm, t as student
from common import ROOT, t2, table

KEY = t2.KEY
warnings.filterwarnings("ignore")
p = argparse.ArgumentParser(); p.add_argument("--results"); a = p.parse_args()
S = t2.read_json("second_settings.json"); T = {k: table(k, a.results) for k in ("stations", "shares", "told", "windows", "wrong_neighbour")}; ST = T["stations"]; OK = ST[ST.supported]; KIND = ST.groupby("location").kind.first()


def share(bias, column, waiting, N=14, limit=1., method="new", stations=ST):
    """One value per location. column: accept, reject or wrong; bias: added error in units of the limit."""
    return t2.by_location(stations, t2.pick(T, S, method, N, limit, bias), column, waiting)


show = lambda v, d=1: "%.*f%% (%.*f to %.*f)" % (d, 100 * v[0], d, 100 * v[1], d, 100 * v[2])
ci = lambda v, d=1: show(t2.interval(v, S), d)

print("SECTION 4.1 AND TABLE 2, DATA")
C = pd.read_csv(ROOT / "closed_stations.csv"); near = C[C["name"] != "USCRN"]
for k in ("old", "new"):
    q = ST[ST.kind == k]; print(f"  {k} locations: {q.location.nunique()}, tested stations: {q.station.nunique()}, neighbors: {near[near.area.map(KIND) == k].station_id.nunique()}, station-years: {len(q)}, without enough trusted neighbors: {int((~q.supported).sum())}")
print(f"  states: {ST.station.str[:2].nunique()}; data files with a checksum: {int(pd.read_csv(ROOT / 'closed_files.csv').file.notna().sum()):,}")
print(f"  mean distance of the trusted neighbors: {OK.groupby('location').mean_km.mean().mean():.0f} km; trusted neighbors per station-year: {OK.trusted.mean():.1f} ({OK.trusted.min()} to {OK.trusted.max()})")

print("\nTABLE 3, PASS MARKS FOR ALL, OLD AND NEW LOCATIONS")
for k in ("all", "old", "new"):
    m = t2.marks(T, S, ST if k == "all" else ST[ST.kind == k]); print(f"  {k}: " + "; ".join(f"mark {i}: " + " and ".join(show(v) for v in x["values"].values()) for i, x in m.items()))

print("\nTABLE 4, COMPARISON TIME (healthy accepted, 2 C rejected; locations whose predicted chance reaches 50% and 80% for accepting, 50% and 80% for rejecting)")
told = T["told"].groupby(["location", "N"])[["told_accept", "told_reject_2T"]].mean().reset_index(); reach = lambda c, x, N: int((told[told[c] >= x].groupby("location").N.min() <= N).sum())
for N in (7, 10, 14, 21, 30, 45): print(f"  {N:2d} days: {100 * share(0, 'accept', True, N).mean():.1f}% {100 * share(2, 'reject', True, N).mean():.1f}%; {reach('told_accept', .5, N)} {reach('told_accept', .8, N)}; {reach('told_reject_2T', .5, N)} {reach('told_reject_2T', .8, N)}")

print("\nSECTION 5.2, SECOND TEST, 14 DAYS")
inside, outside = share(.999, "wrong", False), share(1.001, "wrong", False)
print(f"  healthy windows rejected: {ci(share(0, 'reject', False))}; error of half the tolerance still accepted: {ci(share(.5, 'accept', True))}")
print("  errors of 1.5, 2 and 3 C rejected: " + ", ".join(f"{100 * share(b, 'reject', True).mean():.0f}%" for b in (1.5, 2, 3)))
print(f"  locations with more than 10% wrong decisions just inside: {int((inside > .1).sum())}; more than 5%: {int((inside > .05).sum())}; highest: {100 * inside.max():.0f}% at {inside.idxmax()}")
print(f"  windows that wait at the limit: {100 * (1 - share(1.001, 'accept', False).mean() - share(1.001, 'reject', False).mean()):.0f}%")
D = T["windows"]; D = D[(D.N == 14) & (D.part == "judged")].groupby("location").D.mean(); print("  mean difference in the judged year: " + ", ".join(f"{k} {D[k]:+.1f} C" for k in ("AZ_Williams_35_NNW", "Asheville", "OH_Wooster_3_SSE")))
w = T["wrong_neighbour"]; print(f"  healthy windows accepted with one wrong neighbor: {ci(t2.by_location(ST, w[w.N == 14], 'accept', True))}")
new = ST[ST.kind == "new"]; print(f"  new locations, 30 days: healthy accepted {ci(share(0, 'accept', True, 30, stations=new))}; only station-years with a result: healthy accepted {ci(share(0, 'accept', True, 30, stations=new[new.supported]))}, 2 C rejected {ci(share(2, 'reject', True, 30, stations=new[new.supported]))}")
for x in (.5, .75, 1.5, 2.): print(f"  tolerance {x} C: healthy accepted {100 * share(0, 'accept', True, 14, x).mean():.0f}%, twice the tolerance rejected {100 * share(2, 'reject', True, 14, x).mean():.0f}%, wrong inside {100 * share(.999, 'wrong', False, 14, x).mean():.1f}%, outside {100 * share(1.001, 'wrong', False, 14, x).mean():.1f}%")

print("\nSECTION 5.3")
print("  healthy accepted after 1, 7, 14, 45 days: " + ", ".join(f"{100 * share(0, 'accept', True, N).mean():.0f}%" for N in (1, 7, 14, 45)) + f"; median with the same guard band after 45 days: {100 * share(0, 'accept', True, 45, method='first, same guard band').mean():.0f}%")

print("\nSECTION 5.4, PREDICTED AND OBSERVED SHARE")
t = T["told"].dropna(subset=["seen_accept"]); q = t[t.N.isin([7, 14, 30])].groupby(["location", "year", "N"])[["told_accept", "seen_accept"]].mean(); g = 100 * q.groupby(pd.cut(q.told_accept, np.linspace(0, 1, 11), include_lowest=True), observed=False).mean()
print("  ten groups, predicted and observed (%): " + "; ".join(f"{x:.0f} {y:.0f}" for x, y in g.values))
e = t[t.N == 14].assign(e=lambda x: (x.told_accept - x.seen_accept).abs()).groupby("location").e.mean(); print(f"  average error after 14 days: {ci(e)}; largest: " + ", ".join(f"{100 * v:.0f} points at {k}" for k, v in e.sort_values().tail(2)[::-1].items()))
for N in (7, 14, 30):
    v = t[t.N == N]; v = v.assign(x=(v.seen_accept >= v.range_low - 1e-9) & (v.seen_accept <= v.range_high + 1e-9)); print(f"  observed share within the predicted 90% range, {N} days: {100 * v.groupby('location').x.mean().mean():.0f}%")
x = student.ppf(.95, .7 * 26 - 1); print(f"  largest u at which a healthy station can be accepted (14 days, T = 1 C): {1 / x:.3f} C; u for a chance of 80%: {1 / (x + norm.ppf(.9)):.3f} C")

print("\nSECTION 6.3, STATIONS AT LEAST 100 m ABOVE THEIR TRUSTED NEIGHBORS")
u, high, h = OK.groupby("location").u14.mean(), OK.groupby("location").height_above_neighbours_m.mean() >= S["high_station_m"], share(0, "accept", False)
for name, i in (("high", high), ("others", ~high)): print(f"  {name}: {int(i.sum())} locations, mean u(14) {u[i].mean():.2f} C, healthy accepted {100 * h[i.reindex(h.index)].mean():.0f}% (station-years with a result)")

print("\nSECTION 7.2, A NETWORK WHOSE TRUE CHANGES FOLLOW A NORMAL DISTRIBUTION (14 days, 1 C, mean 0)")
B = np.array(sorted(T["shares"].bias.unique())); A, R = (np.array([share(b, c, True).mean() for b in B]) for c in ("accept", "reject")); x = np.linspace(0, 5, 5001); within = x <= 1
for sd in (.5, 1.):
    f = norm.pdf(x, 0, sd); f /= f.sum(); acc, rej = f * np.interp(x, B, A), f * np.interp(x, B, R)
    print(f"  standard deviation {sd} C: outside the tolerance {100 * f[~within].sum():.1f}%; accepted {100 * acc.sum():.0f}%, of these wrong {100 * acc[~within].sum() / acc.sum():.1f}%; rejected {100 * rej.sum():.1f}%, of these wrong {100 * rej[within].sum() / rej.sum():.0f}%")
