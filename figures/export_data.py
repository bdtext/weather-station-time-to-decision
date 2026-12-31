"""Numbers behind the plots of the paper, from the official tables of the second test and the exploratory results. Needs no data files.
  python export_data.py                     writes the tables into the folder my-figure-data
"""
import argparse, sys, warnings
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent / "exploratory"))
import numpy as np
import pandas as pd
from scipy.stats import norm, t as student
from common import ROOT, t2, table

warnings.filterwarnings("ignore")
p = argparse.ArgumentParser(); p.add_argument("--out", default="my-figure-data"); a = p.parse_args(); OUT = Path(a.out); OUT.mkdir(exist_ok=True)
S, KEY, X = t2.read_json("second_settings.json"), t2.KEY, ROOT / "exploratory" / "results"
T = {k: table(k) for k in ("stations", "shares", "told")}; ST = T["stations"]; DAYS = S["windows_days"]


def out(name, **columns): pd.DataFrame({k: pd.Series(list(v)) for k, v in columns.items()}).to_csv(OUT / f"{name}.csv", index=False)


def albers(lon, lat):
    """Equal-area map projection of the 48 states."""
    p1, p2, p0, l0 = np.radians([29.5, 45.5, 37.5, -96]); n = (np.sin(p1) + np.sin(p2)) / 2; c = np.cos(p1) ** 2 + 2 * n * np.sin(p1)
    r = lambda p: np.sqrt(c - 2 * n * np.sin(p)) / n; t = n * (np.radians(lon) - l0); return r(np.radians(lat)) * np.sin(t), r(p0) - r(np.radians(lat)) * np.cos(t)


# Figure 2: share of the healthy 30-day windows accepted; stations with no support count as waiting
v = 100 * t2.by_location(ST, t2.pick(T, S, N=30), "accept", True); c = pd.read_csv(ROOT / "closed_stations.csv"); c = c[c["name"] == "USCRN"].groupby("area")[["lat", "lon"]].mean().reindex(v.index)
x, y = albers(c.lon.values, c.lat.values); out("map", location=v.index, x=x, y=y, group=np.where(v >= 80, "most", np.where(v >= 50, "half", np.where(v > 0, "less", "never"))), kind=ST.groupby("location").kind.first().reindex(v.index), accepted=v)
# Figure 3: answers after 14 days by size of the added error
B = S["bias_times_limit"]; A, R = ([100 * t2.by_location(ST, t2.pick(T, S, bias=b), k, True).mean() for b in B] for k in ("accept", "reject")); out("errors", error=B, accept=A, reject=R, wait=[100 - i - j for i, j in zip(A, R)])
# Figure 4: chance of a decision by comparison time
for name, b, k in (("days_accept", 0, "accept"), ("days_reject", 2, "reject")):
    q = {m: np.array([t2.interval(t2.by_location(ST, t2.pick(T, S, m, N, None, b), k, True), S) for N in DAYS]) * 100 for m in ("new", "first, same guard band")}; n, m = q["new"], q["first, same guard band"]
    out(name, days=DAYS, new=n[:, 0], new_low=n[:, 1], new_high=n[:, 2], median=m[:, 0], median_low=m[:, 1], median_high=m[:, 2])
# Figure 5: predicted and observed; predicted chance against the uncertainty, and the simple formula
t = T["told"].dropna(subset=["seen_accept"]); q = t[t.N == 14]; out("told_single", told=100 * q.told_accept, seen=100 * q.seen_accept)
q = t[t.N.isin([7, 14, 30])].groupby(["location", "year", "N"])[["told_accept", "seen_accept"]].mean(); r = q.groupby(pd.cut(q.told_accept, np.linspace(0, 1, 11), include_lowest=True).astype(str)).agg(told=("told_accept", "mean"), seen=("seen_accept", "mean"), cases=("told_accept", "size")); out("told_groups", told=100 * r.told, seen=100 * r.seen, cases=r.cases)
q = T["told"][T["told"].N == 14].merge(ST[KEY + ["u14"]], on=KEY).dropna(subset=["told_accept", "u14"]); out("told_u", u=q.u14, told=100 * q.told_accept)
k, x = student.ppf(.95, .7 * 26 - 1), np.geomspace(.1, 1.6, 200); out("told_line", u=x, chance=100 * np.maximum(0, 2 * norm.cdf(1 / x - k) - 1))
# Figures 6 and 7: single stations, points at the middle of each window
middle = lambda q: (q.start + pd.Timedelta(days=7)).dt.strftime("%Y-%m-%dT%H:%M:%S")
z = pd.read_csv(X / "airport_windows.csv", parse_dates=["start"])
for name, s in (("cape_canaveral", "USW00012868"), ("charlottesville", "USW00093736")): q = z[z.station == s]; out(name, middle=middle(q), D=q.D, decision=q.decision)
z = pd.read_csv(X / "real_cases.csv", parse_dates=["start"]); q = z[(z.case == "Perryton") & (z.start < "2024-04-20")]; out("perryton", middle=middle(q), D=q.D, decision=q.decision)
q = z[(z.case == "Stillwater") & (z["T"] == .5)]; out("stillwater_05", middle=middle(q), D=q.D, decision=q.decision)
# Figure 8: uncertainty by comparison time, median and quartiles over the locations
ok = ST[ST.supported]; u = ok.groupby("location")[[f"u{n}" for n in DAYS]].mean(); hi = ok.groupby("location").height_above_neighbours_m.mean() >= S["high_station_m"]
out("time", days=DAYS, **{f"{k}{e}": u[i].quantile(f).values for k, i in (("high", hi), ("other", ~hi)) for e, f in (("", .5), ("_low", .25), ("_high", .75))})
# Figure 9: clear nights; uncertainty by month
q = pd.read_csv(X / "clear_nights.csv"); out("nights", station=q.station, height=q.height, clear_minus_cloudy=q.clear_minus_cloudy)
m = pd.read_csv(X / "by_month.csv"); f = lambda r, g, k: m[(m.reference == r) & (m.stations == g)].sort_values("month")[k]
out("month", month=range(1, 13), **{f"{r}_{g}": f(r, g, "mean") for r in ("median", "learned") for g in ("high", "other")}, **{f"learned_{g}_{k}": f("learned", g, k) for g in ("high", "other") for k in ("low", "high")})
print("tables written:", len(list(OUT.glob("*.csv"))))
