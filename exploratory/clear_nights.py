"""Exploratory: clear nights and the uncertainty of the 14-day mean, with the open data of the first test (2024 to 2026).

1. Clear against cloudy nights. A night is the time without sun at a station. The index of a clear night is the air temperature minus the
   temperature of the ground (infrared sensor of the USCRN station), mean of the night. The difference of the station from the median of its
   neighbors is averaged over each night (at least five hours). Nights of the same month are compared: mean difference in the clearest third
   minus mean difference in the cloudiest third of the nights of 2025 and 2026.
2. Does the index improve the reference? What the index and the terms of hour and season explain of the difference from the reference is
   learned in one year and removed in the next (2024 to 2025 and 2025 to 2026). The uncertainty of the 14-day mean is compared with and without it.

Data: the files of the first test, and the files of the USCRN stations with sun and ground temperature.
  python clear_nights.py noaa_test_data_for_chat.zip noaa_wide_test_part*.zip --weather weather_2024_2026.zip
"""
import argparse, sys, warnings, zipfile
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from common import NEW, files, parallel, t2

first, YEARS, HIGH = t2.first, (2024, 2025, 2026), 100


def weather(station):
    """Sun (W/m2) and ground temperature (C) for every hour; only values with a good flag."""
    out = {k: pd.Series(np.nan, index=DATA.hours) for k in ("sun", "ground")}
    with zipfile.ZipFile(WEATHER) as z:
        for y in YEARS:
            q = pd.read_csv(z.open(f"uscrn/CRNH0203-{y}-{station}.txt"), sep="|", dtype=str); q.index = pd.to_datetime(q.UTC_DATE + q.UTC_TIME, format="%Y%m%d%H%M"); q = q[~q.index.duplicated()]; q = q[q.index.isin(DATA.hours)]
            sun, ground = pd.to_numeric(q.SOLARAD, errors="coerce"), pd.to_numeric(q.SUR_TEMP, errors="coerce")
            sun, ground = sun[(q.SOLARAD_FLAG == "0") & (sun > -50)], ground[(q.SUR_TEMP_FLAG == "0") & (q.SUR_TEMP_TYPE == "C") & (ground > -80)]
            out["sun"][sun.index], out["ground"][ground.index] = sun.values, ground.values
    return out["sun"].values, out["ground"].values


def one(job):
    loc, t, offered = job
    ids, _ = t2.neighbours(DATA, {"station": t, "years": YEARS, "offered": offered}, S, F)
    if len(ids) < S["neighbours"]["minimum_trusted"]: return None
    sun, ground = weather(t); x, A, meta = DATA.T[t], np.column_stack([DATA.T[j] for j in ids]), DATA.meta
    heights = [meta[j]["elev"] for j in ids if meta[j]["elev"] is not None]; row = {"location": loc, "station": t, "height": meta[t]["elev"] - np.mean(heights)}
    dark = np.where(np.isfinite(sun), sun <= 2, False); index = np.where(dark, x - ground, 0.0); nights, sq = [], {k: [] for k in ("median", "median, index", "learned", "learned, index")}
    for a, b in ((2024, 2025), (2025, 2026)):
        i, j = np.flatnonzero(DATA.year == a), np.flatnonzero(DATA.year == b); E = A + np.nanmean(x[i, None] - A[i], 0); need = max(2, int(np.ceil(len(ids) / 2))); there = (~np.isnan(A)).sum(1) >= need
        R = t2.Reference(x[i], A[i], CLOCK, i, S["reference"]); d = {"median": [np.where(there[q], x[q] - np.nanmedian(E[q], 1), np.nan) for q in (i, j)], "learned": [x[q] - R.expected(A[q], q)[0] for q in (i, j)]}
        # 1. nights
        n = (j + int(round(meta[t]["lon"] / 15)) - 12) // 24; q = pd.DataFrame({"night": n, "d": d["median"][1], "g": np.where(dark[j], x[j] - ground[j], np.nan), "month": DATA.month[j]}).dropna()
        q = q.groupby("night").agg(d=("d", "mean"), g=("g", "mean"), hours=("d", "size"), month=("month", "first")); nights.append(q[q.hours >= 5].assign(year=b))
        # 2. the index as a further term
        for k, (di, dj) in d.items():
            ok = np.isfinite(di) & np.isfinite(index[i]); X = np.column_stack([CLOCK.terms[i], index[i]])[ok]; w = np.linalg.solve(X.T @ X + S["reference"]["penalty"] * np.diag([0] + [1] * (X.shape[1] - 1)), X.T @ di[ok])
            e = dj - np.column_stack([CLOCK.terms[j], np.where(np.isfinite(index[j]), index[j], np.nanmean(index[i]))]) @ w
            for name, v in ((k, dj), (k + ", index", e)): sq[name].append(first.Days(v, v[:, None], np.isfinite(v), F).windows(14, None)[0])
    q = pd.concat(nights); k = q.groupby(["year", "month"]); d0, g0 = q.d - k.d.transform("mean"), q.g - k.g.transform("mean"); lo, hi = g0.quantile([1 / 3, 2 / 3])
    return row | {"nights": len(q), "clear_minus_cloudy": d0[g0 >= hi].mean() - d0[g0 <= lo].mean()} | {f"u {k}": np.sqrt(np.nanmean(np.concatenate(v) ** 2)) for k, v in sq.items()}


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="+"); p.add_argument("--weather", required=True); p.add_argument("--out", default=NEW); a = p.parse_args()
    WEATHER, S, F = a.weather, t2.read_json("second_settings.json"), t2.read_json("settings.json"); DATA = first.Data(files(a.zips), F, 2024); CLOCK = t2.Clock(DATA.hours)
    with zipfile.ZipFile(WEATHER) as z: have = {n.split("-", 2)[2][:-4] for n in z.namelist() if "CRNH0203" in n}
    JOBS = [(loc, t, v["neighbours"]) for loc, v in DATA.locations.items() for t in v["targets"] if t in have]
    q = pd.DataFrame([r for r in parallel(one, JOBS) if r])
    out = Path(a.out); out.mkdir(exist_ok=True); q.to_csv(out / "clear_nights.csv", index=False); high = q.height >= HIGH
    print("stations", len(q), "locations", q.location.nunique(), "nights", int(q.nights.sum()))
    for name, v in (("at least 100 m above the neighbors", q[high]), ("others", q[~high])):
        print(f"{name} ({len(v)}): clear minus cloudy %.1f (%.1f to %.1f) C" % tuple(t2.interval(v.clear_minus_cloudy, S)), "|", {k: round(float(v[k].mean()), 2) for k in v if k.startswith("u ")})
