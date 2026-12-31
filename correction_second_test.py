"""Correction of the second test: the same calculation with the gaps of the judged station counted as missing hours.

The rules (second-test-rules.md) say: "As in the first test: ... a window needs 80% of its hours and 80% complete days".
In the first test, an hour was missing if the tested station had no reading or if too few neighbours reported.
second_test.py counts an hour as missing only if too few neighbours report. This script also counts the gaps of the
station that is judged, for the tested station and for every neighbour that is checked, and repeats the second test.
The frozen code (second_test.py, run_test.py), the settings and the official result are not changed.

  python correction_second_test.py KEEP_CLOSED_*.zip --out RESULTS
  python correction_second_test.py KEEP_CLOSED_*.zip --out RESULTS --only-tested-station
        The second command counts the gaps of the tested station only, not those of the neighbours that are checked.

KEEP_CLOSED_*.zip: the data files of the second test. They are compared with the published checksums first.
Keep second_test.py, run_test.py, their settings and the folder results-second-test in the same folder.
"""
import argparse
import glob
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

import second_test as t2

HERE = Path(__file__).resolve().parent
Published = t2.Comparison


class AllGapsCounted(Published):
    """The published comparison. Only the count of the missing hours is different."""
    only_tested = False

    def __init__(self, *a):
        super().__init__(*a)
        # d is empty where the judged station has a gap; columns 0 to K judge the tested station, the others its neighbours
        count = lambda columns: [(d, there if self.only_tested and i > self.K else there & np.isfinite(d)) for i, (d, there) in enumerate(columns)]
        self.past, self.now = count(self.past), count(self.now)


def official(name):
    with zipfile.ZipFile(HERE / "results-second-test" / "tables.zip") as z:
        return pd.read_csv(z.open(f"{name}.csv"))


def judged(shares, windows):
    """Number of the 14-day windows of every judged year that can be judged."""
    n = windows[(windows.N == 14) & (windows.part == "judged")].groupby(t2.KEY).size()
    a = shares[(shares.method == "new") & (shares.N == 14) & (shares["T"] == 1) & (shares.bias == 0)].set_index(t2.KEY).judged
    return (a * n).round().astype(int)


def windows_left_out(data, new):
    """14-day windows of the judged years that have a mean difference officially, but not with the gaps counted."""
    pick = lambda w: w[(w.N == 14) & (w.part == "judged")][[*t2.KEY, "window", "D"]]
    q, rows = pick(official("windows")).merge(pick(new), on=[*t2.KEY, "window"], suffixes=("", "_corrected")), []
    for r in q[q.D.notna() & q.D_corrected.isna()].itertuples():
        there = np.isfinite(data.T[r.station][data.year == r.year][r.window * 336:(r.window + 1) * 336])
        rows.append({"location": r.location, "station": r.station, "year": r.year, "window": r.window,
                     "first_day": (pd.Timestamp(r.year, 1, 1) + pd.Timedelta(days=14 * r.window)).date(), "hours_of_the_station_percent": round(100 * there.mean(), 1), "D_official": round(r.D, 3)})
    return pd.DataFrame(rows)


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("zips", nargs="+", type=Path)
p.add_argument("--out", type=Path, required=True)
p.add_argument("--only-tested-station", action="store_true")
a = p.parse_args()
if a.out.exists():
    raise SystemExit("Give a new folder with --out. Results are never overwritten.")
zips = [Path(q) for z in a.zips for q in (sorted(glob.glob(str(z))) or [str(z)])]      # Windows does not expand *.zip itself
S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json")
problems = t2.closed_files(zips)
if problems:
    raise SystemExit("The calculation was not started:\n  " + "\n  ".join(problems[:20]))
data = t2.first.Data(zips, F, S["years"]["first_year"])
AllGapsCounted.only_tested, t2.Comparison = a.only_tested_station, AllGapsCounted
T, C = t2.calculate(data, S, F, t2.kinds(zips))
which = "the tested station" if a.only_tested_station else "the judged station"
print(t2.save(a.out, T, S, C, f"Second test with all gaps of {which} counted (correction, not the official result)").split("\n## ")[0])
before, after, q = judged(official("shares"), official("windows")), judged(T["shares"], T["windows"]), windows_left_out(data, T["windows"])
q.to_csv(a.out / "windows-left-out.csv", index=False)
share = q.hours_of_the_station_percent
print(f"14-day windows that can be judged: {before.sum()} officially, {after.sum()} with the gaps counted. The {before.sum() - after.sum()} windows belong to {(before > after).sum()} station-years.")
print(f"{len(q)} of them have no mean difference any more. {(share < 80).sum()} of these hold less than 80% of the hours of the station and {(share < 50).sum()} less than 50%; the lowest share is {share.min():.0f}% ({q.station[share.idxmin()]}).")
