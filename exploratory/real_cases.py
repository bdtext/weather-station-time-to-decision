"""Exploratory: two real changes at stations outside the tests, Perryton and Stillwater (Section 5.8, Fig. 7), judged with the code of the second test.
Data: the Oklahoma files.
  python real_cases.py noaa_data_for_chat.zip
"""
import argparse, sys, warnings
from pathlib import Path
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from common import NEW, files, t2

first, PERRYTON, STILLWATER = t2.first, "USW00003045", "USW00003965"


def judge(name, station, group, years, T, N=14):
    """All windows of the judged year (third of the three years; for Perryton the past years lie after it)."""
    ids = [s for s in group if min(DATA.cover(s, y) for y in years) >= .8 and DATA.km(station, s) <= 150]; ids = first.trusted(DATA, station, ids, years[0], years[1], F)
    c = t2.Comparison(DATA, CLOCK, station, ids, years, S, F); W, (_, u, _), g = c.judged(N), c.before(N), c.guard(N); a, r, ok = c.decide(W, N, T, g); start = DATA.hours[DATA.year == years[2]]
    q = pd.DataFrame([dict(case=name, year=years[2], T=T, N=N, start=str(start[w * N * 24])[:10], D=W[w, 0], u=u[0], guard=g[0], suspicious=int((np.abs(W[w, c.K + 1:]) > u[c.K + 1:]).sum()),
                           decision="accept" if a[w] else "reject" if r[w] else "wait" if ok[w] else "not judged") for w in range(len(W))])
    print(f"\n{name}, judged {years[2]}, past years {years[0]} and {years[1]}, {len(ids)} trusted neighbors, tolerance {T} C: u {u[0]:.3f}, guard band {g[0]:.3f} C; {q.decision.value_counts().to_dict()}"); print(q[["start", "D", "suspicious", "decision"]].round(2).to_string(index=False))
    return q


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs=1); p.add_argument("--out", default=NEW); a = p.parse_args()
    S, F = t2.read_json("second_settings.json"), t2.read_json("settings.json"); DATA = first.Data(files(a.zips), F, 2023); CLOCK = t2.Clock(DATA.hours); L = DATA.locations
    others = lambda place, station: [*L[place]["targets"], *[s for s in L[place]["neighbours"] if s != station]]
    R = [judge("Perryton", PERRYTON, others("Goodwell", PERRYTON), (2026, 2025, y), 1.) for y in (2023, 2024)] + [judge("Stillwater", STILLWATER, others("Stillwater", STILLWATER), (2023, 2024, 2025), T) for T in (1., .5)]
    out = Path(a.out); out.mkdir(exist_ok=True); pd.concat(R).to_csv(out / "real_cases.csv", index=False)
