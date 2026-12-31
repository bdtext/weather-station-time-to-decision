"""Exploratory: the number of samples that a handbook asks for two weather instruments side by side, applied to a comparison with neighbors.

The handbook of the US Environmental Protection Agency (EPA/600/4-90/003, 1989, Section 4.1.5, Eq. 9) asks for n = (3 s / r)^2 independent samples.
s is the standard deviation of the differences and r one step of the resolution. The mean difference is then within r with a confidence of 99.7%.
Here the tolerance of 1 C takes the place of r, and s comes from the past year, once for hourly values and once for daily means.
Counted is how often the mean over n hours or n days of a healthy station is within the tolerance in the judged year.

  W  stations of the second test, learned reference
       python handbook_rule.py KEEP_CLOSED_*.zip
  X  Oklahoma, median of the neighbors, the 72 groups that served to develop the first method. The rules of the first test announce this result (settings.md)
       python handbook_rule.py --oklahoma noaa_data_for_chat.zip
"""
from common import NEW, ROOT, files, t2                  # first, because it sets one thread per process
import argparse, ast, warnings
from pathlib import Path
import numpy as np
import pandas as pd

first, KEY, S, F = t2.first, t2.KEY, t2.read_json("second_settings.json"), t2.read_json("settings.json")
T, PROMISE = 1.0, 99.7


def days(e):
    """Daily means of days with at least 20 hours."""
    v = e[:len(e) // 24 * 24].reshape(-1, 24); n = np.isfinite(v).sum(1)
    return np.where(n >= 20, np.nansum(v, 1) / np.maximum(n, 1), np.nan)


def rule(past, now):
    """Samples asked for by the past year, and share of the means over this length within the tolerance in the judged year (windows in a row, at least 80% of the hours)."""
    out = {}
    for name, hours, s in (("hours", 1, np.nanstd(past, ddof=1)), ("days", 24, np.nanstd(days(past), ddof=1))):
        n = max(1, int(np.ceil((3 * s / T) ** 2))); m = len(now) // (n * hours)
        v = now[:m * n * hours].reshape(m, n * hours); v = v[np.isfinite(v).mean(1) >= .8]
        out |= {f"s of the {name}": s, f"{name} asked for": n, f"share within T, {name}": np.mean(np.abs(np.nanmean(v, 1)) <= T) if len(v) else np.nan}
    return out


def show(letter, q, group):
    """Median of the lengths and mean of the shares, first within every location or group, then over all of them."""
    g = q.drop(columns=[c for c in q if c in KEY and c != group]).groupby(group).mean(numeric_only=True)
    print(f"{letter}  {len(q)} cases, {len(g)} locations or groups; the rule promises {PROMISE}% within {T:g} C")
    for name in ("hours", "days"):
        v = g[f"share within T, {name}"]; low, high = t2.interval(v, S)[1:]
        print(f"  {letter} {name}: asked for at the median {g[f'{name} asked for'].median():.1f} (from {q[f'{name} asked for'].min()} to {q[f'{name} asked for'].max()}); healthy means within the tolerance {100 * v.mean():.1f}% ({100 * low:.1f} to {100 * high:.1f})")


def second(zips, out):
    names = files(zips); data, rows = first.Data(names, F, 2021), []; clock = t2.Clock(data.hours)
    for u in t2.units(data, S, t2.kinds(names)):
        ids, _ = t2.neighbours(data, u, S, F)
        if len(ids) < S["neighbours"]["minimum_trusted"]:
            continue
        y, A = data.T[u["station"]], np.column_stack([data.T[j] for j in ids]); y1, y2, y3 = (np.flatnonzero(data.year == k) for k in u["years"])
        differences = lambda a, b: y[b] - t2.Reference(y[a], A[a], clock, a, S["reference"]).expected(A[b], b)[0]
        rows.append({k: u[k] for k in KEY} | rule(differences(y1, y2), differences(y2, y3)))
    q = pd.DataFrame(rows); q.to_csv(out / "handbook_rule.csv", index=False); show("W", q, "location")


def oklahoma(zips, out):
    tree = ast.parse((ROOT / "check_oklahoma.py").read_text(encoding="utf-8"))              # the published function that draws the 72 groups, used unchanged
    space = {"np": np, "A": first, "S": F, "data": first.Data(files(zips), F, 2023), "FOLDS": ((2023, 2024, 2025), (2024, 2025, 2026))}
    exec(compile(ast.Module([n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "groups"], []), "check_oklahoma.py", "exec"), space)
    data, rows = space["data"], []
    for u in space["groups"]():
        if u["case"] is None:
            continue
        ids = first.trusted(data, u["target"], u["neighbours"], *u["years"][:2], F); r = first.Reference(data, u["target"], ids, u["years"], F)
        rows.append({"group": u["case"], "station": u["target"], "year": u["years"][2]} | rule(r.d2, r.d3))
    q = pd.DataFrame(rows); q.to_csv(out / "handbook_rule_oklahoma.csv", index=False); show("X", q, "group")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(); p.add_argument("zips", nargs="*"); p.add_argument("--oklahoma", nargs="+"); p.add_argument("--out", default=NEW)
    a = p.parse_args(); folder = Path(a.out); folder.mkdir(parents=True, exist_ok=True)
    if a.zips:
        second(a.zips, folder)
    if a.oklahoma:
        oklahoma(a.oklahoma, folder)
