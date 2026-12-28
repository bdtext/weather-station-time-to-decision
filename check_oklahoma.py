"""Checks run_test.py on Oklahoma only.

  python check_oklahoma.py noaa_data_for_chat.zip

1. The 72 groups of five neighbours used to develop the method: every rate is compared with the old scripts
   (oklahoma_reference.csv), and the seven marks with the values in the settings file.
2. Tests with a known answer: added bias, moved neighbour, missing hours, closed test data.
"""
import json, sys, tempfile, zipfile, copy
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_test as A

HERE = Path(__file__).resolve().parent
S = json.loads((HERE / "settings.json").read_text(encoding="utf-8"))
ZIP = sys.argv[1]
if A.targets_in([ZIP]) - set(S["locations"]["development_targets"]):
    sys.exit("This check is for the Oklahoma file only.")
data = A.Data([ZIP], S, first_year=2023)
FOLDS = ((2023, 2024, 2025), (2024, 2025, 2026))


def groups():
    """The same random groups as in development (same seeds, same order)."""
    rng, pick, out = np.random.default_rng(20261228), np.random.default_rng(7), []
    for years in FOLDS:
        for loc in ("Goodwell", "Stillwater"):
            for t in sorted(data.locations[loc]["targets"]):
                pool = [s for s in sorted(data.locations[loc]["neighbours"]) if data.km(t, s) <= 150 and min(data.cover(s, y) for y in years) >= .8]
                seen = set()
                for _ in range(48):
                    g = tuple(sorted(rng.choice(pool, min(5, len(pool)), replace=False)))
                    if g in seen: continue
                    seen.add(g)
                    out.append((t, years, [str(s) for s in g], A.trusted(data, t, list(g), years[0], years[1], S)))
                    if len(seen) == 12: break
    U, n = [], 0
    for t, years, g, keep in out:
        u = {"target": t, "years": years, "neighbours": g, "partner": None}
        if len(keep) >= 3:
            order, sign = pick.permutation(len(keep)), pick.choice([-1, 1])
            U.append({**u, "location": f"case {n:02d}", "case": n, "fault_used": (keep[order[0]], sign * 1.5)}); n += 1
        else:
            U.append({**u, "location": f"unsupported {len(U):02d}", "case": None})
    return U


def say(ok, text):
    print(("ok    " if ok else "WRONG ") + text)
    BAD.append(text) if not ok else None


BAD = []
U = groups()
good = [u for u in U if u["case"] is not None]
print(f"{len(U)} groups, {len(good)} with at least 3 trusted neighbours\n")
print("1. Against the old scripts")
ref = pd.read_csv(HERE / "oklahoma_reference.csv")
T = {}
for sc in ("healthy", "one_faulty"):
    T[sc] = A.run(data, [{**u, **({"fault": u["fault_used"]} if sc != "healthy" else {})} for u in good], S)
    R = pd.DataFrame(T[sc]["rates"])
    R = R[(R.rule == "final") & (R.reference == "median") & R["T"].isin([1., .5])]
    R["case"] = R.location.str[5:].astype(int)
    w = R.pivot_table(index=["case", "N", "T"], columns="m", values=["accept", "reject"])
    p = R[R.m == 0].set_index(["case", "N", "T"]).sort_index()
    share = p.judged / p.windows
    new = pd.DataFrame({"wrong_reject": w["reject"][.999], "wrong_accept": w["accept"][1.001], "accept": w["accept"][0] * share, "reject2T": w["reject"][2] * share,
                        "pred": p.predicted, "obs": w["accept"][0], "judged": share}).sort_index()
    old = ref[ref.sc == sc].set_index(["case", "N", "T"])[new.columns].sort_index()
    gap = (new - old).abs().max()
    say(len(new) == len(old) and gap.max() < 1e-8, f"{sc}: {len(new)} settings x {len(new.columns)} rates, largest difference {gap.max():.1e}")
M, extra, P = A.summarise(T["healthy"], S)
Mf, _, _ = A.summarise(T["one_faulty"], S)
m, f = {x["id"]: x for x in M}, {x["id"]: x for x in Mf}
curve = pd.read_csv(HERE / "oklahoma_reference.csv"); curve = curve[(curve.sc == "healthy") & (curve["T"] == 1)]
curve = curve.assign(sy=curve.t + curve.y.astype(str)).groupby(["N", "sy"]).obs.mean().groupby("N").mean()
say(all(abs(curve[int(k)] - v) < 6e-5 for k, v in S["simple_guess_curve_T1"].items()), "simple-guess curve equals the settings file")
# development compared each station-year with the curve of the other seven; the test uses the curve of all eight
a = pd.DataFrame(T["healthy"]["rates"]); a = a[(a.rule == "final") & (a.reference == "median") & (a["T"] == 1) & (a.m == 0)].copy()
sy = {u["location"]: u["target"] + str(u["years"][2]) for u in good}; a["sy"] = a.location.map(sy)
by = a.groupby(["N", "sy"]).accept.mean().unstack()
others = np.mean([abs(by.loc[r.N].drop(r.sy).mean() - r.accept) for r in a.itertuples()])
print("\nmark  settings file            new code")
line = lambda i, want, got: print(f"{i:<5} {want:24s} {got}")
pc = lambda v: f"{100 * v:.1f}%"
line("1", "3.6% and 3.6%", f"{pc(m[1]['just_inside']['value'])} and {pc(m[1]['just_outside']['value'])};  one neighbour wrong: {pc(f[1]['just_inside']['value'])} (4.6%)")
line("2", "11.4 points", f"{100 * m[2]['error']['value']:.1f}")
line("3", "11.4 against 22.2", f"{100 * m[3]['error']['value']:.1f} against {100 * others:.1f} (curve of the other seven); {100 * m[3]['simple_guess']['value']:.1f} with the curve of all eight")
line("4", "99%", pc(m[4]["not_reached"]["value"]))
line("5", "3.6% against 50%", f"{pc(m[5]['just_inside']['ours'])} against {pc(m[5]['just_inside']['simple'])}")
x6, m6 = extra["mark_6_whole_windows_only"], m[6]
# development gave every station-year the same weight
W = P["windows"].assign(location=lambda z: z.location.map(sy)); W["station"] = W.location
dev = A.same_false_rate(W, S, "score", "mdsva_median", exact=False); dex = A.same_false_rate(W, S, "score", "mdsva_median")
for lab, q in (("6, as in development", dev), ("6, same, exact 5%", dex), ("6, equal weight per group", x6), ("6, final definition", m6)):
    line(lab[:1], "94/25% and 99/47%", f"{pc(q['1.5 C']['ours'])}/{pc(q['1.5 C']['baseline'])} and {pc(q['2 C']['ours'])}/{pc(q['2 C']['baseline'])}  false rejections {pc(q['false_rejections'])}/{pc(q['false_rejections_baseline'])}  [{lab[3:]}]")
line("7", "57% and 75%", f"{pc(m[7]['healthy_accepted']['value'])} and {pc(m[7]['bias_2C_rejected']['value'])}")
v = [m[1]["just_inside"]["value"], m[1]["just_outside"]["value"], f[1]["just_inside"]["value"], m[2]["error"]["value"], others, m[4]["not_reached"]["value"], m[7]["healthy_accepted"]["value"],
     m[7]["bias_2C_rejected"]["value"], dev["1.5 C"]["ours"], dev["1.5 C"]["baseline"], dev["2 C"]["ours"], dev["2 C"]["baseline"]]
want = [3.6, 3.6, 4.6, 11.4, 22.2, 99, 57, 75, 94, 25, 99, 47]; dig = [1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0]
for i, (x, y, d) in enumerate(zip(v, want, dig)): say(round(100 * x, d) == y, f"value {i + 1:2d}: {100 * x:.2f} rounds to {y}")
say(extra["failing_locations"]["failing"] == 16, f"failing groups: {extra['failing_locations']['failing']} of {extra['failing_locations']['of']} (16 of 72)")

print("\n2. Known answers")
u = next(x for x in good if x["years"] == FOLDS[1]); t, K = u["target"], u["neighbours"]
base = A.Reference(data, t, A.trusted(data, t, K, 2024, 2025, S), FOLDS[1], S); j0 = base.judge(14)
keep = data.T[t].copy(); data.T[t] = keep + np.where(data.year == 2026, 2.0, 0)
j = A.Reference(data, t, A.trusted(data, t, K, 2024, 2025, S), FOLDS[1], S).judge(14); data.T[t] = keep
say(np.nanmax(abs(j["x"] - j0["x"] - 2)) < 1e-9 and np.array_equal(j["used"], j0["used"]), "2 C added to the target's 2026 readings moves every D by exactly 2 C and changes nothing else")
n0 = data.T[K[0]].copy(); data.T[K[0]] = n0 + 7
j = A.Reference(data, t, A.trusted(data, t, K, 2024, 2025, S), FOLDS[1], S).judge(14)
say(np.nanmax(abs(j["x"] - j0["x"])) < 1e-9, "a neighbour that always reads 7 C higher changes nothing")
data.T[K[0]] = n0 + np.where(data.year >= 2025, 1.0, 0)
say(K[0] not in A.trusted(data, t, K, 2024, 2025, S), "a neighbour that moved by 1 C between 2024 and 2025 is dropped"); data.T[K[0]] = n0
d = np.zeros(24 * 6); there = np.ones(24 * 6, bool)
there[[1, 5, 9, 13]] = False; there[24 + np.array([1, 5, 9, 13, 17])] = False; there[48:51] = False; there[72:76] = False; there[96 + 22:120] = False; there[120:122] = False
g = A.Days(np.where(there, d, np.nan), np.zeros((144, 1)), there, S).good
say(g.tolist() == [True, False, True, False, True, True], "complete day: 4 scattered hours missing is allowed, 5 is not; 3 in a row is allowed, 4 is not")
none = {**u, "location": "x", "neighbours": K[:2], "case": None}
Tn = A.run(data, [{**x, "location": x["location"]} for x in good[-3:]] + [none], S); Mn, en, _ = A.summarise(Tn, S); q = {x["id"]: x for x in Mn}
say(q[1]["just_inside"]["locations"] == 3 and q[7]["healthy_accepted"]["locations"] == 4 and q[4]["not_reached"]["locations"] == 4 and en["locations"]["without_a_result_for_any_station"] == 1,
    "a location with 2 neighbours: left out of mark 1, waiting in mark 7, not reached in mark 4, and counted")
with tempfile.TemporaryDirectory() as tmp:
    fake = Path(tmp) / "fake.zip"
    with zipfile.ZipFile(fake, "w") as z: z.writestr("uscrn/CRNH0203-2024-XX_Closed_1_N.txt", "x"); z.writestr("stations_chosen.csv", "area\nx\n")
    say(bool(A.targets_in([fake]) - set(S["locations"]["development_targets"])) and len(A.frozen(S, [fake])) >= 3, "a file with any other station, which is not in the settings file, is refused")
print("\nAll checks passed." if not BAD else f"\n{len(BAD)} checks FAILED")
sys.exit(bool(BAD))
