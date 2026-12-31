"""One Veusz project and one PDF per plot, from the tables in the folder data. Writes into the folder my-plots.
  python make_plots.py [names, for example Figure_3]
Needs veusz (made with version 3.6.2) and numpy; run it with the Python that has veusz.
Veusz draws the first element on top, so the most important series is always added first."""
import csv, math, os, sys
from datetime import datetime
import numpy as np
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import veusz.embed as veusz
HERE = os.path.dirname(os.path.abspath(__file__)); ONLY = sys.argv[1:]
BLUE, RED, GREY, DARK, GOLD, PURPLE, GREEN, PALE = "#0072B2", "#C44E00", "#6B6B6B", "#222222", "#B07A00", "#5B4B8A", "#2B8C6B", "#9DB9CB"
FONT = "Arial"; EPOCH = datetime(2009, 1, 1)

def table(name):
    rows = list(csv.DictReader(open(f"{HERE}/data/{name}.csv", encoding="utf-8")))
    def col(k):
        v = [r[k] for r in rows]
        try: return np.array([float(a) if a else np.nan for a in v])
        except ValueError: return v
    return {k: col(k) for k in rows[0]}

class Plot:
    def __init__(self, name, w, h, left, right, top, bottom, x=None, y=None):
        self.name = name; self.e = e = veusz.Embedded(name, hidden=True)
        e.Root.width.val, e.Root.height.val = f"{w}in", f"{h}in"
        page = e.Root.Add("page", name="page1"); g = self.g = page.Add("graph", name="graph1", autoadd=False)
        for k, v in (("left", left), ("right", right), ("top", top), ("bottom", bottom)): getattr(g, k + "Margin").val = f"{v}in"
        g.Border.hide.val = True; g.Background.hide.val = True
        self.axis("x", **(x or {"hide": True})); self.axis("y", **(y or {"hide": True}))
    def axis(self, d, label="", lo=None, hi=None, ticks=None, log=False, fmt=None, grid=False, hide=False, dates=False):
        a = self.g.Add("axis", name=d)
        if d == "y": a.direction.val = "vertical"
        if dates: a.mode.val = "datetime"
        if lo is not None: a.min.val, a.max.val = lo, hi
        a.log.val, a.autoMirror.val, a.hide.val, a.label.val = log, False, hide, label
        a.Label.font.val = a.TickLabels.font.val = FONT; a.Label.size.val, a.TickLabels.size.val = "8pt", "7.5pt"
        a.Line.width.val = a.MajorTicks.width.val = "0.7pt"; a.MajorTicks.length.val = "3pt"; a.MinorTicks.hide.val = True; a.outerticks.val = True
        if ticks: a.MajorTicks.manualTicks.val = [float(t) for t in ticks]
        if fmt: a.TickLabels.format.val = fmt
        a.GridLines.hide.val = not grid; a.GridLines.color.val = "#E2E2E2"; a.GridLines.width.val = "0.5pt"; a.GridLines.style.val = "solid"
    def series(self, name, x, y, color, key="", marker="none", size=1.6, line=None, width=1.0):
        p = self.g.Add("xy", name=name); a, b = f"{name}_x", f"{name}_y"
        if len(x) and isinstance(x[0], datetime): self.e.SetDataDateTime(a, list(x))
        else: self.e.SetData(a, np.asarray(x, float))
        self.e.SetData(b, np.asarray(y, float)); p.xData.val, p.yData.val, p.key.val, p.marker.val, p.markerSize.val = a, b, key, marker, f"{size}pt"
        p.color.val = color; p.MarkerFill.color.val = color; p.MarkerLine.hide.val = True
        if line: p.PlotLine.color.val, p.PlotLine.style.val, p.PlotLine.width.val = color, line, f"{width}pt"
        else: p.PlotLine.hide.val = True
        return p
    def key(self, h, v, columns=1, size=7.5, length="0.55cm", order=None):
        k = self.g.Add("key", name="key1"); k.Border.hide.val = k.Background.hide.val = True
        k.horzPosn.val = k.vertPosn.val = "manual"; k.horzManual.val, k.vertManual.val = h, v; k.columns.val = columns; k.keyLength.val = length; k.marginSize.val = 0
        k.Text.font.val, k.Text.size.val = FONT, f"{size}pt"; return k
    def label(self, x, y, text, h="centre", v="centre", size=7.5, color=DARK, on="axes", paper=False):
        l = self.g.Add("label", autoadd=False); l.Background.hide.val = not paper; l.Background.color.val = "#FFFFFF"; l.positioning.val = on; l.xPos.val, l.yPos.val, l.label.val, l.alignHorz.val, l.alignVert.val = [x], [y], text, h, v
        l.margin.val = "0pt"; l.Text.font.val, l.Text.size.val, l.Text.color.val = FONT, f"{size}pt", color; return l
    def line(self, x1, y1, x2, y2, color=GREY, width=0.6, style="solid", on="axes"):
        l = self.g.Add("line", autoadd=False); l.mode.val = "point-to-point"; l.positioning.val = on; l.xPos.val, l.yPos.val, l.xPos2.val, l.yPos2.val = [x1], [y1], [x2], [y2]
        l.Line.color.val, l.Line.width.val, l.Line.style.val = color, f"{width}pt", style; return l
    def band(self, y1, y2, color):                # full width of the plot, y in axis units
        lo, hi = float(self.g.y.min.val), float(self.g.y.max.val); f = lambda v: (v - lo) / (hi - lo)
        p = self.g.Add("polygon", name="tolerance", autoadd=False); p.positioning.val = "relative"; p.xPos.val, p.yPos.val = [0, 1, 1, 0], [f(y1), f(y1), f(y2), f(y2)]
        p.Fill.color.val, p.Fill.hide.val, p.Line.hide.val = color, False, True
    def save(self):
        self.e.Save(f"{OUT}/{self.name}.vsz"); self.e.Export(f"{OUT}/{self.name}.pdf"); self.e.Export(f"{OUT}/{self.name}.png", dpi=220, backcolor="white"); self.e.Close(); print(self.name)
OUT = "my-plots"; os.makedirs(OUT, exist_ok=True)
want = lambda n: not ONLY or n in ONLY
DAYS = [1, 7, 14, 21, 30, 45]; PCT = [0, 25, 50, 75, 100]; W3, H3 = 2.36, 2.55; W2, H2 = 3.52, 2.75


# ---------------------------------------------------------------- Figure 2: map of the 87 locations
if want("Figure_2"):
    lo, hi, ylo, yhi = -0.383, 0.434, -0.232, 0.262; w = 5.2; h = w * (yhi - ylo) / (hi - lo)
    p = Plot("Figure_2", w, h + 0.50, 0, 0, 0, 0.50, dict(lo=lo, hi=hi, hide=True), dict(lo=ylo, hi=yhi, hide=True)); d = table("map"); g, k = np.array(d["group"]), np.array(d["kind"])
    for n, c, m, z, t in (("most", BLUE, "circle", 2.5, "80% or more"), ("half", GREEN, "square", 2.3, "50 to 80%"), ("less", "#8A8A8A", "diamond", 2.8, "Below 50%"), ("never", RED, "cross", 2.7, "None")):
        i = g == n; p.series(n, d["x"][i], d["y"][i], c, f"{t} ({i.sum()})", m, z)
    i = k == "new"; r = p.series("new_location", d["x"][i], d["y"][i], DARK, f"New location ({i.sum()})", "circle", 4.4); r.MarkerFill.hide.val = True; r.MarkerLine.hide.val = False; r.MarkerLine.color.val = DARK; r.MarkerLine.width.val = "0.7pt"
    s = table("states"); p.series("states", s["x"], s["y"], "#B4B4B4", line="solid", width=0.45); p.key(0.10, -0.15, 3, size=8, length="0.30cm"); p.save()
# ---------------------------------------------------------------- Figure 4: chance by days
for f, t, lab in (("Figure_4a", "days_accept", "Healthy station accepted (%)"), ("Figure_4b", "days_reject", "Error of 2 °C rejected (%)")):
    if want(f):
        p = Plot(f, W2, H2, 0.47, 0.06, 0.42, 0.42, dict(label="Comparison time (days)", lo=0.88, hi=51, ticks=[1, 2, 3, 5, 7, 14, 30, 45], log=True, fmt="%Vg"), dict(label=lab, lo=-3, hi=103, ticks=PCT, grid=True)); a = table(t)
        for k, c, m, z, l, wd, n in (("new", BLUE, "circle", 2.0, "solid", 1.7, "Learned reference"), ("median", "#7A7A7A", "square", 1.8, "dashed", 1.2, "Median, same guard band")):
            q = p.series(k, a["days"] * (1.0 if k == "new" else 1.045), a[k], c, n, m, z, l, wd); p.e.SetData(k + "_y", a[k], poserr=a[k + "_high"] - a[k], negerr=a[k + "_low"] - a[k]); q.ErrorBarLine.color.val = c; q.ErrorBarLine.width.val = "0.7pt"; q.errorStyle.val = "bar"
        p.key(0.0, 1.03); p.save()
# ---------------------------------------------------------------- Figure 3: answers by size of the error
if want("Figure_3"):
    p = Plot("Figure_3", 4.2, 2.85, 0.47, 0.08, 0.30, 0.42, dict(label="Error of the station (°C)", lo=-0.05, hi=3.05, ticks=[0, .5, 1, 1.5, 2, 2.5, 3], fmt="%Vg"), dict(label="Share of 14-day windows (%)", lo=-3, hi=103, ticks=PCT, grid=True)); a = table("errors")
    for k, c, m, l, wd, n in (("accept", BLUE, "circle", "solid", 1.7, "Accept"), ("wait", "#7A7A7A", "diamond", "dashed", 1.2, "Wait"), ("reject", RED, "square", "solid", 1.7, "Reject")): p.series(k, a["error"], a[k], c, n, m, 2.0, l, wd)
    p.line((1 + 0.05) / 3.1, 0, (1 + 0.05) / 3.1, 1, DARK, 0.7, "dotted", "relative"); p.label(0.352, 0.557, "tolerance limit", "left", on="relative", size=7.5); p.key(0.0, 1.03, 3); p.save()
# ---------------------------------------------------------------- Figure 5: predicted and observed; chance from the uncertainty
if want("Figure_5a"):
    p = Plot("Figure_5a", W2, 3.05, 0.47, 0.07, 0.44, 0.42, dict(label="Predicted chance of acceptance (%)", lo=-4, hi=104, ticks=PCT), dict(label="Observed share accepted (%)", lo=-4, hi=104, ticks=PCT)); a, b = table("told_groups"), table("told_single")
    p.series("groups", a["told"], a["seen"], BLUE, "Mean of ten groups (7, 14, and 30 days)", "circle", 2.7, "solid", 1.3); p.series("single", b["told"], b["seen"], "#A9A9A9", "One location and year, 14 days (133)", "circle", 1.4); p.series("equal", [0, 100], [0, 100], DARK, line="dashed", width=0.7); p.key(0.0, 1.03); p.save()
if want("Figure_5b"):
    p = Plot("Figure_5b", W2, 3.05, 0.47, 0.07, 0.44, 0.42, dict(label="Uncertainty \\italic{u}(14 days) (°C)", lo=0.095, hi=1.7, ticks=[.1, .2, .3, .5, 1, 1.5], log=True, fmt="%Vg"), dict(label="Predicted chance of acceptance (%)", lo=-4, hi=104, ticks=PCT, grid=True)); a, b = table("told_u"), table("told_line")
    p.series("told", a["u"], a["told"], BLUE, "Prediction, one location and year (133)", "circle", 1.6); p.series("formula", b["u"], b["chance"], DARK, "Simple formula, without the neighbor check", line="dashed", width=1.0); p.key(0.0, 1.03); p.save()
# ---------------------------------------------------------------- Figure 6: two ordinary airport stations; Figure 7: two real changes outside the tests
sec = lambda y, m, d=1: (datetime(y, m, d) - EPOCH).total_seconds()
QUARTERS = lambda y, n=5: [(y + i // 4, 1 + 3 * (i % 4)) for i in range(n)]
for f, t, lo, hi, yl, yh, yt, xt, L in (
        ("Figure_6a", "cape_canaveral", datetime(2022, 12, 22), datetime(2024, 1, 12), -1.65, 2.75, [-1, 0, 1, 2], QUARTERS(2023), 1.),
        ("Figure_6b", "charlottesville", datetime(2023, 12, 22), datetime(2025, 1, 12), -2.35, 1.55, [-2, -1, 0, 1], QUARTERS(2024), 1.),
        ("Figure_7a", "perryton", datetime(2022, 12, 22), datetime(2024, 5, 5), -5.9, 1.9, range(-5, 2), QUARTERS(2023, 6), 1.),
        ("Figure_7b", "stillwater_05", datetime(2024, 12, 22), datetime(2026, 1, 12), -1.35, 0.95, [-1, -.5, 0, .5], QUARTERS(2025), .5)):
    if want(f):
        p = Plot(f, W2, H2, 0.46, 0.10, 0.22, 0.42, dict(lo=(lo - EPOCH).total_seconds(), hi=(hi - EPOCH).total_seconds(), dates=True, ticks=[sec(*q) for q in xt], fmt="%VDb\\\\%VDY"), dict(label="Mean difference \\italic{D} (°C)", lo=yl, hi=yh, ticks=yt, fmt="%Vg")); d = table(t)
        when = [datetime.fromisoformat(s) for s in d["middle"]]; what = np.array(d["decision"]); X = lambda t: (t - lo) / (hi - lo); Y = lambda v: (v - yl) / (yh - yl)
        change = {"Figure_6a": (datetime(2023, 6, 9), datetime(2023, 7, 12), 2.2, "too warm from\\\\9 to 28 June 2023"), "Figure_6b": (datetime(2024, 6, 22), datetime(2024, 6, 14), -1.55, "change in\\\\June 2024"), "Figure_7b": (datetime(2025, 3, 31), datetime(2025, 4, 8), 0.72, "change of about −0.9 °C")}
        if f in change: t0, tx, y, text = change[f]
        if f in ("Figure_6b", "Figure_7b"): p.line(X(t0), 0, X(t0), 1, DARK, 0.8, "dashed", "relative")
        if f in change: p.label(X(tx), Y(y), text, "right" if f == "Figure_6b" else "left", on="relative")
        for k, c, m, z, n in (("accept", BLUE, "circle", 2.1, "Accept"), ("wait", "#808080", "diamond", 2.4, "Wait"), ("reject", RED, "cross", 2.5, "Reject")): i = np.flatnonzero(what == k); p.series(k, [when[j] for j in i], np.clip(d["D"][i], -5.4, None), c, n, m, z)
        if f == "Figure_7a":
            p.line(X(datetime(2023, 3, 19)), Y(-2.85), X(datetime(2023, 4, 20)), Y(-0.12), on="relative"); p.label(X(datetime(2023, 6, 12)), Y(0.52), "first rejection:\\\\window from 12 Mar. 2023", on="relative")
            p.line(X(datetime(2024, 4, 8)), Y(-5.15), X(datetime(2024, 4, 8)), Y(-2.45), on="relative"); p.label(X(datetime(2024, 1, 14)), Y(-1.95), "complete failure 3 April 2024\\\\(off the scale: −12 and −22 °C)", on="relative")
        p.label(0.985, Y({"Figure_6a": -0.80, "Figure_6b": 0.78, "Figure_7a": 0.72, "Figure_7b": -0.40}[f]), "tolerance ±1 °C" if L == 1 else "tolerance ±0.5 °C", "right", color="#3F6277", on="relative"); p.series("zero", [lo, hi], [0, 0], "#BBBBBB", line="solid", width=0.6); p.band(-L, L, "#E8F0F5"); p.key(0.0, 1.02, 3, length="0.28cm"); p.save()
# ---------------------------------------------------------------- Figure 8: uncertainty against time
if want("Figure_8"):
    p = Plot("Figure_8", 4.2, 3.0, 0.50, 0.08, 0.46, 0.44, dict(label="Comparison time \\italic{N} (days)", lo=0.88, hi=51, ticks=[1, 2, 3, 5, 7, 14, 30, 45], log=True, fmt="%Vg"), dict(label="Uncertainty \\italic{u}(\\italic{N}) (°C)", lo=0.08, hi=1.6, ticks=[.1, .2, .3, .5, 1, 1.5], log=True, fmt="%Vg", grid=True)); a = table("time")
    for k, c, m, l, wd, n in (("high", RED, "square", "solid", 1.7, "At least 100 m above the neighbors (23)"), ("other", BLUE, "circle", "solid", 1.7, "Other locations (64)")):
        q = p.series(k, a["days"] * (1.045 if k == "high" else 1.0), a[k], c, n, m, 2.0, l, wd); p.e.SetData(k + "_y", a[k], poserr=a[k + "_high"] - a[k], negerr=a[k + "_low"] - a[k]); q.ErrorBarLine.color.val = c; q.ErrorBarLine.width.val = "0.7pt"; q.errorStyle.val = "bar"
    p.series("independent", [1, 45], [a["other"][0], a["other"][0] / 45 ** .5], "#7A7A7A", "If the days were independent", line="dotted", width=1.2); p.key(0.0, 1.03); p.save()
# ---------------------------------------------------------------- Figure 9: clear nights, and the uncertainty by month
if want("Figure_9a"):
    p = Plot("Figure_9a", W2, 3.05, 0.44, 0.08, 0.44, 0.42, dict(label="Height of the station above its neighbors (m)", lo=-125, hi=745, ticks=[0, 200, 400, 600]), dict(label="Clear minus cloudy nights (°C)", lo=-2.3, hi=6.4, ticks=range(-2, 7), grid=True)); a = table("nights"); h, v, n = a["height"], a["clear_minus_cloudy"], a["station"]; far = h > 700; hx = np.where(far, 700, h); up = h >= 100
    p.series("high", hx[up], v[up], RED, f"At least 100 m above the neighbors ({up.sum()})", "square", 2.0); p.series("other", hx[~up], v[~up], BLUE, f"Other stations ({(~up).sum()})", "circle", 1.8)
    p.series("mean_high", [100, 745], [v[up].mean()] * 2, RED, line="dashed", width=1.0); p.series("mean_other", [-125, 100], [v[~up].mean()] * 2, BLUE, line="dashed", width=1.0); p.series("zero", [-125, 745], [0, 0], "#9A9A9A", line="solid", width=0.6)
    j = int(np.flatnonzero(far)[0]); p.label(700, v[j] + 0.42, "1390 m →", size=7); p.key(0.0, 1.03, length="0.3cm"); p.save()
if want("Figure_9b"):
    p = Plot("Figure_9b", W2, 3.05, 0.44, 0.08, 0.72, 0.42, dict(label="Month", lo=(datetime(2022, 12, 28) - EPOCH).total_seconds(), hi=(datetime(2024, 1, 3) - EPOCH).total_seconds(), dates=True, ticks=[sec(2023, m, 15) for m in range(1, 13, 2)], fmt="%VDb"), dict(label="Uncertainty \\italic{u}(14 days) (°C)", lo=0, hi=1.5, ticks=[0, .5, 1, 1.5], fmt="%Vg", grid=True)); a = table("month")
    for k, c, m, l, wd, n in (("learned_high", RED, "square", "solid", 1.7, "At least 100 m higher (23), learned reference"), ("median_high", RED, "none", "dashed", 1.1, "At least 100 m higher (23), median"), ("learned_other", BLUE, "circle", "solid", 1.7, "Other locations (64), learned reference"), ("median_other", BLUE, "none", "dashed", 1.1, "Other locations (64), median")):
        q = p.series(k, [datetime(2023, int(j), 15) for j in a["month"]], a[k], c, n, m, 1.8, l, wd)
        if k.startswith("learned"): p.e.SetData(k + "_y", a[k], poserr=a[k + "_high"] - a[k], negerr=a[k + "_low"] - a[k]); q.ErrorBarLine.color.val = c; q.ErrorBarLine.width.val = "0.6pt"; q.errorStyle.val = "bar"
    p.key(0.0, 1.03, length="0.6cm"); p.save()
