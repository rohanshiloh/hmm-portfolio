"""build.py - bench/*.csv + doc/*.html -> index.html. Standard library only.

    cd ~/Code/hmm-portfolio && python3 build.py

doc/body.html holds the text. {{name fmt}} is a number from bench/numbers.csv; <!--FIG x--> a chart drawn here;
<!--FN ...--> a footnote, numbered through the paper and set at the foot of its page. After q dump.q has
rewritten the CSVs, this redraws every chart and number from q's run."""
import csv, html, json, math, os, re
os.chdir(os.path.dirname(os.path.abspath(__file__)))
def rd(n):
    def v(x):
        try: return float(x)
        except ValueError: return x
    with open(f"bench/{n}.csv") as f: return [{k: v(x) for k, x in r.items()} for r in csv.DictReader(f)]
NUM = {r["name"]: r["val"] for r in rd("numbers")}
_gap = [r["name"] for r in rd("expected") if r["name"] not in NUM]
if _gap: print(f"warning: {len(_gap)} numbers missing from bench/numbers.csv (a lab failed in q?); using the mirror's for: {', '.join(_gap[:6])}{' ...' if len(_gap) > 6 else ''}")
NUM.update({r["name"]: r["val"] for r in rd("expected") if r["name"] not in NUM})
minus = lambda s: "0" + s[2:] if re.fullmatch(r"-0(\.0+)?", s) else s.replace("-", "−")
def fmt(v, f):
    if f == "d": return f"{v:.0f}"
    if f == "c0": return f"{v:,.0f}"
    if f == "x0": return f"{100 * (v - 1):.0f}"
    if f == "p1x": return f"{v:.1f}"
    if f == "e":
        if v == 0: return "the last digit"
        e = math.floor(math.log10(v)); return f"{v / 10 ** e:.0f} × 10<sup>{minus(str(e))}</sup>"
    if f[0] in "pP": return minus(f"{100 * v:.{f[1]}f}")
    return minus(f"{v:.{f[1]}f}")

# ---------- a small SVG kit: colours are the page's variables, so both themes work -----------
class Svg:
    def __init__(s, w, h, label): s.w, s.h, s.o, s.l = w, h, [], label
    def line(s, x1, y1, x2, y2, c="line", w=1, d="", o=1): s.o.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="var(--{c})" stroke-width="{w}"{f" stroke-dasharray={chr(34)}{d}{chr(34)}" if d else ""} opacity="{o}" stroke-linecap="round"/>')
    def text(s, x, y, t, a="start", k=""): s.o.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{a}"{f" class={chr(34)}{k}{chr(34)}" if k else ""}>{t}</text>')
    def path(s, p, c="s0", w=2, d="", o=1): s.o.append('<path d="M' + "L".join(f"{x:.1f} {y:.1f}" for x, y in p) + f'" fill="none" stroke="var(--{c})" stroke-width="{w}" stroke-linejoin="round"{f" stroke-dasharray={chr(34)}{d}{chr(34)}" if d else ""} opacity="{o}"/>')
    def area(s, p, c="s0", o=.15): s.o.append('<path d="M' + "L".join(f"{x:.1f} {y:.1f}" for x, y in p) + f'Z" fill="var(--{c})" opacity="{o}"/>')
    def rect(s, x, y, w, h, c="s0", o=1, r=0, t="", st=""): s.o.append(f'<rect class="hit" x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{r}" fill="var(--{c})" opacity="{o}"{f" stroke={chr(34)}var(--{st}){chr(34)}" if st else ""}>{f"<title>{t}</title>" if t else ""}</rect>')
    def dot(s, x, y, r=4.5, c="s0", t="", o=1, hollow=False):
        f = f'fill="var(--sheet)" stroke="var(--{c})" stroke-width="2"' if hollow else f'fill="var(--{c})" stroke="var(--sheet)" stroke-width="{2 if r > 3 else 0}"'
        s.o.append(f'<circle class="{"hit" if t else ""}" cx="{x:.1f}" cy="{y:.1f}" r="{r}" {f} opacity="{o}">{f"<title>{t}</title>" if t else ""}</circle>')
    def out(s): return f'<svg viewBox="0 0 {s.w} {s.h}" role="img" aria-label="{html.escape(s.l)}">' + "".join(s.o) + "</svg>"
def sc(a, b, c, d, log=False):
    if log: a, b = math.log(a), math.log(b)
    return lambda v: c + ((math.log(v) if log else v) - a) / (b - a) * (d - c)
def yax(g, y, ticks, x0, x1, f): [(g.line(x0, y(t), x1, y(t)), g.text(x0 - 8, y(t) + 4, f(t), "end")) for t in ticks]
def xax(g, x, ticks, y0, f): [g.text(x(t), y0 + 18, f(t), "middle") for t in ticks]
pct = lambda t: minus(f"{100 * t:.0f}%")
F = {}; cap = {}

def stress_bands(g, x, rows, key, y0, y1, day="day"):
    """shade the days a column marks as stress"""
    run = None
    for i, r in enumerate(rows + [None]):
        on = r is not None and r[key] >= .5
        if on and run is None: run = r[day]
        if not on and run is not None:
            end = rows[i - 1][day] + 1; g.rect(x(run), y0, max(x(end) - x(run), 1), y1 - y0, "sig", .13); run = None
def flow():
    g = Svg(960, 172, "Flow: returns are fitted by Baum-Welch; the filter turns each day into regime probabilities; the transition matrix carries them to tomorrow; the mixture's mean and covariance go to OSQP")
    def box(x, y, w, h, a, b, c="s0"): g.rect(x, y, w, h, "s1-bg" if c == "s1" else "s0-bg", 1, 4, "", c); g.text(x + w / 2, y + h / 2 - 3, a, "middle", "h"); g.text(x + w / 2, y + h / 2 + 15, b, "middle")
    def arr(x1, y1, x2, y2):
        g.line(x1, y1, x2, y2, "muted", 1.5); a = math.atan2(y2 - y1, x2 - x1)
        for s_ in (.45, -.45): g.line(x2, y2, x2 - 8 * math.cos(a + s_), y2 - 8 * math.sin(a + s_), "muted", 1.5)
    box(4, 10, 150, 62, "History", "ten years"); box(4, 98, 150, 62, "Today's bar", "from the TP")
    box(196, 10, 150, 62, "Baum–Welch", "π, A, μₖ, Σₖ"); box(196, 98, 150, 62, "Filter", "p(sₜ | r₁…rₜ)")
    box(388, 54, 130, 62, "Tomorrow", "pₜ A"); box(560, 54, 140, 62, "Mixture", "mean, covariance"); box(742, 54, 92, 62, "OSQP", "one QP", "s1"); box(866, 54, 90, 62, "Weights", "and cash", "s1")
    arr(156, 41, 192, 41); arr(156, 129, 192, 129); arr(271, 74, 271, 94); arr(348, 120, 384, 95); arr(520, 85, 556, 85); arr(702, 85, 738, 85); arr(836, 85, 862, 85)
    return g.out()
def a1():
    L = rd("a1_ll"); Fp = {r["param"]: r for r in rd("a1_fit")}; g = Svg(960, 320, "Left: the log-likelihood at each Baum-Welch step. Right: each name's annual volatility in each regime, true and fitted")
    x, y = sc(1, max(r["iter"] for r in L), 60, 400), sc(L[0]["ll"] - 50, L[-1]["ll"] + 50, 260, 40); g.text(60, 18, "Log-likelihood, step by step", k="h")
    lo, hi = L[0]["ll"], L[-1]["ll"]; tk = [lo + (hi - lo) * i / 4 for i in range(5)]; yax(g, y, tk, 60, 400, lambda v: f"{v:,.0f}")
    g.path([(x(r["iter"]), y(r["ll"])) for r in L], "s0", 2.2); [g.dot(x(r["iter"]), y(r["ll"]), 3.5, t=f"step {r['iter']:.0f}: {r['ll']:,.1f}") for r in L]
    xax(g, x, [1] + list(range(5, int(L[-1]["iter"]) + 1, 5)), 260, lambda v: f"{v:.0f}"); g.text(230, 302, "Baum–Welch step", "middle")
    X, Y = sc(0, 11, 480, 940), sc(.05, .45, 260, 40); g.text(480, 18, "Annual volatility by name", k="h"); yax(g, Y, [.1, .2, .3, .4], 480, 940, pct)
    for i, n in enumerate("ABCDEFGHIJ"):
        for tag, c in (("calm", "s0"), ("stress", "sig")):
            r = Fp[f"name{n}.{tag}"]; g.line(X(i + 1), Y(r["truth"]), X(i + 1), Y(r["fitted"]), c, 1.5, o=.6)
            g.dot(X(i + 1), Y(r["truth"]), 4.5, c, f"{n}, {tag}: true {pct(r['truth'])}", hollow=True); g.dot(X(i + 1), Y(r["fitted"]), 3.5, c, f"{n}, {tag}: fitted {100 * r['fitted']:.1f}%")
        g.text(X(i + 1), 278, n, "middle")
    g.dot(500, 302, c="s0"); g.text(511, 306, "calm"); g.dot(570, 302, c="sig"); g.text(581, 306, "stress"); g.dot(660, 302, c="muted", hollow=True); g.text(671, 306, "truth"); g.dot(730, 302, 3.5, "muted"); g.text(741, 306, "fitted")
    return g.out()
def a2():
    R = rd("a2_path"); d0, d1 = R[0]["day"], R[-1]["day"] + 1; g = Svg(960, 420, "Two hundred days around a switch into stress: the market, the true regime, and the filter's, the smoother's and Viterbi's reading of it")
    x = sc(d0, d1, 70, 930); ym = sc(min(r["mkt"] for r in R) - .01, max(r["mkt"] for r in R) + .01, 120, 30)
    stress_bands(g, x, R, "state", 30, 120); stress_bands(g, x, R, "state", 150, 350)
    g.text(70, 18, "The equal-weighted book, cumulative", k="h"); g.path([(x(r["day"] + .5), ym(r["mkt"])) for r in R], "fg", 1.6)
    yax(g, ym, [t for t in (-.2, -.15, -.1, -.05, 0, .05, .1) if ym(t) <= 120 and ym(t) >= 30], 70, 930, pct)
    y = sc(0, 1, 350, 150); yax(g, y, [0, .5, 1], 70, 930, lambda v: f"{v:.1f}"); g.text(70, 142, "P(stress)", k="h")
    st = lambda k: [p for i, r in enumerate(R) for p in ((x(r["day"]), y(r[k])), (x(r["day"] + 1), y(r[k])))]
    g.path(st("vit"), "faint", 5, o=.9); g.path([(x(r["day"] + .5), y(r["smooth"])) for r in R], "s1", 2, "5 3"); g.path([(x(r["day"] + .5), y(r["filt"])) for r in R], "s0", 2.2)
    xax(g, x, [d0 + 20 * i for i in range(11)], 350, lambda d: f"{d:.0f}"); g.text(500, 390, "day of the in-sample decade", "middle")
    g.rect(250, 403, 20, 10, "sig", .2); g.text(276, 412, "truly stress"); g.line(400, 408, 424, 408, "s0", 2.5); g.text(431, 412, "filter"); g.line(500, 408, 524, 408, "s1", 2, "5 3"); g.text(531, 412, "smoother"); g.line(620, 408, 644, 408, "faint", 5); g.text(651, 412, "Viterbi")
    return g.out()
def a3():
    R = rd("a3_weights"); g = Svg(960, 340, "Weights under the true model as the probability of stress tomorrow runs from 0 to 1: ten names stacked, cash on top")
    x, y = sc(0, 1, 70, 800), sc(0, 1, 290, 30); yax(g, y, [0, .25, .5, .75, 1], 70, 800, pct); xax(g, x, [0, .2, .4, .6, .8, 1], 290, pct); g.text(435, 332, "probability that tomorrow is stressed", "middle")
    cols = list("ABCDEFGHIJ") + ["CASH"]; base = [0.0] * len(R)
    for j, c in enumerate(cols):
        top = [b + r[c] for b, r in zip(base, R)]
        if max(r[c] for r in R) > 1e-4:
            pts = [(x(r["p"]), y(t)) for r, t in zip(R, top)] + [(x(r["p"]), y(b)) for r, b in zip(R[::-1], base[::-1])]
            g.area(pts, "sig" if c == "CASH" else "s0", .55 if c == "CASH" else .12 + .07 * (j % 4)); g.path([(x(r["p"]), y(t)) for r, t in zip(R, top)], "sheet", 1)
            i = max(range(len(R)), key=lambda q: R[q][c]); g.text(x(R[i]["p"]) + (8 if c != "CASH" else 0), y((top[i] + base[i]) / 2) + 4, c if c != "CASH" else "cash", "middle" if c == "CASH" else "start", "f")
        base = top
    g.text(808, y(.9), "all cash from"); g.text(808, y(.9) + 17, f"p = {NUM['a3.pAll']:.2f}" if "a3.pAll" in NUM else "")
    return g.out()
RL = dict(static="Static", filter="Filter", smoother="Smoother", oracle="Oracle")
R5 = dict(filter="filter, with memory", gmm="mixture, no memory", vol="volatility threshold")
def a5():
    R = rd("a5_path"); d0, d1 = R[0]["day"], R[-1]["day"] + 1; g = Svg(960, 330, "One hundred and sixty days of world 0's test decade around a switch into stress: the true regime and three real-time readings of it")
    x = sc(d0, d1, 70, 930); y = sc(0, 1, 270, 30); stress_bands(g, x, R, "state", 30, 270)
    yax(g, y, [0, .5, 1], 70, 930, lambda v: f"{v:.1f}"); g.text(70, 18, "P(stress), or the threshold's call", k="h"); g.line(70, y(.5), 930, y(.5), "muted", 1, "2 3")
    st = lambda k: [p for i, r in enumerate(R) for p in ((x(r["day"]), y(r[k])), (x(r["day"] + 1), y(r[k])))]
    g.path(st("vol"), "faint", 5, o=.9); g.path([(x(r["day"] + .5), y(r["gmm"])) for r in R], "s1", 1.2); g.path([(x(r["day"] + .5), y(r["filter"])) for r in R], "s0", 2.4)
    xax(g, x, [d0 + 20 * i for i in range(9)], 270, lambda d: f"{d:.0f}"); g.text(500, 306, "day of the test decade", "middle")
    g.rect(250, 316, 20, 10, "sig", .2); g.text(276, 325, "truly stress"); g.line(380, 321, 404, 321, "s0", 2.5); g.text(411, 325, R5["filter"]); g.line(570, 321, 594, 321, "s1", 1.4); g.text(601, 325, R5["gmm"]); g.line(770, 321, 794, 321, "faint", 5); g.text(801, 325, R5["vol"])
    return g.out()
def b1():
    R = rd("b1_worlds"); g = Svg(960, 330, "Sharpe ratio over ten years out of sample, by rule, one dot per world, with the mean and a 95% interval")
    x, y = sc(-.5, 3.5, 90, 900), sc(-.5, 1.1, 280, 30); yax(g, y, [-.4, -.2, 0, .2, .4, .6, .8, 1], 90, 900, lambda v: minus(f"{v:.1f}")); g.text(90, 14, "Sharpe ratio over the test decade", k="h")
    for j, k in enumerate(RL):
        q = [r["sharpe"] for r in R if r["rule"] == k]; m = sum(q) / len(q); se = math.sqrt(sum((v - m) ** 2 for v in q) / (len(q) - 1) / len(q))
        for i, v in enumerate(q): g.dot(x(j) - 40 + 4 * i, y(v), 2.6, "faint", f"{RL[k]}, world {i}: {v:.2f}")
        g.line(x(j) + 30, y(m - 1.96 * se), x(j) + 30, y(m + 1.96 * se), "s0", 2.2); g.dot(x(j) + 30, y(m), 5.5, "s1" if k == "smoother" else "s0", f"{RL[k]}: {m:.3f} ± {se:.3f}")
        g.text(x(j), 300, RL[k], "middle", "h")
    g.text(x(2), 322, "reads the future", "middle"); g.text(x(3), 322, "knows today's state", "middle")
    return g.out()
def b1path():
    R = rd("b1_path"); g = Svg(960, 330, "One world, ten years out of sample: wealth under each rule, with the true stress periods shaded"); x = sc(0, len(R), 70, 860)
    hi = max(max(r[k] for k in RL) for r in R); lo = min(min(r[k] for k in RL) for r in R); y = sc(lo * .95, hi * 1.05, 290, 30, True); stress_bands(g, x, R, "state", 30, 290)
    yax(g, y, [t for t in (.5, .6, .75, .9, 1, 1.25, 1.5, 2, 3) if lo * .95 < t < hi * 1.05], 70, 860, lambda v: f"{v:.2f}".rstrip("0").rstrip("."))
    for k, c, d in (("static", "muted", ""), ("filter", "s0", ""), ("smoother", "s1", "5 3"), ("oracle", "sig", "")):
        g.path([(x(r["day"]), y(r[k])) for r in R[::3]], c, 2 if k != "static" else 1.6, d)
    ends = sorted(((y(R[-1][k]), k) for k in RL)); last = -1e9
    for yy, k in ends: yy = max(yy, last + 15); g.text(868, yy + 4, RL[k], k="f"); last = yy
    xax(g, x, [252 * i for i in range(11)], 290, lambda d: f"year {d // 252:.0f}" if d else "start")
    return g.out()
def b2():
    R = rd("b2_decay"); g = Svg(960, 310, "The probability of stress h days ahead, starting from stress and from calm, under the fitted and the true transition matrix")
    x, y = sc(0, 120, 70, 800), sc(0, 1, 260, 30); yax(g, y, [0, .25, .5, .75, 1], 70, 800, pct); xax(g, x, [0, 21, 42, 63, 84, 105], 260, lambda v: f"{v:.0f}"); g.text(435, 300, "days ahead", "middle")
    for k, c, d in (("fromStressT", "s1", "5 3"), ("fromCalmT", "s1", "5 3"), ("fromStress", "s0", ""), ("fromCalm", "s0", "")): g.path([(x(r["h"]), y(r[k])) for r in R], c, 2.2, d)
    hh = NUM["b2.half"]; pi1 = NUM["b2.pi1"]; g.line(70, y(pi1), 800, y(pi1), "muted", 1, "2 4"); g.text(808, y(pi1) + 4, "long-run share")
    g.line(x(hh), y(pi1 + .5 * (1 - pi1)), x(hh), 260, "muted", 1, "3 3"); g.dot(x(hh), y(pi1 + .5 * (1 - pi1)), 4.5, "s0", f"half-life {hh:.1f} days"); g.text(x(hh) + 8, y(pi1 + .5 * (1 - pi1)) - 8, f"half-life, {hh:.0f} days", k="f")
    g.line(600, 60, 624, 60, "s0", 2.5); g.text(631, 64, "fitted"); g.line(700, 60, 724, 60, "s1", 2.5, "5 3"); g.text(731, 64, "true")
    return g.out()
def c1():
    R = rd("c1_bands"); g = Svg(960, 470, "Weights at a calm date and at a date when the filter is undecided: each name's 90% band over 1,000 draws, the mixture's own weight, and the share of draws that hold it")
    x = sc(0, 1, 70, 760); [(g.line(x(t), 34, x(t), 440), g.text(x(t), 460, pct(t), "middle")) for t in (0, .25, .5, .75, 1)]
    g.dot(76, 14, 4.5, "s0"); g.text(88, 18, "calm date"); g.dot(186, 14, 4.5, "sig"); g.text(198, 18, "undecided date"); g.rect(330, 9, 30, 9, "muted", .3, 4); g.text(368, 18, "90% of the draws; dot: the mixture's weight"); g.text(860, 18, "draws holding it", "middle")
    nm = list("ABCDEFGHIJ") + ["CASH"]; D = {(r["date"], r["name"]): r for r in R}
    for i, n in enumerate(nm):
        yy = 50 + i * 36; g.text(36, yy + 5, n if n != "CASH" else "cash", "middle", "h")
        for tag, c, dy in (("calm", "s0", -7), ("trans", "sig", 7)):
            r = D[(tag, n)]; t = f"{n}, {'calm' if tag == 'calm' else 'undecided'}: mixture {pct(r['point'])}, band {pct(r['lo'])} to {pct(r['hi'])}, held in {pct(r['held'])} of draws"
            g.rect(x(r["lo"]), yy + dy - 4, max(x(r["hi"]) - x(r["lo"]), 3), 8, c, .3, 4, t); g.dot(x(r["point"]), yy + dy, 4.2, c, t)
            g.rect(800, yy + dy - 5, 100, 10, "line", .8, 3); g.rect(800, yy + dy - 5, max(100 * r["held"], 2), 10, c, .8, 3, t)
    return g.out()

def a4():
    """the one figure drawn in the reader's browser: the landscape turns, so it is a canvas, and doc/a4.js draws it"""
    S = rd("a4_surface"); Q = rd("a4_paths"); top = NUM["a4.top"]
    g = sorted({round(100 * r["s0"], 6) for r in S}); gap = [round(top - r["ll"], 4) for r in S]   # s0 outer, s1 inner, as written
    paths = {k: [[round(100 * r["s0"], 6), round(100 * r["s1"], 6), round(max(top - r["ll"], 0), 8)] for r in Q if r["path"] == k] for k in "ABCD"}
    data = json.dumps(dict(n=len(g), g=g, gap=gap, paths=paths, N=len(paths["A"]) - 1, sbar=100 * NUM["a4.sbar"], passGap=NUM["a4.gap"]), separators=(",", ":"))
    key = "".join(f'<span><i style="background:var(--{c})"></i><b>{k}</b> {t}</span>' for k, c, t in (
        ("A", "sig", "starts at σ₀ 9%, σ₁ 21%, and climbs one summit"), ("B", "s1", "starts at σ₀ 21%, σ₁ 9%, and climbs the other"),
        ("C", "fg", "starts with the two equal: one step to the pass, and it stays"), ("D", "ok", "starts at the pass, nudged a thousandth of a point")))
    return ('<div class="fig3d"><canvas id="a4c" tabindex="0" role="img" aria-label="A landscape in three dimensions: the log-likelihood over the two state volatilities, with two equal summits, a pass between them on the diagonal, and four Baum–Welch climbs"></canvas>'
            '<div class="ctl3d"><button class="btn" id="a4play" type="button">Run Baum–Welch</button>'
            '<input type="range" id="a4step" min="0" max="30" value="30" aria-label="Baum–Welch step"><span id="a4lab">step 30 of 30</span>'
            '<button class="btn" id="a4top" type="button">From above</button><button class="btn" id="a4reset" type="button">Reset view</button></div>'
            f'<p class="read3d" id="a4read" aria-live="polite"></p><div class="key3d">{key}</div></div>'
            f'<script type="application/json" id="a4data">{data}</script><script>{open("doc/a4.js").read()}</script>')

R3 = dict(static="Static, one normal", filter="Filter, no cost", cost="One period, with cost", decay="Three periods, mean × 0.7ʰ", regime="Three periods, regime forecast")
def b3():
    R = rd("b3_worlds"); g = Svg(960, 340, "Sharpe ratio before and after a 20 basis point charge on every unit of the ten names traded, by rule, over twenty worlds")
    x, y = sc(-.5, 4.5, 90, 900), sc(-.4, .8, 270, 30); yax(g, y, [-.4, -.2, 0, .2, .4, .6, .8], 90, 900, lambda v: minus(f"{v:.1f}")); g.text(90, 14, "Sharpe ratio over the test decade", k="h")
    g.line(90, y(0), 900, y(0), "muted", 1)
    for j, k in enumerate(R3):
        qn = [r["net"] for r in R if r["rule"] == k]; qg = [r["gross"] for r in R if r["rule"] == k]
        for i, (a, b) in enumerate(zip(qg, qn)): X = x(j) - 38 + 3.8 * i; g.line(X, y(a), X, y(b), "faint", 1); g.dot(X, y(b), 2.4, "faint", f"{R3[k]}, world {i}: gross {a:.2f}, net {b:.2f}")
        mg, mn = sum(qg) / len(qg), sum(qn) / len(qn); se = math.sqrt(sum((v - mn) ** 2 for v in qn) / (len(qn) - 1) / len(qn))
        X = x(j) + 38; g.line(X, y(mg), X, y(mn), "muted", 1.5, "3 3"); g.dot(X, y(mg), 5, "s0", f"{R3[k]}: gross {mg:.3f}", hollow=True)
        g.line(X, y(mn - 1.96 * se), X, y(mn + 1.96 * se), "s0", 2.2); g.dot(X, y(mn), 5.5, "s0", f"{R3[k]}: net {mn:.3f} ± {se:.3f}")
        for t, dy in zip(R3[k].split(", "), (292, 310)): g.text(x(j), dy, t, "middle", "h" if dy == 292 else "")
    g.dot(560, 14, 5, "s0", hollow=True); g.text(571, 18, "gross"); g.dot(630, 14, 5.5, "s0"); g.text(641, 18, "net of 20 bp, with a 95% interval")
    return g.out()
def b3path():
    R = rd("b3_path"); g = Svg(960, 300, "Cash held through a stress spell under each rule"); d0 = R[0]["day"]; x = sc(d0, R[-1]["day"] + 1, 70, 800); y = sc(0, 1, 250, 30)
    stress_bands(g, x, R, "state", 30, 250); yax(g, y, [0, .25, .5, .75, 1], 70, 800, pct); g.text(70, 18, "Cash, share of the book", k="h")
    st = lambda k: [p for i, r in enumerate(R) for p in ((x(r["day"]), y(r[k])), (x(r["day"] + 1), y(r[k])))]
    for k, c, w, d in (("static", "muted", 1.4, "2 3"), ("filter", "faint", 2.5, ""), ("decay", "s1", 1.8, "5 3"), ("regime", "sig", 2.2, ""), ("cost", "s0", 2.4, "")): g.path(st(k), c, w, d)
    SH = dict(static="static", filter="filter, no cost", cost="one period + cost", decay="fixed fade", regime="regime plan")
    ends = sorted((y(R[-1][k]), k) for k in R3); last = -1e9
    for yy, k in ends: yy = max(yy, last + 15); g.text(808, yy + 4, SH[k], k="f"); last = yy
    xax(g, x, [d0 + 20 * i for i in range(9)], 250, lambda d: f"{d:.0f}"); g.text(435, 292, "day of the test decade", "middle")
    return g.out()
CAP = dict(
 flow="<b>The whole procedure.</b> The left half is fitted once on history. The right half runs at every close: one filter step, one matrix product, one mixture, one solve.",
 a1="<b>Measured · Lab A1.</b> Left: Baum–Welch from a start that knows nothing, {{a1.iters d}} steps to convergence, never going down. Right: hollow dots are the true volatilities, filled dots the fitted ones; blue calm, orange stress. Data: <code>a1_ll.csv</code>, <code>a1_fit.csv</code>.",
 a2="<b>Measured · Lab A2.</b> The first switch into stress after day 300 of world 0, with 60 days before and 140 after. The shading is the true regime, which no method sees. The filter uses only the past; the smoother and Viterbi use the whole decade. Data: <code>a2_path.csv</code>.",
 a3="<b>Measured · Lab A3.</b> The true model, solved at 21 values of the stress probability. Blue bands are the ten names, orange is cash. The book empties into cash well before stress is more likely than not. Data: <code>a3_weights.csv</code>.",
 a4="<b>Measured · Lab A4.</b> World 0's equal-weighted book over ten years, under a two-state model whose only free numbers are the two volatilities. Height is the log-likelihood below the best, on a log scale, and the floor carries its contour map. The two summits are one model with its states named both ways; the pass between them, on the dashed diagonal, is a single normal. Each dot is one Baum–Welch step. Drag to turn it, or run the climb again. Data: <code>a4_surface.csv</code>, <code>a4_paths.csv</code>.",
 b1="<b>Measured · Lab B1.</b> Twenty worlds, each fitted on ten years and traded weekly through the next ten. Grey: one dot per world. Blue: the mean, with a 95% interval. The smoother is purple because it cheats. Data: <code>b1_worlds.csv</code>.",
 b1path="<b>Measured · Lab B1.</b> World {{b1.pathWorld d}}, the world whose filter-over-static gain is closest to the average of the twenty. Its static book is all cash: ten years of history gave it no positive mean worth the risk. Shading marks the true stress periods. Data: <code>b1_path.csv</code>.",
 b2="<b>Measured · Lab B2.</b> Solid: the fitted matrix. Dashed: the true one. Every curve approaches the long-run share at the rate λ = a₀₀ + a₁₁ − 1. Data: <code>b2_decay.csv</code>.",
 b3="<b>Measured · Lab B3.</b> Twenty worlds, ten years each after the fit. Each grey line runs from one world's Sharpe ratio before costs to its ratio after a charge of 20 basis points on every unit of the ten names traded. The static book trades once, so its two are the same. Blue: the means, hollow before costs and filled after, with a 95% interval. Data: <code>b3_worlds.csv</code>.",
 b3path="<b>Measured · Lab B3.</b> World {{b1.pathWorld d}}, the first stress spell after day 250 of its test decade, shaded. Grey: B1's filter with no cost. Dotted: the static book, which never trades. Blue: one period with the cost. Orange: the three-period plan with the regime forecast, which expects the stress to fade. Purple, dashed: three periods with a fixed fade. Data: <code>b3_path.csv</code>.",
 a5="<b>Measured · Lab A5.</b> World 0, the first switch into stress after day 300 of its test decade, with 40 days before and 120 after. Every line uses only the days up to its own. Blue: the filter. Purple: the same fitted densities with no memory, so each day is judged alone. Grey: the trailing 21-day volatility of the equal-weighted book above its in-sample 80th percentile, {{a5.thr p1}}% a year on average over the twenty fits. Data: <code>a5_path.csv</code>, <code>a5_worlds.csv</code>.",
 c1="<b>Measured · Lab C1.</b> World 0. Blue: the calmest weekly date of the test decade, P(stress) = {{c1.p.calm p1}}%. Orange: the date closest to an even chance, {{c1.p.trans p0}}%. The dot is what the mixture of Lab A3 holds; the band is what 1,000 draws would hold if each knew its state. Data: <code>c1_bands.csv</code>.")
figs = dict(flow=flow, a1=a1, a2=a2, a3=a3, a4=a4, a5=a5, b1=b1, b1path=b1path, b2=b2, b3=b3, b3path=b3path, c1=c1)
def tbl(h, rows): return '<div class="scroll"><table class="num"><thead><tr>' + "".join(f"<th>{x}</th>" for x in h) + "</tr></thead><tbody>" + "".join("<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>" for r in rows) + "</tbody></table></div>"
N = lambda k, f: fmt(NUM[k], f)
def a1t():
    F = {r["param"]: r for r in rd("a1_fit")}; p1 = lambda v: fmt(v, "p1")
    rows = [["Stay calm, a day", N("a1.A00", "f4"), "0.9900"], ["Stay stressed, a day", N("a1.A11", "f4"), "0.9600"],
            ["Calm spell, days", N("a1.dur0", "f0"), "100"], ["Stress spell, days", N("a1.dur1", "f0"), "25"],
            ["Share of days stressed, %", N("a1.share1", "p1"), N("a1.share1t", "p1") + " (sample)"],
            ["Equal-weighted book, calm: mean %", p1(F["mkt.calm"]["fitted"]), p1(F["mkt.calm"]["truth"])], ["… calm: volatility %", p1(F["vol.calm"]["fitted"]), p1(F["vol.calm"]["truth"])],
            ["… stress: mean %", p1(F["mkt.stress"]["fitted"]), p1(F["mkt.stress"]["truth"])], ["… stress: volatility %", p1(F["vol.stress"]["fitted"]), p1(F["vol.stress"]["truth"])]]
    return tbl(["", "Fitted", "True"], rows)
def b1t():
    rows = [[RL[k], N(f"b1.ret.{k}", "p1"), N(f"b1.vol.{k}", "p1"), N(f"b1.sr.{k}", "f3"), N(f"b1.dd.{k}", "p0"), N(f"b1.to.{k}", "f1"), N(f"b1.cash.{k}", "p0")] for k in RL]
    return tbl(["Rule", "Return, % a year", "Volatility, %", "Sharpe", "Worst drawdown, %", "Turnover a year", "Cash, average %"], rows)
def b3t():
    return tbl(["Rule", "Sharpe, gross", "Sharpe, net of 20 bp", "Turnover a year", "Cash on stressed days, %", "Cash on calm days, %"],
               [[R3[k], N(f"b3.gross.{k}", "f3"), N(f"b3.net.{k}", "f3"), N(f"b3.to.{k}", "f1"), N(f"b3.cashS.{k}", "p0"), N(f"b3.cashC.{k}", "p0")] for k in R3])
def a5t():
    return tbl(["Detector", "Right, % of days", "Days late into stress", "Spells missed, %", "False-alarm days a year", "Flips a year", "Turnover a year", "Sharpe, gross", "Sharpe, net of 20 bp"],
               [[R5[k], N(f"a5.acc.{k}", "p1"), N(f"a5.lag.{k}", "f1"), N(f"a5.miss.{k}", "p0"), N(f"a5.fa.{k}", "f1"), N(f"a5.flip.{k}", "f1"), N(f"a5.to.{k}", "f1"), N(f"a5.gross.{k}", "f3"), N(f"a5.net.{k}", "f3")] for k in R5])
tables = dict(a1=a1t, a5=a5t, b1=b1t, b3=b3t)
SRC = [("hmm.q", "the library", ""), ("dump.q", "every lab, and the comparison", ""), ("mirror.py", "the same in NumPy", "py")]
WJ = "{\u2060{"
def main():
    b = open("doc/body.html").read(); no = [0]; fig = [0]
    def f(m): fig[0] += 1; return f'<figure id="fig-{m[1]}"><div class="fig">{figs[m[1]]()}</div><figcaption>{CAP[m[1]].replace("<b>", f"<b>Fig. {fig[0]}. ", 1)}</figcaption></figure>'
    b = re.sub(r"<!--FIG (\w+)-->", f, b); b = re.sub(r"<!--TABLE (\w+)-->", lambda m: tables[m[1]](), b)
    b = b.replace("<!--SRC-->", "<div>" + "".join(f'<details class="srcfile" id="src-{n.split(".")[0]}"><summary>{n}<span>{r}</span></summary><div class="code"><pre{" data-lang=" + chr(34) + l + chr(34) if l else ""}>{html.escape(open(n).read().replace("{{", WJ))}</pre></div></details>' for n, r, l in SRC) + "</div>")
    b = re.sub(r"<!--R (\w+)\|(.*?)-->", lambda m: (no.__setitem__(0, no[0] + 1), f'<div class="refitem"><span class="rtag">[{no[0]}] {m[1]}</span><div>{m[2]}</div></div>')[1], b)
    used = set()
    def num(m): used.add(m[1]); return fmt(NUM[m[1]], m[2])
    b = re.sub(r"\{\{([\w.]+) (\w+)\}\}", num, b).replace("{{engine}}", open("bench/engine.txt").read().strip()).replace("{{nchecks}}", str(len(rd("expected"))))
    k = [0]; out = []
    for i, pg in enumerate(re.split(r'<!--PAGE id="([\w-]+)"-->', b)[1:]):
        if i % 2 == 0: pid = pg; continue
        notes = []
        def fn(m): k[0] += 1; notes.append((k[0], m[1])); return f'<sup class="fn" id="fr{k[0]}"><a href="#fn{k[0]}">{k[0]}</a></sup>'
        pg = re.sub(r"<!--FN (.*?)-->", fn, pg, flags=re.S)
        foot = '<div class="foot" role="note">' + "".join(f'<p id="fn{a}"><sup>{a}</sup>{t} <a href="#fr{a}" aria-label="back to the text">↩</a></p>' for a, t in notes) + "</div>" if notes else ""
        out.append(f'<section class="page" id="{pid}">{pg.strip()}\n{foot}<div class="pn">{i // 2 + 1}</div></section>')
    s = open("doc/head.html").read() + "\n".join(out) + '\n<a class="totop" href="#contents">↑ Contents</a>\n' + open("doc/tail.html").read() + "</body></html>\n"
    assert "{{" not in s.replace("{\u2060{", ""), re.findall(r"\{\{.{0,40}", s)[:3]
    s = s.replace("{\u2060{", "{{"); ids = re.findall(r'\bid="([^"]+)"', s); bad = [h for h in re.findall(r'href="#([^"]+)"', s) if h not in ids]
    assert not bad, bad; assert len(ids) == len(set(ids)), [i for i in ids if ids.count(i) > 1]
    open("index.html", "w").write(s); print(f"index.html: {len(s) // 1024} KB, {len(out)} pages, {k[0]} footnotes, {fig[0]} figures, {len(used)} numbers filled")
if __name__ == "__main__": main()
