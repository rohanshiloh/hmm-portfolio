(function () {
"use strict";
const D = JSON.parse(document.getElementById("a4data").textContent);
const cv = document.getElementById("a4c"), ctx = cv.getContext("2d");
const play = document.getElementById("a4play"), sl = document.getElementById("a4step"), lab = document.getElementById("a4lab"), out = document.getElementById("a4read");
const MONO = '"JetBrains Mono", ui-monospace, Menlo, monospace', SANS = '"Schibsted Grotesk", -apple-system, "Segoe UI", sans-serif';
const n = D.n, g = D.g, lo = g[0], hi = g[n - 1], mid = (lo + hi) / 2, hw = (hi - lo) / 2, N = D.N;
const ZF = 3.3, ZS = 0.95 / ZF, TOPZ = ZF * ZS, TK = [8, 10, 12, 14, 16, 18, 20, 22];
const wz = v => (ZF - Math.log10(1 + Math.max(v, 0))) * ZS;     /* height: the log-likelihood below the best, on a log scale */
const wx = s => (s - mid) / hw;                                  /* volatility, % a year -> -1 .. 1 */
const X = g.map(wx), Z = D.gap.map(wz);
const zAt = (u, v) => {
  const fi = Math.min(Math.max((u + 1) / 2 * (n - 1), 0), n - 1.000001), fj = Math.min(Math.max((v + 1) / 2 * (n - 1), 0), n - 1.000001);
  const i = Math.floor(fi), j = Math.floor(fj), a = fi - i, b = fj - j;
  return Z[i * n + j] * (1 - a) * (1 - b) + Z[(i + 1) * n + j] * a * (1 - b) + Z[i * n + j + 1] * (1 - a) * b + Z[(i + 1) * n + j + 1] * a * b;
};

/* the four climbs: each Baum-Welch step drawn as a hop that clears the ground */
const KEYS = ["A", "B", "C", "D"], PC = { A: "sig", B: "s1", C: "fg", D: "ok" }, P = {}, HOP = {};
for (const k of KEYS) {
  P[k] = D.paths[k].map(p => [wx(p[0]), wx(p[1]), wz(p[2]) + 0.012]);
  HOP[k] = [];
  for (let s = 0; s < N; s++) {
    const a = P[k][s], b = P[k][s + 1], len = Math.hypot(b[0] - a[0], b[1] - a[1]), m = 14, pts = [];
    if (len < 2e-4) { HOP[k].push(null); continue; }
    let clr = 0;
    for (let t = 0; t <= m; t++) { const u = t / m; clr = Math.max(clr, zAt(a[0] + (b[0] - a[0]) * u, a[1] + (b[1] - a[1]) * u) - (a[2] + (b[2] - a[2]) * u)); }
    const ap = clr + 0.02 + 0.16 * len;
    for (let t = 0; t <= m; t++) {
      const u = t / m, x = a[0] + (b[0] - a[0]) * u, y = a[1] + (b[1] - a[1]) * u;
      pts.push([x, y, Math.max(a[2] + (b[2] - a[2]) * u + ap * 4 * u * (1 - u), zAt(x, y) + 0.012)]);
    }
    HOP[k].push(pts);
  }
}

/* contours: marching squares at 1, 3, 10 ... 1,000 below the best, and at the pass's own level, which is a figure-eight */
const HL = D.gap.map(v => Math.log10(1 + Math.max(v, 0))), segs = [], CS = [], LV = [1, 3, 10, 30, 100, 300, 1000, D.passGap];
for (let q = 0; q < (n - 1) * (n - 1); q++) CS.push([]);
for (let li = 0; li < LV.length; li++)
  for (let i = 0; i < n - 1; i++) for (let j = 0; j < n - 1; j++) {
    const L = Math.log10(1 + LV[li]);
    const c = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]], h = c.map(q => HL[q[0] * n + q[1]]), pts = [];
    for (let e = 0; e < 4; e++) {
      const p = c[e], q = c[(e + 1) % 4], h1 = h[e], h2 = h[(e + 1) % 4];
      if ((h1 < L) !== (h2 < L)) { const t = (L - h1) / (h2 - h1); pts.push([X[p[0]] + (X[q[0]] - X[p[0]]) * t, X[p[1]] + (X[q[1]] - X[p[1]]) * t]); }
    }
    const add = (p, q) => { if (li < 7) segs.push([p, q]); CS[i * (n - 1) + j].push([p, q, wz(LV[li]) + 0.004, li === 7]); };
    if (pts.length === 2) add(pts[0], pts[1]); else if (pts.length === 4) { add(pts[0], pts[1]); add(pts[2], pts[3]); }
  }

/* colours come from the page, so both themes work */
const C = {}; let QC = [], MESH = "", CL = "", CP = "";
const hex = h => { h = (h || "#888888").trim().replace("#", ""); if (h.length === 3) h = h.split("").map(c => c + c).join(""); const v = parseInt(h, 16); return [v >> 16 & 255, v >> 8 & 255, v & 255]; };
const rgb = (a, al) => "rgba(" + Math.round(a[0]) + "," + Math.round(a[1]) + "," + Math.round(a[2]) + "," + (al === undefined ? 1 : al) + ")";
const mix = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
const LT = [-0.45, -0.55, 0.7].map((v, i, a) => v / Math.hypot(a[0], a[1], a[2]));
function theme() {
  const st = getComputedStyle(document.documentElement);
  for (const k of ["s0", "s1", "sig", "ok", "fg", "muted", "line", "sheet", "code-bg"]) C[k] = st.getPropertyValue("--" + k).trim();
  const sh = hex(C.sheet), s0 = hex(C.s0), dark = sh[0] + sh[1] + sh[2] < 300, d = 2 / (n - 1);
  const low = mix(sh, s0, dark ? 0.2 : 0.08), high = mix(sh, s0, dark ? 1 : 0.8);
  QC = [];
  for (let i = 0; i < n - 1; i++) for (let j = 0; j < n - 1; j++) {
    const z00 = Z[i * n + j], z10 = Z[(i + 1) * n + j], z01 = Z[i * n + j + 1], z11 = Z[(i + 1) * n + j + 1];
    const zx = (z10 + z11 - z00 - z01) / (2 * d), zy = (z01 + z11 - z00 - z10) / (2 * d), nl = Math.hypot(zx, zy, 1);
    const lam = Math.max(0, (-zx * LT[0] - zy * LT[1] + LT[2]) / nl), t = Math.pow((z00 + z10 + z01 + z11) / 4 / TOPZ, 1.7);
    QC.push(rgb(mix([0, 0, 0], mix(low, high, t), 0.6 + 0.4 * lam)));
  }
  MESH = rgb(sh, dark ? 0.22 : 0.36); const fg = hex(C.fg); CL = rgb(fg, dark ? 0.3 : 0.26); CP = rgb(fg, dark ? 0.85 : 0.75);
}

/* a camera: turn (psi) about the vertical, tilt (eps) towards looking down, a little perspective */
const V0 = [0.94, 0.55];
let psi = V0[0], eps = V0[1], W = 0, HH = 0, dpr = 1, step = N, dots = [], drag = null, raf = 0, timer = null;
let cp = 1, sp = 0, ce = 1, se = 0, SC = 1, CY = 0, boxes = [];
const PX = new Float64Array(n * n), PY = new Float64Array(n * n), PD = new Float64Array(n * n);
function pr(x, y, z) {
  const x1 = x * cp - y * sp, y1 = x * sp + y * cp, zc = z - 0.42, dp = y1 * ce - zc * se, up = y1 * se + zc * ce, f = 10 / (10 + dp);
  return [W / 2 + SC * x1 * f, CY - SC * up * f, dp];
}
/* the scale depends on the tilt alone, so turning the landscape never zooms it */
const RZ = []; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) RZ.push([Math.hypot(X[i], X[j]), Z[i * n + j] + 0.06]);
RZ.push([1, TOPZ + 0.2]);                                        /* the height axis and its title stand at a side corner */
function fit() {
  const f = dp => 10 / (10 + dp), r2 = Math.SQRT2, zb = -0.42;
  let yt = -9; for (const q of RZ) { const zc = q[1] - 0.42; yt = Math.max(yt, (q[0] * se + zc * ce) * f(q[0] * ce - zc * se)); }
  const yb = (-r2 * se + zb * ce) * f(-r2 * ce - zb * se), xs = r2 * f(-r2 * ce);
  SC = Math.min((W / 2 - (W < 600 ? 14 : 40)) / xs, (HH - 96) / (yt - yb));
  /* then centre what this view actually shows: the scale stays put as it turns, only the height shifts */
  let top = -9, bot = 9;
  const up = (x, y, z) => { const y1 = x * sp + y * cp, zc = z - 0.42; return (y1 * se + zc * ce) * f(y1 * ce - zc * se); };
  for (let i = 0; i < n; i += 2) for (let j = 0; j < n; j += 2) top = Math.max(top, up(X[i], X[j], Z[i * n + j] + 0.06));
  for (const c of [[-1, -1], [1, -1], [1, 1], [-1, 1]]) { bot = Math.min(bot, up(c[0], c[1], 0)); top = Math.max(top, up(c[0], c[1], 0)); }
  if (eps < 1.15) {                                              /* the height axis stands at the leftmost corner */
    let lc = [-1, -1]; for (const c of [[1, -1], [1, 1], [-1, 1]]) if (c[0] * cp - c[1] * sp < lc[0] * cp - lc[1] * sp) lc = c;
    top = Math.max(top, up(lc[0], lc[1], TOPZ + 0.2));
  }
  CY = 52 + SC * top + Math.max(0, (HH - 98 - SC * (top - bot)) / 2);
}
function txt(s, x, y, al, col, font) {
  ctx.font = font || "12px " + MONO; ctx.textAlign = al || "left"; ctx.lineWidth = 4; ctx.strokeStyle = C.sheet;
  ctx.strokeText(s, x, y); ctx.fillStyle = col || C.fg; ctx.fillText(s, x, y);
}
function quad(i, j) {
  const a = i * n + j, b = a + n, c = b + 1, d = a + 1, col = QC[i * (n - 1) + j];
  ctx.beginPath(); ctx.moveTo(PX[a], PY[a]); ctx.lineTo(PX[b], PY[b]); ctx.lineTo(PX[c], PY[c]); ctx.lineTo(PX[d], PY[d]); ctx.closePath();
  ctx.fillStyle = col; ctx.fill(); ctx.strokeStyle = col; ctx.lineWidth = 0.7; ctx.stroke();
  const ei = i % 8 === 0, ej = j % 8 === 0, li = i === n - 2 && (n - 1) % 8 === 0, lj = j === n - 2 && (n - 1) % 8 === 0;
  if (ei || ej || li || lj) {
    ctx.beginPath();
    if (ei) { ctx.moveTo(PX[a], PY[a]); ctx.lineTo(PX[d], PY[d]); }
    if (ej) { ctx.moveTo(PX[a], PY[a]); ctx.lineTo(PX[b], PY[b]); }
    if (li) { ctx.moveTo(PX[b], PY[b]); ctx.lineTo(PX[c], PY[c]); }
    if (lj) { ctx.moveTo(PX[d], PY[d]); ctx.lineTo(PX[c], PY[c]); }
    ctx.strokeStyle = MESH; ctx.lineWidth = 0.8; ctx.stroke();
  }
  for (const s of CS[i * (n - 1) + j]) {
    const p = pr(s[0][0], s[0][1], s[2]), q = pr(s[1][0], s[1][1], s[2]);
    ctx.beginPath(); ctx.moveTo(p[0], p[1]); ctx.lineTo(q[0], q[1]); ctx.strokeStyle = s[3] ? CP : CL; ctx.lineWidth = s[3] ? 1.6 : 1; ctx.stroke();
  }
}
function draw() {
  raf = 0;
  if (!W) return;
  cp = Math.cos(psi); sp = Math.sin(psi); ce = Math.cos(eps); se = Math.sin(eps); fit(); boxes = [];
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, W, HH); ctx.lineJoin = "round"; ctx.lineCap = "round";
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const k = i * n + j, p = pr(X[i], X[j], Z[k]); PX[k] = p[0]; PY[k] = p[1]; PD[k] = p[2]; }
  const seg = (p, q) => { ctx.moveTo(p[0], p[1]); ctx.lineTo(q[0], q[1]); };

  /* the floor: grid, contours, the diagonal where the two volatilities are equal, and the climbs' shadows */
  const FC = [[-1, -1], [1, -1], [1, 1], [-1, 1]], fc = FC.map(q => pr(q[0], q[1], 0));
  ctx.beginPath(); fc.forEach((p, i) => i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1])); ctx.closePath();
  ctx.fillStyle = C["code-bg"]; ctx.fill(); ctx.strokeStyle = C.line; ctx.lineWidth = 1; ctx.stroke();
  ctx.beginPath(); for (const t of TK) { const u = wx(t); seg(pr(u, -1, 0), pr(u, 1, 0)); seg(pr(-1, u, 0), pr(1, u, 0)); } ctx.stroke();
  ctx.beginPath(); for (const s of segs) seg(pr(s[0][0], s[0][1], 0), pr(s[1][0], s[1][1], 0));
  ctx.strokeStyle = C.muted; ctx.globalAlpha = 0.4; ctx.stroke(); ctx.globalAlpha = 1;
  ctx.setLineDash([5, 4]); ctx.beginPath(); seg(pr(-1, -1, 0), pr(1, 1, 0)); ctx.strokeStyle = C.muted; ctx.stroke();
  for (const k of KEYS) {
    ctx.beginPath();
    for (let s = 0; s <= step; s++) { const q = P[k][s], p = pr(q[0], q[1], 0); s ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
    ctx.strokeStyle = C[PC[k]]; ctx.lineWidth = 1.4; ctx.globalAlpha = 0.55; ctx.stroke(); ctx.globalAlpha = 1;
  }
  ctx.setLineDash([]);

  /* everything above the floor, far to near */
  const it = [];
  for (let i = 0; i < n - 1; i++) for (let j = 0; j < n - 1; j++) { const a = i * n + j; it.push([(PD[a] + PD[a + n] + PD[a + 1] + PD[a + n + 1]) / 4, 0, i, j]); }
  let ci = 0; fc.forEach((p, i) => { if (p[0] < fc[ci][0]) ci = i; });
  const AX = FC[ci];
  for (let t = 0; t < 12; t++) { const a = pr(AX[0], AX[1], TOPZ * t / 11), b = pr(AX[0], AX[1], TOPZ * (t + 1) / 11); it.push([(a[2] + b[2]) / 2, 3, a, b]); }
  for (const k of KEYS) for (let s = 0; s < step; s++) {
    const h = HOP[k][s]; if (!h) continue;
    for (let t = 0; t < h.length - 1; t++) { const a = pr(h[t][0], h[t][1], h[t][2]), b = pr(h[t + 1][0], h[t + 1][1], h[t + 1][2]); it.push([(a[2] + b[2]) / 2 - 0.01, 1, a, b, k]); }
  }
  for (const k of KEYS) for (let s = 0; s <= step; s++) { const q = P[k][s], p = pr(q[0], q[1], q[2]); it.push([p[2] - 0.03, 2, p, k, s]); }
  it.sort((a, b) => b[0] - a[0]);
  dots = [];
  for (const e of it) {
    if (e[1] === 0) quad(e[2], e[3]);
    else if (e[1] === 1) { ctx.beginPath(); seg(e[2], e[3]); ctx.strokeStyle = C[PC[e[4]]]; ctx.lineWidth = 2.2; ctx.stroke(); }
    else if (e[1] === 2) {
      const s = e[4], end = s === step, r = s === 0 ? 5.5 : end ? 5 : 2.8;
      ctx.beginPath(); ctx.arc(e[2][0], e[2][1], r, 0, 2 * Math.PI); ctx.fillStyle = C[PC[e[3]]]; ctx.fill();
      ctx.lineWidth = s === 0 || end ? 2 : 1; ctx.strokeStyle = C.sheet; ctx.stroke(); dots.push([e[2][0], e[2][1], e[3], s]);
    } else { ctx.beginPath(); seg(e[2], e[3]); ctx.strokeStyle = C.muted; ctx.lineWidth = 1; ctx.stroke(); }
  }

  /* words last, on top, kept apart */
  const sm = W < 600, MF = (sm ? "10px " : "12px ") + MONO;
  const yE = pr(0, -1, 0)[2] < pr(0, 1, 0)[2] ? -1 : 1, xE = pr(-1, 0, 0)[2] < pr(1, 0, 0)[2] ? -1 : 1;
  for (const t of sm ? [8, 12, 16, 20] : TK) { const p = pr(wx(t), yE * 1.1, 0), q = pr(xE * 1.1, wx(t), 0); put(String(t), p[0], p[1] + 4, [[0, 0, "center"]], C.muted, MF); put(String(t), q[0], q[1] + 4, [[0, 0, "center"]], C.muted, MF); }
  const a0 = pr(0, yE * 1.36, 0), a1 = pr(xE * 1.36, 0, 0);
  put("σ₀, % a year", a0[0], a0[1] + 6, [[0, 0, "center"], [0, 16, "center"]], C.fg, MF); put("σ₁, % a year", a1[0], a1[1] + 6, [[0, 0, "center"], [0, 16, "center"]], C.fg, MF);
  if (eps < 1.15) {
    for (const v of sm ? [0, 1000] : [0, 10, 100, 1000]) { const p = pr(AX[0], AX[1], wz(v)); put(v ? "−" + v.toLocaleString("en") : "best", p[0] - 9, p[1] + 4, [[0, 0, "right"]], C.muted, MF); }
    const ta = pr(AX[0], AX[1], TOPZ); put("log-likelihood,", ta[0] + 2, ta[1] - 40, [[0, 0, "center"]], C.fg, MF); put("below the best", ta[0] + 2, ta[1] - 24, [[0, 0, "center"]], C.fg, MF);
  }
  const B = (sm ? "600 11px " : "600 13px ") + SANS, sa = P.A[N], sb = P.B[N];
  const pa = pr(sa[0], sa[1], sa[2]), pb = pr(sb[0], sb[1], sb[2]), ps = pr(wx(D.sbar), wx(D.sbar), wz(D.passGap) + 0.012);
  const around = [[0, -16, "center"], [0, 26, "center"], [14, 4, "left"], [-14, 4, "right"], [0, -34, "center"], [0, 44, "center"]];
  put(sm ? "0 calm" : "summit: state 0 is calm", pa[0], pa[1], around, C.fg, B); put(sm ? "0 stressed" : "summit: state 0 is stressed", pb[0], pb[1], around, C.fg, B);
  put(sm ? "pass" : "pass: one normal, " + D.sbar.toFixed(1) + "%", ps[0], ps[1], [[16, 24, "left"], [-16, 24, "right"], [16, -14, "left"], [-16, -14, "right"], [0, 42, "center"]], C.fg, B);
  if (step >= 1) {
    const q = P.D[1], p = pr(q[0], q[1], q[2]);
    const at = put(sm ? "§4 stops D" : "§4's rule stops D here", p[0], p[1], [[-40, -44, "right"], [40, -44, "left"], [-40, 52, "right"], [40, 52, "left"], [0, -62, "center"]], C.ok, B);
    ctx.beginPath(); ctx.moveTo(p[0], p[1]); ctx.lineTo(at[0], at[1] + (at[1] < p[1] ? 5 : -15)); ctx.strokeStyle = C.ok; ctx.lineWidth = 1.4; ctx.stroke();
  }
  for (const k of KEYS) { if (k === "D") continue; const q = P[k][0], p = pr(q[0], q[1], q[2]); put(k, p[0], p[1], [[10, -9, "left"], [-10, -9, "right"], [10, 18, "left"], [-10, 18, "right"]], C[PC[k]], "700 14px " + SANS); }
}
/* a label goes at the first of its places that is free; the last resort is its first place */
function put(s, x, y, cands, col, font) {
  ctx.font = font || "12px " + MONO; const w = ctx.measureText(s).width;
  for (let pass = 0; pass < 2; pass++) for (const c of cands) {
    const X0 = c[2] === "right" ? x + c[0] - w : c[2] === "center" ? x + c[0] - w / 2 : x + c[0], Y0 = y + c[1] - 11, r = [X0 - 3, Y0 - 2, X0 + w + 3, Y0 + 16];
    if (pass === 0 && boxes.some(b => r[0] < b[2] && r[2] > b[0] && r[1] < b[3] && r[3] > b[1])) continue;
    boxes.push(r); txt(s, x + c[0], y + c[1], c[2], col, font); return [x + c[0], y + c[1]];
  }
}
const req = () => { if (!raf) raf = requestAnimationFrame(draw); };

/* what a dot says */
const f3 = v => v.toFixed(3), gfmt = v => v < 0.01 ? v.toExponential(1) : v < 10 ? v.toFixed(2) : v.toFixed(1);
function say(d) {
  if (d) {
    const k = d[2], s = d[3], p = D.paths[k][s];
    let t = k + ", step " + s + ": σ₀ " + f3(p[0]) + "%, σ₁ " + f3(p[1]) + "%, " + (p[2] < 1e-6 ? "at the top" : gfmt(p[2]) + " below the best");
    if (s) t += " · this step gained " + gfmt(Math.max(D.paths[k][s - 1][2] - p[2], 0));
    out.textContent = t; return;
  }
  const q = D.paths.D[step], sep = Math.abs(q[0] - q[1]);
  out.textContent = step === N ? "Drag to turn the landscape, or use the arrow keys. Point at a dot for its numbers."
    : "Step " + step + ". D's two volatilities are " + (sep < 0.01 ? sep.toExponential(1) : sep.toFixed(2)) + " points apart" +
      (step === 1 ? "; this step gained " + gfmt(D.paths.D[0][2] - q[2]) + ", under §4's 10⁻⁴, so §4 would stop here." : ".");
}
function setStep(s) { step = s; sl.value = String(s); lab.textContent = "step " + s + " of " + N; say(null); req(); }

/* turning it */
cv.addEventListener("pointerdown", e => { drag = [e.clientX, e.clientY, psi, eps]; cv.setPointerCapture(e.pointerId); });
cv.addEventListener("pointermove", e => {
  if (drag) { psi = drag[2] - (e.clientX - drag[0]) * 0.008; eps = Math.min(1.5, Math.max(0.08, drag[3] + (e.clientY - drag[1]) * 0.006)); req(); return; }
  const r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
  let best = null, bd = 100;
  for (const d of dots) { const q = (d[0] - x) * (d[0] - x) + (d[1] - y) * (d[1] - y); if (q < bd) { bd = q; best = d; } }
  say(best);
});
const stop = () => { drag = null; };
cv.addEventListener("pointerup", stop); cv.addEventListener("pointercancel", stop);
cv.addEventListener("pointerleave", () => { if (!drag) say(null); });
cv.addEventListener("dblclick", () => { psi = V0[0]; eps = V0[1]; req(); });
cv.addEventListener("keydown", e => {
  const k = e.key;
  if (k === "ArrowLeft") psi += 0.08; else if (k === "ArrowRight") psi -= 0.08;
  else if (k === "ArrowUp") eps = Math.min(1.5, eps + 0.06); else if (k === "ArrowDown") eps = Math.max(0.08, eps - 0.06);
  else return;
  e.preventDefault(); req();
});
const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
play.addEventListener("click", () => {
  if (timer) { clearInterval(timer); timer = null; play.textContent = "Run Baum–Welch"; return; }
  if (reduce) { setStep(N); return; }
  if (step >= N) setStep(0);
  play.textContent = "Pause";
  timer = setInterval(() => {
    if (step >= N) { clearInterval(timer); timer = null; play.textContent = "Run Baum–Welch"; return; }
    setStep(step + 1);
  }, 340);
});
sl.addEventListener("input", () => setStep(+sl.value));
document.getElementById("a4top").addEventListener("click", () => { psi = 0; eps = 1.5; req(); });
document.getElementById("a4reset").addEventListener("click", () => { psi = V0[0]; eps = V0[1]; req(); });

const ro = new ResizeObserver(() => {
  const r = cv.getBoundingClientRect(); W = r.width; HH = r.height; dpr = window.devicePixelRatio || 1;
  cv.width = Math.round(W * dpr); cv.height = Math.round(HH * dpr); draw();
});
ro.observe(cv);
const mo = new MutationObserver(() => { theme(); req(); });
mo.observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { theme(); req(); });
theme(); say(null);
if (document.fonts) document.fonts.ready.then(req);
})();
