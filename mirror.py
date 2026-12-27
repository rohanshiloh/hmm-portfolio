"""mirror.py - hmm.q in NumPy, function for function, on the same random stream.

Every number in the paper can be produced by either engine:
    python3 mirror.py        writes bench/*.csv, bench/numbers.csv and bench/expected.csv
    q dump.q                 writes the same bench/*.csv from q and compares with expected.csv
The two share a generator (Park-Miller, below), so every lab agrees to solver tolerance.
Needs numpy only.
"""
import math, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "bench")

# ---------- the shared random stream: x -> 16807 x mod 2^31-1 ------------------
M31, A0, BLK = 2147483647, 16807, 4096
PW = np.empty(BLK, dtype=np.int64); _x = 1
for _i in range(BLK): _x = _x * A0 % M31; PW[_i] = _x
AB = int(PW[-1])

class Rng:
    def __init__(s, seed): s.s = seed
    def u(s, n):
        k = -(-n // BLK); out = np.empty((k, BLK), dtype=np.int64)
        out[0] = s.s * PW % M31
        for i in range(1, k): out[i] = out[i - 1] * AB % M31
        r = out.ravel()[:n]; s.s = int(r[-1]); return r / M31
    def nrm(s, n):
        h = -(-n // 2); u = s.u(h); v = s.u(h); r = np.sqrt(-2 * np.log(u)); t = 2 * np.pi * v
        return np.r_[r * np.cos(t), r * np.sin(t)][:n]

# ---------- the known truth: ten names, three factors, two regimes ----------------
NAMES = list("ABCDEFGHIJ"); N = 10; YR = 252; DEL = 3.0; K = 2; CASHV = 1e-6
LOAD = np.array([[1.10, .6, -.2], [.95, .5, .3], [1.25, -.4, .5], [.80, -.3, -.6], [1.00, .2, .8],
                 [.70, -.7, .1], [1.30, .8, .4], [.90, .1, -.7], [1.05, -.6, -.3], [.75, .3, .2]])
SV = np.array([.18, .20, .26, .15, .22, .16, .30, .17, .24, .14])
FV = np.array([[.12, .05, .04], [.20, .07, .05]])            # factor vols: calm, stress
PREM = np.array([[.08, .015, .010], [-.20, .010, .020]])    # factor premia, a year
SVM = np.array([.85, 1.10])                                  # specific vol, scaled
TA = np.array([[.99, .01], [.04, .96]])                      # daily transitions
TPI = np.array([.8, .2])                                     # its stationary distribution
MU = np.array([LOAD @ PREM[k] for k in range(K)])            # annual, by regime
SIG = np.array([(LOAD * FV[k] ** 2) @ LOAD.T + np.diag((SV * SVM[k]) ** 2) for k in range(K)])

def sim(g, T):
    """T days: the hidden path first, then factor and specific shocks. Returns (states, returns)."""
    u = g.u(T); s = np.empty(T, dtype=int); s[0] = 0 if u[0] < TPI[0] else 1
    for t in range(1, T): p = s[t - 1]; s[t] = p if u[t] < TA[p, p] else 1 - p
    f = g.nrm(T * 3).reshape(T, 3); e = g.nrm(T * N).reshape(T, N)
    with np.errstate(all="ignore"):
        r = MU[s] / YR + (f * FV[s] / YR ** .5) @ LOAD.T + e * SV * SVM[s][:, None] / YR ** .5
    return s, r

# ---------- the hidden Markov model -------------------------------------------------
def chol(A): return np.linalg.cholesky(A)
def loglik(P, r):
    """T x K: log N(r_t; mu_k, S_k)"""
    n = r.shape[1]; out = np.empty((len(r), K))
    for k in range(K):
        C = chol(P["S"][k]); Si = np.linalg.inv(P["S"][k]); d = r - P["mu"][k]
        out[:, k] = -.5 * (n * math.log(2 * math.pi) + 2 * np.log(np.diag(C)).sum() + ((d @ Si) * d).sum(1))
    return out

def forward(P, L):
    """scaled forward pass: alpha_t = P(s_t | r_1..r_t). Also the scales and the log-likelihood."""
    mx = L.max(1); B = np.exp(L - mx[:, None]); T = len(L); al = np.empty((T, K)); c = np.empty(T)
    a = P["pi"] * B[0]; c[0] = a.sum(); al[0] = a / c[0]
    for t in range(1, T): a = (al[t - 1] @ P["A"]) * B[t]; c[t] = a.sum(); al[t] = a / c[t]
    return al, c, B, np.log(c).sum() + mx.sum()

def backward(P, B, c):
    T = len(B); be = np.ones((T, K))
    for t in range(T - 2, -1, -1): be[t] = P["A"] @ (B[t + 1] * be[t + 1]) / c[t + 1]
    return be

def smooth(P, r):
    L = loglik(P, r); al, c, B, ll = forward(P, L); be = backward(P, B, c); g = al * be
    return g / g.sum(1)[:, None]

def mstep(r, G):
    w = G.sum(0); n = r.shape[1]; mu = np.empty((K, n)); S = np.empty((K, n, n))
    for k in range(K):
        mu[k] = G[:, k] @ r / w[k]; d = r - mu[k]
        S[k] = (d * G[:, k][:, None]).T @ d / w[k] + 1e-12 * np.eye(n)
    return mu, S

def init(r):
    """a start that knows nothing: the 20% of days with the largest average move are 'stress'"""
    a = np.abs(r.mean(1)); thr = np.sort(a)[int(math.floor(.8 * len(a)))]; g1 = (a > thr).astype(float)
    mu, S = mstep(r, np.c_[1 - g1, g1])
    return dict(pi=np.array([.5, .5]), A=np.array([[.95, .05], [.05, .95]]), mu=mu, S=S)

def em(r, maxit=400, tol=1e-4):
    """Baum-Welch. Returns the fitted model, ordered so that state 0 is the calmer, and the log-likelihood path."""
    P = init(r); lls = []
    for it in range(maxit):
        L = loglik(P, r); al, c, B, ll = forward(P, L); be = backward(P, B, c)
        G = al * be; G = G / G.sum(1)[:, None]
        Xi = P["A"] * (al[:-1].T @ (B[1:] * be[1:] / c[1:, None]))
        mu, S = mstep(r, G)
        P = dict(pi=G[0], A=Xi / Xi.sum(1)[:, None], mu=mu, S=S); lls.append(ll)
        if it > 0 and lls[-1] - lls[-2] < tol: break
    if np.trace(P["S"][0]) > np.trace(P["S"][1]):
        o = [1, 0]; P = dict(pi=P["pi"][o], A=P["A"][np.ix_(o, o)], mu=P["mu"][o], S=P["S"][o])
    P["n"] = smooth(P, r).sum(0)                                 # effective days in each regime
    return P, np.array(lls)

def viterbi(P, L):
    lA = np.log(P["A"]); d = np.log(P["pi"]) + L[0]; T = len(L); psi = np.zeros((T, K), dtype=int)
    for t in range(1, T):
        M = d[:, None] + lA; psi[t] = M.argmax(0); d = L[t] + M.max(0)
    s = np.empty(T, dtype=int); s[-1] = d.argmax()
    for t in range(T - 1, 0, -1): s[t - 1] = psi[t][s[t]]
    return s

def upd(P, p, x):
    """one bar, streaming: the filter's update, for a tickerplant subscriber"""
    l = loglik(P, x[None, :])[0]; a = (p @ P["A"]) * np.exp(l - l.max()); return a / a.sum()

# ---------- from regime probabilities to the optimiser's inputs ----------------------
def mix(P, p):
    """annual mean and covariance of tomorrow's return under regime probabilities p, cash appended"""
    p = np.atleast_2d(p); D = len(p); n = P["mu"].shape[1]
    m = p @ P["mu"]
    S = np.einsum("dk,kij->dij", p, P["S"] + np.einsum("ki,kj->kij", P["mu"], P["mu"])) - np.einsum("di,dj->dij", m, m)
    mu = np.zeros((D, n + 1)); mu[:, :n] = YR * m
    Sg = np.zeros((D, n + 1, n + 1)); Sg[:, :n, :n] = YR * S; Sg[:, n, n] = CASHV
    return mu, Sg

def qp(del_, mu, Sig):
    """max w'mu - del/2 w'Sig w, 1'w = 1, w >= 0, by pivoting on which names are held.
    The q side asks OSQP the same question. Every answer is checked against the KKT conditions."""
    mu = np.atleast_2d(mu); D, n = mu.shape; Q = del_ * np.broadcast_to(Sig, (D, n, n))
    act = np.ones((D, n), bool); W = np.zeros((D, n)); todo = np.arange(D)
    best = np.full(D, n + 1); tries = np.full(D, 3)
    for it in range(400):
        a = act[todo]; Kk = np.zeros((len(todo), n + 1, n + 1))
        Kk[:, :n, :n] = Q[todo] * (a[:, :, None] & a[:, None, :]); ii = np.arange(n)
        Kk[:, ii, ii] += ~a; Kk[:, :n, n] = a; Kk[:, n, :n] = a
        b = np.c_[mu[todo] * a, np.ones(len(todo))]
        x = np.linalg.solve(Kk, b[..., None])[..., 0]; w, lam = x[:, :n] * a, x[:, n]
        red = np.einsum("dij,dj->di", Q[todo], w) - mu[todo] + lam[:, None]
        bad = (a & (w < -1e-12)) | (~a & (red < -1e-12)); nb = bad.sum(1); ok = nb == 0
        W[todo[ok]] = w[ok]; keep = ~ok
        if not keep.any(): break
        t, bad, nb, a = todo[keep], bad[keep], nb[keep], a[keep]
        imp = nb < best[t]; best[t] = np.where(imp, nb, best[t]); tries[t] = np.where(imp, 3, tries[t] - 1)
        one = np.zeros_like(bad); one[np.arange(len(t)), n - 1 - bad[:, ::-1].argmax(1)] = True
        act[t] = a ^ np.where((tries[t] >= 0)[:, None], bad, one); todo = t
    else: raise RuntimeError("qp: pivoting did not finish")
    W = np.maximum(W, 0); return W * (W > 1e-7)
def qt(p, x): return np.sort(x, 0)[np.floor(np.atleast_1d(p) * len(x)).astype(int)]
def solve_mix(P, p): mu, S = mix(P, p); return qp(DEL, mu, S)

# ---------- portfolio arithmetic -----------------------------------------------------
def sharpe(x): s = x.std(ddof=1); return YR ** .5 * x.mean() / s if s > 0 else 0.
def maxdd(x): w = np.cumprod(1 + x); return (1 - w / np.maximum.accumulate(w)).max()
def eqw(P, k):
    """an equal-weighted book of the ten in regime k: annual mean, annual vol"""
    w = np.full(N, .1); return YR * w @ P["mu"][k], math.sqrt(YR * w @ P["S"][k] @ w)

# ---------- Lab A4: a model with two free numbers ----------------------------------
def P2(x, a, v):
    """one series; both means at its average; both states stay with probability a; free: the two volatilities"""
    mu = x.mean(); return dict(pi=np.array([.5, .5]), A=np.array([[a, 1 - a], [1 - a, a]]),
                               mu=np.array([[mu], [mu]]), S=np.array([[[v[0] * v[0]]], [[v[1] * v[1]]]]))
def ll2(x, a, s0, s1):
    """the log-likelihood at many pairs (s0, s1) at once"""
    d = x - x.mean(); p0 = np.full(len(s0), .5); p1 = p0.copy(); l = np.zeros(len(s0))
    for dd in d:
        e = .5 * dd * dd
        u0 = (p1 + a * (p0 - p1)) * (np.exp(-(e / (s0 * s0))) / s0)
        u1 = (p0 + a * (p1 - p0)) * (np.exp(-(e / (s1 * s1))) / s1)
        c = u0 + u1; p0 = u0 / c; p1 = u1 / c; l += np.log(c)
    return l - .5 * len(x) * math.log(2 * math.pi)
def vstep(x, a, v):
    G = smooth(P2(x, a, v), x[:, None]); d2 = (x - x.mean()) ** 2
    return np.sqrt(d2 @ G / G.sum(0))
def vpath(x, a, v0, n):
    V = [np.asarray(v0, float)]
    for _ in range(n): V.append(vstep(x, a, V[-1]))
    return np.array(V)

# ---------- Lab B3: the plan: H periods ahead, a cost for every change -----------------
def qpm(G, c, H):
    """min 1/2 x'Gx - c'x, each of H blocks of x summing to 1, x >= 0, batched; exact, by pivoting as qp does"""
    D, Nn = c.shape; blk = np.repeat(np.arange(H), Nn // H); E = (blk[None, :] == np.arange(H)[:, None]).astype(float)
    act = np.ones((D, Nn), bool); X = np.zeros((D, Nn)); todo = np.arange(D); best = np.full(D, Nn + 1); tries = np.full(D, 3)
    for it in range(500):
        a = act[todo]; K = np.zeros((len(todo), Nn + H, Nn + H)); ii = np.arange(Nn)
        K[:, :Nn, :Nn] = G[todo] * (a[:, :, None] & a[:, None, :]); K[:, ii, ii] += ~a
        K[:, :Nn, Nn:] = E.T[None] * a[:, :, None]; K[:, Nn:, :Nn] = E[None] * a[:, None, :]
        b = np.c_[c[todo] * a, np.ones((len(todo), H))]
        x = np.linalg.solve(K, b[..., None])[..., 0]; w, lam = x[:, :Nn] * a, x[:, Nn:]
        red = np.einsum("dij,dj->di", G[todo], w) - c[todo] + lam[:, blk]
        bad = (a & (w < -1e-12)) | (~a & (red < -1e-12)); nb = bad.sum(1); ok = nb == 0
        X[todo[ok]] = w[ok]; keep = ~ok
        if not keep.any(): break
        t, bad, nb, a = todo[keep], bad[keep], nb[keep], a[keep]
        imp = nb < best[t]; best[t] = np.where(imp, nb, best[t]); tries[t] = np.where(imp, 3, tries[t] - 1)
        one = np.zeros_like(bad); one[np.arange(len(t)), Nn - 1 - bad[:, ::-1].argmax(1)] = True
        act[t] = a ^ np.where((tries[t] >= 0)[:, None], bad, one); todo = t
    else: raise RuntimeError("qpm: pivoting did not finish")
    X = np.maximum(X, 0); return X * (X > 1e-7)
def planG(Ss, kap):
    """the plan's quadratic: blocks DEL*Sigma_h + kap*I (2*kap where a later period follows), -kap*I between neighbours"""
    D, H, n, _ = Ss.shape; G = np.zeros((D, H * n, H * n)); I = np.eye(n)
    for h in range(H):
        s = slice(h * n, (h + 1) * n); G[:, s, s] = DEL * Ss[:, h] + kap * I * (1 + (h < H - 1))
        if h + 1 < H: s2 = slice((h + 1) * n, (h + 2) * n); G[:, s, s2] = -kap * I; G[:, s2, s] = -kap * I
    return G
def plan(mus, Ss, wprev, kap):
    """max sum_h w_h'mu_h - DEL/2 w_h'Sigma_h w_h - kap/2 |w_h - w_(h-1)|^2, w_(-1) the book now held; returns the first period's book"""
    H = mus.shape[1]; n = mus.shape[2]; c = mus.reshape(len(mus), -1).copy(); c[:, :n] += kap * wprev
    return qpm(planG(Ss, kap), c, H)[:, :n]
B3RULES = ["static", "filter", "cost", "decay", "regime"]; KAP, HP, DECAY, BPS = 1.0, 3, .7, .002
def b3inputs(W_, j, rule):
    """the moments each period of the plan sees: one period; three with alpha fading by 0.7; three with the regime forecast"""
    P = W_["P"]; al = W_["al"][W_["ts"][j]]
    if rule == "cost": return [mix(P, al @ P["A"])]
    if rule == "decay": mu, S = mix(P, al @ P["A"]); return [(mu * DECAY ** h, S) for h in range(HP)]
    return [mix(P, al @ np.linalg.matrix_power(P["A"], 1 + h * STEP)) for h in range(HP)]
def b3run(WS, rule):
    D = len(WS); J = len(WS[0]["ts"]); wp = np.zeros((D, N + 1)); wp[:, N] = 1; Wb = np.zeros((D, J, N + 1))
    for j in range(J):
        ins = [b3inputs(W_, j, rule) for W_ in WS]
        mus = np.array([[m_[0][0] for m_ in x] for x in ins]); Ss = np.array([[m_[1][0] for m_ in x] for x in ins])
        wp = plan(mus, Ss, wp, KAP); Wb[:, j] = wp
    return Wb
def b3score(W_, Wb):
    """gross and net Sharpe (BPS a unit traded, paid on the first day of the week), turnover a year, cash on stressed and calm days"""
    R = np.c_[W_["r"], np.zeros(len(W_["r"]))][TIN:]; Wd = np.repeat(Wb, STEP, 0); x = (Wd * R).sum(1)
    tr = np.abs(np.diff(Wb[:, :N], axis=0)).sum(1); cost = np.zeros(len(x)); cost[STEP::STEP] = BPS * tr   # the ten names: cash is the other side
    st = W_["s"][TIN:]
    return dict(gross=sharpe(x), net=sharpe(x - cost), to=tr.sum() / (TOUT / YR), cashS=Wd[st == 1, N].mean(), cashC=Wd[st == 0, N].mean(), x=x - cost)

# ---------- Lab A5: what the memory is worth -------------------------------------------
A5RULES = ["filter", "gmm", "vol"]
def detectors(W_):
    """three readings of the state, each from data up to the day itself: the filter (with memory), the same
    densities with A's rows set to pi (a Gaussian mixture, no memory), and a trailing volatility above its
    in-sample 80th percentile. Returns P(stress) for each day and the threshold."""
    P, L, r = W_["P"], W_["L"], W_["r"]; a = P["A"]; pi = np.array([a[1, 0], a[0, 1]]) / (a[0, 1] + a[1, 0])
    B = pi * np.exp(L - L.max(1)[:, None]); g = B / B.sum(1)[:, None]
    x = r[:, :N].mean(1); v = np.array([x[max(0, t - 20):t + 1].std() for t in range(len(x))])
    thr = np.sort(v[20:TIN])[int(math.floor(.8 * (TIN - 20)))]
    return dict(filter=W_["al"][:, 1], gmm=g[:, 1], vol=(v > thr).astype(float)), thr
def calls(p, st):
    """accuracy, lag into stress, spells missed, false-alarm days and flips a year, on the test decade"""
    c = (p > .5).astype(int); sw = np.where((st[1:] == 1) & (st[:-1] == 0))[0] + 1; lags = []
    for t in sw:
        h = np.where(c[t:t + 26] == 1)[0]
        if len(h): lags.append(h[0])
    return dict(acc=(c == st).mean(), lags=lags, nsw=len(sw), fa=((c == 1) & (st == 0)).sum() / (TOUT / YR), flip=(np.diff(c) != 0).sum() / (TOUT / YR))

RULES = ["static", "filter", "smoother", "oracle"]
TIN, TOUT, STEP, NW = 2520, 2520, 5, 20
def world(w):
    """one world: 20 years, fitted on the first ten, traded weekly through the second ten"""
    s, r = sim(Rng(100 + w), TIN + TOUT); P, lls = em(r[:TIN])
    L = loglik(P, r); al, c, B, llf = forward(P, L); be = backward(P, B, c); gm = al * be; gm /= gm.sum(1)[:, None]
    ts = TIN - 1 + STEP * np.arange(TOUT // STEP)                 # decision days: after the close
    pf = al[ts] @ P["A"]                                           # tomorrow's regime, from today's filter
    X = r[:TIN]; ms = X.mean(0); d = X - ms; Ss = d.T @ d / (TIN - 1)
    mu0 = np.r_[YR * ms, 0]; S0 = np.zeros((N + 1, N + 1)); S0[:N, :N] = YR * Ss; S0[N, N] = CASHV
    Wo = solve_mix(P, np.eye(K) @ P["A"])                          # one book per known state
    Wt = dict(static=np.repeat(qp(DEL, mu0, S0), len(ts), 0), filter=solve_mix(P, pf),
              smoother=solve_mix(P, gm[ts + 1]), oracle=Wo[s[ts]])
    R = np.c_[r, np.zeros(len(r))]; out = {}
    for k in RULES:
        W = np.repeat(Wt[k], STEP, 0); x = (W * R[TIN:]).sum(1); dw = np.abs(np.diff(Wt[k][:, :N], axis=0)).sum()   # the ten names: cash is the other side
        out[k] = dict(ret=YR * x.mean(), vol=YR ** .5 * x.std(ddof=1), sr=sharpe(x), dd=maxdd(x),
                      to=dw / (TOUT / YR), cash=Wt[k][:, N].mean(), x=x)
    return dict(s=s, r=r, P=P, lls=lls, llf=llf, al=al, gm=gm, ts=ts, pf=pf, W=Wt, out=out, L=L)

def csv(name, cols, rows):
    with open(os.path.join(BENCH, name + ".csv"), "w") as f:
        f.write(",".join(cols) + "\n")
        for r in rows: f.write(",".join(x if isinstance(x, str) else repr(float(x)) for x in r) + "\n")

def main():
    os.makedirs(BENCH, exist_ok=True); E = []; NUMX = []
    def put(k, v, tol): E.append((k, float(v) + 0., float(tol)))
    t0 = time.time(); WS = [world(w) for w in range(NW)]; w0 = WS[0]; P = w0["P"]; s, r = w0["s"], w0["r"]
    print(f"20 worlds: {time.time() - t0:.1f}s")

    # A1: what Baum-Welch gets back
    lls = w0["lls"]; put("a1.iters", len(lls), 2); put("a1.ll", lls[-1], 1e-3)
    put("a1.mono", float((np.diff(lls) > -1e-6).all()), 0)
    put("a1.A00", P["A"][0, 0], 1e-6); put("a1.A11", P["A"][1, 1], 1e-6)
    put("a1.dur0", 1 / (1 - P["A"][0, 0]), 1e-3); put("a1.dur1", 1 / (1 - P["A"][1, 1]), 1e-3)
    put("a1.share1", P["n"][1] / TIN, 1e-6); put("a1.share1t", (s[:TIN] == 1).mean(), 0)
    T_ = dict(mu=MU / YR, S=SIG / YR)
    for k, tag in ((0, "C"), (1, "S")):
        m, v = eqw(P, k); mt, vt = eqw(T_, k)
        put(f"a1.mkt{tag}", m, 1e-6); put(f"a1.vol{tag}", v, 1e-6); put(f"a1.mkt{tag}t", mt, 1e-12); put(f"a1.vol{tag}t", vt, 1e-12)
    X = r[:TIN]; mu1 = X.mean(0); d = X - mu1; S1 = d.T @ d / TIN
    ll1 = -.5 * (TIN * N * math.log(2 * math.pi) + TIN * np.linalg.slogdet(S1)[1] + TIN * N)
    k1, k2 = N + N * (N + 1) / 2, 2 * (N + N * (N + 1) / 2) + 3
    b1, b2 = -2 * ll1 + k1 * math.log(TIN), -2 * lls[-1] + k2 * math.log(TIN)
    put("a1.bic1", b1, 1e-3); put("a1.bic2", b2, 1e-3); put("a1.dbic", b1 - b2, 1e-3)
    Y = r[TIN:]; dY = Y - mu1; S1i = np.linalg.inv(S1)                 # the next ten years, scored by each model
    o1 = -.5 * (TOUT * N * math.log(2 * math.pi) + TOUT * np.linalg.slogdet(S1)[1] + ((dY @ S1i) * dY).sum())
    o2 = w0["llf"] - forward(P, w0["L"][:TIN])[3]
    put("a1.oos1", o1, 1e-3); put("a1.oos2", o2, 1e-3); put("a1.doos", o2 - o1, 1e-3)
    rows = [("A00", .99, P["A"][0, 0]), ("A11", .96, P["A"][1, 1]), ("share1", .2, P["n"][1] / TIN)]
    for k, tag in ((0, "calm"), (1, "stress")):
        m, v = eqw(P, k); mt, vt = eqw(T_, k); rows += [(f"mkt.{tag}", mt, m), (f"vol.{tag}", vt, v)]
        vn = np.sqrt(YR * np.diag(P["S"][k])); rows += [(f"name{n}.{tag}", math.sqrt(SIG[k][i, i]), vn[i]) for i, n in enumerate(NAMES)]
    csv("a1_fit", ["param", "truth", "fitted"], [(a, b, c) for a, b, c in rows])
    csv("a1_ll", ["iter", "ll"], [(i + 1, v) for i, v in enumerate(lls)])

    # A2: filter, smoother, Viterbi, scored against the true path (in sample)
    al, gm = w0["al"][:TIN], w0["gm"][:TIN]; sv = viterbi(P, w0["L"][:TIN]); st = s[:TIN]
    put("a2.accF", ((al[:, 1] > .5) == st).mean(), 0); put("a2.accS", ((gm[:, 1] > .5) == st).mean(), 0)
    put("a2.accV", (sv == st).mean(), 0)
    sw = np.where((st[1:] == 1) & (st[:-1] == 0))[0] + 1; lagF, lagS = [], []
    for t in sw:
        for arr, lag in ((al[:, 1], lagF), (gm[:, 1], lagS)):
            hit = np.where(arr[t:t + 26] > .5)[0]
            if len(hit): lag.append(hit[0])
    put("a2.nsw", len(sw), 0); put("a2.lagF", np.mean(lagF), 1e-9); put("a2.lagS", np.mean(lagS), 1e-9)
    put("a2.missF", len(sw) - len(lagF), 0)
    put("a2.fpF", ((al[:, 1] > .5) & (st == 0)).sum(), 0); put("a2.fnF", ((al[:, 1] <= .5) & (st == 1)).sum(), 0)
    put("a2.vitSw", (np.diff(sv) != 0).sum(), 0); put("a2.trueSw", (np.diff(st) != 0).sum(), 0)
    put("a2.filtSw", (np.diff((al[:, 1] > .5).astype(int)) != 0).sum(), 0)
    t1 = sw[sw > 300][0]; ix = np.arange(t1 - 60, t1 + 140); cm = np.cumsum(np.log1p(r[:, :N].mean(1)))
    csv("a2_path", ["day", "state", "filt", "smooth", "vit", "mkt"], [(i, st[i], al[i, 1], gm[i, 1], sv[i], cm[i] - cm[ix[0]]) for i in ix])
    put("a2.t1", t1, 0)

    # A3: weights as the stress probability runs from 0 to 1
    PT = dict(pi=TPI, A=TA, mu=MU / YR, S=SIG / YR)                     # the grid under the true model
    ps = np.round(np.arange(21) * .05, 2); Wg = solve_mix(PT, np.c_[1 - ps, ps])
    Wf = solve_mix(P, np.c_[1 - ps, ps]); put("a3.fitCash100", Wf[-1, N], 1e-5); put("a3.fitCash50", Wf[10, N], 1e-5)
    put("a3.fitPos", (P["mu"][1] > 0).sum(), 0); put("a3.fitMuSd", (YR * P["mu"][1] - MU[1]).std(ddof=1), 1e-6)
    csv("a3_weights", ["p"] + NAMES + ["CASH"], [[p] + list(w) for p, w in zip(ps, Wg)])
    for p_, tag in ((0, "0"), (.25, "25"), (.5, "50"), (1, "100")): put(f"a3.cash{tag}", Wg[list(ps).index(p_), N], 1e-5)
    put("a3.pHalf", ps[np.argmax(Wg[:, N] > .5)], 0); put("a3.pAll", ps[np.argmax(Wg[:, N] > .999)], 0)
    m = .5 * PT["mu"][0] + .5 * PT["mu"][1]; Bt = .5 * np.outer(PT["mu"][0] - m, PT["mu"][0] - m) + .5 * np.outer(PT["mu"][1] - m, PT["mu"][1] - m)
    Wi = .5 * PT["S"][0] + .5 * PT["S"][1]; rb = np.trace(Bt) / np.trace(Wi)
    for H in (1, 21, 252): put(f"a3.betw{H}", rb * H, 1e-6)

    # A4: two free numbers, the two volatilities: the landscape Baum-Welch climbs
    x = r[:TIN, :N].mean(1); a = .98; q = np.sqrt(252.); sb = math.sqrt(((x - x.mean()) ** 2).mean())
    gd = (.08 + .0025 * np.arange(57)) / q; S0 = np.repeat(gd, 57); S1 = np.tile(gd, 57); Ls = ll2(x, a, S0, S1)
    csv("a4_surface", ["s0", "s1", "ll"], zip(q * S0, q * S1, Ls))
    st = [np.array([.09, .21]) / q, np.array([.21, .09]) / q, np.array([.21, .21]) / q, (q * sb + np.array([-5e-6, 5e-6])) / q]
    V = [vpath(x, a, v, 30) for v in st]; Lp = [ll2(x, a, v[:, 0], v[:, 1]) for v in V]
    csv("a4_paths", ["path", "step", "s0", "s1", "ll"], [(p, k, q * V[i][k, 0], q * V[i][k, 1], Lp[i][k]) for i, p in enumerate("ABCD") for k in range(31)])
    top = Lp[0][-1]; ps = ll2(x, a, np.array([sb]), np.array([sb]))[0]; sep = np.abs(V[3][:, 0] - V[3][:, 1])
    put("a4.peak0", q * V[0][-1, 0], 1e-7); put("a4.peak1", q * V[0][-1, 1], 1e-7); put("a4.sbar", q * sb, 1e-12)
    put("a4.top", top, 1e-6); put("a4.gap", top - ps, 1e-6); put("a4.gainD1", Lp[3][1] - Lp[3][0], 1e-9)
    put("a4.sepStop", 100 * q * sep[1], 1e-8); put("a4.grow", sep[3] / sep[2], 1e-4)
    put("a4.escD", np.argmax(100 * q * sep > 1), 0); put("a4.topD", np.argmax(top - Lp[3] < .01), 0); put("a4.topA", np.argmax(top - Lp[0] < .01), 0)
    put("a4.gridGap", top - Ls.max(), 1e-6); put("a4.floor", top - Ls.min(), 1e-6)

    # B1: four rules over twenty worlds, ten years out of sample each
    rowsw = [(w, k, *[WS[w]["out"][k][m_] for m_ in ("ret", "vol", "sr", "dd", "to", "cash")]) for w in range(NW) for k in RULES]
    csv("b1_worlds", ["world", "rule", "ret", "vol", "sharpe", "maxdd", "turnover", "cash"], [(str(w), k, *v) for w, k, *v in rowsw])
    for k in RULES:
        for m_ in ("ret", "vol", "sr", "dd", "to", "cash"): put(f"b1.{m_}.{k}", np.mean([W_["out"][k][m_] for W_ in WS]), 1e-5)
    for a, b in (("filter", "static"), ("smoother", "filter"), ("oracle", "filter")):
        q = np.array([W_["out"][a]["sr"] - W_["out"][b]["sr"] for W_ in WS]); put(f"b1.d.{a}", q.mean(), 1e-5); put(f"b1.se.{a}", q.std(ddof=1) / NW ** .5, 1e-5)
        put(f"b1.win.{a}", (q > 0).sum(), 0)
    q = np.array([W_["out"]["filter"]["sr"] - W_["out"]["static"]["sr"] for W_ in WS]); wm = int(np.argmin(np.abs(q - q.mean())))
    put("b1.pathWorld", wm, 0); Wm = WS[wm]; o = Wm["out"]; pf = Wm["pf"]; days = np.arange(TOUT)
    wl = {k: np.cumprod(1 + o[k]["x"]) for k in RULES}; pd_ = np.repeat(pf[:, 1], STEP); sd = Wm["s"][TIN:]
    csv("b1_path", ["day"] + RULES + ["pStress", "state"], [(i, *[wl[k][i] for k in RULES], pd_[i], sd[i]) for i in days])

    # B3: the plan: costs, and the regime forecast over three periods
    t0 = time.time(); B3 = {k: [W_["W"][k] for W_ in WS] if k in ("static", "filter") else b3run(WS, k) for k in B3RULES}
    S3 = {k: [b3score(W_, B3[k][w]) for w, W_ in enumerate(WS)] for k in B3RULES}; print(f"B3: {time.time() - t0:.1f}s")
    csv("b3_worlds", ["world", "rule", "gross", "net", "turnover", "cashStress", "cashCalm"],
        [(str(w), k, S3[k][w]["gross"], S3[k][w]["net"], S3[k][w]["to"], S3[k][w]["cashS"], S3[k][w]["cashC"]) for w in range(NW) for k in B3RULES])
    for k in B3RULES:
        for m_ in ("gross", "net", "to", "cashS", "cashC"): put(f"b3.{m_}.{k}", np.mean([s_[m_] for s_ in S3[k]]), 1e-4)
    for a, b in (("cost", "filter"), ("regime", "cost"), ("regime", "decay"), ("decay", "cost"), ("cost", "static"), ("filter", "static")):
        q = np.array([S3[a][w]["net"] - S3[b][w]["net"] for w in range(NW)])
        put(f"b3.d.{a}.{b}", q.mean(), 1e-4); put(f"b3.se.{a}.{b}", q.std(ddof=1) / NW ** .5, 1e-4); put(f"b3.win.{a}.{b}", (q > 0).sum(), 0)
    Wm = WS[wm]; st = Wm["s"][TIN:]; sw = np.where((st[1:] == 1) & (st[:-1] == 0))[0] + 1; t1 = sw[sw > 250][0]; ix = np.arange(t1 - 40, t1 + 120)
    cw = {k: np.repeat(np.asarray(B3[k][wm]), STEP, 0)[:, N] for k in B3RULES}
    csv("b3_path", ["day", "state"] + B3RULES, [(i, st[i], *[cw[k][i] for k in B3RULES]) for i in ix]); put("b3.t1", t1, 0)

    # A5: the filter against a memoryless mixture and a volatility threshold, on the twenty test decades
    A5 = {k: [] for k in A5RULES}; S5 = {k: [] for k in A5RULES}; thrs = []
    for W_ in WS:
        dp, thr = detectors(W_); thrs.append(thr); P5 = W_["P"]; ts5 = W_["ts"]; st5 = W_["s"][TIN:]
        for k in A5RULES:
            A5[k].append(calls(dp[k][TIN:], st5))
            if k == "filter": Wb = W_["W"]["filter"]
            else: Wb = solve_mix(P5, np.c_[1 - dp[k][ts5], dp[k][ts5]])
            S5[k].append(b3score(W_, Wb))
    for k in A5RULES:
        lags = [l for c in A5[k] for l in c["lags"]]; nsw = sum(c["nsw"] for c in A5[k])
        put(f"a5.acc.{k}", np.mean([c["acc"] for c in A5[k]]), 1e-9); put(f"a5.lag.{k}", np.mean(lags), 1e-9)
        put(f"a5.miss.{k}", 1 - len(lags) / nsw, 1e-9); put(f"a5.fa.{k}", np.mean([c["fa"] for c in A5[k]]), 1e-9)
        put(f"a5.flip.{k}", np.mean([c["flip"] for c in A5[k]]), 1e-9)
        for m_ in ("gross", "net", "to"): put(f"a5.{m_}.{k}", np.mean([s_[m_] for s_ in S5[k]]), 1e-4)
    for k in ("gmm", "vol"):
        q = np.array([S5["filter"][w]["net"] - S5[k][w]["net"] for w in range(NW)])
        put(f"a5.d.{k}", q.mean(), 1e-4); put(f"a5.se.{k}", q.std(ddof=1) / NW ** .5, 1e-4); put(f"a5.win.{k}", (q > 0).sum(), 0)
    put("a5.thr", YR ** .5 * np.mean(thrs), 1e-9)
    csv("a5_worlds", ["world", "rule", "acc", "lag", "fa", "flip", "gross", "net", "turnover"],
        [(str(w), k, A5[k][w]["acc"], np.mean(A5[k][w]["lags"]) if A5[k][w]["lags"] else float("nan"), A5[k][w]["fa"], A5[k][w]["flip"],
          S5[k][w]["gross"], S5[k][w]["net"], S5[k][w]["to"]) for w in range(NW) for k in A5RULES])
    dp, _ = detectors(w0); st5 = s[TIN:]; sw = np.where((st5[1:] == 1) & (st5[:-1] == 0))[0] + 1; t1 = sw[sw > 300][0]; ix = np.arange(t1 - 40, t1 + 120)
    csv("a5_path", ["day", "state"] + A5RULES, [(i, st5[i], *[dp[k][TIN + i] for k in A5RULES]) for i in ix]); put("a5.t1", t1, 0)

    # B2: how fast the regime is forgotten
    lam = P["A"][0, 0] + P["A"][1, 1] - 1; lt = TA[0, 0] + TA[1, 1] - 1; pi1 = (1 - P["A"][0, 0]) / (2 - P["A"][0, 0] - P["A"][1, 1])
    put("b2.lam", lam, 1e-6); put("b2.lamT", lt, 1e-12); put("b2.half", math.log(.5) / math.log(lam), 1e-4); put("b2.halfT", math.log(.5) / math.log(lt), 1e-9)
    put("b2.lam21", lam ** 21, 1e-6); put("b2.pi1", pi1, 1e-6); put("b2.days07", math.log(.7) / math.log(lam), 1e-4)
    hs = np.arange(121); csv("b2_decay", ["h", "fromStress", "fromCalm", "fromStressT", "fromCalmT"],
        [(h, pi1 + lam ** h * (1 - pi1), pi1 - lam ** h * pi1, .2 + lt ** h * .8, .2 - lt ** h * .2) for h in hs])

    # C1: error bars on a regime: the state drawn from the filter, each regime's mean from its posterior
    pf = w0["pf"]; jC = int(np.argmin(pf[:, 1])); jT = int(np.argmin(np.abs(pf[:, 1] - .5))); g = Rng(77); D = 1000; rows = []
    for j, tag in ((jC, "calm"), (jT, "trans")):
        u = g.u(D); z = g.nrm(D * N).reshape(D, N); k = (u < pf[j, 1]).astype(int)
        Ls = np.array([chol(P["S"][q] / P["n"][q]) for q in range(K)])
        md = P["mu"][k] + np.einsum("dij,dj->di", Ls[k], z)
        mu = np.zeros((D, N + 1)); mu[:, :N] = YR * md; Sg = np.zeros((D, N + 1, N + 1)); Sg[:, :N, :N] = YR * P["S"][k]; Sg[:, N, N] = CASHV
        Wd = qp(DEL, mu, Sg); pt = w0["W"]["filter"][j]; b = qt([.05, .95], Wd)
        rows += [(tag, nm, pt[i], Wd[:, i].mean(), b[0, i], b[1, i], (Wd[:, i] > .001).mean()) for i, nm in enumerate(NAMES + ["CASH"])]
        put(f"c1.p.{tag}", pf[j, 1], 1e-6); put(f"c1.allCash.{tag}", (Wd[:, N] > .99).mean(), 0)
        put(f"c1.width.{tag}", (b[1] - b[0]).mean(), 1e-5); put(f"c1.ptCash.{tag}", pt[N], 1e-5); put(f"c1.day.{tag}", STEP * j, 0)
        put(f"c1.stress.{tag}", k.mean(), 0)
    csv("c1_bands", ["date", "name", "point", "mean", "lo", "hi", "held"], rows)

    # C2: the filter one bar at a time
    p = w0["al"][TIN - 1]; on = np.empty((TOUT, K)); t0 = time.perf_counter()
    for t in range(TOUT): p = upd(P, p, r[TIN + t]); on[t] = p
    us = 1e6 * (time.perf_counter() - t0) / TOUT
    put("c2.maxdiff", np.abs(on - w0["al"][TIN:]).max(), 1e-12); NUMX.append(("c2.us", us))

    csv("expected", ["name", "val", "tol"], E); csv("numbers", ["name", "val"], [x[:2] for x in E] + NUMX)
    with open(os.path.join(BENCH, "engine.txt"), "w") as f: f.write(f"mirror.py (NumPy {np.__version__})\n")
    for k, v, _ in E: print(f"{k:16s} {v:.6g}")

if __name__ == "__main__": main()
