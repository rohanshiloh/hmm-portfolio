/ mcmc.q — Markov chain Monte Carlo in q. Chapter One: Metropolis–Hastings.
/ Everything is in log space: lp is log p(y|θ) + log p(θ), up to a constant.
/ Load: q mcmc.q        Then: \l models.q   for the labs' posteriors and data.

\d .mc

pi:acos -1

/ ---------- random numbers ------------------------------------------------
/ n standard normals, Box–Muller. 1-n?1f is in (0,1], so log never sees 0.
nrm:{n:ceiling x%2; u:1-n?1f; v:n?1f; r:sqrt -2*log u; t:2*pi*v; x#(r*cos t),r*sin t}

/ chi-square with x degrees of freedom (x an integer): a sum of squared normals
chi2:{g:nrm x; g wsum g}

/ one normal draw above zero, by rejection — fine while the mean is not far below 0
tn:{[m;sd] x:-1f; while[x<=0f; x:m+sd*first nrm 1]; x}

/ log-gamma, scalar: Stirling's series, shifted up to x>=7 for accuracy
lgam:{$[x<7f; .z.s[x+1]-log x; ((x-.5)*log x)-x-(.5*log 2*pi)+(1%12*x)-(1%360*x*x*x)-1%1260*x xexp 5]}
lbeta:{(lgam x)+(lgam y)-lgam x+y}

/ ---------- the model a sampler runs --------------------------------------
/ A model is a dictionary of three functions:
/   lp   θ             -> log p(y|θ) + log p(θ)
/   prop [j;x;z]       -> a proposal for component j, from its current value x and one N(0,1) draw z
/   lq   [j;x;y]       -> log q(x|y): log density of proposing x from y. 0 when q is symmetric.

/ random walk on every component: symmetric, so the Hastings term is zero
rwm:{[lp;sc] `lp`prop`lq!(lp;{[sc;j;x;z] x+sc[j]*z}[sc];{[j;x;y] 0f})}

/ multiplicative (log-normal) walk on the components in pos, random walk on the rest.
/ Not symmetric: q(x|y) ∝ 1/x, so lq is -log x on those components. hastings:0b drops it — Lab A1 shows the bias.
lnm:{[lp;sc;pos;hastings]
  `lp`prop`lq!(lp;
    {[sc;pos;j;x;z] $[j in pos; x*exp sc[j]*z; x+sc[j]*z]}[sc;pos];
    {[pos;h;j;x;y] $[h&j in pos; neg log x; 0f]}[pos;hastings])}

/ ---------- component-wise Metropolis–Hastings ----------------------------
/ The pseudo-code, line for line. upd1 is the body of the inner loop (u, propose, ratio, accept).
upd1:{[m;s;j;z;u]
  p:@[s`th;j;:;m[`prop][j;s[`th]j;z]];                          / θ*: θ with component j replaced
  lp:m[`lp] p;                                                  / log p(y|θ*) + log p(θ*)
  lr:(lp-s`lp)+m[`lq][j;s[`th]j;p j]-m[`lq][j;p j;s[`th]j];     / log r, Hastings term included
  $[(log u)<lr;                                                 / u < min(1,r)  ⇔  log u < log r
    `th`lp`acc!(p;lp;@[s`acc;j;+;1]);                           / accept: θj(i) = θ*j
    s]}                                                         / reject: θj(i) = θj(i-1)

/ one sweep: the inner loop, for j = 1..k, threading the state through the components
sweep:{[m;s;z;u] upd1[m]/[s;til count z;z;u]}

/ the outer loop, for i = 1..N. Returns N states: th (the draws), lp, acc (running accept counts)
mwg:{[m;th0;n] k:count th0; mwgz[m;th0;(n;k)#nrm n*k;(n;k)#1-(n*k)?1f]}

/ the same chain from draws you supply: Z an n×k matrix of N(0,1), U an n×k matrix in (0,1].
/ Lets another implementation (the PyKX check) be fed exactly the same randomness.
mwgz:{[m;th0;Z;U] sweep[m]\[`th`lp`acc!(th0;m[`lp] th0;(count th0)#0);Z;U]}

/ pilot run, then each component's step set to 2.4 x its posterior sd, then the real run
fit:{[lp;th0;sc0;n;b]
  p:mwg[rwm[lp;sc0];th0;b]; T:(b div 2)_p`th;
  sc:2.4*dev each flip T; sc:?[sc>0;sc;sc0];
  c:mwg[rwm[lp;sc];last T;n];
  `sc`acc`draws!(sc;(last c`acc)%n;c`th)}

/ ---------- block random-walk MH, keeping what it rejected ----------------
/ Each step records the proposal and its acceptance probability a = min(1,r): the weighted estimator needs both.
rw:{[lp;th0;sc;n]
  k:count th0; Z:(n;k)#nrm n*k; U:1-n?1f;
  st:{[lp;sc;s;z;u] p:s[`th]+sc*z; lpp:lp p; a:1f&exp lpp-s`lp;
     $[u<a; `th`lp`prop`a!(p;lpp;p;a); `th`lp`prop`a!(s`th;s`lp;p;a)]}[lp;sc];
  st\[`th`lp`prop`a!(th0;lp th0;th0;1f);Z;U]}

/ estimators of E[f(θ)] from a chain c of rw, started at th0
plain:{[f;c] avg f each c`th}
wr:{[f;th0;c] p0:(enlist th0),-1_c`th;                        / θ(i-1), the state each proposal was made from
  avg (c[`a]*f each c`prop)+(1-c`a)*f each p0}               / weighted: a f(θ*) + (1-a) f(θ(i-1))

/ ---------- multivariate pieces ---------------------------------------------
/ Cholesky factor: lower-triangular L with L Lᵀ = A, for a small symmetric positive-definite A
chol:{[A] n:count A; L:(n;n)#0f; j:0;
  while[j<n; i:j;
    while[i<n; v:A[i;j]-L[i;til j] wsum L[j;til j];
      L[i;j]:$[i=j;sqrt v;v%L[j;j]]; i+:1];
    j+:1];
  L}
covm:{[D] D:D-\:avg D; (flip[D] mmu D)%-1+count D}             / sample covariance of an n×k matrix of draws
eye:{`float${x=/:x} til x}                                      / k×k identity

/ ---------- independence sampler ------------------------------------------
/ Proposals ignore the current state: θ* ~ t_ν(μ, L Lᵀ). The Hastings term no longer cancels:
/ log r = [lp(θ*) − lq(θ*)] − [lp(θ) − lq(θ)], a ratio of importance weights w = p/q.
/ Every proposal is known up front, so all n log weights are computed at once; the chain is then a scan over indices.
lqt:{[mu;Li;nu;th] y:Li mmu th-mu; neg[.5*nu+count th]*log 1+(y wsum y)%nu}   / log t density, up to a constant
ind:{[lp;mu;L;nu;n]
  k:count mu; g:(n;nu)#nrm n*nu;                                / ν normals per draw for the χ² mixing variable
  P:(enlist mu),mu+/:(sqrt nu%sum each g*g)*L mmu/:(n;k)#nrm n*k;   / row 0 is the start, μ itself
  lw:(lp each P)-lqt[mu;inv L;nu] each P;                       / log importance weight of every candidate
  lu:0f,log 1-n?1f;
  ix:{[lw;lu;c;i] $[lu[i]<lw[i]-lw c;i;c]}[lw;lu]\[0;1+til n];  / accept: move to candidate i; reject: stay at c
  w:exp v-max v:1_lw;                                           / the n proposals' weights, scaled so the largest is 1
  `th`ix`acc`isEss!(P ix;ix;avg 1_differ 0,ix;((sum w)*sum w)%n*w wsum w)}   / isEss: (Σw)²/Σw², as a share of n
stick:{max deltas (where differ x),count x}                     / longest run without a move

/ ---------- block random walk, and adaptive Metropolis ---------------------
/ θ* = θ + L z, z ~ N(0, I): every parameter moves at once, along the shape L gives the step. Symmetric: no Hastings term.
bstep:{[lp;L;s;z;u] p:s[`th]+L mmu z; lpp:lp p;
  $[(log u)<lpp-s`lp; `th`lp`acc!(p;lpp;1+s`acc); s]}
brw:{[lp;th0;L;n] k:count th0; bstep[lp;L]\[`th`lp`acc!(th0;lp th0;0);(n;k)#nrm n*k;1-n?1f]}

/ Adaptive Metropolis (Haario, Saksman & Tamminen, 2001): the proposal learns the posterior's covariance.
/ nb batches of B steps; after each, Σ = (2.38²/k)·cov(the later half of the draws so far) + ε I, and L = chol Σ.
/ Dropping the earlier half forgets the walk in from the start, which would otherwise inflate Σ.
/ Then adaptation stops and the n kept draws come from one fixed kernel, so the ordinary MH guarantees hold.
am:{[lp;th0;sc0;B;nb;n]
  k:count th0; I:eye k;
  ad:{[lp;B;k;I;s] c:brw[lp;s`th;s`L;B]; h:s[`hist],c`th;
     `th`L`hist`accs!(last c`th;chol (I*1e-10)+((2.38*2.38)%k)*covm (count[h] div 2)_h;h;s[`accs],(last c`acc)%B)}[lp;B;k;I];
  s:ad/[nb;`th`L`hist`accs!(th0;sc0*I;();`float$())];
  c:brw[lp;s`th;s`L;n];
  `L`accs`acc`draws!(s`L;s`accs;(last c`acc)%n;c`th)}

/ ---------- diagnostics ---------------------------------------------------
qt:{[p;x] (asc x) floor p*count x}                              / empirical quantile(s)
ess:{n:count x; x:x-avg x; v:x wsum x;                          / effective sample size,
  r:({[x;k](k _ x) wsum neg[k]_x}[x] each 1+til 200&n-1)%v;     / autocorrelations to the first non-positive
  n%1+2*sum ((r<=0)?1b)#r}
rhat:{[chs] n:count first chs;                                  / Gelman–Rubin, classical and unsplit: chains of one parameter
  W:avg svar each chs; B:n*svar avg each chs;
  sqrt ((((n-1)%n)*W)+B%n)%W}
rhatSplit:{[chs] h:(count first chs) div 2; rhat raze {[h;c](h#c;neg[h]#c)}[h] each chs}   / split R-hat: each chain halved
summ:{[nm;D] C:flip D;
  ([] param:nm; mean:avg each C; sd:dev each C;
      q025:qt[.025] each C; q50:qt[.5] each C; q975:qt[.975] each C; ess:ess each C)}
acf:{[x;L] x:x-avg x; v:x wsum x; ({[x;k](k _ x) wsum neg[k]_x}[x] each 1+til L)%v}   / autocorrelation, lags 1..L
run:{(sums x)%1+til count x}                                    / running mean, for convergence charts
burn:{[b;c] b _ c}
thin:{[k;c] c k*til (count c) div k}

\d .
