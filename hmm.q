/ hmm.q — portfolios with a hidden state  (.hm namespace)
/ Returns switch between a calm regime and a stressed one that nobody announces. This file fits the
/ switching by Baum–Welch, filters it day by day, turns regime probabilities into the optimiser's μ and Σ,
/ and solves through OSQP.
/ Load: q hmm.q      Needs mcmc.q (Chapter One: .mc.chol, .mc.eye, .mc.qt) and qp.q (Weights in Motion's
/ OSQP loader), both copied here unchanged, and the shim ~/Code/port-opt-stack/c/qosqp.so, built by its setup.sh.
/ Defined from the root with explicit .hm. names, for KDB-X, like qp.q.

if[not `mc in key `; system"l mcmc.q"];
if[not count getenv`QOSQP; `QOSQP setenv getenv[`HOME],"/Code/port-opt-stack/c/qosqp"];
if[not `qp in key `; system"l qp.q"];

/ ── a random stream Python can follow (as in Weights with Error Bars) ─────────
/ Park-Miller: x -> 16807 x mod 2^31-1, in blocks of 4096. mirror.py runs the same stream.
.hm.m31:2147483647;
.hm.mul:{[x;c] h:c div 65536; l:c-65536*h; ((65536*(x*h) mod .hm.m31)+x*l) mod .hm.m31};
.hm.pw:1_{.hm.mul[x;16807]}\[4096;1];                              / 16807^1 .. 16807^4096
.hm.ab:last .hm.pw;
.hm.s:42;                                                        / the state; set it to seed
.hm.u:{[n] k:ceiling n%4096;
  r:n#raze .hm.mul[;.hm.ab]\[k-1;.hm.mul[.hm.pw;.hm.s]];
  .hm.s::last r; r%.hm.m31};
.hm.nrm:{[n] h:ceiling n%2; u:.hm.u h; v:.hm.u h; r:sqrt -2*log u; t:2*.mc.pi*v; n#(r*cos t),r*sin t};

/ ── the known truth: ten names, three factors, two regimes, annual units ───────
.hm.NM:`A`B`C`D`E`F`G`H`I`J; .hm.YR:252f; .hm.DEL:3f; .hm.CASHV:1e-6;
.hm.LOAD:(1.10 0.6 -0.2;0.95 0.5 0.3;1.25 -0.4 0.5;0.80 -0.3 -0.6;1.00 0.2 0.8;
          0.70 -0.7 0.1;1.30 0.8 0.4;0.90 0.1 -0.7;1.05 -0.6 -0.3;0.75 0.3 0.2);
.hm.SV:0.18 0.20 0.26 0.15 0.22 0.16 0.30 0.17 0.24 0.14;
.hm.FV:(0.12 0.05 0.04;0.20 0.07 0.05);                            / factor vols: calm; stress
.hm.PREM:(0.08 0.015 0.010;-0.20 0.010 0.020);                     / factor premia, a year
.hm.SVM:0.85 1.10;                                               / specific vol, scaled by regime
.hm.TA:(0.99 0.01;0.04 0.96); .hm.TPI:0.8 0.2;                    / daily transitions; their stationary law
.hm.MU:.hm.LOAD mmu/: .hm.PREM;
.hm.SIG:{((.hm.LOAD*\:f*f:.hm.FV x) mmu flip .hm.LOAD)+(s*s:.hm.SV*.hm.SVM x)*.mc.eye 10} each 0 1;

/ T days: the hidden path first, then factor and specific shocks
.hm.sim:{[T] u:.hm.u T; s0:$[u[0]<.hm.TPI 0;0;1];
  s:s0,{[A;s;u] $[u<A[s;s];s;1-s]}[.hm.TA]\[s0;1_u];
  f:(T;3)#.hm.nrm T*3; e:(T;10)#.hm.nrm T*10; q:sqrt .hm.YR;
  `s`r!(s;((.hm.MU s)%.hm.YR)+((f*(.hm.FV s)%q) mmu flip .hm.LOAD)+e*(.hm.SV*/:.hm.SVM s)%q)};

/ ── the hidden Markov model ────────────────────────────────────────────────────
/ A model P is a dictionary: pi (start), A (transitions), mu and S (one mean and covariance per regime).
.hm.dg:{x@'til count x};
.hm.imax:{x?max x};                                               / the first index of the maximum
/ T x K: log N(r_t; mu_k, S_k)
.hm.ll:{[P;r] c:(count first r)*log 2*.mc.pi;
  flip {[c;r;m;S] d:r-\:m; -0.5*c+(2*sum log .hm.dg .mc.chol S)+sum each d*d mmu inv S}[c;r]'[P`mu;P`S]};
/ the scaled forward pass: al_t = P(s_t | r_1..r_t), the scales c, and the log-likelihood
.hm.fwd:{[P;L] mx:max each L; B:exp L-mx; a0:(P`pi)*first B; c0:sum a0;
  st:{[A;x;b] u:b*(x 0) mmu A; c:sum u; (u%c;c)}[P`A]\[(a0%c0;c0);1_B];
  c:c0,st[;1]; `al`c`B`ll!((enlist a0%c0),st[;0];c;B;(sum log c)+sum mx)};
/ the backward pass, on the same scales
.hm.bwd:{[P;B;c] k:count P`pi;
  (reverse {[A;b;y] (A mmu (-1_y)*b)%last y}[P`A]\[k#1f;reverse 1_B,'c]),enlist k#1f};
/ everything at once; g is the smoother: P(s_t | all the data)
.hm.post:{[P;r] L:.hm.ll[P;r]; f:.hm.fwd[P;L]; be:.hm.bwd[P;f`B;f`c]; g:(f`al)*be;
  f,`L`be`g!(L;be;g%sum each g)};
/ the M step: a weighted mean and covariance per regime, from the regime probabilities G (T x K)
.hm.mstep:{[r;G] I:.mc.eye count first r;
  {[r;I;g] w:sum g; m:(g wsum r)%w; d:r-\:m; (m;(I*1e-12)+(flip[d*g] mmu d)%w)}[r;I] each flip G};
/ a start that knows nothing: the 20% of days with the largest average move are 'stress'
.hm.init:{[r] a:abs avg each r; g:`float$a>(asc a) floor 0.8*count a; m:.hm.mstep[r;flip (1-g;g)];
  `pi`A`mu`S!(0.5 0.5;(0.95 0.05;0.05 0.95);m[;0];m[;1])};
/ one Baum–Welch step: E (forward, backward), then M
.hm.step:{[r;x] P:x`P; o:.hm.post[P;r]; al:o`al; G:o`g;
  Xi:(P`A)*flip[-1_al] mmu (1_(o`B)*o`be)%1_o`c; m:.hm.mstep[r;G];
  `P`ll!(`pi`A`mu`S!(first G;Xi%sum each Xi;m[;0];m[;1]);(x`ll),o`ll)};
.hm.go:{[x] ll:x`ll; $[2>count ll;1b;(400>count ll)&1e-4<=(last ll)-ll -2+count ll]};
/ Baum–Welch to convergence; state 0 is made the calmer. Returns (model; the log-likelihood path).
.hm.em:{[r] x:.hm.go .hm.step[r]/`P`ll!(.hm.init r;`float$()); P:x`P;
  if[(sum .hm.dg P[`S]0)>sum .hm.dg P[`S]1; o:1 0; P:`pi`A`mu`S!(P[`pi]o;P[`A][o;o];P[`mu]o;P[`S]o)];
  P[`n]:sum .hm.post[P;r]`g;                                     / effective days in each regime
  (P;x`ll)};
/ Viterbi, in logs: the single most likely path. It reads the whole sample, so it is for looking back.
.hm.vit:{[P;L] lA:log P`A; d0:(log P`pi)+first L;
  st:{[lA;x;l] M:lA+x 0; (l+max each flip M;.hm.imax each flip M)}[lA]\[(d0;0 0);1_L];
  sT:.hm.imax last (enlist d0),st[;0];
  reverse sT,{[s;p] p s}\[sT;reverse st[;1]]};
/ the filter, one bar at a time: what a tickerplant subscriber runs
.hm.upd:{[P;p;x] l:first .hm.ll[P;enlist x]; a:(p mmu P`A)*exp l-max l; a%sum a};

/ ── from regime probabilities to the optimiser's inputs ────────────────────────
/ daily mean m and covariance S of ten names -> annual mu and Sigma of eleven, cash last
.hm.aug:{[m;S] ((.hm.YR*m),0f; ((.hm.YR*S),'0f),enlist ((count m)#0f),.hm.CASHV)};
/ tomorrow's moments under regime probabilities p: the mixture's mean and covariance
.hm.mix:{[P;p] m:p mmu P`mu; .hm.aug[m;(sum p*{[m;S] S+m*\:m}'[P`mu;P`S])-m*\:m]};

/ ── weights: long-only, fully invested, through OSQP (as in Weights with Error Bars) ──
.hm.S:`eps_abs`eps_rel`polishing`max_iter!(1e-9;1e-9;1;100000);
.hm.open:{[n]
  ix:raze {(til 1+x),\:x} each til n;                            / the upper triangle, column by column
  P:.qp.csc[n;n;ix[;0];ix[;1];`float$ix[;0]=ix[;1]];
  A:.qp.csc[n+1;n;(n#0),1+til n;(til n),til n;(2*n)#1f];        / row 0: the budget; then one row a name
  `h`n`ix!(.qp.setup[P;n#0f;A;1f,n#0f;1f,n#1f;.hm.S];n;ix)};
.hm.retries:0;
.hm.solve:{[o;del;mu;Sig]
  .qp.updmat[o`h;del*Sig ./: o`ix;::]; .qp.update[o`h;neg mu;::;::];
  r:.qp.solve o`h;
  if[not `solved=r`status; r:.hm.retry o];
  if[not `solved=r`status; '"osqp: ",string r`status];
  w:0f|r`x; w*w>1e-7};
.hm.retry:{[o] .hm.retries+:1;
  .qp.warm[o`h;(o`n)#0f;(1+o`n)#0f]; .qp.set[o`h;`eps_abs`eps_rel`max_iter!(1e-7;1e-7;1000000)];
  r:.qp.solve o`h; .qp.set[o`h;`eps_abs`eps_rel`max_iter!(1e-9;1e-9;100000)]; r};
.hm.solveMix:{[o;P;p] .hm.solve[o;.hm.DEL] . .hm.mix[P;p]};

/ ── portfolio arithmetic ───────────────────────────────────────────────────────
.hm.sr:{s:sdev x; $[s>0;(sqrt .hm.YR)*(avg x)%s;0f]};             / annualised Sharpe ratio of daily returns
.hm.dd:{w:prds 1+x; max 1-w%maxs w};                              / maximum drawdown
.hm.eqw:{[mu;S;k] w:10#0.1; (.hm.YR*w wsum mu k;sqrt .hm.YR*w wsum (S k) mmu w)};   / an equal-weighted book

/ ── Lab A4: a model with two free numbers ─────────────────────────────────────
/ One return series x. Both means are held at its average and both states stay with probability a, so that
/ swapping the names of the states changes nothing. The two volatilities v are all that is left to fit.
.hm.P2:{[x;a;v] `pi`A`mu`S!(0.5 0.5;(a,1-a;(1-a),a);2#enlist enlist avg x;{enlist enlist x*x} each v)};
/ the log-likelihood at many pairs (s0;s1) at once: one forward pass, each day a vector op across the pairs
.hm.ll2:{[x;a;s0;s1] d:x-avg x; g:count s0;
  st:{[a;s0;s1;st;d] p0:st 0; p1:st 1; e:0.5*d*d;
    u0:(p1+a*p0-p1)*(exp neg e%s0*s0)%s0; u1:(p0+a*p1-p0)*(exp neg e%s1*s1)%s1;
    c:u0+u1; (u0%c;u1%c;st[2]+log c)}[a;s0;s1]/[(g#0.5;g#0.5;g#0f);d];
  st[2]-0.5*(count x)*log 2*.mc.pi};
/ one Baum–Welch step on the two volatilities: the smoother, then a weighted variance per state
.hm.vstep:{[x;a;v] G:.hm.post[.hm.P2[x;a;v];enlist each x]`g; d2:{x*x} x-avg x; sqrt (d2 wsum G)%sum G};
/ n steps from v0: n+1 points, the start included
.hm.vpath:{[x;a;v0;n] .hm.vstep[x;a]\[n;v0]};

/ ── Lab A5: what the memory is worth ────────────────────────────────────────────
/ Three readings of the state, each from data up to the day itself: the filter, the same densities with A's rows
/ set to pi (a Gaussian mixture: no memory), and a trailing 21-day volatility of the equal-weighted book above its
/ in-sample 80th percentile. Returns (P(stress) by detector, every day; the threshold).
.hm.det:{[W] P:W`P; L:W`L; a:P`A; pi:(a[1;0];a[0;1])%a[0;1]+a[1;0];
  B:pi*/:exp L-max each L; g:B%sum each B;
  v:21 mdev avg each W`r; thr:(asc 20_.hm.TIN#v) floor 0.8*.hm.TIN-20;
  (`filter`gmm`vol!((W`al)[;1];g[;1];`float$v>thr);thr)};
/ accuracy, the lags into stress, false-alarm days and flips a year, over the test decade
.hm.calls:{[p;st] c:`long$p>0.5; sw:1+where (1=1_st)&0=-1_st;
  lg:{[c;t] first where 1=c t+til 26}[c] each sw; lg:lg where not null lg; y:.hm.TOUT%.hm.YR;
  `acc`lags`nsw`fa`flip!(avg c=st;lg;count sw;(sum (c=1)&st=0)%y;(sum 0<>1_deltas c)%y)};

/ ── one world: 20 years, fitted on the first ten, traded weekly through the second ten ──
.hm.TIN:2520; .hm.TOUT:2520; .hm.STEP:5; .hm.RULES:`static`filter`smoother`oracle;
.hm.world:{[o;w] .hm.s:100+w; sm:.hm.sim .hm.TIN+.hm.TOUT; s:sm`s; r:sm`r;
  fe:.hm.em .hm.TIN#r; P:fe 0; po:.hm.post[P;r]; al:po`al; gm:po`g;
  ts:(.hm.TIN-1)+.hm.STEP*til .hm.TOUT div .hm.STEP;              / decision days, after the close
  pf:(al ts) mmu P`A;                                             / tomorrow's regime, from today's filter
  X:.hm.TIN#r; ms:avg X; d:X-\:ms; w0:.hm.solve[o;.hm.DEL] . .hm.aug[ms;(flip[d] mmu d)%.hm.TIN-1];
  Wo:.hm.solveMix[o;P] each P`A;                                  / one book per known state
  W:.hm.RULES!(count[ts]#enlist w0;.hm.solveMix[o;P] each pf;.hm.solveMix[o;P] each gm ts+1;Wo s ts);
  R:.hm.TIN _ r,'0f;
  out:{[R;W] x:sum each R*raze {.hm.STEP#enlist x} each W;
    `ret`vol`sr`dd`to`cash`x!(.hm.YR*avg x;(sqrt .hm.YR)*sdev x;.hm.sr x;.hm.dd x;
      (sum sum abs 10#/:1_deltas W)%.hm.TOUT%.hm.YR;avg last each W;x)}[R] each W;
  `s`r`P`lls`L`ll`al`gm`ts`pf`W`out!(s;r;P;fe 1;po`L;po`ll;al;gm;ts;pf;W;out)};

/ ── Lab B3: the plan: H periods ahead, a cost for every change ─────────────────
/ Weights in Motion's .po.mpo stacks periods of its factor problem and fades alpha by a fixed decay. This is the same
/ shape on the eleven assets here, with each period's mean AND covariance from the regime forecast, and a quadratic
/ cost on every change of book, the one before the first period included.
.hm.KAP:1f; .hm.HP:3; .hm.DECAY:0.7; .hm.BPS:0.002;
/ the quadratic over (w_0;..;w_(H-1)): DEL Sigma_h + kap I down the diagonal (2 kap where a later period follows), -kap I beside it
.hm.G:{[kap;Ss] H:count Ss; n:count first Ss; I:.mc.eye n; Z:(n;n)#0f;
  B:{[kap;Ss;I;Z;H;h;k] $[h=k;(.hm.DEL*Ss h)+kap*I*1+h<H-1;1=abs h-k;neg kap*I;Z]}[kap;Ss;I;Z;H];
  raze {[B;H;h] (,'/) B[h] each til H}[B;H] each til H};
/ one OSQP handle per plan length. P: each block's upper triangle and the -kap diagonal above it, column by column.
/ A: H budgets, then one row a variable for w >= 0.
.hm.popen:{[n;H] N:n*H;
  ix:raze {[n;j] b:j div n; ($[b>0;enlist j-n;0#0],(b*n)+til 1+j mod n),\:j}[n] each til N;
  P:.qp.csc[N;N;ix[;0];ix[;1];`float$ix[;0]=ix[;1]];
  A:.qp.csc[H+N;N;((til N) div n),H+til N;(til N),til N;(2*N)#1f];
  `h`n`N`M`ix!(.qp.setup[P;N#0f;A;(H#1f),N#0f;(H#1f),N#1f;.hm.S];n;N;H+N;ix)};
.hm.pretry:{[o] .hm.retries+:1;
  .qp.warm[o`h;(o`N)#0f;(o`M)#0f]; .qp.set[o`h;`eps_abs`eps_rel`max_iter!(1e-7;1e-7;1000000)];
  r:.qp.solve o`h; .qp.set[o`h;`eps_abs`eps_rel`max_iter!(1e-9;1e-9;100000)]; r};
/ max sum_h w_h'mu_h - DEL/2 w_h'Sigma_h w_h - kap/2 |w_h - w_(h-1)|^2, from the book wp now held. Returns the first period's book.
.hm.plan:{[o;mus;Ss;wp] n:o`n; c:raze mus; c[til n]+:.hm.KAP*wp;
  .qp.updmat[o`h;.hm.G[.hm.KAP;Ss] ./: o`ix;::]; .qp.update[o`h;neg c;::;::];
  r:.qp.solve o`h;
  if[not `solved=r`status; r:.hm.pretry o];
  if[not `solved=r`status; '"osqp: ",string r`status];
  w:0f|n#r`x; w*w>1e-7};
.hm.mpow:{[A;k] k {x mmu y}[;A]/ .mc.eye count A};
/ what each period sees: one period; three with the mean fading by 0.7; three with the regime forecast alpha A^(1+5h)
.hm.b3in:{[W;j;rule] P:W`P; al:W[`al] W[`ts] j; m:.hm.mix[P;al mmu P`A];
  $[rule=`cost;enlist m;
    rule=`decay;{[m;h] ((.hm.DECAY xexp h)*m 0;m 1)}[m] each til .hm.HP;
    {[P;al;h] .hm.mix[P;al mmu .hm.mpow[P`A;1+h*.hm.STEP]]}[P;al] each til .hm.HP]};
/ one world, week by week: each book is planned from the one before, so this is a scan
.hm.b3run:{[o1;o3;W;rule] o:$[rule=`cost;o1;o3];
  {[o;W;rule;wp;j] i:.hm.b3in[W;j;rule]; .hm.plan[o;i[;0];i[;1];wp]}[o;W;rule]\[(10#0f),1f;til count W`ts]};
/ gross and net Sharpe (BPS a unit traded, paid on the first day of the week), turnover a year, cash on stressed and calm days
.hm.b3score:{[W;Wb] R:.hm.TIN _ W[`r],'0f; Wd:raze {.hm.STEP#enlist x} each Wb; x:sum each R*Wd;
  tr:sum each abs 10#/:1_deltas Wb;                              / the ten names: cash is the other side
   cost:@[count[x]#0f;.hm.STEP*1+til count tr;:;.hm.BPS*tr]; st:.hm.TIN _ W`s;
  `gross`net`to`cashS`cashC!(.hm.sr x;.hm.sr x-cost;(sum tr)%.hm.TOUT%.hm.YR;avg Wd[where st=1;10];avg Wd[where st=0;10])};

/ ── a tickerplant subscriber, for real bars (not run by the labs) ───────────────
/ Fit P on history with .hm.em, seed .hm.p with the last filtered row, then subscribe to a table of
/ daily (or bar) returns, one row a bar, one column a name, in the order of the fitted model:
/   .hm.P:first .hm.em R; .hm.p:last .hm.post[.hm.P;R]`al
/   upd:{[t;x] if[t=`bars; {.hm.p::.hm.upd[.hm.P;.hm.p;x]} each flip value flip x]}
/   pTomorrow:.hm.p mmu .hm.P`A;  w:.hm.solveMix[o;.hm.P;pTomorrow]
