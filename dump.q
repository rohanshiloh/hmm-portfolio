/ dump.q — every lab, on the shared random stream.   Run from the repo root:   q dump.q
/ Writes  bench/*.csv       the data behind the charts (python3 build.py redraws the paper from them)
/         bench/numbers.csv every number the paper quotes
/         hmmData.txt       the run log: each number beside the mirror's, PASS or FAIL
/ expected.csv is the mirror's answer and is only read here. Each lab is trapped, so one failure
/ prints its error and the rest still run. Most of the time goes on the twenty worlds of B1.

system"l hmm.q"; system"P 0"; system"mkdir -p bench";

.d.E:(); .d.err:();
.d.put:{[k;v] .d.E,:enlist (`$k;`float$v);};
.d.csv:{[f;c;v] (hsym `$"bench/",f,".csv") 0: csv 0: flip c!v;};
.d.run:{[k;f] t0:.z.p; @[f;::;{[k;e] .d.err,:enlist k," '",e; -2 k," '",e;}[k]]; -1 k," · ",string[`long$1e-6*`long$.z.p-t0]," ms";};
.d.se:{(sdev x)%sqrt count x};

/ ── what every lab shares: one solver, twenty worlds; world 0 is the one A1, A2, C1 and C2 read ──
o:.hm.open 11; t0:.z.p; WS:.hm.world[o] each til 20;
-1 "20 worlds · ",string[`long$1e-6*`long$.z.p-t0]," ms";
w0:WS 0; P:w0`P; s:w0`s; r:w0`r; TIN:.hm.TIN; TOUT:.hm.TOUT;

/ ── A1: what Baum–Welch gets back ──────────────────────────────────────────────
.d.a1:{[] lls:w0`lls; T:`float$TIN;
  .d.put'[("a1.iters";"a1.ll";"a1.mono";"a1.A00";"a1.A11";"a1.dur0";"a1.dur1";"a1.share1";"a1.share1t");
    (count lls;last lls;all -1e-6<1_deltas lls;P[`A;0;0];P[`A;1;1];1%1-P[`A;0;0];1%1-P[`A;1;1];P[`n;1]%T;avg 1=TIN#s)];
  mt:.hm.MU%.hm.YR; St:.hm.SIG%.hm.YR;
  {[mt;St;k;tag] a:.hm.eqw[P`mu;P`S;k]; b:.hm.eqw[mt;St;k];
    .d.put'[("a1.mkt";"a1.vol";"a1.mkt";"a1.vol"),'(tag;tag;tag,"t";tag,"t");a,b]}[mt;St]'[0 1;("C";"S")];
  X:TIN#r; m1:avg X; d:X-\:m1; S1:(flip[d] mmu d)%T; ld:2*sum log .hm.dg .mc.chol S1; l2p:log 2*.mc.pi;
  ll1:-0.5*((T*10*l2p)+(T*ld)+T*10); k1:65f; k2:133f;
  b1:(-2*ll1)+k1*log T; b2:(-2*last lls)+k2*log T;
  .d.put'[("a1.bic1";"a1.bic2";"a1.dbic");(b1;b2;b1-b2)];
  dY:(TIN _ r)-\:m1; o1:-0.5*((TOUT*10*l2p)+(TOUT*ld)+sum sum dY*dY mmu inv S1);
  o2:(w0`ll)-(.hm.fwd[P;TIN#w0`L])`ll;
  .d.put'[("a1.oos1";"a1.oos2";"a1.doos");(o1;o2;o2-o1)];
  rw:{[mt;St;k;tag] a:.hm.eqw[P`mu;P`S;k]; b:.hm.eqw[mt;St;k];
    (("mkt.";"vol."),\:tag;b;a)}[mt;St]'[0 1;("calm";"stress")];
  nv:{[St;k;tag] (("name",/:string .hm.NM),\:".",tag;sqrt .hm.YR*.hm.dg St k;sqrt .hm.YR*.hm.dg P[`S]k)}[St]'[0 1;("calm";"stress")];
  p:("A00";"A11";"share1"),(rw[0;0]),nv[0;0],(rw[1;0]),nv[1;0];
  tr:(0.99;0.96;0.2),(rw[0;1]),nv[0;1],(rw[1;1]),nv[1;1];
  ft:(P[`A;0;0];P[`A;1;1];P[`n;1]%T),(rw[0;2]),nv[0;2],(rw[1;2]),nv[1;2];
  .d.csv["a1_fit";`param`truth`fitted;(`$p;tr;ft)];
  .d.csv["a1_ll";`iter`ll;(1+til count lls;lls)];};

/ ── A2: filter, smoother and Viterbi against the true path, in sample ──────────
.d.a2:{[] al:TIN#w0`al; gm:TIN#w0`gm; vp:.hm.vit[P;TIN#w0`L]; st:TIN#s; pf:al[;1]; ps:gm[;1];
  .d.put'[("a2.accF";"a2.accS";"a2.accV");(avg st=pf>0.5;avg st=ps>0.5;avg st=vp)];
  sw:1+where (1=1_st)&0=-1_st;
  lag:{[a;t] first where 0.5<a t+til 26};
  lF:lag[pf] each sw; lS:lag[ps] each sw; lF:lF where not null lF; lS:lS where not null lS;
  .d.put'[("a2.nsw";"a2.lagF";"a2.lagS";"a2.missF";"a2.fpF";"a2.fnF");
    (count sw;avg lF;avg lS;count[sw]-count lF;sum (pf>0.5)&st=0;sum (pf<=0.5)&st=1)];
  nsw:{sum 0<>1_deltas x};
  .d.put'[("a2.vitSw";"a2.trueSw";"a2.filtSw");(nsw vp;nsw st;nsw `long$pf>0.5)];
  t1:first sw where sw>300; ix:(t1-60)+til 200; cm:sums log 1+avg each r;
  .d.csv["a2_path";`day`state`filt`smooth`vit`mkt;(ix;st ix;pf ix;ps ix;vp ix;(cm ix)-cm first ix)];
  .d.put["a2.t1";t1];};

/ ── A3: weights as the stress probability runs from 0 to 1 ─────────────────────
.d.a3:{[] PT:`pi`A`mu`S!(.hm.TPI;.hm.TA;.hm.MU%.hm.YR;.hm.SIG%.hm.YR);
  ps:0.05*til 21; Wg:.hm.solveMix[o;PT] each flip (1-ps;ps); Wf:.hm.solveMix[o;P] each flip (1-ps;ps);
  .d.csv["a3_weights";`p,.hm.NM,`CASH;enlist[ps],flip Wg];
  .d.put'[("a3.cash0";"a3.cash25";"a3.cash50";"a3.cash100");Wg[0 5 10 20;10]];
  .d.put["a3.pHalf";ps (Wg[;10]>0.5)?1b]; .d.put["a3.pAll";ps (Wg[;10]>0.999)?1b];
  .d.put'[("a3.fitCash100";"a3.fitCash50";"a3.fitPos";"a3.fitMuSd");(Wf[20;10];Wf[10;10];sum 0<P[`mu]1;sdev (.hm.YR*P[`mu]1)-.hm.MU 1)];
  m:0.5*sum PT`mu; Bt:0.5*sum {x*\:x} each (PT`mu)-\:m; Wi:0.5*sum PT`S;
  rb:(sum .hm.dg Bt)%sum .hm.dg Wi;
  .d.put'[("a3.betw1";"a3.betw21";"a3.betw252");rb*1 21 252];};

/ ── A4: two free numbers, the two volatilities: the landscape Baum–Welch climbs ──
.d.a4:{[] x:avg each TIN#r; a:0.98; q:sqrt 252f; sb:sqrt avg {x*x} x-avg x;
  gd:(0.08+0.0025*til 57)%q; gg:gd cross gd; Ls:.hm.ll2[x;a;gg[;0];gg[;1]];
  .d.csv["a4_surface";`s0`s1`ll;(q*gg[;0];q*gg[;1];Ls)];
  st:(0.09 0.21%q;0.21 0.09%q;0.21 0.21%q;((q*sb)+-5e-6 5e-6)%q);
  V:.hm.vpath[x;a;;30] each st; Lp:{[x;a;v] .hm.ll2[x;a;v[;0];v[;1]]}[x;a] each V;
  .d.csv["a4_paths";`path`step`s0`s1`ll;(raze 31#'`A`B`C`D;raze 4#enlist til 31;q*raze V[;;0];q*raze V[;;1];raze Lp)];
  top:last Lp 0; ps:first .hm.ll2[x;a;enlist sb;enlist sb]; sep:abs V[3;;0]-V[3;;1];
  .d.put'[("a4.peak0";"a4.peak1";"a4.sbar";"a4.top";"a4.gap";"a4.gainD1";"a4.sepStop";"a4.grow");
    (q*last[V 0]0;q*last[V 0]1;q*sb;top;top-ps;Lp[3;1]-Lp[3;0];100*q*sep 1;sep[3]%sep 2)];
  .d.put'[("a4.escD";"a4.topD";"a4.topA";"a4.gridGap";"a4.floor");
    (first where 1<100*q*sep;first where 0.01>top-Lp 3;first where 0.01>top-Lp 0;top-max Ls;top-min Ls)];};

/ ── A5: the filter against a memoryless mixture and a volatility threshold ────────
.d.a5:{[] R5:`filter`gmm`vol; D:.hm.det each WS;
  C:R5!{[D;k] {[D;k;w] .hm.calls[.hm.TIN _ D[w;0;k];.hm.TIN _ WS[w;`s]]}[D;k] each til 20}[D] each R5;
  S:R5!{[D;k] {[D;k;w] W:WS w; q:D[w;0;k] W`ts;
      Wb:$[k=`filter;W[`W;`filter];.hm.solveMix[o;W`P] each flip (1-q;q)]; .hm.b3score[W;Wb]}[D;k] each til 20}[D] each R5;
  {[C;S;k] lg:raze (C k)`lags;
    .d.put'[("a5.acc.";"a5.lag.";"a5.miss.";"a5.fa.";"a5.flip.";"a5.gross.";"a5.net.";"a5.to."),\:string k;
      (avg (C k)`acc;avg lg;1-(count lg)%sum (C k)`nsw;avg (C k)`fa;avg (C k)`flip;avg (S k)`gross;avg (S k)`net;avg (S k)`to)]}[C;S] each R5;
  {[S;k] q:((S`filter)`net)-(S k)`net; .d.put'[("a5.d.";"a5.se.";"a5.win."),\:string k;(avg q;.d.se q;sum q>0)]}[S] each `gmm`vol;
  .d.put["a5.thr";(sqrt .hm.YR)*avg D[;1]];
  wk:(til 20) cross R5;
  v:{[C;S;x] c:C[x 1;x 0]; s:S[x 1;x 0]; (c`acc;$[count c`lags;avg c`lags;0n];c`fa;c`flip;s`gross;s`net;s`to)}[C;S] each wk;
  .d.csv["a5_worlds";`world`rule`acc`lag`fa`flip`gross`net`turnover;(wk[;0];wk[;1]),flip v];
  st:TIN _ s; sw:1+where (1=1_st)&0=-1_st; t1:first sw where sw>300; ix:(t1-40)+til 160;
  .d.csv["a5_path";`day`state,R5;(ix;st ix),{[d;ix;k] (TIN _ d k) ix}[D[0;0];ix] each R5]; .d.put["a5.t1";t1];};

/ ── B1: four rules, twenty worlds, ten years out of sample each ─────────────────
.d.b1:{[] ms:`ret`vol`sr`dd`to`cash; R:.hm.RULES;
  g:{[m;k] {[m;k;W] W[`out;k;m]}[m;k] each WS};                  / one measure, one rule, every world
  wk:(til 20) cross R; v:{[ms;x] WS[x 0;`out;x 1] ms}[ms] each wk;
  .d.csv["b1_worlds";`world`rule`ret`vol`sharpe`maxdd`turnover`cash;(wk[;0];wk[;1]),flip v];
  {[g;m;k] .d.put["b1.",string[m],".",string k;avg g[m;k]]}[g] .' ms cross R;
  {[g;a;b] q:g[`sr;a]-g[`sr;b]; .d.put'[("b1.d.";"b1.se.";"b1.win."),\:string a;(avg q;.d.se q;sum q>0)]}[g]'[`filter`smoother`oracle;`static`filter`filter];
  q:g[`sr;`filter]-g[`sr;`static]; wm:.hm.imax neg abs q-avg q; .d.put["b1.pathWorld";wm]; Wm:WS wm;
  wl:{prds 1+x`x} each Wm`out; pd:raze .hm.STEP#'(Wm`pf)[;1];
  .d.csv["b1_path";`day,R,`pStress`state;(enlist til TOUT),(value wl),(pd;TIN _ Wm`s)];};

/ ── B2: how fast the regime is forgotten ───────────────────────────────────────
.d.b2:{[] A:P`A; lam:A[0;0]+A[1;1]-1; lt:.hm.TA[0;0]+.hm.TA[1;1]-1; pi1:(1-A[0;0])%2-A[0;0]+A[1;1];
  .d.put'[("b2.lam";"b2.lamT";"b2.half";"b2.halfT";"b2.lam21";"b2.pi1";"b2.days07");
    (lam;lt;(log 0.5)%log lam;(log 0.5)%log lt;lam xexp 21;pi1;(log 0.7)%log lam)];
  h:til 121; .d.csv["b2_decay";`h`fromStress`fromCalm`fromStressT`fromCalmT;
    (h;pi1+(lam xexp h)*1-pi1;pi1-(lam xexp h)*pi1;0.2+0.8*lt xexp h;0.2-0.2*lt xexp h)];};

/ ── B3: the plan: costs, and the regime forecast over three periods ────────────────
.d.b3:{[] o1:.hm.popen[11;1]; o3:.hm.popen[11;.hm.HP]; R3:`static`filter`cost`decay`regime;
  B3:R3!{[o1;o3;k] $[k in `static`filter;{[k;W] W[`W;k]}[k] each WS;.hm.b3run[o1;o3;;k] each WS]}[o1;o3] each R3;
  S3:R3!{[B3;k] .hm.b3score'[WS;B3 k]}[B3] each R3;
  wk:(til 20) cross R3; v:{[S3;x] S3[x 1;x 0] `gross`net`to`cashS`cashC}[S3] each wk;
  .d.csv["b3_worlds";`world`rule`gross`net`turnover`cashStress`cashCalm;(wk[;0];wk[;1]),flip v];
  {[S3;m;k] .d.put["b3.",string[m],".",string k;avg (S3 k) m]}[S3] .' `gross`net`to`cashS`cashC cross R3;
  {[S3;a;b] q:((S3 a)`net)-(S3 b)`net; .d.put'[("b3.d.";"b3.se.";"b3.win."),\:string[a],".",string b;(avg q;.d.se q;sum q>0)]}[S3]'[`cost`regime`regime`decay`cost`filter;`filter`cost`decay`cost`static`static];
  qq:{x[`out;`filter;`sr]-x[`out;`static;`sr]} each WS; wm:.hm.imax neg abs qq-avg qq; Wm:WS wm;
  st:TIN _ Wm`s; sw:1+where (1=1_st)&0=-1_st; t1:first sw where sw>250; ix:(t1-40)+til 160;
  cw:{[B3;wm;ix;k] ((raze {.hm.STEP#enlist x} each B3[k] wm)[;10]) ix}[B3;wm;ix] each R3;
  .d.csv["b3_path";`day`state,R3;(ix;st ix),cw]; .d.put["b3.t1";t1];
  .qp.free each (o1`h;o3`h);};

/ ── C1: error bars on a regime ─────────────────────────────────────────────────
/ The state is drawn from the filter, then that regime's mean from its posterior: N(mu_k, S_k / n_k).
.d.c1:{[] pf:(w0`pf)[;1]; jC:.hm.imax neg pf; jT:.hm.imax neg abs pf-0.5; .hm.s:77; D:1000;
  Ls:.mc.chol each P[`S]%P`n;
  one:{[pf;Ls;D;j;tag] u:.hm.u D; z:(D;10)#.hm.nrm D*10; k:`long$u<pf j;
    md:(P[`mu] k)+(Ls k) mmu' z; Wd:.hm.solve[o;.hm.DEL]'[(.hm.YR*md),'0f;{last .hm.aug[x;y]}'[md;P[`S] k]];
    pt:w0[`W;`filter;j]; b:.mc.qt[0.05 0.95] each flip Wd;
    .d.put'[("c1.p.";"c1.allCash.";"c1.width.";"c1.ptCash.";"c1.day.";"c1.stress."),\:tag;
      (pf j;avg Wd[;10]>0.99;avg b[;1]-b[;0];pt 10;.hm.STEP*j;avg k)];
    (11#`$tag;.hm.NM,`CASH;pt;avg Wd;b[;0];b[;1];avg each flip Wd>0.001)}[pf;Ls;D];
  a:one[jC;"calm"]; b:one[jT;"trans"]; x:a,'b;                  / in this order: q reads a line right to left
  .d.csv["c1_bands";`date`name`point`mean`lo`hi`held;x];};

/ ── C2: the filter, one bar at a time ──────────────────────────────────────────
.d.c2:{[] al:w0`al; t0:.z.p; on:.hm.upd[P]\[al TIN-1;TIN _ r]; dt:.z.p-t0;
  .d.put["c2.maxdiff";max max abs on-TIN _ al]; .d.put["c2.us";1e-3*(`long$dt)%TOUT];};

/ ── run, then compare with the mirror ───────────────────────────────────────────
.d.run'[("A1";"A2";"A3";"A4";"A5";"B1";"B2";"B3";"C1";"C2");(.d.a1;.d.a2;.d.a3;.d.a4;.d.a5;.d.b1;.d.b2;.d.b3;.d.c1;.d.c2)];
.d.T:([] name:.d.E[;0]; val:.d.E[;1]);
`:bench/numbers.csv 0: csv 0: .d.T;
`:bench/engine.txt 0: enlist "dump.q (KDB-X / kdb+ ",string[.z.K],", OSQP ",.qp.ver[::],")";
.d.X:("SFF";enlist csv) 0: `:bench/expected.csv;
.d.C:update ok:(not null got)&(abs val-got)<=tol+1e-9 from update got:(.d.T[`name]!.d.T`val) name from .d.X;
.d.log:{("FAIL";"PASS")[x`ok],"  ",(16$string x`name),"  q ",(14$.Q.s1 x`got),"  mirror ",(14$.Q.s1 x`val),"  tol ",string x`tol} each .d.C;
`:hmmData.txt 0: (enlist string .z.P),.d.log,(enlist string[sum .d.C`ok]," of ",string[count .d.C]," pass"),.d.err;
if[any not .d.C`ok; -1 .d.log where not .d.C`ok];
-1 "OSQP second attempts: ",string .hm.retries;
-1 string[sum .d.C`ok]," of ",string[count .d.C]," pass; the full log is hmmData.txt";
exit `int$0<count[.d.err]+sum not .d.C`ok;
