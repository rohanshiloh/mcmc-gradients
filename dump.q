/ mcmc-gradients : write every lab's output to gradData.txt
/ usage, in a q session started in the repo root:   \l dump.q      then   gradDump[]
/ It loads mcmc.q, gibbs.q, grad.q and models.q itself if they are not loaded yet, and writes into the
/ directory q was started in, wherever the repo lives.
/ Each query is trapped, so one failure prints its error and the rest still run.
/ Every lab from A1 to C1 runs on the same seed, so two runs write the same file.
/ Several minutes: most of it Lab B1 (GARCH: two scans inside every gradient) and Lab B2 (360 parameters).
/ Names made here start with dmp, so nothing of the labs' own is overwritten.
/ chainDump[] then writes the chains and diagnostics behind the charts to bench/*.csv;
/ python3 grad_check.py adds its checks to gradData.txt.

if[not `mc in key `; system"l mcmc.q"];
if[not `gb in key `; system"l gibbs.q"];
if[not `hm in key `; system"l grad.q"];
if[not all `g`fun`garch`mf`sr in key `; system"l models.q"];

DMPDIR:raze system"cd";                          / write beside the files: start q in the repo root
if[not `grad.q in key hsym `$DMPDIR; -1"dump: ",DMPDIR," has no grad.q: start q in the repo root"];

/ seconds a niladic function takes, with its result: (result; seconds)
dmpTime:{[f] t0:.z.p; r:f[]; (r;1e-9*`long$.z.p-t0)}
/ ESS of a coordinate and of its square: the square is the honest one for HMC, whose x can be anti-correlated
dmpEss2:{[x] (.gb.ess x;.gb.ess x*x)}

gradQueries:(
  ".z.P";
  "(.z.K;.z.k;.z.o)";
  "system\"S 42\"";
  / ── every hand-written gradient against central differences: the largest relative error
  "dmpRg:.sim.garch[0.05;0.08;0.90;2000]; dmpRg-:avg dmpRg";
  "dmpSl:.sim.slip[]; dmpAg:.fun.agg dmpSl; dmpAg";
  "dmpFc:.sim.fac[50;5;250]; dmpFS:.mf.suff[dmpFc`F;dmpFc`R]; `N`K`T`params!(count dmpFc`R;count dmpFc`F;count first dmpFc`F;count .mf.th0[50;5])";
  "dmpPt:.sim.pretrade[800]; dmpK:1e4*dmpPt`sigma; dmpLu:log dmpPt[`Q]%dmpPt`ADV; dmpY:dmpPt`costBps; `n`meanLogParticipation`sdLogParticipation!(count dmpY;avg dmpLu;dev dmpLu)";
  "([] model:`cor2`diag100`funnelCentred`funnelNonCentred`garch`factors`sqrtLaw`sqrtLawCentred; relErr:(.hm.gcheck[.g.cor2 0.95;0.3 -1.2];.hm.gcheck[.g.diag[(0.01*1+til 100) xexp 2];0.1*.mc.nrm 100];.hm.gcheck[.fun.cen[dmpAg`ybar;dmpAg`se];-3 1 -2 -5 -4 0f];.hm.gcheck[.fun.nc[dmpAg`ybar;dmpAg`se];-3 1 0.5 -1 0.2 0.3];.hm.gcheck[.garch.lg dmpRg;.garch.th[0.07;0.09;0.88]];.hm.gcheck[.mf.lg[dmpFc`F;dmpFc`R];0.1*.mc.nrm 360];.hm.gcheck[.sr.lg[dmpK;dmpLu;dmpY;0f];(2f;log 0.8;0.5;log 8f;log 0.5)];.hm.gcheck[.sr.lg[dmpK;dmpLu;dmpY;avg dmpLu];(2f;log 0.8;0.5;log 8f;log 0.5)]))";
  "(enlist`digammaAt1)!enlist .sr.psi 1f";
  / ── Lab A1: what a gradient buys, as the dimension grows. N(0, I_d).
  / MALA is HMC with one leapfrog step: the same normals and uniforms give the same chain. ε = 0.3, inside the
  / stability limit 2σ_min = 0.45: above it each step multiplies rounding differences, and two exact copies drift apart.
  "dmpL2:.g.cor2 0.95; dmpZ2:(2000;2)#.mc.nrm 4000; dmpU2:1-2000?1f";
  "dmpMa:.hm.malaZ[dmpL2;0.3;1 1f;0 0f;dmpZ2;dmpU2]; dmpHa:.hm.hmcZ[dmpL2;0.3;1;1 1f;0 0f;dmpZ2;dmpU2]; `maxAbsDiff`acceptMala`acceptHmc1!(max abs raze (dmpMa`th)-dmpHa`th;avg 1_differ dmpMa`lp;avg 1_differ dmpHa`lp)";
  "dmpDims:2 10 50 100 250";
  "dmpA1one:{[d] th0:d#0f; lp:.g.lp .g.iso; r1:dmpTime {[lp;d;th0;x] .g.rw[lp;d#1f;th0;20000]}[lp;d;th0]; r2:dmpTime {[d;th0;x] .hm.sample[.hm.kMala .g.iso;.g.iso;0.574;th0;1000;10000]}[d;th0]; r3:dmpTime {[d;th0;x] .hm.sample[.hm.kNuts[.g.iso;10];.g.iso;0.8;th0;500;2000]}[d;th0]; f:{[nm;d;D;g;acc;e;sec] x:D[;0]; e2:dmpEss2 x; `sampler`d`accept`eps`gradsPerIter`essX1`essX1sq`essPer1kGrad`seconds!(nm;d;acc;e;g;e2 0;e2 1;1000*(min e2)%g*count D;sec)}; (f[`rwm;d;(r1 0)`draws;1;(r1 0)`acc;2.38%sqrt d;r1 1];f[`mala;d;(r2 0)`draws;1;avg (r2 0)`a;(r2 0)`eps;r2 1];f[`nuts;d;(r3 0)`draws;avg (r3 0)`nl;avg (r3 0)`a;(r3 0)`eps;r3 1])}";
  "\\t dmpA1:raze dmpA1one each dmpDims";
  "dmpA1";
  "select rwm:first essPer1kGrad, mala:essPer1kGrad 1, nuts:last essPer1kGrad by d from dmpA1";
  / the first 40 iterations of each sampler on two correlated coordinates, and one HMC trajectory, for the figure
  "dmpS2:-2.2 -1.6; dmpRw2:.g.rw[.g.lp dmpL2;1 1f;dmpS2;40]; dmpMl2:.hm.fixed[.hm.kMala dmpL2;dmpL2;0.35;1 1f;dmpS2;40]; dmpNu2:.hm.fixed[.hm.kNuts[dmpL2;10];dmpL2;0.25;1 1f;dmpS2;40]";
  "dmpTr:.hm.path[dmpL2;0.12;1 1f;30;(dmpS2;1.5 0.4),dmpL2 dmpS2]; `accRw`accMala`depthNuts!((dmpRw2`acc);avg dmpMl2`a;avg dmpNu2`dep)";
  / ── Lab A2: the leapfrog, its step size, the path length, and the mass matrix. N(0, diag σ²), σ_i = i/100.
  "dmpV:(0.01*1+til 100) xexp 2; dmpLv:.g.diag dmpV; dmpI:100#1f";
  "dmpDH:{[e] dh:{[e;i] th:(sqrt dmpV)*.mc.nrm 100; x:(th;.mc.nrm 100),dmpLv th; t:.hm.leap[dmpLv;e;dmpI;100;x]; (.hm.en[t 2;t 1;dmpI])-.hm.en[x 2;x 1;dmpI]}[e] each til 200; `eps`meanAbsDH`medAbsDH`accept`blownUp!(e;avg abs dh where dh<0w;med abs dh;avg 1f&exp neg dh;avg dh>1000)}";
  "\\t dmpA2e:dmpDH each 0.002 0.004 0.008 0.012 0.016 0.018 0.0195 0.0205 0.022 0.03";
  "dmpA2e";
  / the slope of log |ΔH| on log ε, inside the stable range: the leapfrog's error is O(ε²)
  "dmpSt:select from dmpA2e where eps<0.019; (enlist`slope)!enlist (cov[log dmpSt`eps;log dmpSt`meanAbsDH])%var log dmpSt`eps";
  / leapfrog against Euler on N(0,1): 60 steps of 0.3 from (θ, p) = (1, 0)
  "dmpLf:.hm.path[.g.iso;0.3;enlist 1f;60;(enlist 1f;enlist 0f),.g.iso enlist 1f]; dmpEu:60 .hm.euler1[.g.iso;0.3;enlist 1f]\\(enlist 1f;enlist 0f),.g.iso enlist 1f";
  "`leapfrogEnergyMaxErr`eulerEnergyAfter60!(max abs -0.5+{.5*(x[0;0]*x[0;0])+x[1;0]*x[1;0]} each dmpLf;{.5*(x[0;0]*x[0;0])+x[1;0]*x[1;0]} last dmpEu)";
  / path length: HMC at ε = 0.018 with L fixed, then with L jittered, from an exact draw. ESS per 1,000 gradients
  "dmpPL:{[j;L] k:$[j;.hm.kHmcJ[dmpLv;L];.hm.kHmc[dmpLv;L]]; r:.hm.fixed[k;dmpLv;0.018;dmpI;(sqrt dmpV)*.mc.nrm 100;1000]; D:r`draws; e:{.gb.ess x*x} each flip D[;0 49 99]; `jitter`L`accept`essSd001`essSd050`essSd100`minEssPer1kGrad!(j;L;avg r`a),e,1000*(min e)%sum r`nl}";
  "\\t dmpA2p:dmpPL ./: (0b,/:5 10 20 40 80 120 175 250),(1b,/:5 10 20 40 80 120 175 250)";
  "dmpA2p";
  / the mass matrix: NUTS with M = I, then with the diagonal M learned in warm-up
  "dmpMM:{[m] r:dmpTime {[m;x] .hm.sampleM[.hm.kNuts[dmpLv;10];dmpLv;0.8;m;100#0f;1000;2000]}[m]; R:r 0; e:{.gb.ess x*x} each flip (R`draws)[;0 49 99]; if[m; dmpMMr::R]; `massMatrix`eps`meanDepth`gradsPerIter`essSd001`essSd050`essSd100`minEssPer1kGrad`seconds!($[m;`learned;`identity];R`eps;avg R`dep;avg R`nl),e,(1000*(min e)%sum R`nl;r 1)}";
  "\\t dmpA2m:dmpMM each 01b";
  "dmpA2m";
  "dmpA2mi:dmpMMr; `learnedSdFirst5`trueSdFirst5`learnedSdLast`trueSdLast!(5#sqrt dmpA2mi`Mi;5#sqrt dmpV;last sqrt dmpA2mi`Mi;last sqrt dmpV)";
  / ── Lab A3: divergences. Chapter One's slippage-by-algo, as four means with standard errors.
  "dmpFy:dmpAg`ybar; dmpFse:dmpAg`se; dmpFth0:(avg dmpFy;log 2f),4#avg dmpFy";
  "dmpFr:{[nm;lg;dl;th0;nc] r:dmpTime {[lg;dl;th0;x] .hm.sample[.hm.kNuts[lg;10];lg;dl;th0;1000;4000]}[lg;dl;th0]; R:r 0; D:R`draws; lt:D[;1]; M:$[nc;.fun.mu each D;D[;2+til 4]]; `nm`R`lt`M`sec!(nm;R;lt;M;r 1)}";
  "\\t dmpF:(dmpFr[`centred;.fun.cen[dmpFy;dmpFse];0.8;dmpFth0;0b];dmpFr[`centred99;.fun.cen[dmpFy;dmpFse];0.99;dmpFth0;0b];dmpFr[`nonCentred;.fun.nc[dmpFy;dmpFse];0.8;(avg dmpFy;log 2f),4#0f;1b])";
  "dmpA3:{[x] R:x`R; tau:exp x`lt; `param`delta`eps`divergent`meanDepth`gradsPerIter`tauMean`tauQ05`tauQ50`logTauEss`eBfmi`seconds!(x`nm;$[x[`nm]=`centred99;0.99;0.8];R`eps;sum R`div;avg R`dep;avg R`nl;avg tau;.mc.qt[.05] tau;.mc.qt[.5] tau;.gb.ess x`lt;.hm.ebfmi R`E;x`sec)} each dmpF; dmpA3";
  "dmpA3m:([] algo:dmpAg`algo; n:dmpAg`n; ybar:dmpFy; se:dmpFse; centred:avg dmpF[0]`M; nonCentred:avg dmpF[2]`M; q05:.mc.qt[.05] each flip dmpF[2]`M; q95:.mc.qt[.95] each flip dmpF[2]`M); dmpA3m";
  / where the centred chain diverged: log τ at its divergent transitions, against all its draws
  "dmpDv:where (dmpF[0]`R)`div; `nDivergent`logTauAtDivergences`logTauAll`logTauNonCentredQ05!(count dmpDv;avg dmpF[0][`lt] dmpDv;avg dmpF[0]`lt;.mc.qt[.05] dmpF[2]`lt)";
  / ── Lab B1: GARCH(1,1), Chapter One's ridge, five samplers on one posterior
  "dmpGl:.garch.lg dmpRg; dmpG0:.garch.th[0.1;0.1;0.8]; `lpCh1`lpCh3`jacobian!(.post.garch[dmpRg;0.1 0.1 0.8];first dmpGl dmpG0;(log 0.1)+(2*log 0.9)+(log 0.1)+(log 1%9)+log 8%9)";
  "\\t dmpGc:dmpTime {.mc.fit[.post.garch dmpRg;0.1 0.1 0.8;0.02 0.02 0.02;20000;5000]}";
  "\\t dmpGa:dmpTime {.mc.am[.post.garch dmpRg;0.1 0.1 0.8;0.005 0.005 0.005;500;20;15000]}";
  "\\t dmpGm:dmpTime {.hm.sample[.hm.kMala dmpGl;dmpGl;0.574;dmpG0;1000;10000]}";
  "\\t dmpGh:dmpTime {.hm.sample[.hm.kHmcJ[dmpGl;8];dmpGl;0.8;dmpG0;1000;2000]}";
  "\\t dmpGn:dmpTime {.hm.sample[.hm.kNuts[dmpGl;10];dmpGl;0.8;dmpG0;1000;2000]}";
  "dmpGD:(5000_(dmpGc 0)`draws;(dmpGa 0)`draws;.garch.wab each (dmpGm 0)`draws;.garch.wab each (dmpGh 0)`draws;.garch.wab each (dmpGn 0)`draws)";
  / evaluations: Chapter One's component-wise sweep costs 3 log posteriors; adaptive Metropolis 1 a step, 10,000 to learn; the gradient samplers count gradients, warm-up included
  "dmpGe:(3*25000;10000+15000;(sum (dmpGm 0)`nl)+1000;(sum (dmpGh 0)`nl)+1000*avg (dmpGh 0)`nl;(sum (dmpGn 0)`nl)+1000*avg (dmpGn 0)`nl)";
  "dmpGs:(dmpGc 1;dmpGa 1;dmpGm 1;dmpGh 1;dmpGn 1)";
  "dmpB1:([] sampler:`ch1ComponentMH`ch1Adaptive`mala`hmcJittered`nuts; kept:count each dmpGD; evals:dmpGe; seconds:dmpGs; essOmega:{.gb.ess x[;0]} each dmpGD; essA:{.gb.ess x[;1]} each dmpGD; essB:{.gb.ess x[;2]} each dmpGD); update minEss:min each flip (essOmega;essA;essB) from `dmpB1";
  "update essPerSec:minEss%seconds, essPer1kEvals:1000*minEss%evals from `dmpB1; dmpB1";
  "([] sampler:dmpB1`sampler; eps:(0n;0n;(dmpGm 0)`eps;(dmpGh 0)`eps;(dmpGn 0)`eps); accept:(avg (dmpGc 0)`acc;(dmpGa 0)`acc;avg (dmpGm 0)`a;avg (dmpGh 0)`a;avg (dmpGn 0)`a); divergent:(0;0;0;sum (dmpGh 0)`div;sum (dmpGn 0)`div); meanDepth:(0n;0n;0n;0n;avg (dmpGn 0)`dep))";
  ".gb.summ[`omega`a`b;dmpGD 4]";
  ".gb.summ[`omega`a`b;dmpGD 1]";
  "dmpGC:{x cor/:\\:x} flip dmpGD 4; `corOmegaA`corOmegaB`corAB`corABlogit!(dmpGC[0;1];dmpGC[0;2];dmpGC[1;2];{x[;1] cor x[;2]} (dmpGn 0)`draws)";
  "dmpGv:.garch.var99[dmpRg] each .mc.thin[2;(dmpGn 0)`draws]; `var99q05`q50`q95!.mc.qt[.05 .5 .95] dmpGv";
  "`ebfmiNuts`ebfmiHmc!(.hm.ebfmi (dmpGn 0)`E;.hm.ebfmi (dmpGh 0)`E)";
  / ── Lab B2: a multi-factor model with many betas. NUTS on all 360 parameters, against Gibbs and a random walk
  "dmpFl:.mf.lg[dmpFc`F;dmpFc`R]";
  "\\t dmpFn:dmpTime {.hm.sample[.hm.kNuts[dmpFl;10];dmpFl;0.8;.mf.th0[50;5];1000;2000]}";
  "dmpFN:dmpFn 0; `eps`accept`divergent`meanDepth`gradsPerIter`ebfmi!(dmpFN`eps;avg dmpFN`a;sum dmpFN`div;avg dmpFN`dep;avg dmpFN`nl;.hm.ebfmi dmpFN`E)";
  "dmpFs0:`ab`v`m`s2!(.mf.ols dmpFS;50#2f;5#0f;5#0.1)";
  "\\t dmpFg:dmpTime {.gb.chain[.mf.step dmpFS;.mf.f;dmpFs0;5000;1000]}";
  "dmpFG:1000_(dmpFg 0)`draws";
  "dmpFNb:{(x[350+til 5]),(exp x[355+til 5]),.mf.betas[50;5;x]} each dmpFN`draws";
  "dmpFsd:dev each flip dmpFN`draws";
  "\\t dmpFr:dmpTime {.g.rw[.g.lp dmpFl;dmpFsd;avg dmpFN`draws;20000]}";
  "dmpFR:{(x[350+til 5]),(exp x[355+til 5]),.mf.betas[50;5;x]} each 5000_(dmpFr 0)`draws";
  "dmpB2:{[nm;D;sec;evals] e:.gb.ess each flip D; `sampler`kept`seconds`evals`essMin`essMedian`essMinPerSec`essMinPer1kEvals!(nm;count D;sec;evals;min e;med e;(min e)%sec;1000*(min e)%evals)}'[`nuts`gibbs`rwHandedScales;(dmpFNb;dmpFG;dmpFR);(dmpFn 1;dmpFg 1;dmpFr 1);((sum dmpFN`nl)+1000*avg dmpFN`nl;5000;20000)]; dmpB2";
  "([] param:`m1`m2`m3`m4`m5`s1`s2`s3`s4`s5; truth:(dmpFc`m),dmpFc`s; nuts:avg dmpFNb[;til 10]; gibbs:avg dmpFG[;til 10]; nutsSd:dev each flip dmpFNb[;til 10]; gibbsSd:dev each flip dmpFG[;til 10]; rw:avg dmpFR[;til 10])";
  "dmpBt:raze dmpFc`B; dmpBo:raze 1_'.mf.ols dmpFS; dmpBn:avg dmpFNb[;10+til 250]; dmpBg:avg dmpFG[;10+til 250]";
  "`rmseOls`rmseNuts`rmseGibbs`maxAbsNutsMinusGibbsOverSd!({sqrt avg x*x} dmpBo-dmpBt;{sqrt avg x*x} dmpBn-dmpBt;{sqrt avg x*x} dmpBg-dmpBt;max abs (dmpBn-dmpBg)%dev each flip dmpFNb[;10+til 250])";
  "([] factor:`mkt`size`value`mom`quality; rmseOls:{sqrt avg x*x} each flip 5 cut dmpBo-dmpBt; rmseNuts:{sqrt avg x*x} each flip 5 cut dmpBn-dmpBt)";
  / ── Lab C1: the square-root law with its exponent set free. Chapter One's D3 data and model, δ freed.
  "`olsLogLog_C`olsLogLog_delta!.sr.ols[dmpK;dmpLu;dmpY]";
  "dmpSq:.sr.lg[dmpK;dmpLu;dmpY;0f]; dmpSt0:.sr.th0[dmpK;dmpLu;dmpY]";
  "\\t dmpSa:dmpTime {.mc.am[.g.lp dmpSq;dmpSt0;0.2 0.05 0.02 0.02 0.1;500;20;15000]}";
  "\\t dmpSn:dmpTime {.hm.sample[.hm.kNuts[dmpSq;10];dmpSq;0.8;dmpSt0;1000;2000]}";
  / two centres: the mean log participation, and c* = −cov(log C, δ)/var(δ) from the raw run's draws
  "dmpSm:avg dmpLu; dmpSs:neg ({x[;1] cov x[;2]} (dmpSn 0)`draws)%var (dmpSn 0)[`draws][;2]; `meanLogU`cStar`participationAtCStar!(dmpSm;dmpSs;exp dmpSs)";
  "dmpSqm:.sr.lg[dmpK;dmpLu;dmpY;dmpSm]; dmpSqs:.sr.lg[dmpK;dmpLu;dmpY;dmpSs]";
  "\\t dmpSc:dmpTime {.hm.sample[.hm.kNuts[dmpSqm;10];dmpSqm;0.8;@[dmpSt0;1;+;0.5*dmpSm];1000;2000]}";
  "\\t dmpSx:dmpTime {.hm.sample[.hm.kNuts[dmpSqs;10];dmpSqs;0.8;@[dmpSt0;1;+;0.5*dmpSs];1000;2000]}";
  / every run's draws back on the raw scale, log C = log C_c − δc, then (a; C; δ; s; ν)
  "dmpSD:{[D] {(x 0;exp x 1;x 2;exp x 3;2+exp x 4)} each D} each ((dmpSa 0)`draws;(dmpSn 0)`draws;{@[x;1;-;x[2]*dmpSm]} each (dmpSc 0)`draws;{@[x;1;-;x[2]*dmpSs]} each (dmpSx 0)`draws); .gb.summ[`a`C`delta`s`nu;dmpSD 3]";
  "dmpSR:((dmpSa 0;dmpSa 1);(dmpSn 0;dmpSn 1);(dmpSc 0;dmpSc 1);(dmpSx 0;dmpSx 1))";
  "dmpC1:([] sampler:`ch1Adaptive`nutsRaw`nutsCentredMean`nutsCentredCStar; centre:(0f;0f;dmpSm;dmpSs); seconds:dmpSR[;1]; evals:(25000;{(sum x`nl)+1000*avg x`nl} dmpSn 0;{(sum x`nl)+1000*avg x`nl} dmpSc 0;{(sum x`nl)+1000*avg x`nl} dmpSx 0); eps:(0n;(dmpSn 0)`eps;(dmpSc 0)`eps;(dmpSx 0)`eps); meanDepth:(0n;avg (dmpSn 0)`dep;avg (dmpSc 0)`dep;avg (dmpSx 0)`dep); divergent:(0;sum (dmpSn 0)`div;sum (dmpSc 0)`div;sum (dmpSx 0)`div); corLogCcDelta:{x[;1] cor x[;2]} each dmpSR[;0]@\\:`draws; essC:{.gb.ess x[;1]} each dmpSD; essDelta:{.gb.ess x[;2]} each dmpSD); update essPerSec:(min each flip (essC;essDelta))%seconds from `dmpC1; dmpC1";
  "`deltaMean`deltaQ05`deltaQ95`pDeltaBelowHalf!(avg dmpSD[3][;2];.mc.qt[.05] dmpSD[3][;2];.mc.qt[.95] dmpSD[3][;2];avg dmpSD[3][;2]<0.5)";
  / cost of a 200,000-share order, 1% daily vol, ADV 4m (Chapter One's example): with δ fixed at ½, and free
  "dmpU0:200000%4e6; dmpK0:1e4*0.01; dmpCo:{[d] d[;0]+d[;1]*dmpK0*dmpU0 xexp d[;2]} dmpSD 3; `u`costQ05`costQ50`costQ95!dmpU0,.mc.qt[.05 .5 .95] dmpCo");

gradDump:{[]
  file:hsym `$DMPDIR,"/gradData.txt";
  c:system"c"; system"c 2000 2000";                 / wide console so tables are not truncated
  run:{[q] "q)",q,"\n",@[{.Q.s value x};q;{"'",x,"\n"}],"\n"};
  out:raze run each gradQueries;
  system"c ",(" " sv string c);                     / restore the console size
  file 0: "\n" vs out;
  -1"wrote ",(1_string file);
  file };

/ the chains behind the charts: one CSV each in bench/. Run gradDump[] first.
chainDump:{[]
  if[not `dmpA1 in key `.; :"run gradDump[] first"];
  system"mkdir -p ",DMPDIR,"/bench";
  w:{[nm;t] d:flip 0!t; d:@[d;where 0h=type each d;{`float$x}]; t:flip d;     / mixed-number columns (1 and 7f) to float, for csv
     p:hsym `$DMPDIR,"/bench/",nm,".csv"; p 0: csv 0: t;
     -1"wrote ",(1_string p)," · ",string[count t]," rows"; p};
  / A1: efficiency against dimension; the first 40 iterations of each sampler; one leapfrog trajectory
  w["a1_dims"; dmpA1];
  w["a1_paths"; raze {[nm;D] ([] sampler:nm; i:til count D; x:D[;0]; y:D[;1])}'[`rwm`mala`nuts;(enlist[dmpS2],dmpRw2`draws;enlist[dmpS2],dmpMl2`draws;enlist[dmpS2],dmpNu2`draws)]];
  w["a1_traj"; ([] step:til count dmpTr; x:dmpTr[;0;0]; y:dmpTr[;0;1])];
  / A2: energy error against ε; leapfrog and Euler in phase space; ESS against path length; the mass matrix
  w["a2_eps"; dmpA2e];
  w["a2_phase"; ([] step:til 61; lfTheta:dmpLf[;0;0]; lfP:dmpLf[;1;0]; euTheta:dmpEu[;0;0]; euP:dmpEu[;1;0])];
  w["a2_path"; dmpA2p];
  w["a2_mass"; dmpA2m];
  / A3: the draws in (μ_1, log τ), divergent transitions marked, centred and non-centred
  w["a3_draws"; raze {[x] ([] param:x`nm; i:til count x`lt; logTau:x`lt; mu1:(x`M)[;0]; divergent:(x`R)`div)} each dmpF];
  w["a3_summary"; dmpA3];
  w["a3_algos"; dmpA3m];
  / B1: the samplers' table, NUTS' draws in (ω, a, b), the first 300 draws of each sampler's b, the VaR draws
  w["b1_compare"; dmpB1];
  w["b1_draws"; ([] omega:(dmpGD 4)[;0]; a:(dmpGD 4)[;1]; b:(dmpGD 4)[;2])];
  w["b1_trace"; ([] i:til 300; ch1ComponentMH:300#(dmpGD 0)[;2]; ch1Adaptive:300#(dmpGD 1)[;2]; mala:300#(dmpGD 2)[;2]; nuts:300#(dmpGD 4)[;2])];
  w["b1_acf"; ([] lag:1+til 60; ch1ComponentMH:.mc.acf[(dmpGD 0)[;2];60]; ch1Adaptive:.mc.acf[(dmpGD 1)[;2];60]; mala:.mc.acf[(dmpGD 2)[;2];60]; hmcJittered:.mc.acf[(dmpGD 3)[;2];60]; nuts:.mc.acf[(dmpGD 4)[;2];60])];
  w["b1_var99"; ([] var99:dmpGv)];
  / B2: the samplers' table; every beta: truth, least squares, NUTS, Gibbs
  w["b2_compare"; dmpB2];
  w["b2_betas"; ([] stock:raze 5#/:til 50; factor:250#`mkt`size`value`mom`quality; truth:dmpBt; ols:dmpBo; nuts:dmpBn; gibbs:dmpBg; nutsSd:dev each flip dmpFNb[;10+til 250])];
  w["b2_trace"; ([] i:til 2000; nutsS1:2000#dmpFNb[;5]; gibbsS1:2000#dmpFG[;5]; rwS1:2000#dmpFR[;5])];
  / C1: the samplers' table; draws in (log C, δ) under both parameterisations; the orders
  w["c1_compare"; dmpC1];
  w["c1_draws"; ([] i:til 2000; logCRaw:(dmpSn 0)[`draws][;1]; deltaRaw:(dmpSn 0)[`draws][;2]; logCMean:(dmpSc 0)[`draws][;1]; deltaMean:(dmpSc 0)[`draws][;2]; logCStar:(dmpSx 0)[`draws][;1]; deltaStar:(dmpSx 0)[`draws][;2])];
  w["c1_points"; ([] logU:dmpLu; k:dmpK; costBps:dmpY)] };

-1"dump → gradDump[]  writes ",DMPDIR,"/gradData.txt; then chainDump[] writes bench/*.csv";
