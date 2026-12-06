if[not `hm in key `; system"l grad.q"];                                        / models need the .hm engine (it loads .mc and .gb)
/ models.q — Chapter Three's labs: synthetic data (.sim) and, for each model, lg: its log posterior and
/ gradient together. Data come first in every argument list and θ last, so lg:.garch.lg[r] is a projection.
/ Every gradient here is written by hand and checked against .hm.fd in dump.q.

/ ======================= A · Gaussians, where the answer is known =======================
/ N(0, I) in d dimensions, and N(0, diag v): lp = −½ Σ θ²/v, gradient −θ/v
.g.iso:{[th] g:neg th; (.5*th wsum g;g)}
.g.diag:{[v;th] g:neg th%v; (.5*th wsum g;g)}
/ N(0, Σ) given its precision P = Σ⁻¹
.g.full:{[P;th] g:neg P mmu th; (.5*th wsum g;g)}
.g.cor2:{[r] .g.full[inv (1f,r;r,1f)]}                                            / two coordinates, correlation r
/ Chapter One's random walk, as the baseline: block steps (2.38/√d)·σ·z. Returns draws and acceptance.
.g.rw:{[lp;sd;th0;n] k:count th0; c:.mc.brw[lp;th0;(2.38%sqrt k)*sd*.mc.eye k;n];
  `draws`acc!(c`th;(last c`acc)%n)}                                        / f\[s0;Z;U] leaves out the seed: n draws
.g.lp:{[lg;th] first lg th}                                                      / the log posterior alone, for Chapter One's samplers

/ ======================= A3 · divergences: a funnel in the TCA data =======================
/ Chapter One's Lab D1: arrival slippage by algo. Here as four algo means with standard errors,
/ ȳ_k ~ N(μ_k, se_k²), μ_k ~ N(μ0, τ²), μ0 flat, τ ~ half-normal(0, 10 bps). Two ways to write θ:
/ centred      θ = (μ0; log τ; μ_1 … μ_K)
/ non-centred  θ = (μ0; log τ; η_1 … η_K), μ_k = μ0 + τ η_k, η_k ~ N(0, 1)
/ Same posterior. The centred one has a funnel — at small τ the μ_k are pinned to μ0 — and HMC's
/ fixed step cannot follow it into the neck. The non-centred one is a gentle bowl.
.sim.slip:{[]
  a:`VWAP`TWAP`POV`IS; n:400 200 60 10; mu:-3 -4 -6 -1f;
  g:raze n#'til count a;
  ([] parentOrderID:til count g; algo:a g; slipBps:mu[g]+15*.sim.tn[count g;3])}
.sim.tn:{[N;v] z:.mc.nrm N; g:(N;v)#.mc.nrm N*v; z%sqrt (sum each g*g)%v}      / Student-t, v df (integer)
.fun.agg:{[t] 0!select n:count i, ybar:avg slipBps, se:(dev slipBps)%sqrt count i by algo from t}
.fun.cen:{[y;se;th] m0:th 0; lt:th 1; t:exp lt; K:count y; m:2_th;
  d:(m-m0)%t*t; r:(y-m)%se*se;
  lp:(neg .5*(y-m) wsum r)+((1-K)*lt)+(neg .5*(m-m0) wsum d)+neg t*t%200;
  (lp;(sum d;1-(K+t*t%100)-(m-m0) wsum d),r-d)}
.fun.nc:{[y;se;th] m0:th 0; lt:th 1; t:exp lt; h:2_th;
  r:(y-m0+t*h)%se*se;
  lp:(neg .5*(y-m0+t*h) wsum r)+(neg .5*h wsum h)+lt-t*t%200;
  (lp;(sum r;(1+t*h wsum r)-t*t%100),(t*r)-h)}
/ μ_k from a non-centred draw, to compare the two on the same scale
.fun.mu:{[th] th[0]+(exp th 1)*2_th}

/ ======================= B1 · GARCH(1,1): Chapter One's ridge =======================
/ Chapter One's Labs B3 and B5: h_t = ω + a r²_(t−1) + b h_(t−1), h_1 = var r, % returns, flat prior on
/ the stationary region. Its .post.garch is copied here unchanged, for its samplers.
.sim.garch:{[w;a;b;n] last each {[w;a;b;s;z] h:w+(a*s[1]*s[1])+b*s 0; (h;z*sqrt h)}[w;a;b]\[(w%1-a+b;0f);.mc.nrm n]}
.post.gh:{[r;w;a;b] (var r),{[w;a;b;hp;rp] w+(a*rp*rp)+b*hp}[w;a;b]\[var r;-1_r]}
.post.garch:{[r;th] w:th 0; a:th 1; b:th 2;
  if[(w<=0)|(a<0)|(b<0)|1<=a+b; :-0w];
  h:.post.gh[r;w;a;b]; neg .5*sum (log h)+(r*r)%h}
/ The same posterior on an unbounded θ, as a gradient sampler needs: θ = (log ω; logit(a+b); logit(a/(a+b))).
/ Persistence p = a + b and the split s = a/p. The flat prior on (ω, a, b) becomes, on θ, its Jacobian:
/ log ω + 2 log p + log(1−p) + log s + log(1−s).
/ The gradient runs through the recursion: dh_t = (1; r²_(t−1); h_(t−1)) + b dh_(t−1), for (ω, a, b) at once —
/ one more scan, over 3-vectors, beside the one that makes h.
.garch.sg:{1%1+exp neg x}
.garch.wab:{[th] w:exp th 0; p:.garch.sg th 1; s:.garch.sg th 2; (w;p*s;p*1-s)}
.garch.lg:{[r;th]
  w:exp th 0; p:.garch.sg th 1; s:.garch.sg th 2; a:p*s; b:p*1-s; T:count r; r2:r*r;
  h:{[b;x;c] c+b*x}[b]\[0f;(var r),w+a*-1_r2];                       / h_1 = var r, then ω + a r² + b h
  D:{[b;x;c] c+b*x}[b]\[0 0 0f;(enlist 0 0 0f),flip ((T-1)#1f;-1_r2;-1_h)];   / ∂h_t/∂(ω, a, b)
  q:.5*((r2%h)-1)%h;                                                   / ∂ℓ/∂h_t
  ga:q mmu D;                                                          / ∂ℓ/∂(ω, a, b)
  jac:(2*log p)+(log 1-p)+(log s)+(log 1-s)+th 0;
  lp:jac-.5*sum (log h)+r2%h;
  j:p*1-p; k:s*1-s;
  (lp;((ga[0]*w)+1;(j*(ga[1]*s)+ga[2]*1-s)+2-3*p;(p*k*ga[1]-ga 2)+1-2*s))}
.garch.th:{[w;a;b] p:a+b; (log w;log p%1-p;log a%b)}                  / (ω, a, b) → θ, to start a chain
.garch.var99:{[r;th] .post.var99[r] .garch.wab th}
.post.var99:{[r;th] h:.post.gh[r;th 0;th 1;th 2]; rT:last r; 2.326*sqrt th[0]+(th[1]*rT*rT)+th[2]*last h}

/ ======================= B2 · a multi-factor model with many betas =======================
/ N stocks, K factors, T days. r_it = α_i + Σ_k β_ik f_kt + e_it, e_it ~ N(0, σ_i²).
/ The betas are pooled by factor: β_ik ~ N(m_k, s_k²). Priors: α_i ~ N(0, 1), m_k ~ N(0, 2²),
/ s_k² ~ IG(2, 0.1), flat on log σ_i. With N = 50, K = 5: 250 betas and 360 parameters in all.
/ Non-centred for the gradient sampler: β_ik = m_k + s_k z_ik, z_ik ~ N(0, 1).
/ θ = (α (N); z (N×K, by stock); log σ (N); m (K); log s (K)).
.sim.fac:{[N;K;T]
  C:(1 .3 .2 .1 .3;.3 1 .4 -.2 .1;.2 .4 1 -.3 -.1;.1 -.2 -.3 1 .2;.3 .1 -.1 .2 1);  / factor correlations
  sd:1 .5 .5 .6 .4; L:.mc.chol C*sd*/:sd;                              / % a day
  F:L mmu (K;T)#.mc.nrm K*T;                                           / K×T
  m:1 .2 -.1 .1 .3; s:.3 .4 .3 .3 .2;
  B:m+/:s*/:(N;K)#.mc.nrm N*K; al:0.02*.mc.nrm N; sg:1+1.5*N?1f;
  R:(al+B mmu F)+sg*(N;T)#.mc.nrm N*T;
  `F`R`B`alpha`sigma`m`s!(F;R;B;al;sg;m;s)}
.mf.split:{[N;K;th] o:N*K+1;
  `al`Z`ls`m`lt!(N#th;(N;K)#N _th;N#o _th;K#(o+N)_th;K#(o+N+K)_th)}
.mf.lg:{[F;R;th] N:count R; K:count F; T:count first F; x:.mf.split[N;K;th];
  Z:x`Z; s:exp x`lt; v:exp 2*x`ls;
  B:(x`m)+/:s*/:Z;                                                     / β = m + s z
  E:R-(x`al)+B mmu F; W:E%v;                                           / residuals, and residuals over σ²
  gB:W mmu flip F;                                                     / ∂ℓ/∂β, N×K
  lp:(neg T*sum x`ls)+(neg .5*sum sum E*W)+(neg .5*(x`al) wsum x`al)+(neg .5*sum sum Z*Z)+neg ((x`m) wsum x`m)%8;
  lp+:sum (-4*x`lt)-0.1%s*s;                                           / s² ~ IG(2, 0.1), on log s
  g:((sum each W)-x`al),(raze (gB*\:s)-Z),((neg T)+sum each E*W),((sum gB)-(x`m)%4),(s*sum gB*Z)+(-4)+0.2%s*s;
  (lp;g)}
.mf.betas:{[N;K;th] x:.mf.split[N;K;th]; raze (x`m)+/:(exp x`lt)*/:x`Z}  / every β_ik from one draw, by stock
.mf.th0:{[N;K] ((N*K+2)#0f),(K#0f),K#log 0.3}
/ Chapter Two's way, for comparison: the same model, centred, by Gibbs. Every conditional is exact:
/ (α_i, β_i) | · normal — a regression on the factors with the pool as its prior; σ_i² | · inverse gamma;
/ m_k | · normal; s_k² | · inverse gamma. One sweep draws 50 small regressions.
.mf.suff:{[F;R] T:count first F; X:flip enlist[T#1f],F;                     / T×(K+1)
  `X`XX`XR`RR`T!(X;flip[X] mmu X;R mmu X;sum each R*R;T)}
.mf.step:{[S;s] N:count S`XR; K:-1+count first S`XR;
  Di:1f,K#1%s`s2;                                                      / the prior precisions: α, then the betas
  pm:0f,(s`m)%s`s2;
  ab:{[S;Di;pm;v;xr;rr] P:(S[`XX]%v)+.mc.eye[count Di]*\:Di;            / posterior precision
    Vi:inv P; .gb.mvn[Vi mmu (xr%v)+pm;.mc.chol Vi]}[S;Di;pm]'[s`v;S`XR;S`RR];
  e:{[S;b;xr;rr] rr-(2*b wsum xr)-b wsum S[`XX] mmu b}[S]'[ab;S`XR;S`RR];       / e'e per stock
  v:{[T;q] .gb.ig[.5*T;.5*q]}[S`T] each e;
  B:1_'ab;
  P:(N%s`s2)+1%4f; m:((sum B)%(s`s2)*P)+(sqrt 1%P)*.mc.nrm K;
  d:B-\:m; s2:{[n;q] .gb.ig[2+.5*n;0.1+.5*q]}[N] each sum d*d;
  `ab`v`m`s2!(ab;v;m;s2)}
.mf.f:{(x`m),(sqrt x`s2),raze 1_'x`ab}                                 / m, s, then every β by stock
.mf.ols:{[S] {[S;xr] inv[S`XX] mmu xr}[S] each S`XR}                   / per-stock least squares, (α, β)

/ ======================= C1 · the square-root law, exponent set free =======================
/ Chapter One's Lab D3 fitted cost_i = a + C·x_i + e_i with x_i = 1e4·σ_i·√(Q_i/ADV_i) and Student-t errors.
/ Here the ½ is a parameter: cost_i = a + C·k_i·u_i^δ + e_i, k_i = 1e4·σ_i, u_i = Q_i/ADV_i, e ~ t_ν(0, s).
/ Participation sits near 1%, log u near −4.5: log C and δ trade off almost one for one along a ridge.
/ θ = (a; log C; δ; log s; log(ν−2)). Flat on a and C (so + log C), δ ~ N(½, 1), ν−2 ~ Exponential(0.1).
/ c moves the reference participation: C_c = C·e^(δc) is the cost coefficient at log u = c, and c = 0 is the
/ raw model. log C_c = log C + δc exactly, so the ridge's tilt changes with c, and one c makes log C_c and δ
/ uncorrelated: c* = −cov(log C, δ)/var(δ), the log participation the data pin down best. Same model, any c.
.sim.pretrade:{[N]
  sig:0.01+0.02*N?1f; adv:1e6*exp 1.5*.mc.nrm N; q:adv*exp -4.5+.mc.nrm N;   / participation near 1%
  x:1e4*sig*sqrt q%adv; cost:2+(0.8*x)+8*.sim.tn[N;3];
  big:where x>.mc.qt[.8] x; bad:neg[floor 0.02*N]?big; cost[bad]+:300f;   / 2% busted prints, on orders in the top quintile of impact
  ([] parentOrderID:til N; sigma:sig; Q:q; ADV:adv; costBps:cost)}
/ digamma ψ(x), for ν's gradient: shifted up to x ≥ 6, then the asymptotic series
.sr.psi:{$[x<6f; .z.s[x+1]-1%x; (log x)-(1%2*x)+(1%12*x*x)+(neg 1%120*x*x*x*x)+1%252*x*x*x*x*x*x]}
.sr.lg:{[k;lu;y;c;th]
  a:th 0; C:exp th 1; dl:th 2; s:exp th 3; v:2+exp th 4; n:count y;
  lx:lu-c; mx:k*exp dl*lx;                                             / k·u^δ, or k·(u/e^c)^δ
  z:(y-a+C*mx)%s; q:1+(z*z)%v;
  ll:(n*(.mc.lgam[.5*v+1]-.mc.lgam .5*v)-(.5*log v*.mc.pi)+log s)-(.5*v+1)*sum log q;
  w:(v+1)*z%s*v*q;                                                     / ∂ℓ/∂μ_i
  gv:(n*.5*(.sr.psi[.5*v+1]-.sr.psi[.5*v])-1%v)+(neg .5*sum log q)+.5*(v+1)*sum (z*z)%v*v*q;
  lp:ll+(th 1)+(th 4)-(.1*v-2)+.5*(dl-.5)*dl-.5;
  (lp;(sum w;1+C*w wsum mx;(C*w wsum mx*lx)-dl-.5;(neg n)+sum (v+1)*(z*z)%v*q;1+((v-2)*gv)-.1*v-2))}
.sr.th0:{[k;lu;y] (2f;log .8;.5;log 8f;log 1f)}
/ least squares on the log scale, for the start and to show what it misses: log(cost−a) is not defined
/ for the busted prints or the negative costs, so this uses cost > 0 only — one more reason to model.
.sr.ols:{[k;lu;y] i:where y>0; X:flip ((count i)#1f;lu i); b:inv[flip[X] mmu X] mmu flip[X] mmu log y[i]%k i; (exp b 0;b 1)}
