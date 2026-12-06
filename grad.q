/ grad.q — Markov chain Monte Carlo in q. Chapter Three: gradients — MALA, then HMC, then NUTS.
/ Adds .hm beside Chapter One's .mc (mcmc.q) and Chapter Two's .gb (gibbs.q), both unchanged.
/ A model is now one function, lg: θ -> (log p(y|θ) + log p(θ); its gradient), the two together
/ because they share almost all their work. Every sampler here takes lg and a diagonal inverse
/ mass matrix Mi (a vector: the scale each coordinate moves on; all 1s to begin with).
/ Load: q grad.q        Then: \l models.q   for the labs' log posteriors and data.

if[not `mc in key `; system"l mcmc.q"];
if[not `gb in key `; system"l gibbs.q"];

\d .hm

/ ---------- gradients, checked ------------------------------------------------
/ central differences: a slow, model-free gradient, only for checking a hand-written one
fd:{[lg;th;h] I:.mc.eye count th; ((first each lg each th+/:h*I)-first each lg each th-/:h*I)%2*h}
/ the largest relative error of lg's gradient against fd, at θ (relative to the larger of |f| and 10⁻³ max|f|,
/ so a component that is nearly zero is not judged by rounding in the differences)
gcheck:{[lg;th] g:last lg th; f:fd[lg;th;1e-6]; max (abs g-f)%(1e-3*max abs f)|abs f}

/ ---------- energy and the leapfrog --------------------------------------------
/ H(θ, p) = −log p(θ|y) + ½ pᵀ M⁻¹ p: potential plus kinetic. A null H (an overflow) counts as infinite.
fixH:{$[null x;0w;x]}
en:{[lp;p;Mi] fixH (.5*p wsum Mi*p)-lp}
/ one leapfrog step from x = (θ; p; lp; g): half a kick, a full drift, half a kick. One gradient.
leap1:{[lg;e;Mi;x] p:x[1]+.5*e*x 3; th:x[0]+e*Mi*p; r:lg th; (th;p+.5*e*r 1;r 0;r 1)}
/ L steps, and the whole path (L+1 points) for drawing
leap:{[lg;e;Mi;L;x] L leap1[lg;e;Mi]/x}
path:{[lg;e;Mi;L;x] L leap1[lg;e;Mi]\x}
/ Euler's method, for contrast: kick and drift with the same, old gradient. Not reversible; its energy drifts.
euler1:{[lg;e;Mi;x] r:lg th:x[0]+e*Mi*x 1; (th;x[1]+e*x 3;r 0;r 1)}

/ ---------- the state every kernel returns -------------------------------------
/ th lp g: where the chain is.  a: the acceptance probability of this transition (for step-size
/ adaptation).  div: whether it diverged.  nl: gradients spent.  dep: NUTS tree depth.  E: the energy.
init:{[lg;th] r:lg th; `th`lp`g`a`div`nl`dep`E!(th;r 0;r 1;1f;0b;0;0;0n)}

/ ---------- MALA -----------------------------------------------------------------
/ θ* = θ + (ε²/2) M⁻¹∇log p(θ) + ε M^(−½) z: a random walk pulled uphill by the gradient.
/ q is not symmetric, so the Hastings term stays: log r = lp* − lp + log q(θ|θ*) − log q(θ*|θ).
/ z and u are supplied, so a check can feed the same numbers to another implementation.
malaz:{[lg;e;Mi;s;z;u]
  m:s[`th]+.5*e*e*Mi*s`g; th:m+e*(sqrt Mi)*z; r:lg th;               / the proposal, and its lp and gradient
  b:(s[`th]-th+.5*e*e*Mi*r 1)%e*sqrt Mi;                              / the way back, in units of the noise
  lr:(r[0]-s`lp)+(.5*z wsum z)-.5*b wsum b;                           / log q(θ*|θ) = −½z·z;  log q(θ|θ*) = −½b·b
  lr:$[null lr;-0w;lr]; a:1f&exp lr;
  $[(log u)<lr; `th`lp`g`a`div`nl`dep`E!(th;r 0;r 1;a;0b;1;0;0n); s,`a`div`nl`dep!(a;0b;1;0)]}

/ ---------- HMC ------------------------------------------------------------------
/ p ~ N(0, M), L leapfrog steps of size ε, accept with probability min(1, exp(H₀ − H₁)).
/ The leapfrog is reversible and keeps volume, so no Hastings term: only the energy error.
/ A transition whose energy error passes 1000 has left the posterior's region: a divergence.
hmcz:{[lg;e;L;Mi;s;z;u]
  p:z%sqrt Mi; H0:en[s`lp;p;Mi];
  t:leap[lg;e;Mi;L;(s`th;p;s`lp;s`g)]; H1:en[t 2;t 1;Mi]; d:H1-H0;
  a:1f&exp neg d;
  $[(log u)<neg d; `th`lp`g`a`div`nl`dep`E!(t 0;t 2;t 3;a;d>1000;L;0;H1);
                   s,`a`div`nl`dep`E!(a;d>1000;L;0;H0)]}

/ ---------- NUTS: Hoffman & Gelman (2014), Algorithm 3 ---------------------------
/ Double the trajectory, forwards or backwards at random, until it starts to turn back on itself.
/ A tree is a dictionary: m and p its two edges, c the point it offers (each (θ; p; lp; g)),
/ n how many of its points lie in the slice, s whether it is still good (no U-turn, no divergence),
/ a and na the acceptance-probability sum and count (for adapting ε), div whether any leaf diverged.
DMAX:1000f
noturn:{[Mi;m;p] d:p[0]-m 0; ((d wsum Mi*m 1)>=0)&(d wsum Mi*p 1)>=0}
leaf:{[lg;e;Mi;x;lu;v;H0] t:leap1[lg;v*e;Mi;x]; H:en[t 2;t 1;Mi];
  `m`p`c`n`s`a`na`div!(t;t;t;`long$lu<=neg H;lu<DMAX-H;$[H=0w;0f;1f&exp H0-H];1;not lu<DMAX-H)}
tree:{[lg;e;Mi;x;lu;v;j;H0]
  if[j=0; :leaf[lg;e;Mi;x;lu;v;H0]];
  t:.z.s[lg;e;Mi;x;lu;v;j-1;H0];                                      / the first half
  if[not t`s; :t];
  u:.z.s[lg;e;Mi;$[v<0;t`m;t`p];lu;v;j-1;H0];                         / the second half, from the far edge
  n:t[`n]+u`n; m:$[v<0;u`m;t`m]; p:$[v<0;t`p;u`p];
  c:$[n=0;t`c;(first 1?1f)<u[`n]%n;u`c;t`c];                          / one point, uniform over the slice
  `m`p`c`n`s`a`na`div!(m;p;c;n;u[`s]&noturn[Mi;m;p];t[`a]+u`a;t[`na]+u`na;t[`div]|u`div)}
/ one doubling of the whole trajectory
grow:{[lg;e;Mi;lu;H0;T]
  v:$[.5>first 1?1f;-1f;1f]; k:$[v<0;`m;`p];
  t:tree[lg;e;Mi;T k;lu;v;T`j;H0];
  T[k]:t k;
  if[t[`s]&(first 1?1f)<t[`n]%T`n; T[`c]:t`c];                       / the new half replaces the offer, w.p. n'/n
  T[`n]+:t`n; T[`a]+:t`a; T[`na]+:t`na; T[`div]:T[`div]|t`div; T[`j]+:1;
  T[`s]:t[`s]&noturn[Mi;T`m;T`p];
  T}
nuts:{[lg;maxd;e;Mi;s]
  p:(.mc.nrm count s`th)%sqrt Mi; H0:en[s`lp;p;Mi];
  lu:(log 1-first 1?1f)-H0;                                           / the slice: log u, u ~ U(0, e^−H₀)
  x:(s`th;p;s`lp;s`g);
  T:{[d;T] T[`s]&T[`j]<d}[maxd] grow[lg;e;Mi;lu;H0]/`m`p`c`n`s`a`na`div`j!(x;x;x;1;1b;0f;0;0b;0);
  c:T`c;
  `th`lp`g`a`div`nl`dep`E!(c 0;c 2;c 3;T[`a]%1|T`na;T`div;T`na;T`j;en[c 2;c 1;Mi])}

/ ---------- kernels: each maps (ε; M⁻¹; state) to the next state -----------------
kMala:{[lg;e;Mi;s] malaz[lg;e;Mi;s;.mc.nrm count s`th;1-first 1?1f]}
kHmc:{[lg;L;e;Mi;s] hmcz[lg;e;L;Mi;s;.mc.nrm count s`th;1-first 1?1f]}
kHmcJ:{[lg;L;e;Mi;s] hmcz[lg;e;1+first 1?-1+2*L;Mi;s;.mc.nrm count s`th;1-first 1?1f]}   / L jittered: uniform on 1..2L−1
kNuts:{[lg;maxd;e;Mi;s] nuts[lg;maxd;e;Mi;s]}

/ ---------- adaptation: ε by dual averaging, M from the warm-up's draws ---------
/ Hoffman & Gelman (2014), §3.2: push the running mean acceptance towards a target δ.
/ γ = 0.05, t₀ = 10, κ = 0.75; μ = log 10ε₀ biases ε upwards, where steps are cheaper.
daI:{[e] `mu`le`leb`hb`m!(log 10*e;log e;0f;0f;0)}
daU:{[dl;d;a] m:d[`m]+1; w:1%m+10; hb:((1-w)*d`hb)+w*dl-a;
  le:d[`mu]-(sqrt m)*hb%0.05; mk:m xexp -0.75;
  `mu`le`leb`hb`m!(d`mu;le;(mk*le)+(1-mk)*d`leb;hb;m)}
/ a first ε: double or halve until one leapfrog step's acceptance crosses ½ (Hoffman & Gelman, Algorithm 4)
findE:{[lg;Mi;s] p:(.mc.nrm count s`th)%sqrt Mi; H0:en[s`lp;p;Mi]; x:(s`th;p;s`lp;s`g);
  dh:{[lg;Mi;x;H0;e] t:leap1[lg;e;Mi;x]; H0-en[t 2;t 1;Mi]}[lg;Mi;x;H0];
  a:$[(dh 1f)>log .5;1;-1];
  first {[dh;a;y] (y[1]<60)&(a*dh y 0)>neg a*log 2}[dh;a] {[a;y] (y[0]*2 xexp a;y[1]+1)}[a]/(1f;0)}
/ a diagonal M⁻¹ from warm-up draws: each coordinate's variance, shrunk a little towards 10⁻³ (as Stan)
massv:{[W] n:count W; ((n%n+5)*var each flip W)+1e-3*5%n+5}
/ n transitions with ε adapted after each; returns the last state, the averager, every θ visited
adapt:{[kern;dl;Mi;n;s;e0]
  r:{[kern;dl;Mi;x;i] s:kern[exp x[1]`le;Mi;x 0]; (s;daU[dl;x 1;s`a])}[kern;dl;Mi]\[(s;daI e0);til n];
  `s`d`ths!(last[r] 0;last[r] 1;{x`th} each r[;0])}

/ ---------- the driver ------------------------------------------------------------
/ Warm-up in two halves. First: ε adapted, M = I. Then M⁻¹ = the variances of the first half's
/ last half, and ε adapted again from a fresh start. Then both are frozen at ε̄ (dual averaging's
/ running average) and n transitions are kept, all from one fixed kernel, so the ordinary MCMC
/ guarantees hold — Chapter One's rule for adaptive Metropolis, here for ε and M.
/ kern is a kernel with its model supplied (kNuts[lg;10], kMala lg, kHmc[lg;20]); dl the target acceptance.
/ massv:0b keeps M = I throughout (Lab A2 measures what the mass matrix is worth).
sampleM:{[kern;lg;dl;useM;th0;nw;n]
  s:init[lg;th0]; I:(count th0)#1f; n1:nw div 2;
  A:adapt[kern;dl;I;n1;s;findE[lg;I;s]];
  Mi:$[useM;massv (n1 div 2)_A`ths;I];
  B:adapt[kern;dl;Mi;nw-n1;A`s;findE[lg;Mi;A`s]];
  e:exp B[`d]`leb;
  S:1_kern[e;Mi]\[n;B`s];
  `draws`eps`Mi`a`div`nl`dep`E!(S@\:`th;e;Mi;S@\:`a;S@\:`div;S@\:`nl;S@\:`dep;S@\:`E)}
sample:{[kern;lg;dl;th0;nw;n] sampleM[kern;lg;dl;1b;th0;nw;n]}
/ the same, with ε and M⁻¹ given: no warm-up at all
fixed:{[kern;lg;e;Mi;th0;n] S:1_kern[e;Mi]\[n;init[lg;th0]];
  `draws`eps`Mi`a`div`nl`dep`E!(S@\:`th;e;Mi;S@\:`a;S@\:`div;S@\:`nl;S@\:`dep;S@\:`E)}

/ a list of states with the same keys, as a table (q may already have made it one)
tab:{$[98h=type x;x;flip k!{[x;k] x@\:k}[x] each k:key first x]}
/ chains from supplied randomness: Z an n×k matrix of N(0,1), U n uniforms in (0,1].
/ The PyKX check feeds NumPy the same Z and U and demands the same chain. A scan with its seed in brackets,
/ f\[s0;Z;U], returns one state per row of Z: the seed is not among them.
hmcZ:{[lg;e;L;Mi;th0;Z;U] tab {[lg;e;L;Mi;s;z;u] hmcz[lg;e;L;Mi;s;z;u]}[lg;e;L;Mi]\[init[lg;th0];Z;U]}
malaZ:{[lg;e;Mi;th0;Z;U] tab {[lg;e;Mi;s;z;u] malaz[lg;e;Mi;s;z;u]}[lg;e;Mi]\[init[lg;th0];Z;U]}

/ ---------- diagnostics beyond Chapters One and Two -------------------------------
/ E-BFMI: how far one momentum draw moves the energy, against how far the energy spreads.
/ Below 0.3 the momentum resampling cannot explore the energy levels: heavy tails, a funnel.
ebfmi:{[x] d:1_deltas x; m:x-avg x; (d wsum d)%m wsum m}
/ one row per sampler: what it cost and what it bought
cost:{[nm;r;sec;D] e:.gb.ess each flip D; g:sum r`nl;
  `sampler`iters`eps`accept`divergent`gradsPerIter`minEss`essPer1kGrad`essPerSec!(nm;count D;r`eps;avg r`a;sum r`div;g%count D;min e;1000*(min e)%g;(min e)%sec)}

\d .
