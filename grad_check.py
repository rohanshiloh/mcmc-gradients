"""grad_check.py — check Chapter Three's q against Python, through PyKX.

Run from the repo root (any time; it loads the q files itself):

    python3 grad_check.py

Four checks, each printed and appended to gradData.txt:
  1. Exact: HMC on Lab B1's GARCH posterior, transcribed into NumPy (the leapfrog, the energy, the
     accept test, and the gradient through the GARCH recursion), fed the momenta and uniforms q drew,
     must give the same chain to rounding.
  2. Exact: MALA, the same way, on two correlated coordinates.
  3. The gradients: q's log posteriors and gradients for GARCH, the factor model and the square-root
     law against NumPy copies of the same formulas, and against SciPy's numerical derivative.
  4. Distributions: NUTS in q on targets whose answer is known exactly — two coordinates with
     correlation 0.95, and 100 independent coordinates with scales 0.01 to 1 — against the truth.
Needs: pykx numpy scipy."""
import numpy as np, pykx as kx
from scipy import stats
from scipy.special import gammaln, digamma
from scipy.optimize import approx_fprime

kx.q('system"l models.q"; system"S 42"')
out = []
def say(s=""):
    print(s); out.append(s)
def ok(b): return "PASS" if b else "FAIL"

say("── grad_check.py: q against Python ──")

# ---------- the NumPy copies -----------------------------------------------
sg = lambda x: 1 / (1 + np.exp(-x))
def lin(b, c, x0):                                # x_t = c_t + b x_(t−1), the q scan from x0
    x, o = x0, np.empty((len(c),) + np.shape(x0))
    for t, ct in enumerate(c):
        x = ct + b * x; o[t] = x
    return o
def garch_lg(r, th):
    w, p, s = np.exp(th[0]), sg(th[1]), sg(th[2]); a, b = p * s, p * (1 - s); T = len(r); r2 = r * r
    h = lin(b, np.r_[r.var(), w + a * r2[:-1]], 0.0)
    C = np.r_[[np.zeros(3)], np.c_[np.ones(T - 1), r2[:-1], h[:-1]]]
    D = lin(b, C, np.zeros(3))
    q = .5 * ((r2 / h) - 1) / h; ga = q @ D
    lp = 2 * np.log(p) + np.log(1 - p) + np.log(s) + np.log(1 - s) + th[0] - .5 * np.sum(np.log(h) + r2 / h)
    j, k = p * (1 - p), s * (1 - s)
    return lp, np.array([ga[0] * w + 1, j * (ga[1] * s + ga[2] * (1 - s)) + 2 - 3 * p, p * k * (ga[1] - ga[2]) + 1 - 2 * s])
def mf_lg(F, R, th):
    with np.errstate(all="ignore"):          # NumPy on Apple's Accelerate warns spuriously in matmul; the comparison below is the check
        return _mf_lg(F, R, th)
def _mf_lg(F, R, th):
    N, K, T = len(R), len(F), len(F[0]); o = N * (K + 1)
    al, Z, ls, m, lt = th[:N], th[N:o].reshape(N, K), th[o:o + N], th[o + N:o + N + K], th[o + N + K:]
    s, v = np.exp(lt), np.exp(2 * ls); B = m + s * Z; E = R - (al[:, None] + B @ F); W = E / v[:, None]; gB = W @ F.T
    lp = -T * ls.sum() - .5 * (E * W).sum() - .5 * al @ al - .5 * (Z * Z).sum() - m @ m / 8 + np.sum(-4 * lt - .1 / (s * s))
    g = np.r_[W.sum(1) - al, (gB * s - Z).ravel(), -T + (E * W).sum(1), gB.sum(0) - m / 4, s * (gB * Z).sum(0) - 4 + .2 / (s * s)]
    return lp, g
def sr_lg(k, lu, y, c, th):
    a, C, dl, s, v = th[0], np.exp(th[1]), th[2], np.exp(th[3]), 2 + np.exp(th[4]); n = len(y)
    lx = lu - c; mx = k * np.exp(dl * lx); z = (y - (a + C * mx)) / s; q = 1 + z * z / v
    ll = n * ((gammaln(.5 * (v + 1)) - gammaln(.5 * v)) - (.5 * np.log(v * np.pi) + np.log(s))) - .5 * (v + 1) * np.log(q).sum()
    w = (v + 1) * z / (s * v * q)
    gv = n * .5 * ((digamma(.5 * (v + 1)) - digamma(.5 * v)) - 1 / v) - .5 * np.log(q).sum() + .5 * (v + 1) * np.sum(z * z / (v * v * q))
    lp = ll + th[1] + th[4] - .1 * (v - 2) - .5 * (dl - .5) ** 2
    return lp, np.array([w.sum(), 1 + C * (w @ mx), C * (w @ (mx * lx)) - (dl - .5), -n + np.sum((v + 1) * z * z / (v * q)), 1 + (v - 2) * gv - .1 * (v - 2)])

# the pseudo-code, as loops
def hmc_numpy(lg, e, L, Mi, th, Z, U):
    lp, g = lg(th); out_ = []
    for z, u in zip(Z, U):                         # for i = 1 to N
        p = z / np.sqrt(Mi); H0 = .5 * p @ (Mi * p) - lp
        t, pp, lq, gq = th, p, lp, g
        for _ in range(L):                         #   L leapfrog steps
            pp = pp + .5 * e * gq; t = t + e * Mi * pp; lq, gq = lg(t); pp = pp + .5 * e * gq
        H1 = .5 * pp @ (Mi * pp) - lq
        if not np.isfinite(H1): H1 = np.inf
        if np.log(u) < H0 - H1: th, lp, g = t, lq, gq   #   accept with probability min(1, e^(H0−H1))
        out_.append(th)
    return np.array(out_)
def mala_numpy(lg, e, Mi, th, Z, U):
    lp, g = lg(th); out_ = []
    for z, u in zip(Z, U):
        m = th + .5 * e * e * Mi * g; t = m + e * np.sqrt(Mi) * z; lq, gq = lg(t)
        b = (th - (t + .5 * e * e * Mi * gq)) / (e * np.sqrt(Mi))
        if np.log(u) < (lq - lp) + .5 * z @ z - .5 * b @ b: th, lp, g = t, lq, gq
        out_.append(th)
    return np.array(out_)

# 1 · exact HMC on GARCH
kx.q('r:.sim.garch[0.05;0.08;0.90;2000]; r-:avg r; lg:.garch.lg r; th0:.garch.th[0.07;0.09;0.88]')
kx.q('Z:(300;3)#.mc.nrm 900; U:1-300?1f; Mi:0.04 0.09 0.25; c:.hm.hmcZ[lg;0.1;8;Mi;th0;Z;U]')
r = kx.q('r').np(); Z = kx.q('raze Z').np().reshape(-1, 3); U = kx.q('U').np(); th0 = kx.q('th0').np()
cq = np.array(kx.q('c`th').py())
cn = hmc_numpy(lambda t: garch_lg(r, t), 0.1, 8, np.array([.04, .09, .25]), th0, Z, U)
d = np.abs(cq - cn).max(); acc = np.mean(np.any(np.diff(cn, axis=0) != 0, axis=1))
say(f"1 · exact, HMC on B1's GARCH, 300 transitions of 8 leapfrog steps (accepted {acc:.0%}): max |q − NumPy| = {d:.1e}  {ok(d < 1e-8)}")

# 2 · exact MALA
kx.q('L2:.g.cor2 0.95; Z2:(2000;2)#.mc.nrm 4000; U2:1-2000?1f; m:.hm.malaZ[L2;0.3;1 1f;0 0f;Z2;U2]')
Z2 = kx.q('raze Z2').np().reshape(-1, 2); U2 = kx.q('U2').np()
P = np.linalg.inv(np.array([[1, .95], [.95, 1]]))
mq = np.array(kx.q('m`th').py())
mn = mala_numpy(lambda t: (-.5 * t @ P @ t, -P @ t), 0.3, np.ones(2), np.zeros(2), Z2, U2)
d = np.abs(mq - mn).max()
say(f"2 · exact, MALA on two coordinates (ρ 0.95), ε 0.3, 2,000 steps: max |q − NumPy| = {d:.1e}  {ok(d < 1e-9)}")

# 3 · the gradients
rng = np.random.default_rng(7)
kx.q('fc:.sim.fac[50;5;250]; pt:.sim.pretrade[800]; k:1e4*pt`sigma; lu:log pt[`Q]%pt`ADV; y:pt`costBps')
F, R = np.array(kx.q('fc`F').py()), np.array(kx.q('fc`R').py()); k, lu, y = kx.q('k').np(), kx.q('lu').np(), kx.q('y').np()
cases = [("GARCH", 'lg', lambda t: garch_lg(r, t), np.array([np.log(.07), 2.6, -2.3]) + .1 * rng.standard_normal(3)),
         ("factors (360)", '.mf.lg[fc`F;fc`R]', lambda t: mf_lg(F, R, t), .2 * rng.standard_normal(360)),
         ("square-root law", '.sr.lg[k;lu;y;0f]', lambda t: sr_lg(k, lu, y, 0.0, t), np.array([2, np.log(.8), .5, np.log(8), np.log(.3)])),
         ("square-root law, centred", '.sr.lg[k;lu;y;avg lu]', lambda t: sr_lg(k, lu, y, lu.mean(), t), np.array([2, np.log(.8) - 2.2, .5, np.log(8), np.log(.3)]))]
for nm, qf, pf, th in cases:
    lq, gq = kx.q(qf, th).py(); lq, gq = float(lq), np.array(gq)
    lp_, gp_ = pf(th)
    gn = approx_fprime(th, lambda t: pf(t)[0], 1e-6) if len(th) < 20 else None
    e1 = max(abs(lq - lp_) / max(1, abs(lp_)), np.max(np.abs(gq - gp_) / np.maximum(1e-6, np.abs(gp_))))
    e2 = np.max(np.abs(gq - gn) / np.maximum(1e-3, np.abs(gn))) if gn is not None else float("nan")
    tol = 1e-6 if "square" in nm else 1e-8   # q's log-gamma and digamma are series, good to ~1e-9; SciPy's are exact
    say(f"3 · {nm:<26} q vs NumPy: {e1:.1e}  {ok(e1 < tol)}" + ("" if gn is None else f";  vs SciPy's numerical gradient: {e2:.1e}  {ok(e2 < 1e-3)}"))

# 4 · NUTS against known answers
kx.q('system"S 42"; n2:.hm.sample[.hm.kNuts[.g.cor2 0.95;10];.g.cor2 0.95;0.8;0 0f;1000;4000]')
D = np.array(kx.q('n2`draws').py())
x = D[::4, 0]
say(f"4 · NUTS, ρ 0.95: means {D[:,0].mean():+.3f} {D[:,1].mean():+.3f}, sds {D[:,0].std():.3f} {D[:,1].std():.3f}, corr {np.corrcoef(D.T)[0,1]:.3f}; "
    f"x₁ against N(0,1), every 4th draw: KS p = {stats.kstest(x, 'norm').pvalue:.3f}  {ok(stats.kstest(x, 'norm').pvalue > .001 and abs(np.corrcoef(D.T)[0,1]-.95) < .02)}")
kx.q('system"S 42"; v:(0.01*1+til 100) xexp 2; n100:.hm.sample[.hm.kNuts[.g.diag v;10];.g.diag v;0.8;100#0f;1000;2000]')
D = np.array(kx.q('n100`draws').py()); sd = np.arange(1, 101) / 100
ratio = D.std(0) / sd
pv = stats.kstest(D[::2, 99], stats.norm(0, 1).cdf).pvalue
say(f"4 · NUTS, 100 scales 0.01..1: sample sd ÷ true sd from {ratio.min():.3f} to {ratio.max():.3f}; coordinate 100 against N(0,1): KS p = {pv:.3f}  {ok(pv > .001 and abs(ratio - 1).max() < .15)}")

txt = open("gradData.txt").read()                 # replace an earlier run's block rather than adding another
i = txt.find("\n── grad_check.py")
with open("gradData.txt", "w") as f:
    f.write((txt if i < 0 else txt[:i]).rstrip("\n") + "\n\n" + "\n".join(out) + "\n")
say("written to the end of gradData.txt")
