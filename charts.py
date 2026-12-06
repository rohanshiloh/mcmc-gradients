"""charts.py — the Measured charts in Chapter Three's labs, drawn from the bench/*.csv files that
chainDump[] (dump.q) writes. Run from the repo root, after it:

    python3 charts.py            # writes measured/A1.svg … measured/C1.svg

Each SVG uses the page's CSS variables (--s0, --sig, --sh, --fg, --muted, --line, --sheet), so it
follows the document's light and dark themes. Needs numpy and pandas only."""
import numpy as np, pandas as pd, math, os
B = os.environ.get("BENCH", "bench")
F = 'font-family="Schibsted Grotesk,sans-serif"'
M = 'font-family="JetBrains Mono,monospace"'
C0, C1, C2, REF = "var(--s0)", "var(--sig)", "var(--sh)", "var(--muted)"   # blue / orange / teal
rd = lambda f: pd.read_csv(os.path.join(B, f))

def esc(s): return str(s).replace("&", "&amp;").replace("<", "&lt;")
def T(x, y, s, size=11, fill="var(--muted)", anchor="start", fam=F, extra=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" {fam} font-size="{size}" fill="{fill}" {extra}>{esc(s)}</text>'
HALO = 'stroke="var(--sheet)" stroke-width="3" paint-order="stroke"'

def fmt(v):
    a = abs(v)
    if a == 0: return "0"
    if a >= 1000: return f"{v:,.0f}"
    if a >= 10: return f"{v:.0f}"
    if a >= 1: return f"{v:.2f}".rstrip("0").rstrip(".")
    if a >= 0.01: return f"{v:.3f}".rstrip("0").rstrip(".")
    return f"{v:.1e}"

class Panel:
    """One plot area: scales, recessive grid, axes, title."""
    def __init__(s, x, y, w, h, xl, yl, title, xt=None, yt=None, xlab="", ylab="", logx=False, logy=False, xfmt=fmt, yfmt=fmt):
        s.x, s.y, s.w, s.h, s.xl, s.yl, s.logx, s.logy = x, y, w, h, xl, yl, logx, logy
        s.o = [T(x, y - 12, title, 12, "var(--fg)", extra='font-weight="600"')]
        for v in (yt if yt is not None else np.linspace(*yl, 5)):
            yy = s.sy(v)
            s.o.append(f'<line x1="{x}" x2="{x+w}" y1="{yy:.1f}" y2="{yy:.1f}" stroke="var(--line)" stroke-width="1"/>')
            s.o.append(T(x - 6, yy + 3.5, yfmt(v), 10, anchor="end", fam=M))
        for v in (xt if xt is not None else np.linspace(*xl, 5)):
            s.o.append(T(s.sx(v), y + h + 15, xfmt(v), 10, anchor="middle", fam=M))
        s.o.append(f'<line x1="{x}" x2="{x+w}" y1="{y+h}" y2="{y+h}" stroke="var(--muted)" stroke-width="1"/>')
        if xlab: s.o.append(T(x + w / 2, y + h + 31, xlab, 10.5, anchor="middle"))
        if ylab: s.o.append(T(x - 46, y + h / 2, ylab, 10.5, anchor="middle", extra=f'transform="rotate(-90 {x-46} {y+h/2})"'))
    def sx(s, v):
        a, b = s.xl
        if s.logx: v, a, b = math.log10(v), math.log10(a), math.log10(b)
        return s.x + (min(max(v, a), b) - a) / (b - a) * s.w
    def sy(s, v):
        a, b = s.yl
        if s.logy: v, a, b = math.log10(max(v, 1e-12)), math.log10(a), math.log10(b)
        return s.y + s.h - (min(max(v, a), b) - a) / (b - a) * s.h
    def line(s, xs, ys, col, w=2, dash="", tip="", op=1):
        pts = " ".join(f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs, ys))
        d = f' stroke-dasharray="{dash}"' if dash else ""
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="{w}" stroke-linejoin="round" stroke-opacity="{op}"{d}>{t}</polyline>')
    def band(s, xs, lo, hi, col, op=.18, tip=""):
        pts = [f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs, hi)] + [f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs[::-1], lo[::-1])]
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<polygon points="{" ".join(pts)}" fill="{col}" fill-opacity="{op}" stroke="none">{t}</polygon>')
    def hline(s, v, col=REF, lab="", dash="4 3", right=True):
        yy = s.sy(v)
        s.o.append(f'<line x1="{s.x}" x2="{s.x+s.w}" y1="{yy:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.2" stroke-dasharray="{dash}"/>')
        if lab: s.o.append(T(s.x + s.w - 4 if right else s.x + 4, yy - 5, lab, 10, "var(--fg)", "end" if right else "start", extra=HALO))
    def vline(s, v, col=REF, lab="", dash="4 3", top=0):
        xx = s.sx(v)
        s.o.append(f'<line x1="{xx:.1f}" x2="{xx:.1f}" y1="{s.y}" y2="{s.y+s.h}" stroke="{col}" stroke-width="1.2" stroke-dasharray="{dash}"/>')
        if lab: s.o.append(T(xx + 5, s.y + 10 + top, lab, 10, "var(--fg)", extra=HALO))
    def bars(s, x0s, x1s, ys, col, tips, op=1):
        for a, b, v, t in zip(x0s, x1s, ys, tips):
            X0, X1 = s.sx(a) + 1, s.sx(b) - 1
            Y = s.sy(v); H = s.y + s.h - Y
            if H <= 0: continue
            r = min(3, (X1 - X0) / 2, H)
            s.o.append(f'<path d="M{X0:.1f},{s.y+s.h:.1f} V{Y+r:.1f} Q{X0:.1f},{Y:.1f} {X0+r:.1f},{Y:.1f} H{X1-r:.1f} Q{X1:.1f},{Y:.1f} {X1:.1f},{Y+r:.1f} V{s.y+s.h:.1f}Z" fill="{col}" fill-opacity="{op}"><title>{esc(t)}</title></path>')
    def dot(s, x, y, col, tip="", r=4.5, op=1, ring=True):
        st = ' stroke="var(--sheet)" stroke-width="1.5"' if ring else ""
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<circle cx="{s.sx(x):.1f}" cy="{s.sy(y):.1f}" r="{r}" fill="{col}" fill-opacity="{op}"{st}>{t}</circle>')
    def label(s, x, y, txt, col="var(--fg)", anchor="start", dx=6, dy=-6, size=10.5):
        s.o.append(T(s.sx(x) + dx, s.sy(y) + dy, txt, size, col, anchor, extra=HALO))
    def svg(s): return "".join(s.o)

def legend(x, y, items):
    o, cx = [], x
    for lab, col, dash in items:
        if dash == "dot":
            o.append(f'<circle cx="{cx+9}" cy="{y-4}" r="4" fill="{col}"/>')
        else:
            d = f' stroke-dasharray="{dash}"' if dash else ""
            o.append(f'<line x1="{cx}" x2="{cx+18}" y1="{y-4}" y2="{y-4}" stroke="{col}" stroke-width="2.5"{d}/>')
        o.append(T(cx + 24, y, lab, 10.5, "var(--fg)"))
        cx += 34 + 6.2 * len(lab)
    return "".join(o)

def svg(W, H, aria, parts):
    return f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{esc(aria)}">' + "".join(parts) + "</svg>"

C3 = "var(--s1)"   # purple, a fourth series
DIV = "var(--bad)"

def contours(p, rho, sds=(1, 2, 3), col=REF):
    """ellipses of N(0, [1 ρ; ρ 1]) at 1, 2, 3 sd, drawn in a panel's data coordinates"""
    w, V = np.linalg.eigh(np.array([[1, rho], [rho, 1]]))
    t = np.linspace(0, 2 * np.pi, 120)
    for k in sds:
        pts = (V @ (np.sqrt(w)[:, None] * np.vstack([np.cos(t), np.sin(t)]))) * k
        p.line(pts[0], pts[1], col, 1, op=.45)

# ───────────────────────── A1 ─────────────────────────
def a1():
    d = rd("a1_dims.csv"); pa = rd("a1_paths.csv"); tr = rd("a1_traj.csv")
    p = Panel(70, 40, 380, 230, (1.6, 320), (0.5, 800), "ESS of x₁² per 1,000 gradients, N(0, I_d)", xt=[2, 10, 50, 100, 250],
              yt=[1, 10, 100, 500], logx=True, logy=True, xlab="dimension d (log scale)", ylab="ESS per 1,000 gradients",
              xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for nm, col, lab in [("rwm", REF, "random walk"), ("mala", C1, "MALA"), ("nuts", C0, "NUTS")]:
        s = d[d.sampler == nm]
        p.line(s.d, s.essPer1kGrad, col, 2.2, tip=lab)
        for _, w in s.iterrows():
            p.dot(w.d, w.essPer1kGrad, col, f"{lab}, d = {w.d}: ESS(x₁²) {w.essX1sq:,.0f}, {w.gradsPerIter:g} gradients an iteration, acceptance {w.accept:.2f}, ε {w.eps:.3f}; {w.essPer1kGrad:.1f} per 1,000 gradients", 4)
    r = d[(d.sampler == "rwm")]; m = d[d.sampler == "mala"]
    p.label(250, r.essPer1kGrad.iloc[-1], f"{r.essPer1kGrad.iloc[-1]:.1f}", REF, "end", -8, 14)
    p.label(250, m.essPer1kGrad.iloc[-1], f"{m.essPer1kGrad.iloc[-1]:.0f}", C1, "end", -8, -6)
    q = Panel(590, 40, 350, 230, (-3, 3), (-3, 3), "The first 40 iterations, ρ = 0.95", xt=[-2, 0, 2], yt=[-2, 0, 2], xlab="x₁", ylab="x₂")
    contours(q, 0.95)
    for nm, col in [("rwm", REF), ("mala", C1), ("nuts", C0)]:
        s = pa[pa.sampler == nm]
        q.line(s.x, s.y, col, 1.3, op=.9, tip=nm)
        for a, b in zip(s.x, s.y): q.dot(a, b, col, "", 2, .8, False)
    q.line(tr.x, tr.y, C2, 1.4, dash="3 2", tip="one HMC trajectory: 30 leapfrog steps of 0.12")
    q.dot(pa.x.iloc[0], pa.y.iloc[0], "var(--fg)", "start (−2.2, −1.6)", 4)
    q.label(tr.x.iloc[-1], tr.y.iloc[-1], "one trajectory", C2, "end", -6, -6)
    f_ = lambda nm, d_: d[(d.sampler == nm) & (d.d == d_)].essPer1kGrad.iloc[0]
    return svg(980, 325, f"Lab A1 measured. Left: effective sample size of x-one squared per thousand gradient evaluations on a d-dimensional standard normal; the random walk falls from {f_('rwm',2):.0f} at d = 2 to {f_('rwm',250):.1f} at d = 250, MALA from {f_('mala',2):.0f} to {f_('mala',250):.0f}, NUTS from {f_('nuts',2):.0f} to {f_('nuts',250):.0f}. Right: the first 40 iterations of each sampler from the same start on two coordinates with correlation 0.95, and one leapfrog trajectory crossing the ellipse.",
               [p.svg(), q.svg(), legend(70, 318, [("random walk", REF, ""), ("MALA", C1, ""), ("NUTS", C0, "")]),
                legend(590, 318, [("random walk", REF, ""), ("MALA", C1, ""), ("NUTS", C0, ""), ("a trajectory", C2, "3 2")])])

# ───────────────────────── A2 ─────────────────────────
def a2():
    e = rd("a2_eps.csv"); pl = rd("a2_path.csv")
    p = Panel(70, 40, 380, 230, (0.0017, 0.035), (0.003, 1e4), "Energy error after 100 steps, by ε", xt=[0.002, 0.005, 0.01, 0.02, 0.03],
              yt=[0.01, 0.1, 1, 10, 100, 1000], logx=True, logy=True, xlab="step size ε (log scale)", ylab="mean |ΔH|",
              xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    p.vline(0.02, DIV, "2σ_min = 0.02", top=150)
    st = e[e.eps < 0.0201]
    p.line(st.eps, st.meanAbsDH, C0, 2.2, tip="mean |ΔH|")
    for _, w in e.iterrows():
        v = w.meanAbsDH
        if v < 1e3: p.dot(w.eps, v, C0, f"ε {w.eps}: mean |ΔH| {v:.3g}, acceptance {w.accept:.2f}", 4)
        else:
            p.dot(w.eps, 5e3, DIV, f"ε {w.eps}: blown up, mean |ΔH| {v:.1e}, acceptance 0", 4)
    p.label(0.0205, 5e3, "blown up: |ΔH| > 10³⁸", DIV, "end", -8, 4)
    q = Panel(590, 40, 350, 230, (0, 260), (0, 4), "Path length at ε = 0.018: fixed L, or jittered", xt=[5, 40, 80, 120, 175, 250],
              yt=[0, 1, 2, 3, 4], xlab="leapfrog steps L (mean, if jittered)", ylab="min ESS per 1,000 gradients")
    for j, col, lab in [(0, C1, "fixed L"), (1, C0, "L jittered on 1..2L−1")]:
        s = pl[pl.jitter == j]
        q.line(s.L, s.minEssPer1kGrad, col, 2.2, tip=lab)
        for _, w in s.iterrows():
            q.dot(w.L, w.minEssPer1kGrad, col, f"{lab}, L {w.L}: ESS of x² for sd 0.01, 0.5, 1: {w.essSd001:.0f}, {w.essSd050:.0f}, {w.essSd100:.0f}; acceptance {w.accept:.2f}", 4)
    w = pl[(pl.jitter == 0) & (pl.L == 175)].iloc[0]
    q.label(175, w.minEssPer1kGrad, "L = 175: resonance", C1, "middle", 0, -12)
    return svg(980, 325, "Lab A2 measured. Left: on 100 independent normals with scales 0.01 to 1, the mean energy error after 100 leapfrog steps grows like epsilon squared until epsilon reaches 0.02, twice the smallest scale, where the simulation blows up. Right: with L fixed, some path lengths resonate with a coordinate's period and its effective sample size collapses; jittering L removes the dips.",
               [p.svg(), q.svg(), legend(590, 318, [("fixed L", C1, ""), ("jittered", C0, "")])])

# ───────────────────────── A3 ─────────────────────────
def a3():
    d = rd("a3_draws.csv")
    o = []
    for k, (nm, ttl, x0) in enumerate([("centred", "Centred, δ 0.8: draws and divergences", 70), ("nonCentred", "Non-centred, δ 0.8: the same posterior", 560)]):
        p = Panel(x0, 40, 370, 230, (-14, 8), (-4.5, 3.5), ttl, xt=[-12, -8, -4, 0, 4, 8], yt=[-4, -2, 0, 2], xlab="μ₁ (IS), bps", ylab="log τ")
        s = d[d.param == nm]
        ok_ = s[s.divergent == 0].iloc[::4]
        for a, b in zip(ok_.mu1, ok_.logTau): p.dot(a, b, C0 if k == 0 else C2, "", 1.5, .35, False)
        dv = s[s.divergent == 1]
        for a, b in zip(dv.mu1, dv.logTau): p.dot(a, b, DIV, f"divergent: μ₁ {a:.2f}, log τ {b:.2f}", 2.6, .9, False)
        p.label(7.5, 3.1, f"{len(dv)} divergent of {len(s):,}", DIV, "end", 0, 0)
        o.append(p.svg())
    nd = [int(d[(d.param == nm) & (d.divergent == 1)].shape[0]) for nm in ("centred", "nonCentred")]
    return svg(980, 325, f"Lab A3 measured. The posterior of IS's mean slippage against log tau. Left: written centred, the chain's {nd[0]} divergent transitions, in red, sit at the edge of the neck at small tau, which the kept draws never enter. Right: written non-centred, the same posterior is explored down to log tau of about minus 4, with {nd[1]} divergences.",
               o + [legend(70, 318, [("kept draw", C0, "dot"), ("divergent", DIV, "dot")])])

# ───────────────────────── B1 ─────────────────────────
def b1():
    d = rd("b1_draws.csv"); c = rd("b1_compare.csv"); ac = rd("b1_acf.csv")
    p = Panel(70, 40, 330, 230, (0.04, 0.145), (0.82, 0.955), "NUTS' draws of (a, b)", xt=[.05, .08, .11, .14], yt=[.84, .88, .92],
              xlab="a: yesterday's shock", ylab="b: yesterday's variance")
    for a, b in zip(d.a, d.b): p.dot(a, b, C0, "", 1.6, .35, False)
    ps = float((d.a + d.b).mean())
    p.line([.05, .14], [ps - .05, ps - .14], REF, 1, dash="3 3", tip=f"a + b = {ps:.3f}, the posterior mean persistence")
    p.label(.055, ps - .055, f"a + b = {ps:.3f}", REF, "start", 4, 16)
    p.label(.135, .835, f"corr(a, b) = {np.corrcoef(d.a, d.b)[0,1]:.2f}", "var(--fg)", "end", 0, 0)
    q = Panel(520, 40, 200, 230, (1, 60), (-0.1, 1), "Autocorrelation of b", xt=[1, 20, 40, 60], yt=[0, .5, 1], xlab="lag")
    q.hline(0, REF)
    for nm, col, lab in [("ch1ComponentMH", REF, "Ch. 1 component-wise"), ("ch1Adaptive", C1, "Ch. 1 adaptive"), ("mala", C3, "MALA"), ("nuts", C0, "NUTS"), ("hmcJittered", C2, "HMC, L jittered")]:
        q.line(ac.lag, ac[nm], col, 1.8, tip=lab)
    r = Panel(800, 40, 150, 230, (0, 5.4), (0, 200), "Effective draws a second", xt=[], yt=[0, 50, 100, 150, 200], ylab="")
    names = [("ch1ComponentMH", REF, "Ch.1 MH"), ("ch1Adaptive", C1, "Ch.1 AM"), ("mala", C3, "MALA"), ("hmcJittered", C2, "HMC"), ("nuts", C0, "NUTS")]
    for i, (nm, col, lab) in enumerate(names):
        w = c[c.sampler == nm].iloc[0]
        r.bars([i + .1], [i + .9], [w.essPerSec], col, [f"{lab}: min ESS {w.minEss:,.0f} in {w.seconds:.1f} s, {w.evals:,.0f} evaluations: {w.essPerSec:.1f} a second, {w.essPer1kEvals:.1f} per 1,000 evaluations"])
        r.o.append(T(r.sx(i + .5), r.y + r.h + 14, lab, 9, "var(--fg)", "end", extra=f'transform="rotate(-40 {r.sx(i+.5):.1f} {r.y+r.h+14})"'))
    eps_ = {r_.sampler: r_.essPerSec for r_ in c.itertuples()}
    return svg(980, 330, f"Lab B1 measured. Left: NUTS' posterior draws of the GARCH a and b lie on a ridge along a + b near {ps:.3f}, correlation {np.corrcoef(d.a, d.b)[0,1]:.2f}. Centre: autocorrelation of b at lags up to 60 for five samplers: Chapter One's component-wise MH stays above {ac.ch1ComponentMH.min():.2f}; adaptive Metropolis, NUTS and jittered HMC fall to near zero. Right: effective draws a second: adaptive Metropolis {eps_['ch1Adaptive']:.0f}, jittered HMC {eps_['hmcJittered']:.0f}, MALA {eps_['mala']:.0f}, NUTS {eps_['nuts']:.0f}, component-wise MH {eps_['ch1ComponentMH']:.1f}.",
               [p.svg(), q.svg(), r.svg(), legend(70, 322, [("Ch.1 component-wise", REF, ""), ("Ch.1 adaptive", C1, ""), ("MALA", C3, ""), ("NUTS", C0, ""), ("HMC jittered", C2, "")])])

# ───────────────────────── B2 ─────────────────────────
def b2():
    b = rd("b2_betas.csv"); t = rd("b2_trace.csv")
    p = Panel(70, 40, 360, 240, (-0.6, 1.9), (-0.6, 1.9), "250 betas: estimate against truth", xt=[-.5, 0, .5, 1, 1.5], yt=[-.5, 0, .5, 1, 1.5],
              xlab="true β", ylab="estimate")
    p.line([-.6, 1.9], [-.6, 1.9], REF, 1, dash="3 3", tip="estimate = truth")
    for _, w in b.iterrows():
        p.dot(w.truth, w.ols, REF, f"stock {w.stock}, {w.factor}: truth {w.truth:.2f}, least squares {w.ols:.2f}", 2.2, .55, False)
    for _, w in b.iterrows():
        p.dot(w.truth, w.nuts, C0, f"stock {w.stock}, {w.factor}: truth {w.truth:.2f}, NUTS {w.nuts:.2f} ± {w.nutsSd:.2f}, Gibbs {w.gibbs:.2f}", 2.2, .8, False)
    rm = lambda x: np.sqrt(np.mean((x - b.truth) ** 2))
    p.label(1.85, -0.35, f"RMSE: least squares {rm(b.ols):.3f}, pooled {rm(b.nuts):.3f}", "var(--fg)", "end", 0, 0)
    q = Panel(560, 40, 380, 240, (0, 300), (0.12, 0.42), "s₁ (the market betas' spread): 300 iterations", xt=[0, 100, 200, 300], yt=[.15, .25, .35],
              xlab="iteration")
    for nm, col, lab in [("rwS1", REF, "random walk, handed the scales"), ("gibbsS1", C1, "Gibbs"), ("nutsS1", C0, "NUTS")]:
        q.line(t.i[:300], t[nm][:300], col, 1.4, tip=lab)
    return svg(980, 335, f"Lab B2 measured. Left: 250 betas from 50 stocks on 5 factors; least-squares estimates scatter widely around the truth, the pooled posterior means sit closer, RMSE {rm(b.ols):.3f} against {rm(b.nuts):.3f}. Right: the first 300 iterations of the spread of the market betas: NUTS and Gibbs move across the posterior every few iterations; a random walk, even given the posterior's scales, barely moves.",
               [p.svg(), q.svg(), legend(70, 327, [("least squares", REF, "dot"), ("NUTS posterior mean", C0, "dot")]),
                legend(560, 327, [("NUTS", C0, ""), ("Gibbs", C1, ""), ("random walk", REF, "")])])

# ───────────────────────── C1 ─────────────────────────
def c1():
    d = rd("c1_draws.csv"); c = rd("c1_compare.csv")
    o = []
    um, us = math.exp(c.centre.iloc[2]), math.exp(c.centre.iloc[3])
    specs = [("logCRaw", "deltaRaw", "Raw: C at u = 1", 1), ("logCMean", "deltaMean", f"Centred at the mean, u ≈ {100*um:.1f}%", 2), ("logCStar", "deltaStar", f"Centred at c*: u ≈ {100*us:.0f}%", 3)]
    for k, (cx, cy, ttl, row) in enumerate(specs):
        x0 = 70 + k * 300
        xs, ys = d[cx], d[cy]
        mx, sx = xs.mean(), xs.std()
        p = Panel(x0, 40, 230, 220, (mx - 4 * sx, mx + 4 * sx), (0.40, 0.58), ttl, xt=[mx - 3 * sx, mx, mx + 3 * sx], yt=[.42, .46, .5, .54],
                  xlab="log C_c", ylab="δ" if k == 0 else "", xfmt=lambda v: f"{v:.2f}")
        for a, b in zip(xs[::2], ys[::2]): p.dot(a, b, [C1, REF, C0][k], "", 1.5, .45, False)
        w = c.iloc[row]
        p.label(mx + 3.8 * sx, .575, f"corr {w.corLogCcDelta:+.2f}", "var(--fg)", "end", 0, 0)
        p.label(mx + 3.8 * sx, .412, f"{w.essPerSec:.0f} ESS/s, depth {w.meanDepth:.1f}", "var(--muted)", "end", 0, 0)
        o.append(p.svg())
    cc = c.corLogCcDelta
    return svg(980, 300, f"Lab C1 measured. NUTS draws of log C against the impact exponent delta under three references for C. Raw, at participation one, they lie on a ridge with correlation {cc.iloc[1]:+.2f}; centred at the mean log participation the ridge tilts the other way, {cc.iloc[2]:+.2f}; centred at c star, near {100*us:.0f} percent participation, the correlation is {cc.iloc[3]:+.2f}.", o)

if __name__ == "__main__":
    os.makedirs("measured", exist_ok=True)
    for nm, f in [("A1", a1), ("A2", a2), ("A3", a3), ("B1", b1), ("B2", b2), ("C1", c1)]:
        open(f"measured/{nm}.svg", "w").write(f())
        print("wrote measured/" + nm + ".svg")
