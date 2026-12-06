# MCMC Sampling with q/KDB+ · Chapter Three: Gradients

MALA, then HMC, then NUTS, in q, written to be read beside their pseudo-code. Chapter Three gives
the sampler the slope of the posterior. MALA is the bridge: a random walk pulled uphill by the
gradient, with Chapter One's Metropolis correction kept. HMC turns the slope into momentum and
travels by leapfrog steps; the step size and the path length are its two dials, and a divergence
is how it says the step was too big for the geometry. NUTS is HMC that picks its own path length.
Every gradient is written by hand in q and checked against central differences.

**Read it:** <https://rohanshiloh.github.io/mcmc-gradients/>

## Files

| File | What it is |
|---|---|
| `index.html` | The document: the slow introduction, the leapfrog, pseudo-code ↔ q, the labs, the charts |
| `mcmc.q` | Chapter One's engine, `.mc`, unchanged: normals, Cholesky, the MH samplers, diagnostics |
| `gibbs.q` | Chapter Two's `.gb`, unchanged: the draws, the driver, the longer ESS |
| `grad.q` | `.hm`: the leapfrog (`leap1`), `malaz`, `hmcz`, `nuts`, dual averaging (`daU`), the mass matrix (`massv`), the driver (`sample`), `gcheck`, `ebfmi` |
| `models.q` | The labs' data (`.sim.*`) and log posteriors with gradients: `.g .fun .garch .mf .sr` |
| `dump.q` | Runs every lab on seed 42: `gradDump[]` writes `gradData.txt`, `chainDump[]` writes `bench/*.csv` |
| `grad_check.py` | The PyKX check: HMC and MALA chains matched exactly by NumPy on the same draws, the gradients against NumPy and SciPy, NUTS against known answers |
| `charts.py` | Draws the labs' *Measured* charts from `bench/*.csv` into `measured/*.svg` |
| `gradData.txt` | The reference log of one full run (KDB-X 5.0, seed 42) |

## Run it

```
cd ~/Code/mcmc-gradients && printf 'gradDump[]\nchainDump[]\n\\\\\n' | q dump.q
cd ~/Code/mcmc-gradients && python3 grad_check.py    # ends: every line PASS
cd ~/Code/mcmc-gradients && python3 charts.py        # optional: redraw measured/
```

`grad_check.py` needs `pykx numpy scipy`; `charts.py` needs `numpy pandas`.

## The labs

| Lab | Question | Sampler |
|---|---|---|
| A1 | What does a gradient buy as the dimension grows? | random walk, MALA, NUTS on N(0, I) from 2 to 250 dimensions |
| A2 | The leapfrog: step size, path length, mass matrix | HMC with ε and L by hand; NUTS with and without M |
| A3 | What a divergence is telling you | NUTS on a hierarchy of algos, centred and non-centred |
| B1 | Chapter One's GARCH ridge, by gradients | component-wise MH, adaptive Metropolis, MALA, HMC, NUTS |
| B2 | A factor model with 250 betas | NUTS on 360 parameters, against Gibbs and a random walk |
| C1 | The square-root law with its exponent set free | adaptive Metropolis and NUTS, raw and centred |

## Companions

- [Chapter One: Metropolis–Hastings](https://rohanshiloh.github.io/mcmc-metropolis-hastings/)
- [Chapter Two: Gibbs Sampling](https://rohanshiloh.github.io/mcmc-gibbs-sampling/)
- [Anatomy of a Fill](https://rohanshiloh.github.io/exec-tca-stack/): the TCA measures behind Labs A3 and C1
