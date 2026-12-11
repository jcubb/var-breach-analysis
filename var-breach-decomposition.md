# Diagnosing a 99% VaR breach: volatility day vs. correlation day

## Framing: a VaR breach has three possible parents

For a portfolio loss $L = \mathbf{w}'\mathbf{r}$ against a beginning-of-day 99% VaR
built on some assumed covariance $\Sigma_0$ and marginal distributions:

1. **Marginal-vol miss** — individual assets moved far more than their assumed
   $\sigma_i$ (vol regime shift, GARCH clustering the model hadn't caught up to).
   This is the *"big volatility day."*
2. **Dependence miss** — individual moves were *unremarkable* in size, but they
   lined up. The diversification the VaR model banked on didn't show up. This is
   the *"unusual correlation day."*
3. **Bad luck** — the model was right and you drew from the 1% tail. By
   construction this happens ~2.5×/year at 99%, so one breach is not evidence of
   a broken model.

Caveat: **vol and correlation almost always rise together** in stress. You're
rarely diagnosing a pure case — you're asking *which dominated*.

## The clean first cut: standardize by ex-ante vol, then split the portfolio z-score

Standardize each asset's move using the **beginning-of-day** vol the model
assumed: $x_i = r_i / \sigma_{i,\text{BoD}}$ (the per-asset z-score). Define
vol-scaled weights $b_i = w_i \sigma_{i,\text{BoD}} / \sigma_{p,\text{BoD}}$,
which satisfy $\sum_i\sum_j b_i b_j \rho_{ij} = 1$ under the ex-ante correlation.

The portfolio move in sigma units is:

$$z_p = \frac{L}{\sigma_{p,\text{BoD}}} = \sum_i b_i x_i$$

$$z_p^2 = \underbrace{\sum_i b_i^2 x_i^2}_{\text{D: realized "own variance"}}
        + \underbrace{\sum_{i\neq j} b_i b_j x_i x_j}_{\text{C: realized "co-movement"}}$$

A 99% breach means $z_p \gtrsim 2.33$, so $z_p^2 \gtrsim 6$. Under a well-behaved
model $\mathbb{E}[z_p^2]=1$, split into $\mathbb{E}[D]=\sum_i b_i^2$ and
$\mathbb{E}[C]=1-\sum_i b_i^2$. So: the ~5+ units of "surprise" in $z_p^2$ — did
they come from **D** or **C**?

- **D $\gg$ its expectation** → assets blew through their own vols.
  *Volatility day.* Inspect the distribution of $|x_i|$.
- **C $\gg$ its expectation** → the $x_i$ were modest (say 1–1.5) but *aligned in
  the loss direction*, so cross-products piled up far beyond $\sum b_i b_j \rho_{ij}$.
  *Correlation day.*

## The subtlety: what split should you *expect* on a breach day?

Reporting "$C$ is 82% of $z_p^2$" is only meaningful against the right baseline.
The naive baselines — 50/50, or the unconditional $E[D]:E[C]$ — are both wrong,
because **conditional on a large $|z_p|$, the expected split is neither.** A large
aggregate move is most easily manufactured by positions moving *together*, so
co-movement mechanically dominates the tail even when the model is perfectly
correct. To calibrate a breach we need $E[D \mid z_p]$ and $E[C \mid z_p]$, not
$E[D]$ and $E[C]$.

### Setup

Stack the per-asset standardized moves into a vector $x = (x_1,\dots,x_n)'$. Under
joint normality $x \sim N(0, R)$ with $R$ the ex-ante correlation matrix, and
$z_p = b'x$ with $b'Rb = 1$ (so $\mathrm{Var}(z_p)=1$). Write $D = x'Bx$ with
$B = \mathrm{diag}(b_1^2,\dots,b_n^2)$, and $C = z_p^2 - D$.

### Condition the asset vector on the observed portfolio move

Conditioning a Gaussian on a linear combination is again Gaussian:

$$x \mid z_p = z \;\sim\; N(m\,z,\; V), \qquad m = Rb\;\big(= \mathrm{Cov}(x_i, z_p)\big), \qquad V = R - mm'.$$

Because $D$ is a quadratic form, the standard identities for $Q=x'Bx$ with
$x\sim N(\mu,V)$,

$$E[Q] = \mathrm{tr}(BV) + \mu'B\mu, \qquad \mathrm{Var}[Q] = 2\,\mathrm{tr}(BVBV) + 4\,\mu'BVB\mu,$$

give **closed forms** for everything. And since $C = z^2 - D$ *once we have
conditioned on* $z_p = z$, all of $C$'s conditional moments follow for free:

$$E[C\mid z] = z^2 - E[D\mid z], \qquad \mathrm{Var}(C\mid z) = \mathrm{Var}(D\mid z),
\qquad \mathrm{Corr}(C, D\mid z) = -1.$$

### The conditional means collapse to something interpretable — step by step

Take the quadratic-form mean identity $E[D\mid z] = \mathrm{tr}(BV) + \mu'B\mu$ with
$\mu = mz$ and $V = R - mm'$, and evaluate the two pieces.

**Step 0 — the conditioning moments.** $x$ and $z_p=b'x$ are jointly Gaussian, so
$m = \mathrm{Cov}(x,z_p) = \mathrm{Cov}(x,b'x) = Rb$ and $\mathrm{Var}(z_p)=b'Rb=1$.
The Gaussian conditioning formulas then give the mean $\mu = m\,\mathrm{Var}(z_p)^{-1}z = mz$
and covariance $V = R - m\,\mathrm{Var}(z_p)^{-1}m' = R - mm'$.

**Step 1 — the mean term $\mu'B\mu$.** With $\mu = mz$ and $B=\mathrm{diag}(b_1^2,\dots,b_n^2)$,

$$\mu'B\mu = z^2\,m'Bm = z^2\sum_i b_i^2 m_i^2 = z^2\sum_i (b_i m_i)^2 = z^2\sum_i p_i^2 = z^2\,\kappa_D,$$

where we defined the risk-contribution shares $p_i \equiv b_i m_i = b_i(Rb)_i$ and
$\kappa_D \equiv \sum_i p_i^2$.

**Step 2 — the trace term $\mathrm{tr}(BV)$.** Split $V = R - mm'$:

$$\mathrm{tr}(BV) = \mathrm{tr}(BR) - \mathrm{tr}(Bmm').$$

The first trace uses only the diagonal of $R$ (which is $1$):
$\mathrm{tr}(BR) = \sum_i b_i^2 R_{ii} = \sum_i b_i^2 = E[D]$.
The second, by cyclicity of the trace, is
$\mathrm{tr}(Bmm') = \mathrm{tr}(m'Bm) = m'Bm = \kappa_D$ (the same scalar as Step 1).
Hence

$$\mathrm{tr}(BV) = E[D] - \kappa_D.$$

**Step 3 — combine.**

$$E[D\mid z] = \mathrm{tr}(BV) + \mu'B\mu = \big(E[D] - \kappa_D\big) + z^2\,\kappa_D
= E[D] + (z^2-1)\,\kappa_D.$$

**Step 4 — $C$ for free.** Conditioning fixes $z_p^2 = z^2$, so $C = z^2 - D$ gives
$E[C\mid z] = z^2 - E[D\mid z]$. Writing $z^2 = (z^2-1)+1$ and $E[C]=1-E[D]$,

$$E[C\mid z] = (z^2-1) + 1 - E[D] - (z^2-1)\kappa_D = E[C] + (z^2-1)(1-\kappa_D)
= E[C] + (z^2-1)\,\kappa_C.$$

**Result.**

$$\boxed{\,E[D \mid z] = E[D] + (z^2 - 1)\,\kappa_D\,}\qquad
        E[C \mid z] = E[C] + (z^2 - 1)\,\kappa_C,$$

$$\kappa_D = \sum_i p_i^2, \qquad \kappa_C = 1 - \kappa_D, \qquad
  p_i = b_i\,(Rb)_i = \mathrm{Cov}(b_i x_i,\, z_p),\quad \sum_i p_i = 1.$$

(Sanity check: averaging over the marginal of $z_p$, where $E[z_p^2]=1$, returns
$E[D\mid z]\to E[D]$ and $E[C\mid z]\to E[C]$ — the unconditional split, as it must.)

The $p_i$ are exactly the **component variance contributions** (Euler /
component-VaR shares) of the positions. So:

$$\kappa_D = \text{Herfindahl (HHI) of the risk contributions},\qquad
  \frac{1}{\kappa_D} = N_{\text{eff}} = \text{effective number of bets}.$$

This exposes **two different splits of $z_p^2$ that are not equal**:

| splits $z_p^2$ … | according to | limiting behavior |
|---|---|---|
| the **level** at $z_p^2 = 1$ | $E[D] : E[C] \;=\; \sum b_i^2 : 1-\sum b_i^2$ | — |
| the **incremental surprise** $(z_p^2 - 1)$ | $\kappa_D : \kappa_C \;=\; \mathrm{HHI} : 1-\mathrm{HHI}$ | D-share $\to \kappa_D = 1/N_{\text{eff}}$ as $z\to\infty$ |

Two sanity checks on the intuition:

- **One dominant position** ($p$ concentrated, $\mathrm{HHI}\to 1$): $\kappa_D\to 1$,
  all incremental surprise is own-variance — a one-asset portfolio has no
  co-movement term.
- **Many balanced, near-independent bets** ($\mathrm{HHI}\to 1/n$): $\kappa_D\to 0$,
  incremental surprise is almost all co-movement.

Note $E[D]=\sum b_i^2$ and $\kappa_D=\sum_i b_i^2 (Rb)_i^2$ coincide only when $Rb=b$;
in general they differ, which is *why* the level split and the surprise split
diverge.

### Worked numbers (the sample portfolio, $n=12$)

$$E[D]=0.290,\quad E[C]=0.710,\quad \kappa_D=\mathrm{HHI}=0.177,\quad
  \kappa_C=0.823,\quad N_{\text{eff}}=5.7.$$

All analytic, Monte-Carlo–verified to <0.5% (40M draws):

| $z_p$ | $z_p^2$ | $E[D\mid z]$ | $E[C\mid z]$ | D-share | C-share | $\mathrm{sd}(D\mid z)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1.00 | 1.00 | 0.290 | 0.710 | 29.0% | 71.0% | 0.10 |
| 2.00 | 4.00 | 0.819 | 3.181 | 20.5% | 79.5% | 0.18 |
| **2.33** | **5.41** | **1.068** | **4.343** | **19.7%** | **80.3%** | **0.20** |
| 3.00 | 9.00 | 1.702 | 7.299 | 18.9% | 81.1% | 0.26 |

At $z_p=1$ the split matches the *level* split $0.29:0.71$ (because $z^2=1$, no
surprise). As $z_p$ grows the D-share slides toward $\kappa_D = 0.177$, so by a
99% breach the *expected* co-movement share is $\approx 80\%$ — purely by
construction, model perfectly correct.

### Consequence: benchmark against the conditional mean, not $E[C]$

The first-cut diagnostic that reports "% of surprise from C" as
$(C - E[C])/(z_p^2-1)$ silently uses $E[C]$ as the baseline. But a perfectly
normal breach at $z_p=2.33$ already carries $E[C\mid z]=4.34$, i.e.
$C - E[C] = 3.63$ of "co-movement surprise" — $\approx 82\%$ — *before anything
unusual has happened.* The raw split will almost always read "correlation day."

The honest signals are **standardized residuals against the conditional mean**
(same denominator for both, since $\mathrm{Var}(C\mid z)=\mathrm{Var}(D\mid z)$):

$$\text{vol shock} = \frac{D - E[D\mid z_p]}{\mathrm{sd}(D\mid z_p)}, \qquad
  \text{co-movement shock} = \frac{C - E[C\mid z_p]}{\mathrm{sd}(C\mid z_p)}
  = -\,\text{vol shock}.$$

At $z_p=2.33$: a genuine **vol day** is $D$ meaningfully *above* 1.07; a genuine
**correlation day** is $D$ meaningfully *below* 1.07 (equivalently $C$ above 4.34).

### What is analytic vs. what needs Monte Carlo

**Analytic (exact under joint normality):**

- Conditional means — the $\kappa$ decomposition above.
- Conditional variance — $\mathrm{Var}(D\mid z) = 2\,\mathrm{tr}(BVBV) + 4z^2\, m'BVBm$,
  with $\mathrm{Var}(C\mid z)$ equal to it.

**Needs Monte Carlo (or numerical CDF inversion — Imhof/Davies):**

- **Conditional shape / p-values.** $D\mid z$ is a weighted sum of correlated
  non-central $\chi^2$ terms — a *generalized chi-square*, not Gaussian and not a
  scaled $\chi^2$. It is right-skewed (MC skew $\approx 1.1$ at $z{=}1$, $\approx 0.6$
  at $z{=}2.33$; the 5/50/95 percentiles at $z{=}2.33$ are $0.77 / 1.05 / 1.44$,
  clearly asymmetric about the mean). Turning "$D$ is $X$ above $E[D\mid z]$" into an
  actual probability — the thing you need to call a day *surprising* rather than
  merely tilted — needs those conditional quantiles, not a $\pm 2\sigma$ rule.
- **Per-asset attribution given the breach.** $E[x_i\mid z_p]=m_i z$ is analytic,
  but "which position's $|x_i|$ was anomalously large *given* the portfolio move"
  is a conditional tail probability of an individual $x_i$ — MC.
- **Any departure from joint normality** — $t$-copula, stochastic correlation, fat
  marginals. The entire $E[D\mid z]=E[D]+(z^2-1)\kappa_D$ result is a Gaussian
  identity; under tail dependence the C-share at large $z$ rises *faster* than
  $\kappa_C$ predicts, and only simulation (or the specific copula's algebra) says
  by how much. This is the interesting diagnostic axis: breaches sitting *above*
  the Gaussian $E[C\mid z]$ curve are the ones pointing at genuine tail-correlation
  the model missed.

**Input caveat.** Computing $\kappa_D=\sum_i b_i^2(Rb)_i^2$ from the *minimal*
report input (standalone + portfolio VaR) is impossible — that gives $\sum b_i^2
= E[D]$ but not the $(Rb)_i$. You need either the full $R$, or — as the next
section shows — the marginal-VaR contributions, which hand you $(Rb)_i$ for free.
The conditional variance is a harder story: it needs $R$ no matter what.

## Working from marginal VaRs instead of the full $R$

You often have a **marginal- / component-VaR vector** — the Euler risk allocation
$\text{CVaR}_i$ that sums to $\text{VaR}_p$ — without a stored correlation matrix.
It turns out this is *almost* enough. The reason is that all the conditional
**means** are linear functionals of $R$, while the **variances** are quadratic
ones, and the component vector is exactly the one linear projection of $R$ you're
missing.

### What the component vector is

$$\text{CVaR}_i = p_i\,\text{VaR}_p, \qquad
  p_i = \frac{w_i(\Sigma w)_i}{w'\Sigma w} = b_i\,(Rb)_i = b_i\,m_i, \qquad \sum_i p_i = 1.$$

Dividing the contribution vector by its sum (= $\text{VaR}_p$) gives the
**risk-contribution shares** $p_i = b_i m_i$ directly — the product $b_i(Rb)_i$,
never $b$ and $R$ separately. And the standalone VaRs give $b_i$ whenever they are
*position-level* ($|w_i|k\sigma_i$, the VaR of the actual holding):

$$b_i = \frac{\text{standalone VaR}_i}{\text{VaR}_p}, \qquad
  \text{VaR}_p = \sum_j \text{CVaR}_j.$$

(If your standalone VaR is *per-unit*, $k\sigma_i$, you additionally need the
weights to form $b_i$.) So these two inputs hand you exactly two vectors, $b$ and
$p$. Anything that is a function of $b$ and $p$ alone is recoverable; anything
needing $R$ beyond the single projection $Rb$ is not.

### The means fall out with no correlation matrix

$$E[D]=\sum_i b_i^2,\qquad E[C]=1-\sum_i b_i^2, \qquad
  \kappa_D=\sum_i p_i^2,\qquad N_{\text{eff}}=1/\kappa_D,$$

and therefore the entire conditional-mean curve:

$$\boxed{\,E[D\mid z]=\sum_i b_i^2+(z^2-1)\sum_i p_i^2\,}$$

The point worth underlining: $\kappa_D=\sum_i p_i^2$ **is** the Herfindahl index of
the marginal-VaR contributions, so the component vector is precisely the object
the conditional mean needs. You can calibrate the expected D/C split at the
observed $z_p$ — the whole "was this the split to expect?" benchmark — from
marginal VaRs alone.

### The variance still needs $R$

$$\mathrm{Var}(D)=2\,\mathrm{tr}(BRBR)=2\sum_{i,j}b_i^2b_j^2R_{ij}^2
  =\underbrace{2\sum_i b_i^4}_{\text{known from }b}
   +\underbrace{2\sum_{i\neq j}b_i^2b_j^2\,R_{ij}^2}_{\text{needs off-diagonal }R}.$$

The cross-term is a **quadratic functional of $R$** — it depends on the *squared*
pairwise correlations. The component vector is only the **linear image** $Rb$ ($n$
numbers, one matrix–vector product); you cannot reconstruct a quadratic in all
$n^2$ entries of $R$ from a single linear projection of it. $\mathrm{Var}(D\mid z)$
carries the same $\sum b_i^2b_j^2R_{ij}^2$ term and is blocked identically.

It is genuinely non-identified: for $n\ge 4$ there exists a symmetric, zero-diagonal
$\Delta\neq 0$ with $\Delta b = 0$, so $R$ and $R+\Delta$ give **identical**
standalone VaRs, component VaRs, $E[D]$, and $\kappa_D$ — but different
$\sum b_i^2b_j^2R_{ij}^2$, hence different $\mathrm{Var}(D)$. The inputs cannot tell
those two worlds apart.

| quantity | needs | from {standalone VaR, marginal VaR}? |
|---|---|---|
| $E[D],\ E[C]$ | $b$ | ✅ |
| $\kappa_D,\ N_{\text{eff}}$ | $p$ | ✅ |
| $E[D\mid z],\ E[C\mid z]$ | $b,\ p$ | ✅ |
| $\mathrm{Var}(D),\ \mathrm{Var}(D\mid z)$ | $\sum b_i^2b_j^2R_{ij}^2$ | ❌ needs $R$ |

**Escape hatch.** Impose a structure and back it out from the same two vectors.
Under a single-factor model $R_{ij}=\beta_i\beta_j$ ($i\neq j$), the $n$ equations
$p_i=b_i^2(1-\beta_i^2)+b_i\beta_i\sum_j\beta_j b_j$ pin down the $\beta_i$, which
rebuilds $R$ and hence $\mathrm{Var}(D)$; equicorrelation is the one-parameter
version. But that is an *assumption* manufacturing a synthetic $R$ — the shock's
denominator is then only as trustworthy as the factor structure you imposed. The
shock's numerator and its expected value are free from marginal VaRs; only the
denominator forces you back to $R$.

## Avenues to go deeper

- **Factor attribution.** Regress the day's asset returns on factor returns
  (market, rates, credit, value/momentum/carry/quality). A large common-factor
  move ⇒ correlation event with a name; residual-dominated ⇒ marginal-vol story.
- **PCA / absorption ratio.** A spike in the variance share of the top
  eigenvectors (Kritzman's absorption ratio) is a model-light signal that
  correlations rose and the effective number of bets collapsed.
- **Counterfactual VaR reconstruction.**
  - Realized marginal vols + *ex-ante* correlation → if $\approx$ realized loss, vol event.
  - Ex-ante marginal vols + *stressed* correlation → if $\approx$ realized loss, correlation event.
- **Backtesting context.** One breach is noise; *clustered* breaches aren't.
  Christoffersen's conditional-coverage / independence test flags a model not
  adapting to vol regimes (a vol story).
- **Tail-dependence blind spot.** A Gaussian-copula VaR structurally cannot
  produce joint tail clustering, so it reads genuine correlation events as
  "bad luck." Know which copula generated the breached number.
