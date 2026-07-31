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
assumed: $z_i = r_i / \sigma_{i,\text{BoD}}$. Define vol-scaled weights
$b_i = w_i \sigma_{i,\text{BoD}} / \sigma_{p,\text{BoD}}$, which satisfy
$\sum_i\sum_j b_i b_j \rho_{ij} = 1$ under the ex-ante correlation.

The portfolio move in sigma units is:

$$z_p = \frac{L}{\sigma_{p,\text{BoD}}} = \sum_i b_i z_i$$

$$z_p^2 = \underbrace{\sum_i b_i^2 z_i^2}_{\text{D: realized "own variance"}}
        + \underbrace{\sum_{i\neq j} b_i b_j z_i z_j}_{\text{C: realized "co-movement"}}$$

A 99% breach means $z_p \gtrsim 2.33$, so $z_p^2 \gtrsim 6$. Under a well-behaved
model $\mathbb{E}[z_p^2]=1$, split into $\mathbb{E}[D]=\sum_i b_i^2$ and
$\mathbb{E}[C]=1-\sum_i b_i^2$. So: the ~5+ units of "surprise" in $z_p^2$ — did
they come from **D** or **C**?

- **D $\gg$ its expectation** → assets blew through their own vols.
  *Volatility day.* Inspect the distribution of $|z_i|$.
- **C $\gg$ its expectation** → the $z_i$ were modest (say 1–1.5) but *aligned in
  the loss direction*, so cross-products piled up far beyond $\sum b_i b_j \rho_{ij}$.
  *Correlation day.*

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
