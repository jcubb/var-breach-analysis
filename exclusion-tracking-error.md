# Tracking Error from Excluding a Few Benchmark Names

A portfolio holds the benchmark except for a small set of excluded securities $S$.
The excluded weight is reinvested pro-rata in the rest of the benchmark. What is the
tracking error?

**Inputs:** index vol $\sigma_B$, plus each excluded name's benchmark weight $b_i$,
beta to the index $\beta_i$, and idiosyncratic vol $\sigma_{e,i}$.
The benchmark's average idiosyncratic vol is **not** needed (see below).

## Derivation

Let $W=\sum_{i\in S} b_i$ be the total excluded weight. Each remaining name is held at
$b_i/(1-W)$, so the portfolio return is the benchmark minus the excluded sleeve,
scaled back to fully invested:

$$r_p=\frac{r_B-\sum_{i\in S} b_i r_i}{1-W}$$

The active return is therefore, **exactly**:

$$r_p-r_B=-\frac{1}{1-W}\sum_{i\in S} b_i\,(r_i-r_B)$$

Tracking error is the vol of a weighted basket of five "stock minus index" spreads,
scaled by $1/(1-W)$.

Apply the single-index model $r_i=\beta_i r_B+e_i$ (with $e_i$ uncorrelated with $r_B$),
so $r_i-r_B=(\beta_i-1)r_B+e_i$.

## Formula

$$TE=\frac{1}{1-W}\sqrt{\Big(\sum_{i\in S} b_i(1-\beta_i)\Big)^2\sigma_B^2+\sum_{i\in S} b_i^2\,\sigma_{e,i}^2}$$

- **Beta mismatch (first term):** active beta is $\sum_S b_i(1-\beta_i)/(1-W)$.
  Excluding high-beta names leaves the portfolio with beta below 1. This term is
  usually small because the betas partly offset.
- **Stock-specific risk (second term):** the idiosyncratic risk given up by not
  holding the excluded names. This usually dominates.

## Why the benchmark's average idio vol drops out

Every remaining name is slightly overweight, so it is natural to expect their
idiosyncratic vol to matter. It does carry idiosyncratic risk, but that risk is pinned
down by the excluded names, so no separate input is needed.

### The overweight sleeve's idio is already determined

The benchmark has no idiosyncratic risk against itself. Across all names, the
cap-weighted residuals sum to zero:

$$\sum_{\text{all}} b_i e_i = 0 \quad\Rightarrow\quad \sum_{i\notin S} b_i e_i = -\sum_{i\in S} b_i e_i$$

So the rest of the benchmark is not an independent diversified basket. It is "the
benchmark minus the excluded names." If the excluded names beat their beta-predicted
return today, the remaining names, cap-weighted, must have lagged theirs by the same
amount.

The overweight sleeve is $\tfrac{W}{1-W}$ times that remainder, so its idio return is
fixed by the excluded names:

$$\text{active idio} = \underbrace{-\sum_S b_i e_i}_{\text{underweights}} \;+\; \underbrace{\tfrac{W}{1-W}\Big(-\sum_S b_i e_i\Big)}_{\text{overweights}} = -\frac{1}{1-W}\sum_S b_i e_i$$

In variance terms, writing $\Sigma \equiv \sum_S b_i^2\sigma_{e,i}^2$:

| Piece | Variance |
|---|---|
| Underweights (the excluded names) | $\Sigma$ |
| Overweights (pro-rata sleeve) | $\left(\tfrac{W}{1-W}\right)^2 \Sigma$ |
| Cross term (perfectly correlated, same sign) | $2\,\tfrac{W}{1-W}\,\Sigma$ |
| **Total** | $\tfrac{1}{(1-W)^2}\,\Sigma$ |

The overweights do add risk, and that is exactly what the $1/(1-W)$ factor is. They
add to the underweights' risk rather than diversifying it. They don't add an
independent block of noise that would need $\bar\sigma_e$.

The identity is exact in-sample when betas come from OLS against this same
cap-weighted index: $\sum b_i\beta_i=1$ and $\sum b_i e_i=0$ both hold.

### Does it matter in practice?

Barely. A naive approach treats the remaining names' residuals as independent and adds
$\left(\tfrac{W}{1-W}\right)^2\bar\sigma_e^2\sum_{i\notin S} b_i^2$ to the excluded
names' $\Sigma$. Using the worked example below, with $\bar\sigma_e=25\%$ and about 100
effective names in the benchmark:

- Naive: $4.50\times10^{-5} + 0.17\times10^{-5}$ gives TE ≈ **0.68%**.
- Exact: $4.50\times10^{-5}/0.95^2$ gives TE ≈ **0.71%**.

The overweights are spread thinly across hundreds of names, so either way their
contribution is second order. For small $W$ the exact factor $1/(1-W)^2$ is about
$1+2W$.

### When you would need the benchmark's idio vol

- **Reinvestment isn't pro-rata.** If the proceeds go into a subset, such as the same
  sector or the top 50 names, the identity no longer holds. You then need the idio
  vols of the names actually overweighted.
- **Betas come from a different model.** If betas and residuals are measured against
  a multi-factor model or a different market proxy, $\sum b_i e_i \neq 0$, and the
  remainder's idio becomes a genuine extra input.

## Assumptions to check

1. **Excluded names' residuals are uncorrelated with each other.** This is the one
   most likely to fail. If the names share a sector (say five energy stocks), add
   $2\sum_{i<j} b_ib_j\,\mathrm{cov}(e_i,e_j)$ inside the square root. Leaving it
   out understates TE.
2. **Betas and idio vols are measured against this same index.** A different market
   proxy breaks $\sum b_i e_i=0$.
3. **There is only one factor.** Any sector or style tilt created by the exclusion
   only shows up through the residual correlations in (1).

## Worked example

Five names at 1% each ($W=5\%$), $\beta=1.1$, $\sigma_e=30\%$, $\sigma_B=16\%$:

| Component | Calculation | Variance |
|---|---|---|
| Beta mismatch | $(5\times0.01\times(1-1.1)\times0.16)^2$ | $6.4\times10^{-7}$ |
| Specific | $5\times0.01^2\times0.30^2$ | $4.5\times10^{-5}$ |
| Total, scaled | $4.56\times10^{-5}/0.95^2$ | $5.06\times10^{-5}$ |

$TE\approx$ **0.71% per year**. Almost all of it comes from the specific-risk term.
