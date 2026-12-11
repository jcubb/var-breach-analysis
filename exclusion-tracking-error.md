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

The benchmark has zero residual against itself: $\sum_{\text{all}} b_i e_i=0$. So the
residual of the reinvestment leg is exactly the negative of the excluded names'
residual (scaled). It is not an independent source of noise.

A naive approach treats the remaining names' residuals as independent. It adds
$\left(\tfrac{W}{1-W}\right)^2\bar\sigma_e^2\sum_{i\notin S} b_i^2$, which is slightly
inconsistent with how the betas were estimated. For small $W$ the two versions agree
to first order (the exact version's $1/(1-W)^2$ is about $1+2W$).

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
