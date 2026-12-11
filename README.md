# VaR Breach — First-Cut Decomposition

When a portfolio has a very negative day that **exceeds its beginning-of-day 99% VaR**,
the first question a risk analyst asks is *why*. This tool gives a fast first cut:

> Was it a **volatility day** — positions blew through their own standalone risk —
> or a **correlation day** — the individual moves were unremarkable, but normally-diversified
> sleeves all lost together and the diversification the VaR assumed didn't show up?

It answers that by standardizing each position by its own risk and splitting the squared
portfolio z-score into an **own-variance** term and a **co-movement** term.

## The method

With confidence multiplier `k = Φ⁻¹(level)` (99% → 2.326, 95% → 1.645):

```
z_i  = r_i / σ_i          = k · r_i / VaR_i          # standardized move (per position)
b_i  = w_i σ_i / σ_p      = w_i · VaR_i / VaR_p       # vol-scaled weight (level-independent)
z_p  = Σ b_i z_i          = k · L / VaR_p             # portfolio move, in sigmas

z_p² = D + C     where   D = Σ b_i² z_i²   (own variance)
                         C = z_p² − D       (co-movement)
```

Under a well-calibrated model each standardized move has unit variance, so `E[z_p²] = 1`,
which splits into `E[D] = Σ b_i²` and `E[C] = 1 − Σ b_i²`. The diagnostic compares the
realized `D`, `C` against those expectations:

- **D ≫ E[D]** with a few large `|z_i|` → **volatility day** → interrogate the marginal risk models.
- **C ≫ E[C]** with modest but aligned `z_i` → **correlation day** → interrogate the dependence structure.
- Both elevated → a joint vol-and-correlation stress (the classic crisis signature).

A breach is simply `z_p < −k`, i.e. the loss exceeded the portfolio VaR.

### Only one number from the covariance structure is needed

The whole split depends on the position-level inputs plus a **single scalar**, the portfolio
VaR (equivalently `σ_p`). No correlation matrix is required — the diversification the model
assumed is fully captured by the gap between the standalone VaRs and the portfolio VaR. The
confidence level only rescales the realized z-scores and the breach line; `b_i, E[D], E[C]`
are invariant to it.

## Files

| File | Role |
|------|------|
| `var_first_cut.html` | The report. Open in a browser — no server, no dependencies. Parses the CSV, computes the decomposition, renders verdict + charts + table. Includes a confidence selector, a portfolio-VaR field, and a file loader for your own data. |
| `securities.csv` | Sample input — one row per position. |
| `make_sample_data.py` | Regenerates the sample and prints the reference numbers. Requires Python 3.11 + numpy (the report itself needs neither). |
| `exclusion_te.html` | Browser calculator for the same exclusion TE. Choose any two of the four inputs per name, see the other two filled in, with warnings for infeasible inputs. No server, no dependencies. |
| `exclusion_te.xlsx` | Formula-only spreadsheet version (no macros): up to five names, any two of the four inputs per name, the 12 conversion formulas laid out across each row, and the TE. Shows no TE until every filled row passes its check. |
| `exclusion_te.py` | Tracking error from excluding benchmark names (see `exclusion-tracking-error.md`). Accepts any two of beta, idio vol, total vol, correlation per name. Standard library only; `python3 exclusion_te.py` runs the worked example. |
| `correlations.csv` | Provenance only — the "answer key" correlation structure behind the synthetic sample. **Not a report input.** |

## Using your own data

1. Open `var_first_cut.html`.
2. Set the **confidence level** to whatever level your VaR is quoted at (default 99%).
3. Enter your **portfolio VaR** (%).
4. Load a `securities.csv` with columns:

```
security_id, name, asset_class, weight, standalone_var_pct, realized_return_pct
```

`standalone_var_pct` is a positive loss magnitude; `realized_return_pct` is signed
(negative = loss). All figures are daily, in percent.

## Notes & caveats

- Recovering vol from VaR with a single normal `k` assumes **parametric-normal** VaR. For
  historical-simulation or Monte-Carlo VaR, fatter-tailed positions carry more VaR per unit
  of vol, so the back-out is approximate.
- A single breach at the stated level is expected periodically (~2.5×/yr at 99%). It is not by
  itself proof of a broken model — check for **clustering** before concluding otherwise.
- Natural extensions: factor-attribution and PCA / absorption-ratio panels that corroborate the
  co-movement signal independently, and a pair-level drill-down into `C` (which uses the
  correlation matrix).
- The sample data is **synthetic**, for methodology illustration only.

## License

[MIT](LICENSE) © 2026 Jerry Cubbin.
