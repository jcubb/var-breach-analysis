"""
Generate a synthetic 'VaR breach' dataset for the first-cut vol-vs-correlation
decomposition, and print the computed analysis so the numbers can be verified.

Outputs (written next to this script):
  - securities.csv     one row per position (weight, BoD vol, realized return)
  - correlations.csv   the ex-ante correlation matrix (row/col = security id)

The correlation matrix is built from a factor model
    r_i = a_i * M + b_i * S_class(i) + eps_i
so it is guaranteed positive semi-definite. a_i is the loading on a broad
risk-on/off factor M (negative for rates/gold, the intended diversifiers);
b_i is the loading on a within-asset-class factor. Off-diagonal correlation is
    rho_ij = a_i a_j + b_i b_j * [same class]
which requires a_i^2 + b_i^2 <= 1 (checked below).
"""
import csv
import numpy as np

K99 = 2.3263478740  # standard-normal 99% quantile: VaR_99 = K99 * sigma

# id, name, asset_class, weight, sigma_bod_pct (daily %), z_target, a (mkt), b (class)
# realized return is derived as z_target * sigma so we can dial the scenario.
SPEC = [
    ("US_LC_EQ",  "US Large-Cap Equity",   "Equity",    0.14, 1.10, -1.7,  0.80, 0.34),
    ("INTL_EQ",   "Intl Developed Equity",  "Equity",    0.10, 1.25, -1.5,  0.78, 0.34),
    ("EM_EQ",     "EM Equity",              "Equity",    0.06, 1.60, -2.0,  0.76, 0.36),
    ("TECH_EQ",   "US Tech / Growth",       "Equity",    0.08, 1.75, -1.8,  0.81, 0.30),
    ("IG_CR",     "IG Corporate Credit",    "Credit",    0.12, 0.45, -1.4,  0.34, 0.46),
    ("HY_CR",     "High-Yield Credit",      "Credit",    0.08, 0.70, -1.9,  0.46, 0.44),
    ("EM_DEBT",   "EM Sovereign Debt",      "Credit",    0.05, 0.85, -1.6,  0.44, 0.42),
    ("UST_10Y",   "US Treasury 10y",        "Rates",     0.13, 0.40,  0.15, -0.30, 0.55),
    ("BUND_10Y",  "German Bund 10y",        "Rates",     0.05, 0.35,  0.05, -0.28, 0.55),
    ("GOLD",      "Gold",                   "Commodity", 0.04, 0.95,  0.0, -0.12, 0.10),
    ("OIL",       "Crude Oil",              "Commodity", 0.03, 2.10, -1.6,  0.30, 0.10),
    ("USD_CARRY", "FX Carry Basket",        "FX",        0.12, 0.55, -1.3,  0.36, 0.00),
]

ids     = [s[0] for s in SPEC]
names   = [s[1] for s in SPEC]
klass   = [s[2] for s in SPEC]
w       = np.array([s[3] for s in SPEC])
sigma   = np.array([s[4] for s in SPEC])          # daily %, ex-ante
z_tgt   = np.array([s[5] for s in SPEC])
a       = np.array([s[6] for s in SPEC])
b       = np.array([s[7] for s in SPEC])
ret     = z_tgt * sigma                            # realized daily %, this day

n = len(SPEC)
assert abs(w.sum() - 1.0) < 1e-9, f"weights sum to {w.sum()}"
assert np.all(a**2 + b**2 < 1.0), "factor model not PSD-safe (a^2+b^2 must be <1)"

# --- ex-ante correlation from the factor model ---------------------------------
rho = np.zeros((n, n))
for i in range(n):
    for j in range(n):
        if i == j:
            rho[i, j] = 1.0
        else:
            same = 1.0 if klass[i] == klass[j] else 0.0
            rho[i, j] = a[i] * a[j] + b[i] * b[j] * same
# numeric PSD check
evals = np.linalg.eigvalsh(rho)
assert evals.min() > -1e-10, f"correlation matrix not PSD, min eig {evals.min()}"

# --- the first-cut decomposition (for verification) ----------------------------
cov  = np.outer(sigma, sigma) * rho                # ex-ante covariance (in %^2)
var_p = w @ cov @ w
sig_p = np.sqrt(var_p)                             # portfolio BoD vol, daily %
z     = ret / sigma                                # per-asset standardized move
bvec  = w * sigma / sig_p                          # vol-scaled weights, sum b_i b_j rho = 1
L     = w @ ret                                    # realized portfolio return, %
z_p   = L / sig_p                                  # portfolio move in sigmas

D  = np.sum(bvec**2 * z**2)                         # realized own-variance
C  = z_p**2 - D                                     # realized co-movement
ED = np.sum(bvec**2)                                # E[D] = sum b_i^2
EC = 1.0 - ED                                       # E[C] = 1 - sum b_i^2
EC_check = bvec @ (rho - np.eye(n)) @ bvec          # = sum_{i!=j} b_i b_j rho_ij

var99 = 2.326 * sig_p                               # 99% 1-day VaR (normal), magnitude

# --- write CSVs ----------------------------------------------------------------
import os
here = os.path.dirname(os.path.abspath(__file__))
# standalone VaR per security = K99 * sigma (positive loss magnitude, daily %)
var_i = K99 * sigma
var_p = K99 * sig_p                                # portfolio 99% VaR, daily %
with open(os.path.join(here, "securities.csv"), "w", newline="") as f:
    wtr = csv.writer(f)
    wtr.writerow(["security_id", "name", "asset_class", "weight",
                  "standalone_var_pct", "realized_return_pct"])
    for i in range(n):
        wtr.writerow([ids[i], names[i], klass[i], f"{w[i]:.4f}",
                      f"{var_i[i]:.4f}", f"{ret[i]:.4f}"])

with open(os.path.join(here, "correlations.csv"), "w", newline="") as f:
    wtr = csv.writer(f)
    wtr.writerow(["security_id"] + ids)
    for i in range(n):
        wtr.writerow([ids[i]] + [f"{rho[i, j]:.4f}" for j in range(n)])

# --- report --------------------------------------------------------------------
print(f"n securities              : {n}")
print(f"portfolio BoD vol  sig_p  : {sig_p:.4f} %")
print(f"PORTFOLIO 99% VaR var_p   : {var_p:.4f} %  <-- report input (confidence=99)")
print(f"99% 1-day VaR (normal)    : {var99:.4f} %  (loss threshold)")
print(f"realized loss  L          : {L:.4f} %")
print(f"portfolio z-score  z_p    : {z_p:.4f}   (breach if < -2.326)")
print(f"z_p^2                     : {z_p**2:.4f}")
print("-" * 48)
print(f"D  (realized own-var)     : {D:.4f}   E[D] = {ED:.4f}   ratio {D/ED:5.2f}x")
print(f"C  (realized co-move)     : {C:.4f}   E[C] = {EC:.4f}   ratio {C/EC:5.2f}x")
print(f"E[C] direct check         : {EC_check:.4f}  (should equal E[C])")
print(f"D + C                     : {D + C:.4f}  (should equal z_p^2)")
print("-" * 48)
surprise = z_p**2 - 1.0
print(f"total surprise z_p^2 - 1   : {surprise:.4f}")
print(f"  from co-movement (C-E[C]): {C - EC:.4f}  ({(C-EC)/surprise*100:4.0f}%)")
print(f"  from own-vol    (D-E[D]) : {D - ED:.4f}  ({(D-ED)/surprise*100:4.0f}%)")
print(f"avg |z_i|                  : {np.mean(np.abs(z)):.2f}   max |z_i| : {np.max(np.abs(z)):.2f}")
