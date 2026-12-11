"""
Tracking error from excluding a few benchmark names (pro-rata reinvestment).

See exclusion-tracking-error.md for the derivation. Under the single-index model
    r_i = beta_i * r_B + e_i,   cov(e_i, r_B) = 0
the four per-name risk quantities are linked by
    beta  = rho * sigma / sigma_B
    sigma^2 = beta^2 * sigma_B^2 + sigma_e^2
    sigma_e = sigma * sqrt(1 - rho^2)
so, given the index vol sigma_B, any two of {beta, sigma_e, sigma, rho} determine
the other two. Each excluded name may be specified by a different pair.

    TE = 1/(1-W) * sqrt( (sum b_i (1-beta_i))^2 sigma_B^2 + sum b_i^2 sigma_e,i^2 )

Vols are in decimal units (0.30 = 30%) on whatever horizon sigma_B uses.
Standard library only.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

FIELDS = ("beta", "sigma_e", "sigma", "rho")
TOL = 1e-9


@dataclass(frozen=True)
class Name:
    """A fully resolved excluded name."""
    id: str
    weight: float
    beta: float
    sigma_e: float
    sigma: float
    rho: float
    sign_assumed: bool = False  # True when beta's sign was assumed positive


def resolve(sigma_B: float, *, beta=None, sigma_e=None, sigma=None, rho=None,
            id: str = "", weight: float = 0.0, check: bool = True) -> Name:
    """Fill in the two missing quantities from any two given ones.

    If three or four are given, the extras are checked for consistency
    (when check=True) against the values implied by the first available pair.
    """
    if sigma_B <= 0:
        raise ValueError("sigma_B must be positive")
    given = {k: v for k, v in zip(FIELDS, (beta, sigma_e, sigma, rho)) if v is not None}
    if len(given) < 2:
        raise ValueError(f"{id or 'name'}: need at least two of {FIELDS}, got {sorted(given)}")
    for k in ("sigma_e", "sigma"):
        if k in given and given[k] < 0:
            raise ValueError(f"{id}: {k} must be non-negative")
    if "rho" in given and not -1 <= given["rho"] <= 1:
        raise ValueError(f"{id}: rho must lie in [-1, 1]")

    b, se, s, r = beta, sigma_e, sigma, rho
    sign_assumed = False
    sB = sigma_B

    # Solve from the first available pair, in order of how well-posed it is.
    if b is not None and se is not None:
        s = math.sqrt(b * b * sB * sB + se * se)
        r = b * sB / s if s > 0 else 0.0
        b_, se_, s_, r_ = b, se, s, r
    elif b is not None and s is not None:
        var_e = s * s - b * b * sB * sB
        if var_e < -TOL * max(s * s, 1e-12):
            raise ValueError(
                f"{id}: inconsistent inputs, sigma={s:.4g} < |beta|*sigma_B={abs(b) * sB:.4g}"
                " (implied idiosyncratic variance is negative)")
        se_ = math.sqrt(max(var_e, 0.0))
        b_, s_ = b, s
        r_ = b * sB / s if s > 0 else 0.0
    elif s is not None and r is not None:
        b_, s_, r_ = r * s / sB, s, r
        se_ = s * math.sqrt(1 - r * r)
    elif se is not None and r is not None:
        if abs(r) >= 1:
            raise ValueError(f"{id}: |rho| = 1 with sigma_e given leaves sigma undetermined")
        s_ = se / math.sqrt(1 - r * r)
        b_, se_, r_ = r * s_ / sB, se, r
    elif b is not None and r is not None:
        if abs(r) < TOL:
            raise ValueError(f"{id}: rho = 0 with beta given leaves sigma undetermined")
        s_ = b * sB / r
        if s_ < 0:
            raise ValueError(f"{id}: beta and rho have opposite signs")
        b_, r_ = b, r
        se_ = s_ * math.sqrt(1 - r * r)
    else:  # sigma, sigma_e: beta's sign is not identified
        if se > s * (1 + TOL):
            raise ValueError(f"{id}: inconsistent inputs, sigma_e={se:.4g} > sigma={s:.4g}")
        var_sys = max(s * s - se * se, 0.0)
        b_ = math.sqrt(var_sys) / sB  # assume beta >= 0
        r_ = math.sqrt(var_sys) / s if s > 0 else 0.0
        s_, se_ = s, se
        sign_assumed = True

    resolved = {"beta": b_, "sigma_e": se_, "sigma": s_, "rho": r_}
    if check:
        for k, v in given.items():
            if not math.isclose(v, resolved[k], rel_tol=1e-6, abs_tol=1e-9):
                raise ValueError(
                    f"{id}: overdetermined inputs disagree on {k}: "
                    f"given {v:.6g}, implied {resolved[k]:.6g}")
    return Name(id=id, weight=weight, sign_assumed=sign_assumed, **resolved)


@dataclass(frozen=True)
class TEResult:
    te: float
    beta_term: float       # scaled variance from the beta mismatch
    specific_term: float   # scaled variance from stock-specific risk
    excluded_weight: float
    active_beta: float
    names: tuple[Name, ...]

    def __str__(self) -> str:
        tot = self.beta_term + self.specific_term
        lines = [
            f"Excluded weight W     {self.excluded_weight:8.2%}",
            f"Active beta           {self.active_beta:+8.4f}",
            f"Beta-mismatch var     {self.beta_term:.3e}  ({self.beta_term / tot:6.1%})",
            f"Specific var          {self.specific_term:.3e}  ({self.specific_term / tot:6.1%})",
            f"Tracking error        {self.te:8.3%}",
        ]
        flagged = [n.id for n in self.names if n.sign_assumed]
        if flagged:
            lines.append("Beta sign assumed positive (given sigma and sigma_e only): "
                         + ", ".join(flagged))
        return "\n".join(lines)


def exclusion_te(sigma_B: float, names: list[dict], check: bool = True) -> TEResult:
    """Tracking error of a benchmark-minus-exclusions portfolio.

    names: one dict per excluded security with 'weight' (benchmark weight),
    optional 'id', and any two (or more) of beta, sigma_e, sigma, rho.
    """
    resolved = tuple(
        resolve(sigma_B, check=check,
                **{k: d[k] for k in ("id", "weight", *FIELDS) if k in d})
        for d in names)
    W = sum(n.weight for n in resolved)
    if not 0 <= W < 1:
        raise ValueError(f"total excluded weight must be in [0, 1), got {W}")
    scale = 1.0 / (1.0 - W) ** 2
    mismatch = sum(n.weight * (1 - n.beta) for n in resolved)
    beta_term = scale * (mismatch * sigma_B) ** 2
    specific_term = scale * sum((n.weight * n.sigma_e) ** 2 for n in resolved)
    return TEResult(
        te=math.sqrt(beta_term + specific_term),
        beta_term=beta_term,
        specific_term=specific_term,
        excluded_weight=W,
        active_beta=-mismatch / (1 - W),
        names=resolved,
    )


if __name__ == "__main__":
    sB = 0.16
    # Worked example from the write-up: five names, 1% each, beta 1.1, idio 30%.
    # Each name is specified with a different pair; all describe the same stock.
    ref = resolve(sB, beta=1.1, sigma_e=0.30)
    example = [
        {"id": "A", "weight": 0.01, "beta": 1.1, "sigma_e": 0.30},
        {"id": "B", "weight": 0.01, "beta": 1.1, "sigma": ref.sigma},
        {"id": "C", "weight": 0.01, "sigma": ref.sigma, "rho": ref.rho},
        {"id": "D", "weight": 0.01, "sigma_e": 0.30, "rho": ref.rho},
        {"id": "E", "weight": 0.01, "sigma": ref.sigma, "sigma_e": 0.30},
    ]
    print(f"Reference name: beta={ref.beta:.3f} sigma_e={ref.sigma_e:.3f} "
          f"sigma={ref.sigma:.4f} rho={ref.rho:.4f}\n")
    print(exclusion_te(sB, example))
