"""P1: map mu_bar(gamma, sigma) -- the essential-local share at which
bistability disappears -- by bisection, for every (gamma, sigma) cell of the
main grid whose mu=0 configuration folds. Measures the rank association between
mu_bar and gamma(sigma-1); the product is not assumed to be a sufficient statistic.

Output: results/mu_bar_sweep.csv
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from prototype_regime import Params
from sensitivity_sweep import theta_path, tau_path, n_interior_roots

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"

IA_GRID = np.linspace(0.0, 1.0, 51)
N_GRID = np.linspace(1e-5, 0.95, 300)


def bistable(cfg: Params) -> bool:
    for ia in IA_GRID:
        theta = theta_path(float(ia), cfg, "exp")
        p_m = tau_path(float(ia), cfg, "exp") * cfg.p_star
        if n_interior_roots(theta, p_m, cfg, N_GRID) >= 2:
            return True
    return False


def mu_bar(gamma: float, sigma: float, tol: float = 0.0025) -> float | None:
    cfg0 = replace(Params(), gamma=gamma, sigma=sigma)
    if not bistable(cfg0):
        return None                      # no fold even at mu=0
    lo, hi = 0.0, 0.20
    if bistable(replace(cfg0, mu=hi)):
        return hi                        # censored above
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if bistable(replace(cfg0, mu=mid)):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main() -> None:
    cells = [(g, s) for g in [0.4, 0.5, 0.6, 0.7, 0.8]
             for s in [3.5, 4.0, 5.0, 6.0] if g * (s - 1.0) > 1.0]
    rows = []
    for g, s in cells:
        mb = mu_bar(g, s)
        rows.append({"gamma": g, "sigma": s, "gs_index": round(g * (s - 1), 2),
                     "mu_bar": None if mb is None else round(mb, 4)})
        print(rows[-1])
    df = pd.DataFrame(rows).dropna(subset=["mu_bar"])
    df.to_csv(OUT / "mu_bar_sweep.csv", index=False)
    corr = df["gs_index"].corr(df["mu_bar"], method="spearman")
    print(f"\nSpearman rank correlation mu_bar vs gamma(sigma-1): {corr:.3f}")


if __name__ == "__main__":
    main()
