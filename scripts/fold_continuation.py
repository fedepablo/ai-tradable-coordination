"""P1: locate folds exactly by solving the tangency system

    ED(N, IA) = 0,   dED/dN (N, IA) = 0,

with numerical continuation in b (each solution seeds the next), replacing the
grid-based detection (grid step 0.005) used in the prototype. Also runs the
static-parameter sensitivity requested by the audit: does the baseline fold
survive perturbations of alpha, a_c, theta_min, and where does IA* move?

Outputs:
  results/fold_tangency_by_b.csv      (exact IA*(b), N* at fold)
  results/fold_static_sensitivity.csv (IA* under one-at-a-time perturbations)
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import root

from prototype_regime import Params, excess_demand

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"

H = 1e-6


def ed_and_slope(n: float, ia: float, p: Params) -> tuple[float, float]:
    e = excess_demand(n, ia, p)
    de = (excess_demand(n + H, ia, p) - excess_demand(n - H, ia, p)) / (2 * H)
    return e, de


def solve_fold(p: Params, n0: float, ia0: float,
               ia_max: float = 1.5) -> tuple[float, float] | None:
    def system(x):
        n, ia = x
        e, de = ed_and_slope(float(n), float(ia), p)
        return [e, de]

    seeds = [(n0, ia0), (0.08, 0.80), (0.12, 0.78), (0.09, 0.85),
             (0.07, 0.75), (0.10, 0.90), (0.10, 0.60)]
    for seed in seeds:
        sol = root(system, x0=list(seed), method="hybr", tol=1e-12)
        if not sol.success:
            continue
        n_star, ia_star = float(sol.x[0]), float(sol.x[1])
        if not (0.0 < n_star < 0.95 and 0.0 < ia_star < ia_max):
            continue
        # confirm it is a genuine tangency (slope changes sign across N*)
        _, de_lo = ed_and_slope(n_star - 5e-4, ia_star, p)
        _, de_hi = ed_and_slope(n_star + 5e-4, ia_star, p)
        if de_lo * de_hi >= 0:
            continue
        return n_star, ia_star
    return None


def main() -> None:
    base = replace(Params(), gamma=0.5, sigma=4.0)

    # --- exact IA*(b) by continuation ------------------------------------
    rows = []
    seed_n, seed_ia = 0.10, 0.79          # from the grid prototype
    for b in np.round(np.arange(-0.04, 0.1001, 0.01), 3):
        res = solve_fold(replace(base, b=float(b)), seed_n, seed_ia)
        if res is None:
            print(f"b={b}: tangency solve FAILED")
            continue
        n_star, ia_star = res
        rows.append({"b": float(b), "ia_star": round(ia_star, 6), "n_at_fold": round(n_star, 6)})
        seed_n, seed_ia = n_star, ia_star   # continuation
        print(f"b={b:+.2f}: IA*={ia_star:.6f}, N*={n_star:.5f}")
    tang = pd.DataFrame(rows)
    tang.to_csv(OUT / "fold_tangency_by_b.csv", index=False)
    mono = bool((tang["ia_star"].diff().dropna() < 0).all())
    print(f"IA*(b) strictly decreasing: {mono}")

    # --- static-parameter sensitivity of the baseline fold ----------------
    perturbations = {
        "baseline": base,
        "alpha=0.60": replace(base, alpha=0.60),
        "alpha=0.80": replace(base, alpha=0.80),
        "a_c=0.80": replace(base, a_c=0.80),
        "a_c=1.20": replace(base, a_c=1.20),
        "theta_min=0.01": replace(base, theta_min=0.01),
        "theta_min=0.05": replace(base, theta_min=0.05),
    }
    sens = []
    for name, cfg in perturbations.items():
        res = solve_fold(cfg, 0.10, 0.79)
        sens.append({"variant": name,
                     "ia_star": round(res[1], 4) if res else None,
                     "n_at_fold": round(res[0], 4) if res else None,
                     "fold_exists": res is not None})
        print(f"{name}: {sens[-1]}")
    pd.DataFrame(sens).to_csv(OUT / "fold_static_sensitivity.csv", index=False)


if __name__ == "__main__":
    main()
