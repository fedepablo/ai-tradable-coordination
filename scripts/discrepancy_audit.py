"""P1: automated audit of every cell where gamma(sigma-1)>1 but the sweep found
no fold (and vice versa). For each discrepant cell, classify the reason:

  A  sub-grid unstable root near the knife-edge: bistability appears once the
     N grid floor is refined from 1e-4 to 1e-7,
  B  bistability persists at IA=1 (erosion does not complete in range --
     condition (b) of the fold proposition fails),
  C  no interior equilibrium at IA=0 (condition (a) fails: economy starts
     already tipped).

Output: results/discrepancy_audit.csv (cited in Appendix B).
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

VARIANT_CFG = {
    "baseline": (Params(), "exp"),
    "logistic_paths": (Params(), "logistic"),
    "omega=0.60": (replace(Params(), omega=0.60), "exp"),
    "omega=0.80": (replace(Params(), omega=0.80), "exp"),
    "eta=0.25": (replace(Params(), eta=0.25), "exp"),
    "tau0=1.6": (replace(Params(), tau0=1.6), "exp"),
    "theta0=0.18": (replace(Params(), theta0=0.18), "exp"),
}


def roots_at(ia: float, cfg: Params, form: str, n_grid: np.ndarray) -> int:
    theta = theta_path(ia, cfg, form)
    p_m = tau_path(ia, cfg, form) * cfg.p_star
    return n_interior_roots(theta, p_m, cfg, n_grid)


def asymptotic_unstable_root(ia: float, cfg: Params, form: str) -> float:
    """Corner asymptotics of Lemma 2: ED ~ kappa*Sbar*N^{g(s-1)} - w0*N, so the
    unstable root near the corner is N^U = (w0/(kappa*Sbar))^{1/(g(s-1)-1)}.
    Near the knife-edge g(s-1)=1+eps this is astronomically small and no float
    grid can detect it; the analytic value classifies those cells."""
    theta = theta_path(ia, cfg, form)
    p_m = tau_path(ia, cfg, form) * cfg.p_star
    gs = cfg.gamma * (cfg.sigma - 1.0)
    p_bar = (1.0 - cfg.omega) ** (1.0 / (1.0 - cfg.sigma)) * p_m
    w0 = (1.0 - theta * p_bar) * cfg.alpha * cfg.A_g
    kappa = cfg.omega / (1.0 - cfg.omega) * (w0 / (cfg.a_c * p_m)) ** (1.0 - cfg.sigma)
    s_bar = theta * p_bar * cfg.A_g + cfg.eta * ((1.0 - theta * p_bar) * cfg.A_g - cfg.b)
    ratio = w0 / (kappa * s_bar)
    if gs <= 1.0:
        return float("inf")
    try:
        return float(ratio ** (1.0 / (gs - 1.0)))
    except OverflowError:
        return float("inf") if ratio > 1 else 0.0


def main() -> None:
    df = pd.read_csv(OUT / "threshold_sweep.csv")
    df["predicted"] = df["gs_index"] > 1.0
    disc = df[df["predicted"] != df["fold"]].copy()
    print(f"{len(disc)} discrepant cells to audit")

    fine = np.concatenate([np.geomspace(1e-7, 1e-2, 200), np.linspace(1e-2, 0.95, 400)])
    ia_grid = np.linspace(0.0, 1.0, 51)

    rows = []
    for _, cell in disc.iterrows():
        cfg0, form = VARIANT_CFG[cell["variant"]]
        cfg = replace(cfg0, gamma=float(cell["gamma"]), sigma=float(cell["sigma"]))

        max_mult_fine = max(roots_at(float(ia), cfg, form, fine) for ia in ia_grid)
        roots_ia0 = roots_at(0.0, cfg, form, fine)
        roots_ia1 = roots_at(1.0, cfg, form, fine)
        min_nu = min(asymptotic_unstable_root(float(ia), cfg, form) for ia in ia_grid)

        if roots_ia0 == 0:
            reason = "C: no cluster equilibrium at IA=0 (condition (a) fails)"
        elif max_mult_fine >= 2 and roots_ia1 >= 2:
            reason = "B: bistability persists at IA=1 (condition (b) fails)"
        elif max_mult_fine >= 2:
            reason = "A: sub-grid unstable root (bistability at finer resolution)"
        elif min_nu < 1e-7:
            reason = ("A-asymptotic: knife-edge; leading-order unstable root "
                      f"N^U~{min_nu:.1e} below practical grid resolution")
        else:
            reason = "UNEXPLAINED"

        rows.append({
            "variant": cell["variant"], "gamma": cell["gamma"], "sigma": cell["sigma"],
            "gs_index": round(cell["gs_index"], 3),
            "max_multiplicity_fine": max_mult_fine,
            "roots_at_IA0": roots_ia0, "roots_at_IA1": roots_ia1,
            "min_asymptotic_NU": None if not np.isfinite(min_nu) else float(f"{min_nu:.3e}"),
            "classification": reason,
        })
        print(f"{cell['variant']} g={cell['gamma']} s={cell['sigma']}: {reason}")

    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "discrepancy_audit.csv", index=False)
    unexplained = (audit["classification"] == "UNEXPLAINED").sum()
    print(f"\nUnexplained cells: {unexplained} of {len(audit)}")


if __name__ == "__main__":
    main()
