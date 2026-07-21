"""Phase 2 sensitivity sweep: is the fold threshold really gamma*(sigma-1) = 1?

Scans the (gamma, sigma) plane for fold existence (multiplicity of interior
equilibria at some IA in [0,1]) under the baseline parametrization and under
perturbed variants (home bias, household share, initial trade cost, initial
theta, logistic instead of exponential theta/tau paths).

Outputs:
  results/figures/threshold_heatmap.png -- fold presence vs the curve sigma = 1 + 1/gamma
  results/threshold_sweep.csv           -- cell-level results, all variants
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq

from prototype_regime import Params, solve_wage

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "results" / "figures"
OUT = ROOT / "results"


def theta_path(ia: float, p: Params, form: str) -> float:
    if form == "logistic":
        k = 6.0
        raw = 1.0 / (1.0 + np.exp(k * (ia - 0.5)))
        lo = 1.0 / (1.0 + np.exp(k * 0.5))
        hi = 1.0 / (1.0 + np.exp(-k * 0.5))
        scaled = (raw - lo) / (hi - lo)          # 0 at ia=1, 1 at ia=0
        return p.theta_min + (p.theta0 - p.theta_min) * scaled
    return p.theta_min + (p.theta0 - p.theta_min) * np.exp(-p.phi_theta * ia)


def tau_path(ia: float, p: Params, form: str) -> float:
    if form == "logistic":
        k = 6.0
        raw = 1.0 / (1.0 + np.exp(k * (ia - 0.5)))
        lo = 1.0 / (1.0 + np.exp(k * 0.5))
        hi = 1.0 / (1.0 + np.exp(-k * 0.5))
        scaled = (raw - lo) / (hi - lo)
        return 1.0 + (p.tau0 - 1.0) * scaled
    return 1.0 + (p.tau0 - 1.0) * np.exp(-p.phi_tau * ia)


def excess_demand_at(n_c: float, theta: float, p_m: float, p: Params) -> float:
    """Mirror of prototype_regime.excess_demand with (theta, p_m) explicit.
    MUST stay in sync with it, including the essential-local share mu."""
    w = solve_wage(n_c, theta, p_m, p)
    n_g = 1.0 - n_c
    y_g = p.A_g * n_g ** p.alpha
    p_d = w / (p.a_c * max(n_c, 1e-12) ** p.gamma)
    inner = p.omega * p_d ** (1.0 - p.sigma) + (1.0 - p.omega) * p_m ** (1.0 - p.sigma)
    p_x = inner ** (1.0 / (1.0 - p.sigma))
    s_d = p.omega * p_d ** (1.0 - p.sigma) / inner
    compliance_cost = theta * ((1.0 - p.mu) * p_x + p.mu * p_d)
    income = (1.0 - compliance_cost) * y_g + w * n_c - p.b
    spend_x = (1.0 - p.mu) * theta * p_x * y_g + p.eta * income
    return p.mu * theta * p_d * y_g + s_d * spend_x - w * n_c


def n_interior_roots(theta: float, p_m: float, p: Params, n_grid: np.ndarray) -> int:
    ed = np.array([excess_demand_at(n, theta, p_m, p) for n in n_grid])
    sign_changes = 0
    for i in range(len(n_grid) - 1):
        if np.isfinite(ed[i]) and np.isfinite(ed[i + 1]) and ed[i] * ed[i + 1] < 0:
            sign_changes += 1
    return sign_changes


def has_fold(p: Params, form: str, ia_grid: np.ndarray, n_grid: np.ndarray) -> bool:
    for ia in ia_grid:
        theta = theta_path(float(ia), p, form)
        p_m = tau_path(float(ia), p, form) * p.p_star
        if n_interior_roots(theta, p_m, p, n_grid) >= 2:
            return True
    return False


def sweep(variant: str, base: Params, form: str,
          gammas: np.ndarray, sigmas: np.ndarray,
          ia_grid: np.ndarray, n_grid: np.ndarray) -> pd.DataFrame:
    rows = []
    for g in gammas:
        for s in sigmas:
            cfg = replace(base, gamma=float(g), sigma=float(s))
            fold = has_fold(cfg, form, ia_grid, n_grid)
            rows.append({
                "variant": variant, "gamma": float(g), "sigma": float(s),
                "gs_index": float(g) * (float(s) - 1.0), "fold": fold,
            })
            print(f"[{variant}] gamma={g:.2f} sigma={s:.2f} "
                  f"g(s-1)={float(g)*(float(s)-1.0):.2f} fold={fold}", flush=True)
    return pd.DataFrame(rows)


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    ia_grid = np.linspace(0.0, 1.0, 51)
    n_grid = np.linspace(1e-4, 0.95, 300)
    base = Params()

    gammas_main = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])
    sigmas_main = np.array([1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0])
    gammas_var = np.array([0.15, 0.3, 0.45, 0.6, 0.75, 0.9])
    sigmas_var = np.array([1.5, 2.0, 2.75, 3.5, 4.5, 6.0])

    frames = [sweep("baseline", base, "exp", gammas_main, sigmas_main, ia_grid, n_grid)]
    variants = {
        "logistic_paths": (base, "logistic"),
        "omega=0.60": (replace(base, omega=0.60), "exp"),
        "omega=0.80": (replace(base, omega=0.80), "exp"),
        "eta=0.25": (replace(base, eta=0.25), "exp"),
        "tau0=1.6": (replace(base, tau0=1.6), "exp"),
        "theta0=0.18": (replace(base, theta0=0.18), "exp"),
    }
    for name, (cfg, form) in variants.items():
        frames.append(sweep(name, cfg, form, gammas_var, sigmas_var, ia_grid, n_grid))

    df = pd.concat(frames, ignore_index=True)
    df.to_csv(OUT / "threshold_sweep.csv", index=False)

    # Heatmap for the baseline + threshold curve sigma = 1 + 1/gamma
    dfb = df[df["variant"] == "baseline"]
    fig, ax = plt.subplots(figsize=(9, 6.5))
    for _, r in dfb.iterrows():
        ax.scatter(r["gamma"], r["sigma"], s=340, marker="s",
                   color="#b43c2f" if r["fold"] else "#2b6f3e", alpha=0.85)
    g_line = np.linspace(0.08, 0.95, 200)
    ax.plot(g_line, 1.0 + 1.0 / g_line, color="black", linewidth=1.8,
            label=r"$\gamma(\sigma-1)=1$")
    ax.set_xlabel(r"cluster externality $\gamma$")
    ax.set_ylabel(r"Armington elasticity $\sigma$")
    ax.set_ylim(1.2, 6.4)
    ax.set_xlim(0.05, 0.95)
    ax.set_title("Fold existence (red) vs none (green), baseline parametrization")
    ax.legend(frameon=False)
    ax.grid(alpha=0.2)
    plt.tight_layout()
    plt.savefig(FIG / "threshold_heatmap.png", dpi=200)
    plt.close()

    # Cross-variant check: classification accuracy of the gamma(sigma-1)>1 rule
    df["predicted"] = df["gs_index"] > 1.0
    acc = (df["predicted"] == df["fold"]).mean()
    mis = df[df["predicted"] != df["fold"]]
    print(f"\nThreshold rule accuracy across all variants: {acc:.3f} ({len(df)} cells)")
    if not mis.empty:
        print("Misclassified cells:")
        print(mis.to_string(index=False))
    else:
        print("No misclassified cells.")


if __name__ == "__main__":
    main()
