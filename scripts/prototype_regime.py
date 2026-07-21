"""Prototype: does the coordination-cluster fold (P3b) and the external-burden
shift of the tipping point (P4) actually emerge from the MODEL_SPEC architecture?

Static core of MODEL_SPEC v0.1. For each IA on a grid, find ALL equilibria
N_c in (0,1) by sign changes of excess demand ED(N_c), tracing the full
equilibrium correspondence. Outputs:
  results/figures/prototype_regime.png    -- correspondence, gamma=0 vs gamma>0
  results/figures/prototype_buffers.png   -- tipping point IA* as a function of b
  results/prototype_summary.csv           -- fold points per configuration
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "results" / "figures"
OUT = ROOT / "results"


@dataclass(frozen=True)
class Params:
    A_g: float = 1.0
    alpha: float = 0.70
    a_c: float = 1.0
    gamma: float = 0.0          # cluster externality
    sigma: float = 4.0          # Armington elasticity
    omega: float = 0.70         # home bias in coordination composite
    eta: float = 0.15           # household expenditure share on coordination
    theta0: float = 0.12        # initial institutional requirement
    theta_min: float = 0.03
    phi_theta: float = 1.2
    tau0: float = 2.0           # initial trade cost on coordination imports
    phi_tau: float = 2.5
    p_star: float = 1.0
    b: float = 0.0              # steady-state external interest burden
    mu: float = 0.0             # share of requirement that must be local (non-tradable)


def theta_of(ia: float, p: Params) -> float:
    return p.theta_min + (p.theta0 - p.theta_min) * np.exp(-p.phi_theta * ia)


def tau_of(ia: float, p: Params) -> float:
    return 1.0 + (p.tau0 - 1.0) * np.exp(-p.phi_tau * ia)


def solve_wage(n_c: float, theta: float, p_m: float, p: Params) -> float:
    """Inner fixed point.

    Unit compliance cost is theta*[(1-mu)*P_X + mu*p_d]: a fraction mu of the
    requirement must be met with the domestic variety directly (essential local
    coordination). With mu=0 this reduces to the baseline model.
    w solves w = (1 - theta*[(1-mu)P_X(w) + mu*p_d(w)]) * alpha*A_g*N_g^(alpha-1).
    """
    n_g = 1.0 - n_c
    mpl = p.alpha * p.A_g * n_g ** (p.alpha - 1.0)
    cluster = p.a_c * max(n_c, 1e-12) ** p.gamma

    def px(w: float) -> float:
        p_d = w / cluster
        inner = p.omega * p_d ** (1.0 - p.sigma) + (1.0 - p.omega) * p_m ** (1.0 - p.sigma)
        return inner ** (1.0 / (1.0 - p.sigma))

    def g(w: float) -> float:
        return w * (1.0 + theta * p.mu * mpl / cluster) - (1.0 - theta * (1.0 - p.mu) * px(w)) * mpl

    lo, hi = 1e-12, mpl
    if g(hi) < 0:
        return hi
    return brentq(g, lo, hi, xtol=1e-14, rtol=1e-12)


def excess_demand(n_c: float, ia: float, p: Params) -> float:
    theta = theta_of(ia, p)
    p_m = tau_of(ia, p) * p.p_star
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


def find_equilibria(ia: float, p: Params, n_grid: np.ndarray) -> list[float]:
    ed = np.array([excess_demand(n, ia, p) for n in n_grid])
    roots: list[float] = []
    for i in range(len(n_grid) - 1):
        if np.isfinite(ed[i]) and np.isfinite(ed[i + 1]) and ed[i] * ed[i + 1] < 0:
            roots.append(
                brentq(excess_demand, n_grid[i], n_grid[i + 1], args=(ia, p), xtol=1e-10)
            )
    return roots


def trace_correspondence(p: Params, ia_grid: np.ndarray, n_grid: np.ndarray) -> pd.DataFrame:
    rows = []
    for ia in ia_grid:
        for root in find_equilibria(ia, p, n_grid):
            eps = 1e-4
            slope = (excess_demand(root + eps, ia, p) - excess_demand(root - eps, ia, p)) / (2 * eps)
            rows.append({"ia": ia, "n_c": root, "stable": slope < 0})
    return pd.DataFrame(rows)


def fold_point(df: pd.DataFrame) -> float | None:
    """IA of the saddle-node: last IA at which the interior stable (cluster)
    branch still coexists with the unstable root, i.e. last IA with >= 2
    interior roots. Beyond it only the tipped corner regime remains."""
    if df.empty:
        return None
    counts = df.groupby("ia")["n_c"].count()
    multi = counts[counts >= 2]
    if multi.empty:
        return None
    return float(multi.index.max())


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    ia_grid = np.linspace(0.0, 1.0, 201)
    n_grid = np.linspace(1e-4, 0.95, 500)

    base = Params()
    configs = {
        "gamma=0 (no cluster), sigma=4": replace(base, gamma=0.0, sigma=4.0),
        "gamma=0.5, sigma=4": replace(base, gamma=0.5, sigma=4.0),
        "gamma=0.5, sigma=2": replace(base, gamma=0.5, sigma=2.0),
        "gamma=0.3, sigma=4": replace(base, gamma=0.3, sigma=4.0),
    }

    summary = []
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), sharex=True, sharey=True)
    for ax, (label, cfg) in zip(axes.flat, configs.items()):
        df = trace_correspondence(cfg, ia_grid, n_grid)
        stable = df[df["stable"]]
        unstable = df[~df["stable"]]
        ax.scatter(stable["ia"], stable["n_c"], s=4, color="#2b6f3e", label="stable")
        ax.scatter(unstable["ia"], unstable["n_c"], s=4, color="#b43c2f", label="unstable")
        fp = fold_point(df)
        if fp is not None and not df[df.duplicated("ia", keep=False)].empty:
            ax.axvline(fp, color="gray", linestyle="--", linewidth=1)
            ax.text(fp, 0.02, f" IA*={fp:.2f}", fontsize=8)
        ax.set_title(label, fontsize=10)
        ax.grid(alpha=0.2)
        summary.append({"config": label, "b": cfg.b, "fold_ia": fp,
                        "multiplicity": bool(not df[df.duplicated('ia', keep=False)].empty)})
    axes[0, 0].legend(frameon=False, fontsize=8)
    for ax in axes[1, :]:
        ax.set_xlabel("IA")
    for ax in axes[:, 0]:
        ax.set_ylabel("N_c (coordination employment)")
    fig.suptitle("Equilibrium correspondence: cluster externality vs none", fontsize=12)
    plt.tight_layout()
    plt.savefig(FIG / "prototype_regime.png", dpi=200)
    plt.close()

    # P4: tipping point as a function of the external burden b
    b_grid = np.linspace(-0.04, 0.10, 15)
    fold_by_b = []
    cfg_fold = replace(base, gamma=0.5, sigma=4.0)
    for b in b_grid:
        df = trace_correspondence(replace(cfg_fold, b=float(b)), ia_grid, n_grid)
        fold_by_b.append({"b": float(b), "fold_ia": fold_point(df)})
    fb = pd.DataFrame(fold_by_b)
    fb.to_csv(OUT / "prototype_fold_by_b.csv", index=False)

    plt.figure(figsize=(8, 5))
    plt.plot(fb["b"], fb["fold_ia"], marker="o", color="#8d3d2c")
    plt.xlabel("External interest burden b (share of GDP)")
    plt.ylabel("Tipping point IA*")
    plt.title("P4 check: constrained economies should tip earlier (IA* decreasing in b)")
    plt.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(FIG / "prototype_buffers.png", dpi=200)
    plt.close()

    pd.DataFrame(summary).to_csv(OUT / "prototype_summary.csv", index=False)
    print(pd.DataFrame(summary).to_string(index=False))
    print()
    print(fb.to_string(index=False))


if __name__ == "__main__":
    main()
