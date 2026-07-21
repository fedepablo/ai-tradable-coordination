"""Robustness: essential local coordination (mu > 0).

With a fraction mu of the requirement that must be met domestically, the corner
N_c = 0 stops being an equilibrium: the collapsed regime becomes a low interior
equilibrium N^L(IA) > 0, and hysteresis becomes a finite band bounded by an
upper fold IA* (cluster disappears) and possibly a lower fold IA** (low branch
disappears on reversal). The baseline mu = 0 is the limit in which the band is
unbounded.

Outputs:
  results/figures/fig_hysteresis.pdf/.png
  results/hysteresis_mu.csv  (branch data + fold locations per mu)
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from prototype_regime import Params, trace_correspondence

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "results" / "figures"
OUT = ROOT / "results"

mpl.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "axes.titlesize": 10,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5,
    "savefig.bbox": "tight",
})

GREEN = "#2b6f3e"
RED = "#b43c2f"


def fold_bounds(df: pd.DataFrame) -> tuple[float | None, float | None]:
    """(IA*, IA**): upper fold = last IA with multiplicity; lower fold = first."""
    counts = df.groupby("ia")["n_c"].count()
    multi = counts[counts >= 2]
    if multi.empty:
        return None, None
    return float(multi.index.max()), float(multi.index.min())


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    base = replace(Params(), gamma=0.6, sigma=5.0)   # gamma(sigma-1)=2.4
    ia_grid = np.linspace(0.0, 1.0, 251)
    n_grid = np.linspace(1e-5, 0.95, 600)

    mus = [0.0, 0.01, 0.03, 0.05]
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 7.0), sharex=True, sharey=True)
    records = []
    for ax, mu in zip(axes.flat, mus):
        cfg = replace(base, mu=mu)
        df = trace_correspondence(cfg, ia_grid, n_grid)
        df["mu"] = mu
        records.append(df)
        stable = df[df["stable"]]
        unstable = df[~df["stable"]]
        ax.scatter(stable["ia"], stable["n_c"], s=3, color=GREEN, label="stable")
        if not unstable.empty:
            ax.scatter(unstable["ia"], unstable["n_c"], s=3, color=RED, label="unstable")
        upper, lower = fold_bounds(df)
        title = rf"$\mu={mu:g}$"
        if upper is not None:
            ax.axvline(upper, color="gray", linestyle="--", linewidth=0.9)
            title += rf",  $\mathit{{IA}}^{{*}}={upper:.2f}$"
        if lower is not None and lower > ia_grid[0] + 1e-9:
            ax.axvline(lower, color="gray", linestyle=":", linewidth=0.9)
            title += rf",  $\mathit{{IA}}^{{**}}={lower:.2f}$"
        ax.set_title(title)
        ax.grid(alpha=0.18, linewidth=0.5)
        print(f"mu={mu}: upper fold={upper}, lower fold={lower}")
    for ax in axes[1, :]:
        ax.set_xlabel(r"AI capability $\mathit{IA}$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$N_c$")
    axes[0, 0].legend(frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG / "fig_hysteresis.pdf")
    fig.savefig(FIG / "fig_hysteresis.png", dpi=220)
    plt.close(fig)

    pd.concat(records, ignore_index=True).to_csv(OUT / "hysteresis_mu.csv", index=False)

    # mu-scan for the BASELINE fold configuration (gamma=0.5, sigma=4): at what
    # mu does bistability disappear? Backs the "roughly mu <= 0.02" statement.
    base_weak = replace(Params(), gamma=0.5, sigma=4.0)
    scan = []
    for mu in [0.0, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03]:
        df = trace_correspondence(replace(base_weak, mu=mu), ia_grid, n_grid)
        upper, lower = fold_bounds(df)
        scan.append({"gamma": 0.5, "sigma": 4.0, "mu": mu,
                     "upper_fold": upper, "lower_fold": lower,
                     "bistable": upper is not None})
        print(f"baseline config mu={mu}: upper={upper}, lower={lower}")
    pd.DataFrame(scan).to_csv(OUT / "mu_scan_baseline.csv", index=False)
    print("Hysteresis figure and data written.")


if __name__ == "__main__":
    main()
