"""Phase 4: publication-quality figures (vector PDF + PNG) and appendix tables.

Recomputes the equilibrium correspondence (fast); replots everything else from
the CSVs produced by sensitivity_sweep.py, fold_continuation.py and
transition_dynamics.py. Also writes the sensitivity summary table used in
Appendix B.

Final artifacts (results/figures, results/tables):
  fig_correspondence.pdf/.png
  fig_threshold.pdf/.png
  fig_fold_by_b.pdf/.png
  fig_transition.pdf/.png
  sensitivity_summary.tex
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from prototype_regime import Params, trace_correspondence, fold_point

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "results" / "figures"
TAB = ROOT / "results" / "tables"
OUT = ROOT / "results"

mpl.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "axes.titlesize": 10,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5,
    "figure.dpi": 200,
    "savefig.bbox": "tight",
})

GREEN = "#2b6f3e"
RED = "#b43c2f"


def save(fig, stem: str) -> None:
    fig.savefig(FIG / f"{stem}.pdf")
    fig.savefig(FIG / f"{stem}.png", dpi=220)
    plt.close(fig)


def fig_correspondence() -> None:
    base = Params()
    configs = [
        (r"$\gamma=0$, $\sigma=4$  ($\gamma(\sigma-1)=0$)", replace(base, gamma=0.0, sigma=4.0)),
        (r"$\gamma=0.5$, $\sigma=4$  ($\gamma(\sigma-1)=1.5$)", replace(base, gamma=0.5, sigma=4.0)),
        (r"$\gamma=0.5$, $\sigma=2$  ($\gamma(\sigma-1)=0.5$)", replace(base, gamma=0.5, sigma=2.0)),
        (r"$\gamma=0.3$, $\sigma=4$  ($\gamma(\sigma-1)=0.9$)", replace(base, gamma=0.3, sigma=4.0)),
    ]
    ia_grid = np.linspace(0.0, 1.0, 201)
    n_grid = np.linspace(1e-4, 0.95, 500)

    fig, axes = plt.subplots(2, 2, figsize=(9.6, 7.0), sharex=True, sharey=True)
    for ax, (label, cfg) in zip(axes.flat, configs):
        df = trace_correspondence(cfg, ia_grid, n_grid)
        stable = df[df["stable"]]
        unstable = df[~df["stable"]]
        ax.scatter(stable["ia"], stable["n_c"], s=3, color=GREEN, label="stable")
        if not unstable.empty:
            ax.scatter(unstable["ia"], unstable["n_c"], s=3, color=RED, label="unstable")
            fp = fold_point(df)
            if fp is not None:
                ax.axvline(fp, color="gray", linestyle="--", linewidth=0.9)
                ax.annotate(rf"$\mathit{{IA}}^*={fp:.2f}$", (fp, 0.30),
                            fontsize=8.5, ha="right", rotation=90,
                            xytext=(-4, 0), textcoords="offset points")
        ax.set_title(label)
        ax.grid(alpha=0.18, linewidth=0.5)
    axes[0, 1].legend(frameon=False, loc="upper right")
    for ax in axes[1, :]:
        ax.set_xlabel(r"AI capability $\mathit{IA}$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$N_c$")
    fig.tight_layout()
    save(fig, "fig_correspondence")


def fig_threshold() -> None:
    df = pd.read_csv(OUT / "threshold_sweep.csv")
    dfb = df[df["variant"] == "baseline"]
    fig, ax = plt.subplots(figsize=(6.6, 4.8))
    for _, r in dfb.iterrows():
        ax.scatter(r["gamma"], r["sigma"], s=260, marker="s",
                   color=RED if r["fold"] else GREEN, alpha=0.85,
                   edgecolors="#333333", linewidths=0.4)
    g_line = np.linspace(0.08, 0.95, 200)
    ax.plot(g_line, 1.0 + 1.0 / g_line, color="black", linewidth=1.6,
            label=r"$\gamma(\sigma-1)=1$")
    ax.set_xlabel(r"cluster externality $\gamma$")
    ax.set_ylabel(r"Armington elasticity $\sigma$")
    ax.set_ylim(1.2, 6.4)
    ax.set_xlim(0.05, 0.92)
    ax.legend(frameon=False, loc="upper right")
    ax.grid(alpha=0.18, linewidth=0.5)
    fig.tight_layout()
    save(fig, "fig_threshold")


def fig_fold_by_b() -> None:
    tangency = OUT / "fold_tangency_by_b.csv"
    if tangency.exists():
        fb = pd.read_csv(tangency).rename(columns={"ia_star": "fold_ia"})
        src = "tangency system ED=ED_N=0 (fold_continuation.py)"
    else:
        fb = pd.read_csv(OUT / "prototype_fold_by_b.csv")
        src = "grid detection (prototype_regime.py)"
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    ax.plot(fb["b"], fb["fold_ia"], marker="o", markersize=4, color=RED, linewidth=1.6)
    ax.set_xlabel(r"external interest burden $b$")
    ax.set_ylabel(r"tipping point $\mathit{IA}^*$")
    ax.grid(alpha=0.18, linewidth=0.5)
    fig.tight_layout()
    save(fig, "fig_fold_by_b")
    print(f"fig_fold_by_b source: {src}")


def fig_transition() -> None:
    df = pd.read_csv(OUT / "transition_paths.csv")
    colors = {"Buffer-rich": GREEN, "Constrained": RED}
    df = df[df["economy"].isin(colors)]
    panels = [
        ("n_c", r"coordination employment $N_c$"),
        ("debt", r"net foreign debt $d_t$"),
        ("premium", r"financing premium $r_t-r^{*}$"),
        ("absorption", r"absorption $A_t$"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 6.6), sharex=True)
    for ax, (col, title) in zip(axes.flat, panels):
        for name, g in df.groupby("economy"):
            ax.plot(g["t"], g[col], label=name, color=colors[name], linewidth=1.8)
        ax.set_title(title)
        ax.grid(alpha=0.18, linewidth=0.5)
    axes[0, 0].legend(frameon=False)
    for ax in axes[1, :]:
        ax.set_xlabel(r"$t$")
    fig.tight_layout()
    save(fig, "fig_transition")


def sensitivity_table() -> None:
    TAB.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(OUT / "threshold_sweep.csv")
    df["predicted"] = df["gs_index"] > 1.0
    rows = []
    for variant, g in df.groupby("variant", sort=False):
        rows.append({
            "Variant": variant.replace("_", r"\_").replace("=", " $=$ "),
            "Cells": len(g),
            "Folds found": int(g["fold"].sum()),
            "Rule accuracy": f"{(g['predicted'] == g['fold']).mean():.2f}",
            "Discrepant": int((g["predicted"] != g["fold"]).sum()),
        })
    order = ["baseline", "logistic\\_paths", "omega $=$ 0.60", "omega $=$ 0.80",
             "eta $=$ 0.25", "tau0 $=$ 1.6", "theta0 $=$ 0.18"]
    tab = pd.DataFrame(rows)
    tab["__o"] = tab["Variant"].apply(lambda v: order.index(v) if v in order else 99)
    tab = tab.sort_values("__o").drop(columns="__o")

    lines = [
        r"\begin{tabular}{lcccc}",
        r"\toprule",
        "Variant & Cells & Folds found & Rule accuracy & Discrepant \\\\",
        r"\midrule",
    ]
    for _, r in tab.iterrows():
        lines.append(f"{r['Variant']} & {r['Cells']} & {r['Folds found']} & "
                     f"{r['Rule accuracy']} & {r['Discrepant']} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    (TAB / "sensitivity_summary.tex").write_text("\n".join(lines), encoding="utf-8")
    print(tab.to_string(index=False))


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    fig_correspondence()
    fig_threshold()
    fig_fold_by_b()
    fig_transition()
    sensitivity_table()
    print("Final figures and tables written.")


if __name__ == "__main__":
    main()
