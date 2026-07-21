"""Phase 3: transition dynamics with the full SGU debt-elastic premium (P5).

Same IA(t) path, same technology and preferences, fold configuration
(gamma=0.5, sigma=4). Two economies differ ONLY in their external position:
  - Buffer-rich:  d_0 = -0.30  (net creditor, ample headroom)
  - Constrained:  d_0 = +0.80  (indebted, little headroom)
Both face the same premium schedule, with dbar = 0.40.

Period loop:
  1. r_t = r* + psi*(exp(chi*(d_t - dbar)) - 1)          (SGU premium)
  2. disposable income  Ydisp_t = GDP_t - r_t*d_t
  3. absorption smoothing A_t = lam*A_{t-1} + (1-lam)*Ydisp_t
  4. static block at (theta_t, p_m_t, A_t): wage, prices, ED
  5. sluggish reallocation N_{t+1} = N_t + xi*ED_t  (clipped to [0, 0.95])
  6. debt accumulation d_{t+1} = d_t + r_t*d_t - (GDP_t - A_t)

Outputs: results/figures/transition_dynamics.png, results/transition_paths.csv
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from prototype_regime import Params, solve_wage, theta_of, tau_of

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "results" / "figures"
OUT = ROOT / "results"

R_STAR = 0.03
PSI = 0.02
CHI = 2.0
LAM = 0.60          # absorption smoothing
XI = 1.5            # speed of labor reallocation
T = 41              # periods (t = 0..40)


def ia_path(t: np.ndarray) -> np.ndarray:
    return 1.0 - np.exp(-t / 12.0)


def static_block(n_c: float, theta: float, p_m: float, absorption: float, p: Params):
    """Static equilibrium objects at given N_c, with absorption A replacing I."""
    w = solve_wage(n_c, theta, p_m, p)
    n_g = 1.0 - n_c
    y_g = p.A_g * n_g ** p.alpha
    p_d = w / (p.a_c * max(n_c, 1e-12) ** p.gamma)
    inner = p.omega * p_d ** (1.0 - p.sigma) + (1.0 - p.omega) * p_m ** (1.0 - p.sigma)
    p_x = inner ** (1.0 / (1.0 - p.sigma))
    s_d = p.omega * p_d ** (1.0 - p.sigma) / inner
    gdp = (1.0 - theta * p_x) * y_g + w * n_c
    spend_x = theta * p_x * y_g + p.eta * absorption
    ed = s_d * spend_x - w * n_c
    return w, gdp, ed, s_d, p_x


def initial_equilibrium(d0: float, dbar: float, p: Params,
                        psi: float = PSI, chi: float = CHI) -> float:
    """Solve the static cluster equilibrium at IA=0 with the initial interest
    burden, so paths start on the equilibrium branch (no artificial transient)."""
    from scipy.optimize import brentq

    theta = theta_of(0.0, p)
    p_m = tau_of(0.0, p) * p.p_star
    b0 = (R_STAR + psi * (np.exp(chi * (d0 - dbar)) - 1.0)) * d0

    def ed(n: float) -> float:
        _, gdp, _, _, _ = static_block(n, theta, p_m, 0.0, p)
        _, _, e, _, _ = static_block(n, theta, p_m, gdp - b0, p)
        return e

    return brentq(ed, 0.05, 0.70, xtol=1e-10)


def simulate(name: str, d0: float, dbar: float, p: Params,
             psi: float = PSI, chi: float = CHI,
             lam: float = LAM, xi: float = XI) -> pd.DataFrame:
    t_grid = np.arange(T)
    ia = ia_path(t_grid.astype(float))

    n_c = initial_equilibrium(d0, dbar, p, psi=psi, chi=chi)
    d = d0
    a_prev = None
    rows = []
    for t in t_grid:
        theta = theta_of(float(ia[t]), p)
        p_m = tau_of(float(ia[t]), p) * p.p_star
        r = R_STAR + psi * (np.exp(chi * (d - dbar)) - 1.0)

        # provisional GDP at current N_c to form disposable income
        w, gdp, _, _, _ = static_block(n_c, theta, p_m, 0.0, p)
        ydisp = gdp - r * d
        a = ydisp if a_prev is None else lam * a_prev + (1.0 - lam) * ydisp
        a = max(a, 0.05)

        w, gdp, ed, s_d, p_x = static_block(n_c, theta, p_m, a, p)

        rows.append({
            "economy": name, "t": int(t), "ia": float(ia[t]), "n_c": n_c,
            "debt": d, "premium": r - R_STAR, "r": r, "absorption": a,
            "gdp": gdp, "tb": gdp - a, "s_d": s_d, "wage": w, "ed": ed,
        })

        n_c = float(np.clip(n_c + xi * ed, 0.0, 0.95))
        d = d + r * d - (gdp - a)
        a_prev = a
    return pd.DataFrame(rows)


def displacement_stats(df: pd.DataFrame) -> pd.DataFrame:
    """Reallocation-cost metrics. Displacement flows are DECLINES only,
    f_t = max(N_{c,t-1} - N_{c,t}, 0); paths start at equilibrium so there is
    no initial transient. `mean_flow_per_unit` = sum(f^2)/sum(f): the average
    per-period pace experienced per displaced unit -- the concentration object
    that convex adjustment costs penalize (comparable across different totals).
    """
    rows = []
    for name, g in df.groupby("economy"):
        g = g.sort_values("t")
        flows = (-g["n_c"].diff()).clip(lower=0.0).dropna()
        total = flows.sum()
        horizon = len(flows)
        # Jensen benchmark: constant path with the SAME total over the same
        # horizon has quadratic cost D^2/T; excess factor = actual/benchmark.
        excess = (flows ** 2).sum() * horizon / total ** 2 if total > 0 else np.nan
        rows.append({
            "economy": name,
            "total_displacement": round(total, 4),
            "peak_decline": round(flows.max(), 5),
            "mean_flow_per_unit": round((flows ** 2).sum() / total, 5) if total > 0 else np.nan,
            "excess_cost_factor": round(excess, 3),
        })
    return pd.DataFrame(rows)


def dynamics_sensitivity(p_fold: Params) -> pd.DataFrame:
    """One-at-a-time perturbations of the dynamic parameters. Checks whether
    the three qualitative conclusions survive: (1) constrained economy starts
    with a smaller cluster; (2) its absorption trough is deeper; (3) the
    realized path is a slide, not a jump (peak decline small vs total)."""
    variants = {
        "baseline": {},
        "psi=0.01": {"psi": 0.01}, "psi=0.04": {"psi": 0.04},
        "chi=1.0": {"chi": 1.0}, "chi=4.0": {"chi": 4.0},
        "dbar=0.20": {"dbar": 0.20}, "dbar=0.60": {"dbar": 0.60},
        "lam=0.30": {"lam": 0.30}, "lam=0.80": {"lam": 0.80},
        "xi=0.75": {"xi": 0.75}, "xi=3.0": {"xi": 3.0},
    }
    rows = []
    for name, kw in variants.items():
        dbar = kw.pop("dbar", 0.40)
        rich = simulate("R", d0=-0.30, dbar=dbar, p=p_fold, **kw)
        tight = simulate("C", d0=0.80, dbar=dbar, p=p_fold, **kw)
        flows_t = (-tight.sort_values("t")["n_c"].diff()).clip(lower=0).dropna()
        rows.append({
            "variant": name,
            "constrained_starts_lower": bool(tight["n_c"].iloc[0] < rich["n_c"].iloc[0]),
            "constrained_absorption_deeper": bool(tight["absorption"].min() < rich["absorption"].min()),
            "peak_decline_constrained": round(flows_t.max(), 4),
            "share_peak_of_total": round(flows_t.max() / flows_t.sum(), 3) if flows_t.sum() > 0 else np.nan,
        })
        print(rows[-1])
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "dynamics_sensitivity.csv", index=False)
    return out


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    p = replace(Params(), gamma=0.5, sigma=4.0)
    p_smooth = replace(Params(), gamma=0.0, sigma=4.0)

    # Common premium schedule (same dbar): the two economies differ ONLY in d0.
    DBAR = 0.40
    rich = simulate("Buffer-rich", d0=-0.30, dbar=DBAR, p=p)
    tight = simulate("Constrained", d0=0.80, dbar=DBAR, p=p)
    smooth = simulate("Smooth benchmark (gamma=0)", d0=-0.30, dbar=DBAR, p=p_smooth)
    df = pd.concat([rich, tight, smooth], ignore_index=True)
    df.to_csv(OUT / "transition_paths.csv", index=False)

    stats = displacement_stats(df)
    stats.to_csv(OUT / "displacement_stats.csv", index=False)
    print(stats.to_string(index=False))
    print()
    dynamics_sensitivity(p)
    df = df[df["economy"] != "Smooth benchmark (gamma=0)"]

    colors = {"Buffer-rich": "#2b6f3e", "Constrained": "#b43c2f"}
    panels = [
        ("n_c", "Coordination employment $N_c$"),
        ("debt", "Net foreign debt $d_t$"),
        ("premium", "Financing premium $r_t - r^*$"),
        ("absorption", "Absorption $A_t$"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8), sharex=True)
    for ax, (col, title) in zip(axes.flat, panels):
        for name, g in df.groupby("economy"):
            ax.plot(g["t"], g[col], label=name, color=colors[name], linewidth=2)
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.2)
    axes[0, 0].legend(frameon=False, fontsize=9)
    for ax in axes[1, :]:
        ax.set_xlabel("t")
    fig.suptitle("Same AI path, different external positions (fold configuration)", fontsize=12)
    plt.tight_layout()
    plt.savefig(FIG / "transition_dynamics.png", dpi=200)
    plt.close()

    # descriptive milestones (no arbitrary "tipping date": the realized path is
    # a sustained slide; the discontinuity is in the equilibrium set, not
    # necessarily in the path)
    for name, g in df.groupby("economy"):
        g = g.sort_values("t")
        n0 = g["n_c"].iloc[0]
        half = g[g["n_c"] < 0.5 * n0]
        t_half = int(half["t"].min()) if not half.empty else None
        print(f"{name}: N_c(0)={n0:.4f}, first t with N_c < half of initial = {t_half}, "
              f"final N_c={g['n_c'].iloc[-1]:.4f}, final d={g['debt'].iloc[-1]:.3f}, "
              f"min absorption={g['absorption'].min():.4f}")


if __name__ == "__main__":
    main()
