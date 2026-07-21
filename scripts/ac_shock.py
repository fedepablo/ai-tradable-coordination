"""P2: automation as supplier productivity (a_c) instead of a lower requirement.

The audit's deepest conceptual point: automating the PRODUCTION of compliance
work need not reduce the required quantity theta; it can instead raise the
productivity a_c of coordination suppliers. This script isolates that shock:
a_c(IA) = a_c0 * exp(phi_a * IA), holding theta at theta0 and tau at tau0.

Analytics (checked here numerically):
  - the corner exponent gamma(sigma-1) does not involve a_c: the absorption
    boundary is unchanged;
  - kappa = omega/(1-omega) * (w0/(a_c p_m))^{1-sigma} RISES with a_c, so the
    asymptotic unstable root N^U = (w0/(kappa*Sbar))^{1/(gs-1)} FALLS: the
    corner's basin shrinks -- domestic supplier productivity growth works
    AGAINST tipping;
  - the home share rises (p_d falls), so the trade implication is the opposite
    of the tradability margin.

Outputs: results/ac_shock_paths.csv (+ console summary used in Appendix C).
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from prototype_regime import Params, solve_wage

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"

PHI_A = 0.7          # a_c(1)/a_c(0) = e^0.7 ~ 2.0: doubling supplier productivity


def statics(n_c: float, theta: float, p_m: float, p: Params):
    w = solve_wage(n_c, theta, p_m, p)
    n_g = 1.0 - n_c
    y_g = p.A_g * n_g ** p.alpha
    p_d = w / (p.a_c * max(n_c, 1e-12) ** p.gamma)
    inner = p.omega * p_d ** (1 - p.sigma) + (1 - p.omega) * p_m ** (1 - p.sigma)
    p_x = inner ** (1 / (1 - p.sigma))
    s_d = p.omega * p_d ** (1 - p.sigma) / inner
    income = (1 - theta * p_x) * y_g + w * n_c - p.b
    ed = s_d * (theta * p_x * y_g + p.eta * income) - w * n_c
    return w, s_d, p_d, p_x, ed


def eq_nc(theta: float, p_m: float, p: Params, lo=1e-5, hi=0.9) -> float:
    def f(n):
        return statics(n, theta, p_m, p)[4]
    return brentq(f, lo, hi, xtol=1e-12)


def unstable_root_asym(theta: float, p_m: float, p: Params) -> float:
    gs = p.gamma * (p.sigma - 1.0)
    p_bar = (1 - p.omega) ** (1 / (1 - p.sigma)) * p_m
    w0 = (1 - theta * p_bar) * p.alpha * p.A_g
    kappa = p.omega / (1 - p.omega) * (w0 / (p.a_c * p_m)) ** (1 - p.sigma)
    s_bar = theta * p_bar * p.A_g + p.eta * ((1 - theta * p_bar) * p.A_g - p.b)
    return (w0 / (kappa * s_bar)) ** (1 / (gs - 1)) if gs > 1 else float("inf")


def main() -> None:
    theta0, tau0 = 0.12, 2.0
    rows = []
    for gamma, sigma, label in [(0.0, 4.0, "benchmark gamma=0"),
                                (0.5, 4.0, "fold config gamma=0.5")]:
        for ia in np.linspace(0.0, 1.0, 21):
            p = replace(Params(), gamma=gamma, sigma=sigma,
                        a_c=float(np.exp(PHI_A * ia)))
            p_m = tau0 * p.p_star
            # cluster equilibrium (upper root)
            try:
                n = eq_nc(theta0, p_m, p, lo=0.05 if gamma > 0 else 1e-5)
            except ValueError:
                n = np.nan
            if np.isfinite(n):
                w, s_d, p_d, p_x, _ = statics(n, theta0, p_m, p)
                nu = unstable_root_asym(theta0, p_m, p) if gamma > 0 else np.nan
                rows.append({"config": label, "ia": round(float(ia), 2),
                             "a_c": round(p.a_c, 3), "n_c": round(n, 4),
                             "wage_bill": round(w * n, 4), "s_d": round(s_d, 4),
                             "p_d": round(p_d, 4), "asym_unstable_root": None if not np.isfinite(nu) else round(nu, 5)})
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "ac_shock_paths.csv", index=False)

    for label, g in df.groupby("config"):
        first, last = g.iloc[0], g.iloc[-1]
        print(f"\n{label}: a_c {first['a_c']} -> {last['a_c']}")
        print(f"  N_c        : {first['n_c']} -> {last['n_c']}")
        print(f"  wage bill  : {first['wage_bill']} -> {last['wage_bill']}")
        print(f"  home share : {first['s_d']} -> {last['s_d']}")
        if g["asym_unstable_root"].notna().any():
            print(f"  asym N^U   : {first['asym_unstable_root']} -> {last['asym_unstable_root']}")


if __name__ == "__main__":
    main()
