"""Equilibrium response of N_c to the tradability margin as sigma grows.

The home-share semielasticity conditional on prices is (sigma-1)*s_d*(1-s_d),
but the EQUILIBRIUM response does not inherit unboundedness in sigma: as sigma
grows the equilibrium home share approaches one (the domestic variety is the
cheaper one in the baseline) and the s_d(1-s_d) factor vanishes. This script
produces the numbers cited in the paper: max |dN_c/dIA| through the tau channel
only (theta held fixed), gamma=0.

Output: results/sigma_response.csv
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from prototype_regime import Params, solve_wage, tau_of

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"

THETA_FIXED = 0.12


def eq_nc(theta: float, p_m: float, p: Params) -> float:
    def ed(n_c: float) -> float:
        w = solve_wage(n_c, theta, p_m, p)
        n_g = 1.0 - n_c
        y_g = p.A_g * n_g ** p.alpha
        p_d = w / p.a_c
        inner = p.omega * p_d ** (1 - p.sigma) + (1 - p.omega) * p_m ** (1 - p.sigma)
        p_x = inner ** (1 / (1 - p.sigma))
        s_d = p.omega * p_d ** (1 - p.sigma) / inner
        inc = (1 - theta * p_x) * y_g + w * n_c - p.b
        return s_d * (theta * p_x * y_g + p.eta * inc) - w * n_c
    return brentq(ed, 1e-6, 0.9, xtol=1e-12)


def main() -> None:
    rows = []
    for sigma in [2.0, 4.0, 8.0, 16.0]:
        p = replace(Params(), gamma=0.0, sigma=sigma)
        ias = np.linspace(0.0, 1.0, 201)
        ncs = np.array([eq_nc(THETA_FIXED, tau_of(float(ia), p) * p.p_star, p) for ia in ias])
        d = np.abs(np.diff(ncs) / np.diff(ias))
        k = int(np.argmax(d))
        n, ia_star = ncs[k], ias[k]
        p_m = tau_of(float(ia_star), p) * p.p_star
        w = solve_wage(n, THETA_FIXED, p_m, p)
        p_d = w / p.a_c
        inner = p.omega * p_d ** (1 - sigma) + (1 - p.omega) * p_m ** (1 - sigma)
        s_d = p.omega * p_d ** (1 - sigma) / inner
        rows.append({"sigma": sigma, "max_dNc_dIA_tau_channel": round(float(d.max()), 5),
                     "ia_at_max": round(float(ia_star), 2), "s_d_at_max": round(float(s_d), 4)})
        print(rows[-1])
    pd.DataFrame(rows).to_csv(OUT / "sigma_response.csv", index=False)


if __name__ == "__main__":
    main()
