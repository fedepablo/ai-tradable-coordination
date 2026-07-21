# Artificial Intelligence, Tradable Coordination, and Regime Shifts in Open Economies

Federico Pablo-Martí, University of Alcalá — working paper, July 2026.

This repository contains the paper and its complete computational replication
package. The model treats AI as a dual shock to institutionally sustained
coordination: automation of the coordination requirement (`theta`) and greater
tradability of coordination services (`tau`). The product `gamma*(sigma-1)`
classifies whether the collapsed coordination sector is locally absorbing. A
fold additionally requires an initially viable cluster, completed erosion, and
that the connected cluster branch exhaust the stable interior equilibria along
the AI path. The smooth-versus-tipping comparison is therefore a quantitative
result conditional on these global branch conditions, not an implication of the
local threshold alone.

## Repository layout

```
paper/            main.tex, references.bib, main.pdf
scripts/          computational code (Python 3.10+)
results/figures/  final figures (vector PDF and PNG mirrors)
results/tables/   LaTeX table used in the paper
results/*.csv     numerical outputs behind the figures and reported statistics
MODEL_SPEC.md     development and verification log
RELEASE_NOTES.md  changes and validation for the public working-paper release
requirements.txt  Python dependencies
```

## Replication

Install the Python dependencies from the project root:

```
python -m pip install -r requirements.txt
```

Run the scripts in this order:

```
python scripts/prototype_regime.py
python scripts/sensitivity_sweep.py
python scripts/fold_continuation.py
python scripts/discrepancy_audit.py
python scripts/sigma_response.py
python scripts/hysteresis_mu.py
python scripts/mu_bar_sweep.py
python scripts/ac_shock.py
python scripts/transition_dynamics.py
python scripts/make_figures.py
```

`sensitivity_sweep.py` is the slowest step and may take several minutes. The
other scripts are substantially faster. Scripts resolve `results/` relative to
the project root, so the directory layout must be preserved.

Compile the paper after regenerating the results:

```
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The reported baseline fold is `IA*=0.794776`. Exact continuation gives
`IA*=0.814487` at `b=-0.04` and `IA*=0.747715` at `b=0.10`. The threshold audit
classifies all 16 grid discrepancies, and the essential-local sweep reports a
Spearman rank correlation of 0.937 between `mu_bar` and `gamma*(sigma-1)`; it
does not imply that `mu_bar` is monotone in or determined by that product.

## Script-to-output map

| Script | Main outputs |
|---|---|
| `prototype_regime.py` | `prototype_summary.csv`, `prototype_fold_by_b.csv`, prototype PNGs |
| `sensitivity_sweep.py` | `threshold_sweep.csv`, `threshold_heatmap.png` |
| `fold_continuation.py` | `fold_tangency_by_b.csv`, `fold_static_sensitivity.csv` |
| `discrepancy_audit.py` | `discrepancy_audit.csv` |
| `sigma_response.py` | `sigma_response.csv` |
| `hysteresis_mu.py` | `hysteresis_mu.csv`, `mu_scan_baseline.csv`, `fig_hysteresis` |
| `mu_bar_sweep.py` | `mu_bar_sweep.csv` |
| `ac_shock.py` | `ac_shock_paths.csv` |
| `transition_dynamics.py` | `transition_paths.csv`, `displacement_stats.csv`, `dynamics_sensitivity.csv`, transition prototype PNG |
| `make_figures.py` | final correspondence, threshold, fold and transition figures; `sensitivity_summary.tex` |

## Companion paper

The institutional and empirical side of this research program — the social
functions of employment, institutional lag, and the EU27 empirical mapping — is
developed in Pablo-Martí (2026), *From Implicit Redistribution to Institutional
Lag: AI Acceleration, Employment-Mediated Inclusion, and the Social Balance
Sheet of Nations*, SSRN working paper.
