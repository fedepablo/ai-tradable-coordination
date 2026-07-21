# Release notes

## Initial public working-paper release — July 21, 2026

This is the first public release of *Artificial Intelligence, Tradable
Coordination, and Regime Shifts in Open Economies*. It contains the SSRN-ready
manuscript and the complete computational replication materials.

### Highlights

- Models AI as a joint reduction in institutionally required coordination and
  an increase in the tradability of coordination services.
- Derives the boundary `gamma*(sigma-1)=1` for local absorption of a collapsed
  coordination sector.
- Characterizes a saddle-node regime shift under explicit initial-cluster,
  completed-erosion, and branch-exhaustion conditions.
- Quantifies how external interest burdens advance the fold and how an
  essential local component turns benchmark irreversibility into a finite
  hysteresis band.
- Includes a reduced-form transition module comparing buffer-rich and
  externally constrained economies.

### Formal and interpretive revisions

- Restricted smoothness claims to regular connected branches and to the
  single-valued numerical benchmark; the local-absorption boundary is no longer
  presented as a global no-fold theorem.
- Defined the fold on the maximal connected stable branch issuing from the
  initial cluster and added the condition required to exclude disconnected
  interior attractors.
- Distinguished the institutionally sustained coordination wage bill from a
  wage-premium or markup-based rent measure.
- Separated the static external-burden channel from the debt-premium mapping
  used in the transition illustration.
- Recast the relationship between the essential-local threshold `mu_bar` and
  `gamma*(sigma-1)` as a strong positive rank association rather than strict
  monotonicity or sufficiency.
- Corrected the description of near-corner roots: the asymptotic values are
  representable in double precision but fall below the practical equilibrium
  grid resolution.

### Replication package

The repository includes:

- the [compiled paper](paper/main.pdf), LaTeX source, and bibliography;
- ten Python scripts covering equilibrium correspondence, exact fold
  continuation, threshold sensitivity, discrepancy auditing, hysteresis,
  supplier-productivity shocks, and transition dynamics;
- the CSV outputs behind the reported statistics;
- vector PDF figures, PNG mirrors, and the generated LaTeX sensitivity table;
- environment requirements and ordered reproduction instructions in the
  [README](README.md).

### Validation

- All ten replication scripts completed successfully.
- The 280-cell threshold sensitivity sweep completed successfully.
- All 16 grid discrepancies were classified, with none unexplained.
- The exact baseline fold is `IA*=0.794776`.
- The paper compiled from a clean package extraction to 21 pages.
- The final LaTeX log contained no undefined references, errors, or overfull
  boxes; all PDF fonts are embedded.

### Scope and limitations

- The quantitative exercise disciplines comparative statics; it is not an
  estimated structural model and does not estimate hidden-rent magnitudes.
- Transition dynamics are a reduced-form illustration of the external-burden
  channel, not an Euler-equation system.
- Endogenizing the essential-local share remains a natural extension for future
  work.
