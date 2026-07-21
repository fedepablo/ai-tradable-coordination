# MODEL_SPEC — AI, Tradable Coordination, and Regime Shifts in Open Economies

Status: v0.1 (2026-07-21). This document fixes notation, assumptions, equilibrium definition, and the target propositions P1–P5 **before** any prose is written. All changes to the model go through this file first.

Design decision (per PLAN_PAPER1 §7): **static core with steady-state external block + a separate transition-dynamics section**. Full dynamics are not needed for P1–P4; hysteresis is established through the fold structure plus adaptive adjustment, and the SGU debt dynamics enter only in the transition section (P5).

---

## 1. Environment

Small open economy. One period (steady state). Agents: representative household, competitive goods firms, competitive coordination-service firms, rest of world (ROW).

**Labor.** Total endowment normalized to 1: `N_g + N_c = 1`. Labor is mobile across sectors; a single wage `w`.

**Goods sector (tradable, numéraire).** Output `Y_g = A_g · N_g^α`, `0 < α < 1` (fixed factor, rents `Π` accrue to the household). World goods price = 1.

**Institutional coordination requirement (the θ object).** Producing one unit of goods output requires `θ` units of a composite coordination service `X` (compliance, documentation, legal, audit, certification, administrative interface). `θ = θ(IA)` with `θ' < 0`: AI automates institutionally required coordination. The *technical minimum* is `θ_min ≥ 0`; the excess `θ(IA) − θ_min` is institutionally sustained (reduced-form rent foundation: regulatory/compliance requirement as barrier; microfoundations discussed, not modeled — Garicano hierarchies, credence services, regulation as entry barrier).

Parametrization for the computational illustration:
- `θ(IA) = θ_min + (θ_0 − θ_min)·exp(−φ_θ·IA)`
- `τ(IA) = 1 + (τ_0 − 1)·exp(−φ_τ·IA)`

**Households** also consume coordination services (legal, financial, real-estate services): Cobb-Douglas expenditure shares — `η` on the composite `X`, `1−η` on goods. This household demand channel is what transmits external buffers to the size of the domestic coordination market (needed for P4).

**Coordination services (Armington).** Composite:
`X = [ω^{1/σ} X_d^{(σ−1)/σ} + (1−ω)^{1/σ} X_m^{(σ−1)/σ}]^{σ/(σ−1)}`, price index
`P_X = [ω p_d^{1−σ} + (1−ω) p_m^{1−σ}]^{1/(1−σ)}`.
Imported coordination at `p_m = τ(IA)·p*`, `τ' < 0`: AI raises the tradability of coordination (Baldwin's telemigration; Grossman–Rossi-Hansberg trade in tasks). Home spending share:
`s_d = ω p_d^{1−σ} / (ω p_d^{1−σ} + (1−ω) p_m^{1−σ})`.

**Domestic coordination production with cluster externality.** Firm-level technology is linear; sector productivity carries an agglomeration term external to the firm:
`X_d = a_c · N̄_c^γ · N_c`, so `p_d = w / (a_c · N̄_c^γ)`, `γ ≥ 0`.
`γ > 0` is the thick-market/cluster channel (business-services and financial clusters; Krugman 1991; Baldwin–Krugman 1989 hysteresis). `γ = 0` is the no-externality benchmark. **Both cases are carried through the whole paper** — the contrast is P3.

**External block.** Net foreign debt `d` with debt-elastic premium (Schmitt-Grohé–Uribe): `r(d) = r* + ψ(exp(χ(d − d̄)) − 1)`. In the static core, the steady-state interest burden enters as an income drain `b ≡ r(d_ss)·d_ss` (buffer-rich: `b < 0`; constrained: `b > 0`). The full schedule `(ψ, χ, d̄)` is used only in the transition-dynamics section.

## 2. Equilibrium (static core)

Given `IA` (hence `θ`, `τ`) and `b`:

1. Goods FOC: `w = (1 − θ·P_X) · α·A_g·N_g^{α−1}` (compliance is an intermediate cost per unit of output; require `θ·P_X < 1`).
2. Coordination pricing: `p_d = w / (a_c·N_c^γ)`; payments to coordination labor: `p_d·X_d = w·N_c`.
3. Income: `I = (1 − θ·P_X)·Y_g + w·N_c − b`; all spent (static): expenditure on composite `S_X = θ·P_X·Y_g + η·I`.
4. Domestic coordination market clearing: `s_d·S_X = w·N_c`.
5. Trade balance `= b` holds residually (accounting identity; verified analytically).

Equilibrium = `N_c ∈ [0,1)` such that excess demand `ED(N_c; IA, b) = s_d·S_X − w·N_c = 0`, with `w` solving (1) given `N_c` (inner fixed point; RHS decreasing in `w` ⇒ unique).
Corner `N_c = 0` is an equilibrium of the tipped regime when `γ(σ−1) > 1` (local demand vanishes faster than supply).

**Implicit redistribution (model object).** `R ≡ w·N_r`, where `N_r ≡ N_c(θ(IA), τ(IA)) − N_c(θ_min, τ(IA))`: coordination employment sustained by the institutional requirement in excess of the technical minimum, holding tradability fixed. `N_r` is defined by a counterfactual ⇒ constitutively unobservable in occupational data — this is the formal statement of the measurement-frontier argument (paper §6).

## 3. Target propositions

- **P1 (existence/benchmark uniqueness).** For `γ = 0`, an interior equilibrium exists. If additionally `η = 0` and `σ(1-s_d)>1` at every candidate equilibrium, it is unique. No analytical uniqueness claim is made for `η>0`.
- **P2 (erosion).** At any stable equilibrium, `dN_c/dIA < 0` for `η∈[0,η̄)`, with separate automation (`θ`) and tradability (`τ`) channels. The counterfactual wage bill `W` is a difference between branches and its monotonicity is not claimed.
- **P3a (local absorption and smooth benchmark).** `γ(σ−1)=1` exactly classifies local absorption of the corner. Below the boundary, global smoothness is not a theorem; the computed benchmark correspondence is single-valued and smooth, and the implicit function theorem gives continuity on regular connected branches.
- **P3b (genuine regime shift).** Above the local-absorption boundary, a fold and jump require an initially viable cluster, completed erosion, and that the maximal connected cluster branch exhaust stable interior equilibria along the AI path. At `IA*` the branch terminates generically in a saddle-node; the absorbing corner creates big-push hysteresis.
- **P4 (external constraint).** At a regular fold and for `η∈(0,η̄)`, `dIA*/db<0`: constrained economies tip earlier. Convex premium parameters matter through the mapping from external positions to `b`, not through the static sign itself.
- **P5 (buffers vs constrained, transition).** With SGU debt dynamics, a buffer-rich economy smooths the same `IA` path with a gradual `N_c` decline financed through temporary deficits; a constrained economy facing the convex premium compresses absorption and crosses the fold. Timing, not preferences, separates the two paths.

**Proof strategy.** P1 uses the IVT, with uniqueness only under the stated extra restrictions. P2 uses the implicit function theorem on `ED = 0`. P3a compares the corner exponents. P3b follows the maximal connected cluster branch to a tangency (`ED = 0`, `∂ED/∂N_c = 0`) under the branch-exhaustion condition; hysteresis follows from corner stability. P4 differentiates the fold system with respect to `b`. P5 is numerical; no structural dynamic theorem is claimed.

## 4. Computational illustration — discipline rules

- Two stylized economies only: buffer-rich (`b < 0`) vs externally constrained (`b > 0`). No country blocks.
- Mandatory sensitivity: `σ` (Armington), `γ`, functional forms of `θ(IA)`, `τ(IA)` (exponential vs logistic), `ω`, `η`.
- Fixed sentence in the paper: *"The quantitative exercise is designed to discipline the comparative statics, not to estimate the magnitude of hidden coordination rents."*

## 5. Prototype verification status

`scripts/prototype_regime.py` scans the equilibrium correspondence over `IA ∈ [0,1]` for `γ = 0` vs `γ > 0` and across `b`, to confirm numerically that P3a/P3b/P4 emerge before investing in proofs and prose.

**PROTOTYPE RESULTS (2026-07-21, baseline parametrization of §1):**
- **P3a confirmed.** `γ=0, σ=4`: unique stable equilibrium, smooth monotone erosion of `N_c` over the whole IA range. Same for `γ=0.5, σ=2` and `γ=0.3, σ=4`.
- **P3b confirmed.** `γ=0.5, σ=4`: classic saddle-node structure — interior stable cluster branch + unstable middle branch + stable tipped corner; fold (branch disappearance) at `IA* = 0.79`. Beyond `IA*`, `N_c` jumps from ≈0.10 to the corner regime.
- **Threshold conjecture (to prove as P3b's condition):** fold occurs iff `γ(σ−1) > 1`. Evidence: `γ(σ−1)` = 1.5 folds; 0.9 and 0.5 do not. Heuristic argument: near `N_c → 0`, domestic demand ∝ `N_c^{γ(σ−1)}` vs supply value ∝ `N_c`, so the corner is locally attracting iff `γ(σ−1) > 1` — the same exponent should govern the fold's existence. Prove via the sign structure of `∂ED/∂N_c` at interior roots.
- **P4 confirmed.** `IA*` strictly decreasing in the external burden `b`: 0.810 at `b=−0.04` → 0.790 at `b=0` → 0.745 at `b=+0.10`. Monotone across all 15 grid points (`results/prototype_fold_by_b.csv`).
- Multiplicity region under the fold configuration is wide (unstable branch appears at `IA ≈ 0.08`): hysteresis band is large — recovery of a tipped cluster requires retracing `IA`/`τ` almost to initial conditions. Strong statement for the paper if it survives sensitivity.
- Caveats: single parametrization so far; sensitivity sweep (ω, η, θ_0, τ_0, φ's, functional forms) pending; corner equilibrium not plotted (grid starts at 1e-4) — handle explicitly in the final pipeline.

**PHASE 2 RESULTS (2026-07-21):**
- **Threshold sweep done** (`scripts/sensitivity_sweep.py`, `results/threshold_sweep.csv`): 280 (γ,σ) cells across 7 variants (baseline, logistic θ/τ paths, ω∈{0.6,0.8}, η=0.25, τ₀=1.6, θ₀=0.18). Rule `γ(σ−1)>1` classifies fold existence at 94.3% raw accuracy; **every** discrepant cell is explained by (i) unstable root below the 1e-4 grid floor near the knife-edge (bistability confirmed at 1e-6 resolution), (ii) bistability persisting beyond IA=1 (condition (b), erosion not completing in range), or (iii) no cluster equilibrium even at IA=0 (condition (a); τ₀=1.6, γ=0.9, σ=6 starts already tipped). **No cell contradicts the threshold.** Figure: `results/figures/threshold_heatmap.png`.
- **Formal core proved and written into `paper/main.tex`** (Sections 3–4 + Appendix A, compiles clean):
  - Lemma 1 (wage): existence/uniqueness of w(N_c) via monotone fixed point; comparative statics ∂w/∂θ<0, ∂w/∂p_m<0, w′(N_c)>0.
  - Lemma 2 (corner asymptotics): ED ≈ κS̄·N_c^{γ(σ−1)} − w₀N_c near the corner.
  - Prop 1 (corner classification): tipped regime absorbing ⇔ γ(σ−1)>1. **Proved, not just conjectured.**
  - Prop 2 (existence γ=0; uniqueness for η=0 under σ(1−s_d)>1).
  - Prop 3 (erosion): dN_c/dIA<0 on stable branches for η∈[0,η̄); both ED_θ>0 and ED_{p_m}>0 signed unconditionally at η=0 (the x/(1+x)<1 bound kills the ambiguous indirect terms).
  - Speed remark (γ=0): the partial CES response is proportional to (σ−1)s_d(1−s_d), but this does not sign the full equilibrium response to σ; continuity is local to regular branches and global smoothness is numerical.
  - Prop 5 (fold + big-push hysteresis): IA* ∈ (0,1) under (a) a cluster at IA=0, (b) completed erosion, and (c) exhaustion of stable interior equilibria by the connected cluster branch; corner absorption at every IA implies recovery requires coordinated displacement above N^U.
  - Prop 6 (external constraint): dIA*/db = −ED_b/ED_IA < 0 with ED_b = −s_d·η; requires η ∈ (0, η̄).
- ~~Pending for Phase 3~~ **PHASE 3 DONE (2026-07-21; superseded by Phases 6–9):** the first full prose and transition module were drafted. The final transition specification uses a common premium schedule (`d̄=0.4`), starts each economy at its own equilibrium, and describes the realized adjustment as a sustained slide rather than assigning a discrete observed tipping date.

**PHASE 5 — REVISION AFTER SELF-ASSESSMENT (2026-07-21):** three vulnerabilities addressed before SSRN:

1. **NEG kinship acknowledged** (lit §2, block 4 + Fujita-Krugman-Venables cite): the bifurcation math is core-periphery; contribution framed as the transplant (object, dual shock, closed-form boundary + µ-qualification, external-finance timing).
2. **Essential local coordination µ** (new Prop. `prop:mu`, proof in appendix, `scripts/hysteresis_mu.py`, `fig_hysteresis`): for µ>0 the corner is not absorbing (as N_c→0, p_d→p_d⁰ solving θ[µp_d+(1−µ)P_X]=1 and demand value stays bounded away from 0) — the collapsed regime is a low interior equilibrium; hysteresis becomes a **finite band [IA**, IA*]** that shrinks with µ and vanishes at finite µ̄(γ,σ). Across the sweep, µ̄ is strongly positively rank-associated with γ(σ−1), but is not determined by it. Numbers (γ=0.6, σ=5): band [0.18,0.39] at µ=0.01 → [0.36,0.40] at µ=0.05; baseline gs=1.5 survives only µ≲0.02.
3. **Reallocation costs** (new Prop. `prop:incidence`, Jensen, + displacement stats in `transition_dynamics.py`): with convex adjustment costs, equal-total displacement costs strictly more when concentrated. The wage bill w·N_c drops discontinuously at the static fold; the representative-household model does not identify the incidence of counterpart gains.

Manuscript now 18 pp., compiles clean. Propositions: 8 total.

**PHASE 6 — P0 RESPONSE TO EXTERNAL AUDIT (2026-07-21):** the two most damaging audit claims were verified against our own code and CONFIRMED before acting: (a) the "steep but continuous / unbounded in σ" proposition is false in equilibrium (max tradability response falls 0.053→0.0006 as σ: 2→16 while s_d→1; now `scripts/sigma_response.py` + `results/sigma_response.csv`); (b) the 5.4× displacement figure was an initial-transient artifact of `.diff().abs()`. Changes implemented:

- Headline rewritten everywhere (abstract/intro/§4/§5 caption/conclusion): γ(σ−1)=1 is the **local-absorption boundary of the corner**; folds additionally require conditions (a)+(b) of the fold proposition. "Theoretical boundary" label dropped.
- Prop "steep but continuous" RETIRED → Remark (semi-elasticity is a partial response; equilibrium response declines with σ), with the σ-table cited in §5.
- Definition 1 renamed **institutionally sustained coordination wage bill** W: factual wage, connected-branch selection specified; new Remark distinguishing W from Acemoglu–Restrepo (2026) wage-premium rents; erosion prop no longer claims dW<0 (new Remark: monotonicity of W not claimed; both branches signed instead).
- Prop µ trimmed to what is proved (corner destroyed + local persistence); finite band, µ̄ finite, µ̄ increasing in gs moved to numerical findings; baseline µ-scan now in repo (`mu_scan_baseline.csv`: bistability dies between µ=0.02 and 0.025).
- Prop external: follow-up paragraph isolating the burden channel (only b and η; η=0 closes it; convexity matters only via b=r(d)d mapping and dynamics). "Sustainable rent" → sustainable cluster-branch employment (proof fixed accordingly).
- Transition module: common premium schedule (d̄=0.4 both), paths start at own static equilibria (constrained starts lower: N_c(0)=0.329 vs 0.336 — static channel visible pre-dynamics), displacement = declines only; comparable concentration object Σf²/Σf: 2.4× fold vs smooth (0.011 vs 0.0046), peak decline 2.2× (0.023 vs 0.011); totals stated as different (0.34 vs 0.07). "Tipping date" language removed — realized path is a sustained slide; discontinuity is in the equilibrium set.
- Section renamed "Reallocation costs" (was "Distributional incidence").
- Measurement section: no more bounding claims via wage premia/markups (absent from model); implication (i) recast as composition (import share separates margins), (iii) as earlier fold only.
- "Excel at" → "highest measured exposure (potential, not realized)".
- Lit/bib: Acemoglu–Restrepo 2026 (rent dissipation), Ide–Talamàs 2026 (both flagged "verify final metadata"), Kleiner–Krueger 2013, Stigler 1971, Armington now cited; companion SSRN 6552038.
- θ vs a_c: defense paragraph in model (θ = purchased human coordination services; regtech lowers effective θ under constant mandate) + extension paragraph in conclusion (a_c shock strengthens home variety — different trade implications; µ(IA) endogenous).
- Repro: requirements.txt added; ZIP rebuilt preserving paper/ structure, no __pycache__; README layout note, page count removed.
- Manuscript: 20 pp., compiles clean, 0 undefined refs.

**P1 pending (numerical discipline):** fold via tangency system ED=ED_N=0 with continuation; automate + save the 16-cell discrepancy audit; µ̄(γ,σ) sweep; sensitivities α, a_c, θ_min, ψ, χ, d̄, λ, ξ; equal-total-displacement comparison with explicit convex costs. **P2 pending (substantive):** a_c-shock appendix; verify AR2026/Ide–Talamàs metadata; overfull box in Definition 1.

**PHASE 7 — P1 NUMERICAL DISCIPLINE (2026-07-21):**

- **Tangency continuation** (`fold_continuation.py` → `fold_tangency_by_b.csv`): IA*(b) solved exactly from ED=ED_N=0 with continuation + multi-seed retry; strictly monotone 0.8145 (b=−0.04) → 0.7477 (b=0.10); reproduces the auditor's refined values to 6 decimals; plateau gone; `fig_fold_by_b` now plots tangency points.
- **Static sensitivity** (`fold_static_sensitivity.csv`): fold exists under all 7 perturbations of α, a_c, θ_min; location highly sensitive (IA* 0.52 at a_c=0.8; beyond [0,1] at α=0.6 and a_c=1.2 → condition (b) in action). Framed in §5 as "the absorption boundary is analytic; where the fold lands is not."
- **Discrepancy audit automated** (`discrepancy_audit.py` → `discrepancy_audit.csv`): **0 unexplained of 16** — 11 knife-edge cells classified with the leading-order Lemma-2 asymptotic estimate N^U=(w0/κS̄)^{1/(gs−1)} ∈ [1e-66, 1e-29] (representable in double precision but below the practical equilibrium-grid resolution); 4 condition-(b); 1 condition-(a).
- **BUG FOUND AND FIXED**: `sensitivity_sweep.excess_demand_at` had not been updated for µ (µ-aware wage + µ-less demand → spurious roots). Only mu_bar results were affected (all µ=0 outputs identical by construction); fixed to mirror `prototype_regime.excess_demand`, sync comment added.
- **µ̄(γ,σ) sweep** (`mu_bar_sweep.csv`, post-fix): strong positive rank association, not monotonicity or sufficiency of the product — µ̄ ranges from <0.01 near the knife-edge to 0.157 at gs=4.0; **Spearman 0.937**. Caveat: the bistable IA-window shrinks to a point at µ̄, so vanishing points carry ±0.005 grid-resolution uncertainty (baseline: bisection 0.016 vs fine scan 0.02–0.025).
- **Equal-total convex costs**: per-unit pace Σf²/D = exact quadratic cost per displaced unit: fold 2.4× smooth. Honest surprise: relative to its OWN constant-path benchmark the smooth path is MORE front-loaded (excess factor 2.6 vs 1.3) — with sluggish ξ the fold is a faster sustained slide, not a spike; spike re-emerges at high ξ (peak share 7%→22% at ξ×2). Both facts in `displacement_stats.csv`/`dynamics_sensitivity.csv`; paper states the per-unit result + ξ-dependence.
- **Dynamics sensitivity** (`dynamics_sensitivity.csv`): all 11 variants of ψ, χ, d̄, λ, ξ preserve both qualitative conclusions (constrained starts lower; deeper absorption trough).
- Manuscript 20 pp., compiles clean; Appendix B rewritten around the automated audit; zip rebuilt (43 entries).

**PHASE 8 — P2 COMPLETE (2026-07-21):**

- **Appendix C: automation as supplier productivity** (`scripts/ac_shock.py`, `ac_shock_paths.csv`). Doubling a_c with θ,τ fixed: (i) absorption boundary unchanged (a_c not in the exponent) but κ↑ ⇒ asymptotic N^U collapses 2e-5→0: a_c growth SHRINKS the corner basin — stabilizing; (ii) wage bill still erodes, gently (9–12% per doubling); (iii) home share RISES 0.92→0.99 — trade implication opposite to the τ margin. Punchline in paper: the destabilizing content of AI runs through the requirement θ and foreign adoption (≅ τ margin); domestic supplier productivity alone erodes slowly and stabilizes. Model-section and conclusion pointers updated.
- **Bibliography verified via web**: Acemoglu–Restrepo 2026 = QJE 141(2), 1521–1579, doi 10.1093/qje/qjag006 (confirmed). Ide–Talamàs 2026 = JME vol. 157 (confirmed via RePEc). "To be verified" notes removed.
- **Overfull boxes fixed** (0 remaining): inline file references shortened (dropped `results/` prefix; README maps outputs).
- Manuscript: **21 pp., 0 errors, 0 overfull**; zip rebuilt (45 entries). All items of the auditor's minimum-revision list are now addressed except those explicitly deferred as future work in the paper (µ(IA) endogenous).

**PHASE 9 — SSRN FORMAL AUDIT (2026-07-21):** the local-absorption boundary is no longer used to claim global smoothness; smooth erosion is explicitly a result of the numerical benchmark or of a regular connected branch. The fold proposition now defines IA* on the maximal connected stable cluster branch and adds a branch-exhaustion condition before concluding that no disconnected interior attractor remains. Numerical-resolution language, the µ̄ association claim, dynamic parameters, bibliography metadata, README, and script documentation were synchronized before rebuilding the public package.

## 6. Terminology guard (anti-cannibalization)

This paper says **hidden coordination rents**, never "social balance sheet", "institutional lag", "employment-mediated inclusion". Delimitation note in the introduction: *"This paper studies one specific form of implicit redistribution: institutionally sustained coordination rents. It does not attempt to cover all forms of employment-mediated redistribution or fiscal-social subsidization of low-productivity sectors, which are treated in companion work."* Social inclusion appears only in the last paragraph of the conclusion, as a pointer to the companion paper.
