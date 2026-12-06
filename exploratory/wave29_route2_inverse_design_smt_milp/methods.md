# Methods and exact local reproduction for Wave 29 Route II (W29-R2)

## 1. Provenance-enforced constraint extraction

`build_constraint_bank.py` assembles `40` constraints spanning four blocks (`12` in `B1_lattice_tadpole`, `8` in `B2_moduli_axion`, `12` in `B3_uplift_vs_nonmetastable`, and `8` in `B4_sm_cosmo_link1`) over `23` typed model variables. Before writing `constraint_bank.json`, it runs:

1. `verdict.validate_constraint_bank_structure(bank)` enforcing the frozen Task-0 schema (`constraint_bank_schema.json`) and rejecting any reference to refuted `W26-1` (`ab0ae252` or `wave26_1_coupled_multichannel_eft_sdp`).
2. `build_constraint_bank.verify_git_provenance(bank)` executing `git show <commit_sha>:<repo_path>` for every constraint and asserting that its literal `source_verification_anchor` appears verbatim in the pinned git blob (`40 / 40`).

## 2. Exact MARCO all-MUS / all-MCS enumeration and MILP cross-solving

For each of the `16` paradigm cells (`A1`-`A9` audited Mode A; `N1`-`N3` novel Mode A; `N4`, `N5a`, `N5b`, `N6` novel Mode B), `solver_engine.py` constructs exact Z3 rational, integer, and Boolean constraints with no duplicate assertions across named clauses.

- **Complete MUS and MCS Enumeration:** On every UNSAT cell, `enumerate_all_muses_and_mcses_marco` runs the exact MARCO seed-maximize / shrink-block loop over a Z3 Boolean map solver until the map solver becomes UNSAT, proving completeness. Every emitted MUS `U` is verified UNSAT with `U \ {c}` SAT for all `c in U`. Every emitted MCS `K` is verified via Reiter hitting-set duality (`All \ K` SAT, `(All \ K) U {c}` UNSAT for all `c in K`, and `K` intersects every MUS).
- **1-Axiom Relaxation Ablation:** For every active clause `c` in every UNSAT cell, Z3 checks `All \ {c}`, recording whether any single non-scope physics constraint relaxation yields SAT.
- **Independent MILP Cross-Solver:** `milp_crosscheck_cell` formulates each cell independently as a Mixed-Integer Linear Program solved by `scipy.optimize.milp` (HiGHS), verifying `16 / 16` status agreement with Z3.
- **120-Digit Interval Arithmetic & Frozen `E-BAO` Mapping:** Each novel SAT witness is checked by both direct Z3 substitution and 120-digit `mpmath.iv` outward-rounded interval enclosures. Mode B thawing quintessence slopes `lambda_DE` are integrated via the Copeland-Liddle-Wands FRW autonomous ODE (`scipy.integrate.solve_ivp`), projected onto CPL `(w_0, w_a)` over `a in [0.30, 1.00]`, and queried directly against the frozen Wave 25 `E-BAO` grid `exploratory/wave25_E_bao_cpl/region_grid_map.csv` (`factor = 1.00`, `Delta chi^2 <= 5.991`).

## 3. Pure-`Init` Lean 4.36.0 formalization and mutation battery

`lean/Wave29Route2InverseDesign.lean` imports nothing outside core `Init` and proves `22` cross-class UNSAT core and Mode-B/low-`b_3` boundary theorems (`thm01`-`thm22`). `lean_verify.py` verifies `lean -j1` exit code `0`, `0` warnings, `0` placeholders, `0` `Classical.choice`, `0` `native_decide`, exact `#print axioms` output on all `22` theorems, and rejection of `12 / 12` live kernel mutations (`M01`-`M12`) weakening key thresholds past their true mathematical boundaries.

## 4. Independent zero-import cross-check and figure pipeline

- `crosscheck_independent.py` uses Python AST inspection to confirm zero imports from local track modules, independently re-derives all rational obstruction identities and Reiter hitting-set invariants, and recomputes every 120-digit nonlinear witness enclosure (`14 / 14` checks, `max_rel_err = 7.284e-17 <= 1e-9`).
- `make_figures.py` renders `figures/fig1_unsat_core_graph_and_mcs_rank.{pdf,png}` and `figures/fig2_modeA_modeB_parameter_landscape.{pdf,png}` directly from `results/*.json` and `region_grid_map.csv` at `300 dpi` using Arial TrueType fonts only (`pdffonts` verified).

## 5. Single-threaded local reproduction commands

Run from the repository root (`$0` remote cloud spend, `0` tracked cloud runs):

```bash
export PATH="$HOME/.elan/bin:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1

nice -n 19 python3 -B exploratory/wave29_route2_inverse_design_smt_milp/reproduce.py --check
nice -n 19 python3 -B -m pytest -p no:cacheprovider -W error -v exploratory/wave29_route2_inverse_design_smt_milp/
pdffonts exploratory/wave29_route2_inverse_design_smt_milp/figures/fig1_unsat_core_graph_and_mcs_rank.pdf
pdffonts exploratory/wave29_route2_inverse_design_smt_milp/figures/fig2_modeA_modeB_parameter_landscape.pdf
diff -r exploratory/wave29_route2_inverse_design_smt_milp artifacts/wave29-route2-inverse-design-smt-milp-2026-12-06
```
