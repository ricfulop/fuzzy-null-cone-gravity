# W47-XEIKONAL: cross-family audit of W46-EIKONAL-BRIDGE

This lane is an independent adversarial audit of W46-EIKONAL-BRIDGE.
- **Audited lane:** `exploratory/wave46_eikonal_transplanckian_horizon_bridge/` at final commit `f84ba1e7`, merged into main at `56500fcf`.
- **Frozen verdict:** `AMENDED`. No refute trigger fires and six amend triggers do. See `report.md` for the findings and `results/verdict.json` for the reducer output.
- **Branch:** `research/wave47-audit-x-eikonal-horizon-bridge-2026-12-08`.
- **Task-0 freeze:** commit `c3ed0380` holds `design_gate.json`, `verdict.py` and `tests/test_gate.py`; they never change.
- **Mirror:** `artifacts/wave47-audit-x-eikonal-horizon-bridge-2026-12-08/` is a byte-identical copy of this lane.

## Run

Use the environment from the compute policy of `design_gate.json`:

```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 ELAN_OFFLINE=1
PY="uv run --offline --isolated --no-project --python 3.12 --with python-flint==0.9.0 --with sympy==1.14.0 \
    --with mpmath --with numpy --with scipy --with cvxpy --with matplotlib --with pillow --with pytest python -B"
$PY reproduce.py --check                                   # deterministic check, a few minutes
$PY -m pytest -W error -p no:cacheprovider -q tests        # gate and audit tests
$PY reproduce.py                                           # full pipeline, about 2.5 h on one core
```

The Lean certificate needs Lean 4.36.0 with pure `Init`, run as `lean -j1 lean/W47XEikonalAudit.lean`. `l_lean.py` compiles it, lists its axioms and runs the 32 mutations.

## Layout

| Stage | Script | Result |
|---|---|---|
| custody, clone replays, W46 Lean | `c_custody_replay.py` | `results/c_custody.json`, `c_replay.json`, `c_lean.json` |
| independent rebuild, F1 | `e_model.py`, `e1_rebuild.py`, `e2_rebuild.py`, `e3_rebuild.py` | `results/e1_rebuild.json`, `e2_rebuild.json`, `e3_rebuild.json` |
| Probe 1: inherited W45 defects, F3 | `p1_inherited.py` | `results/p1_inherited.json` |
| Probe 2: dense grid and splices, F2 | `p2_dense.py` | `results/p2_dense.json` |
| Probe 3: tightened ceiling, F4 | `p3_ceiling.py` | `results/p3_ceiling.json` |
| static scan | `s_static.py` | `results/s_static.json` |
| report audit | `r_report.py` | `results/r_report.json` |
| audit Lean certificate | `l_lean.py`, `lean/W47XEikonalAudit.lean` | `results/l_lean.json` |
| verdict assembly and frozen reducer | `a_assemble_verdict.py`, `verdict.py` | `results/verdict_inputs.json`, `audit_summary.json`, `verdict.json` |
| figures | `make_figures.py` | `figures/*.pdf`, `figures/*.png` |
| hygiene and mirror | `hygiene.py`, `reproduce.py` | none; these are checks |

## Independence

No audit script imports a W46 or W45 module. An AST scan in `a_assemble_verdict.py` checks this, and a test checks it again.

W46 code runs only inside `w46_child_replay.py`. That harness is launched as `python -I -B` in its own process and returns JSON. It imports W46 modules only inside functions. Under the frozen repair rule, it may apply the repairs in memory; it never writes to the W46 lane.

## Scope

The audit concerns the exterior eikonal model of W46, for b ≥ R_s. It makes no claim about black-hole interior microstates or full gravitational consistency. It does not equate the Paper I and Paper II regulators, and it identifies neither with the level k.
