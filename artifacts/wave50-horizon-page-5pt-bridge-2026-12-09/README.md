# Wave 50 Track 3A (`W50-HORIZON-PAGE-5PT`)

Finish-Line-A gravitational horizon Page-curve bridge (`Principal3D` + Type `II_1` Gamma-clock) and 5-point `C^infty` spinor-helicity factorization bridge (`Gate E`), with unified cross-pillar scale ledger.

- **Frozen verdict:** `HORIZON_PAGE_5PT_BRIDGE_VERIFIED` (`results/verdict.json`)
- **Full report:** [report.md](report.md)
- **Byte-identical mirror:** `artifacts/wave50-horizon-page-5pt-bridge-2026-12-09/`

## Key Files

- `design_gate.json`, `verdict.py`, `tests/test_gate.py`: Task-0 frozen gate, 4-way reducer, and tests (commit `57e4a6669d2df2b1ef025c0172f210ad09999857`).
- `h1_horizon_page.py`: Pillar H1 (`Principal3D` high-area convergence, species cell-area headroom for `W=292` & `W=411`, `c_log = -3/2`, unitary Type `II_1` Page curve, continuous `II_1` GSL, tripartite SSA, Theorem A boundary, negative controls).
- `h2_5pt_cinf.py`: Pillar H2 (68-digit pure-stdlib `Decimal` 5-point `C^infty` spinor-helicity KLT across `hhhhh`, `hhh_gg`, `hhh_psipsi`, `hh_g_psipsi` in MHV & split-helicity, Weinberg $S^{(0)}$, Cachazo-Strominger $S^{(1)}$, Low soft-photon $S_\gamma^{(0)}$, BMS double-soft commutators, collinear & massive Regge factorization, multi-Regge `< 2`, negative controls).
- `h3_scale_ledger.py`: Pillar H3 unified physical scale ledger.
- `spark_runner.py`, `spark_run.sh`, `harvest.py`: Authorized DGX Spark (`spark-0808`) runner and SHA-256 log harvester.
- `lean/Wave50Track3A.lean`, `lean_check.py`: Pure-`Init` Lean `4.36.0` certificate (15 theorems, `0` warnings, `0` sorry, `100%` mutations killed).
- `make_figures.py`, `figure_checks.py`, `figures/`: Arial-only vector PDFs and 300-dpi PNGs.
- `reproduce.py`, `integrity.json`, `hygiene.py`: End-to-end audit and replay verifier.

## Verification Commands

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider exploratory/wave50_horizon_page_5pt_bridge/tests/
PYTHONDONTWRITEBYTECODE=1 python3 -B -W error exploratory/wave50_horizon_page_5pt_bridge/reproduce.py --check
```
