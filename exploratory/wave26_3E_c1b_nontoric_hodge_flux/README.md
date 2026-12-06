# Wave 26 Track W26-3E — Explicit Geometric $(2,2)$ Hodge Class Realization for Smooth Non-Toric $\mathbb{Z}_2$ F-Theory Fourfolds

- **Verdict**: `SCOPED_OBSTRUCTION` (0 hypercharge-broken SM survivors across `B0, B5, B6, B7`; explicit unbroken-$SU(5)$ $k = 0$ 3-generation realization on `B7` with $G_4^2 = 148, N_{D3} = 17$)
- **Task 0 Immutable Gate Seal Commit**: `145dc37801f46a2e22539881286e55a52f8269b2`
- **Upstream Read-Only Pin**: Wave 25 `C1b` commit `4c4cf0f32ce33651155a0585ecb9c1aa395eab90`
- **Link 4 Status**: `OPEN` (hard-frozen)

## Contents

| File | Role |
|---|---|
| `design_gate.json` | Immutable pre-registered falsification gate (Task 0 sealed) |
| `verdict.py` | Immutable deterministic gate reducer (`GEOMETRIC_FLUX_REALIZED_PASS` / `SCOPED_OBSTRUCTION` / `GATE_ERROR`) |
| `test_gate.py` | Immutable 14-test gate & adversarial mutation suite (Task 0 sealed) |
| `hodge_cycle_engine.py` | Clean-room exact-`Fraction` Atiyah-Bott localization, SNF, and BCV complete-intersection surface engine |
| `audit_hodge_flux.py` | Full deterministic solver: $\Lambda_{\text{vert}}^{\text{ext}}$, universal $\Theta$ mod-5 verification, mod-`1000003` irreducibility audit, Hodge-Riemann PD check, LLL + Fincke-Pohst CVP |
| `lean/Wave26W3ECert.lean` | Pure-`Init` Lean `4.36.0` certificate (`20` theorems, `0` imports, `0` `sorry`, axioms $\subseteq \{\text{propext}, \text{Quot.sound}\}$) |
| `lean_verify.py` | Live Lean `4.36.0` verifier + `12` live kernel mutation kills |
| `make_figures.py` | Arial-only 300-dpi PDF/PNG figure generator + `pdffonts` verifier |
| `figures/w26_3E_hodge_flux_summary.{pdf,png}` | Publication summary figure (Arial TrueType only, 300 dpi) |
| `results.json` | Strict RFC-8259 exact-rational audit output verified by `verdict.py` |
| `reproduce.py` | Deterministic `--full` regeneration and zero-write `--check` verification |
| `test_audit.py` | End-to-end verification test suite (`9` tests) |
| `report.md` | Full technical report |

## Reproducible Commands

```bash
# Zero-write full deterministic verification (Task 0 custody, live audit replay, Lean 4.36.0 + 12 mutations, pdffonts)
nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -I -B exploratory/wave26_3E_c1b_nontoric_hodge_flux/reproduce.py --check

# Full pytest verification (23 tests: 14 immutable gate tests + 9 audit/Lean/figure tests)
nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -I -B -m pytest -p no:cacheprovider -W error \
  exploratory/wave26_3E_c1b_nontoric_hodge_flux/
```
