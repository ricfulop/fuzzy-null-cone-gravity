# Wave 24 Track 24L: the CFI §6.2 metric-flux AdS pilot (C1 route c)

This folder tests whether the Cámara–Font–Ibáñez (hep-th/0506066) §6.2 chiral metric-flux supersymmetric AdS minimum is a C1 witness. The test asks two things: are all moduli fixed and stable at leading order, and is the minimum in control?

**Verdict.** The verdict is AXION-UNLIFTED; CONTROL-FAIL and CONSISTENCY-FAIL are also triggered, and chirality is FAIL (scoped). The recommendation is RECOMMEND-NOT-PRIMARY, a scoped KILL of route c at leading order. The user decides under Gate ii. See `report.md`.

## Files

**Frozen inputs and records**
- `design_gate.json`: the Task 0 design gate. It was frozen at commit `32fd56f` before any minimum was solved, and its thresholds drive `verdict.py`.
- `decisions.tsv`: methodological decisions, gate rows D01–D15 and post-gate rows D16–D24.
- `sources.tsv`: verified references, each checked through alphaXiv or by arXiv e-print download with sha256.

**Code**
- `cfi_model.py`: exact flux algebra.
  - Structure constants, Jacobi, forms and d.
  - Tadpoles, closure and the off-shell Freed–Witten condition.
- `sugra.py`: the N=1 engine. It computes the direct Hessian of V and the fermion (Takagi) mass route.
- `vacuum.py`: the exact F-term certificate (symbolic h), the zero-mode shift symmetry and the spectrum at 130 digits.
- `geometry.py`: geometry of the S³×S³ cover.
  - The so(4) basis, Milnor curvature and Peter–Weyl Laplacian blocks.
  - The curvature calibration, H = dB and the field redefinition.
- `chirality.py`: the toroidal intersection table and the scan of closed-cycle classes on the cover.
- `controls.py`: controls P1 (DGKT T⁶/Z3²), P2 (FHI Example 2) and N3 (DGKT with h21 = 3).
- `checks.py`: builds the measured record G01–G21 and the N1 and N2 records.
- `verdict.py`: frozen grading, verdict and recommendation.

**Outputs**
- `reproduce.py`: runs every job and writes `minimum.json`, `spectrum.json`, `control.json`, `results.json`, `wave24_handoff.json` and `compute.tsv`.
- `figures.py`: writes `fig_spectrum.{png,pdf}` and `fig_control.{png,pdf}` (Arial only).
- `Track24L.lean` and `lean_check.py`: the Lean 4.36 file (pure Init) and its mutation harness. The harness writes `lean_status.json`.
- `test_track24l.py`: the tests.

## Reproduce

Run these from this folder:

```
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 reproduce.py
python3 figures.py
python3 lean_check.py
python3 -m pytest -p no:cacheprovider -W error -v
```
