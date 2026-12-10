# Wave 55 Track 1A — Cross-Family Adversarial Audit of PR #112 (`W55-XB2-SL2CQ-DECOUPLING`)

Independent adversarial audit (`gemini-4-neon-xhigh`) of PR #112 (`exploratory/wave54_b2_sl2cq_decoupling_dynamical/`, `1332281186733613d9d852473f21dc4da3b4ca6f`).

- **Verdict:** `AMENDED` (classified by frozen Task-0 `verdict.py` on `results/evidence.json`).
- **Base anchor:** `f14e01ee8650f42d2f0251fecfeee6c11cba86bc` (PR #114).
- **Task-0 freeze:** `d5021bf38479b618fe52c53e959b66edff81fc4d` (`design_gate.json`, `verdict.py`, `tests/test_gate.py`).
- **Mirror:** `artifacts/wave55-audit-x-b2-sl2cq-decoupling-2026-12-10/` (byte-identical).

## Verification Commands

Run from either `exploratory/wave55_audit_x_b2_sl2cq_decoupling/` or `artifacts/wave55-audit-x-b2-sl2cq-decoupling-2026-12-10/`:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider tests
PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check
```

Add `--full-tampers` to `reproduce.py --check` to also re-run all 20 isolated PR #112 tamper fixtures live. See `report.md` for full findings across Probes 1–5.
