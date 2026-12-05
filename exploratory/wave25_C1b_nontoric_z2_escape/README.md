# Wave 25 Lane `C1b-NonToric-Z2-Escape`

Exact-arithmetic, Lean 4.36.0-certified, and zero-import-reproducible F-theory $SU(5)\times\mathbb{Z}_2$ ($\tau_{4,1}$ bisection) non-toric base-escape and $G_4$-quantization audit (`exploratory/wave25_C1b_nontoric_z2_escape/`).

- **Overall Verdict (Amendment-03 Bound Reducer):** `C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK`
- **Frozen Custody:** All `9` frozen gate/reducer/test files across `D00` (`10ed1cae`), `D01` (`a1ddb135`), and `D04` (`55d77bbd`) are `0`-byte unchanged and SHA-256 pinned in `design_gate_amendment_03.json`.
- **Full Technical Report:** `report.md`

## Dependencies

- Python `>= 3.11` with `pytest`, `matplotlib`, and `numpy` (required by `make_figures.py` and `test_c1b_full.py`).
- Bit-exact committed figure bytes (`PNG` `118b0400…`, `PDF` `98db2a8c…`) were generated with `matplotlib==3.10.6` and `numpy==2.3.3`. Other `matplotlib` versions still pass `reproduce.py --check` (which checks the committed files directly) and the full `pytest` suite (which verifies two-run self-determinism and Arial-only fonts on any version, plus byte-equality to committed figures when `matplotlib==3.10.6`).
- `pdffonts` (Poppler) for Arial-only PDF font verification in `reproduce.py --check`.
- Lean `4.36.0` (only required for `--full` regeneration of `lean/Wave25C1bCert.lean`; `--check` and `pytest` run offline without invoking Lean).

## Deterministic Verification Commands

Works identically in this git worktree and in any `.git`-less copy/mirror:

```bash
cd exploratory/wave25_C1b_nontoric_z2_escape

# 1. Fast (~2s) zero-write custody, 14,698-system zero-import crosscheck, pdffonts, and every-leaf handoff check
python3 -I -B reproduce.py --check

# 2. Complete verification & forgery-rejection suite (using system Python with pytest, matplotlib, numpy)
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -I -B -m pytest -p no:cacheprovider -W error -q

# 2b. Complete verification suite in an isolated uv environment (pinned to reference matplotlib/numpy for bit-exact figure check)
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 uv run --with pytest --with matplotlib==3.10.6 --with numpy==2.3.3 \
  python -I -B -m pytest -p no:cacheprovider -W error -q

# 3. Standalone zero-import crosscheck (stdlib only, zero third-party packages)
python3 -I -B crosscheck_zero_import.py

# 4. Full deterministic regeneration of G1-G6, Lean 4.36.0, figures, and wave25_handoff.json
python3 -I -B reproduce.py --full
```
