# Wave 25 Lane `C1b-NonToric-Z2-Escape`

Exact-arithmetic, Lean 4.36.0-certified, and zero-import-reproducible F-theory $SU(5)\times\mathbb{Z}_2$ ($\tau_{4,1}$ bisection) non-toric base-escape and $G_4$-quantization audit (`exploratory/wave25_C1b_nontoric_z2_escape/`).

- **Overall Verdict (Amendment-03 Bound Reducer):** `C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK`
- **Frozen Custody:** All `9` frozen gate/reducer/test files across `D00` (`10ed1cae`), `D01` (`a1ddb135`), and `D04` (`55d77bbd`) are `0`-byte unchanged and SHA-256 pinned in `design_gate_amendment_03.json`.
- **Full Technical Report:** `report.md`

## Dependencies

- Python `>= 3.11` with `pytest`, `matplotlib`, and `numpy` (required by `make_figures.py` and `test_c1b_full.py`).
- `reproduce.py --check` verifies the committed PNG/PDF SHA-256 bytes (`PNG` `118b0400…`, `PDF` `98db2a8c…`) directly without regenerating them, and `pytest` checks two-run self-determinism (`run1 == run2`) plus live Arial-only `pdffonts` on any rendering stack.
- Exact reference stack for bit-identical figure regeneration (`cipher #10213`, `helix #10240`): Python `3.13.7`, `matplotlib==3.10.6`, `numpy==2.3.3`, `pillow==11.3.0`, `pyparsing==3.2.5`, `kiwisolver==1.4.9`, `contourpy==1.3.3`, `fonttools==4.60.1`, FreeType `2.6.1`. Note: under `matplotlib==3.10.6` with `-W error`, pin `pyparsing==3.2.5` to avoid `pyparsing 3.3.x` deprecation warnings.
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

# 2b. Complete verification suite in an isolated uv environment (full reference stack, zero pyparsing warnings under -W error)
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 uv run --with pytest --with matplotlib==3.10.6 --with numpy==2.3.3 \
  --with pillow==11.3.0 --with pyparsing==3.2.5 --with kiwisolver==1.4.9 --with contourpy==1.3.3 --with fonttools==4.60.1 \
  python -I -B -m pytest -p no:cacheprovider -W error -q

# 3. Standalone zero-import crosscheck (stdlib only, zero third-party packages)
python3 -I -B crosscheck_zero_import.py

# 4. Full deterministic regeneration of G1-G6, Lean 4.36.0, figures, and wave25_handoff.json
python3 -I -B reproduce.py --full
```
