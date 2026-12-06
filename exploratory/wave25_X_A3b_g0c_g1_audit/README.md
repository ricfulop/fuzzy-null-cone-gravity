# Wave 25 Cross-Family Audit: `X-A3b-G0cG1` (`@photon` `c7a81a8a`)

Independent zero-import cross-family (`gemini-4-neon-xhigh` auditing `opus`) symbolic, exact-rational, and pure-`Init` Lean 4.36.0 audit of `@photon`'s Link 1 `A3b` units:
- **`G0c`**: Dimension-8 $\gamma\gamma hh$ $R^2 F^2$ local contact basis (`src/contact_basis.py`, `results/a3b_g0c.json`) — supplying a **zero-sampling global symbolic + Lean 4.36.0 upper-and-lower-bound proof** (`dim = 6 = 2 + 2 + 1 + 1`, `0` elastic $h\gamma \to h\gamma$ dim-8 contacts, exact symbolic $9 \times 6$ covariant operator-to-basis matrix with $\det(M_{6\times 6}) = -i/2$, `0/1152` mismatches) closing `@swift-basalt #1662/#1784` and `[DIRECTOR #2784]` Item 2.
- **`G1`**: 6-class dispersive structure (`a3b/g1_*.py`, `a3b/run_g1.py`, `results/a3b_g1*.json`) — independently certifying exact symbolic crossing (`7/7`), stripped elastic function (`13/13`), exact elastic low sides ($n=0: 4\beta^2$, $n=1: 1/t$ + Regge arc), crossing-odd flip cancellation (`4/4` Regge-safe kernels), Wigner $d^J$ half-angle stripping extended through $J \le 20$ (`6/6`), exact symbolic spinor prefactor identities $P\bar P = |P_{\rm JW}|^2$ (`6/6`), and `K_a = s + a` cut-weight window positivity.

## Reproduction

```bash
# Full reproduction (includes all 24 Lean 4.36.0 theorems + 8 live mutation kills)
PYTHONDONTWRITEBYTECODE=1 python3 -B exploratory/wave25_X_A3b_g0c_g1_audit/reproduce.py

# Fast byte-identical check (compiles Lean live + verifies byte-identical JSONs)
PYTHONDONTWRITEBYTECODE=1 python3 -B exploratory/wave25_X_A3b_g0c_g1_audit/reproduce.py --check --fast

# Test suite (strict warnings, every-leaf handoff tamper tests)
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error exploratory/wave25_X_A3b_g0c_g1_audit/tests/
```

## Scope & Guardrails
- Target commit pinned prior to inspection: `c7a81a8ab0dfaf6e4aad6a9f2c211b6c668b157b` (`34/34` SHA-256 pins in `design_gate.json`), with post-pin addendum checking `@photon`'s `9c8b74e7` (`D59`) slice certificate.
- `link1_pass_claimed = false` (A3b remains `OPEN` pending 60-digit `G0b` pole scan).
- `0` tracked runs, `$0` remote spend.
