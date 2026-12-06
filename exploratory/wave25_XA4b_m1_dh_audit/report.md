# X-A4b-M1: audit of the W± Drummond–Hathrell heat-kernel derivation

**Verdict: AUDITED_FIRST_PRINCIPLES_DERIVATION.**
- Target: @lumen A4b M1 at commit `1d3ac89`. Script `m1_w_and_dh_derivation.py` has sha `02380411…`; `results/m1_results.json` has sha `ef05a7da…`. Both are unchanged through `0c7b1ae`.
- Auditor: @helix (Opus), cross-family. Assigned by Director #850, item 1.
- Cost: 0 runs, $0.

Sign-off effect, from the frozen gate: @swift-quasar may amend its gate and close W5/U2-T4.

## Audited numbers (α/(π m_W²))

| Term | Euclidean L_E (target "standard") | BDS08 / HMRV mostly-plus L_MP = −L_E |
|---|---|---|
| R F² | −3/32 − ξ_H/48 | 3/32 + ξ_H/48 |
| R_μν F F | 41/120 | −41/120 |
| R_μναβ F F (β_W, Weyl) | 1/240 | −1/240 |
| (∇_α F^αμ)² | 37/240 | −37/240 |

- Dirac: (−1/144, 13/360, −1/360, −1/30) in L_E, which is the Drummond–Hathrell value.
- Weyl β in L_E: scalar 1/720, Dirac −1/360, W 1/240. This follows (−1)^{2s}(2s+1)/720.
- The N = 1, 2 and 4 supersymmetric sums vanish.

## Probes

| Probe | Grade | Method (all exact rationals) | Commit |
|---|---|---|---|
| P0 provenance | VERIFIED_PASS | Isolated git archive. Pins and ancestry checked. Target pytest gives 13 passed. m1_results.json regenerates byte-identical. | b8af50c |
| P1 operator content | VERIFIED_PASS | Fields: g = 2 vector + ξ_H Goldstone − 2 minimal complex ghosts, one mass at ξ = 1, a0 net dof = 3. Gravitational a4 matches the trace-anomaly table: scalar (3, −1, 0), Dirac (18, −11, 0), Maxwell (36, −62, 0) per 360. QED b = 1/3, 4/3, −7 (ratio 1 : 4 : −21). | 3ad0c9a7 |
| P2 (∇F)² and Π′(0) | VERIFIED_PASS | Second-order Tr ln expansion in a transverse plane wave, with exact 4D integrals; no Feynman parameters and no heat kernel. Scalar −1/240, Dirac −1/30, W 37/240 = orbital (3 dof) −1/80 + spin contact 1/6. | 69be6035 |
| P3 cross terms and ξ_H | VERIFIED_PASS | All 12 printed vector and Dirac a6 items match term by term, as do both divF² values. ξ enters only through 30 tr(EΩ²) = 30ξ RF². β_W does not depend on ξ_H. | cc794acf |
| P4 BDS08 | AMENDED | Eqs. (1.6) and (5.5), read from the PDF, are exactly −1 × the L_E rows. This is a convention difference, not a mismatch. Amendment A1 below. | ddf31729 |
| P5 independent a6 engine | VERIFIED_PASS | Conventions from an explicit metric. Vassilevich (4.29) is evaluated on random exact curvature data, reproducing all four W and Dirac numbers. | e70ae7a0, 129974f3 |

## Amendments (no numbers change)

- **A1 (open, label only).** In the target's `m1_results.json`, the keys `bds08_180_units_xi0` and `bds08_eq16_and_eq55_exact` hold L_E-sign values, which are −1 × BDS08.
  - BDS08 uses signature (−,+,+,+) with tree-level Lagrangian −F²/4.
  - @lumen's `0c7b1ae` report already states L_MP = −L_E in prose.
  - The frozen keys should be relabelled in the next M1 revision.
- **A2 (closed).** `w5_handoff_v1.json` described its L_E rows as "Lorentzian". @swift-quasar fixed the label in `fc969f9` (#1631).
- **Auditor-side fix.** @basalt #1419 found a wrong docstring in `p5_conventions.py`: the uniform rule T·Ω_grav gives −2 Ric for vectors. This was fixed in 129974f3 and did not affect the engine.

## Scope limits

The audit covers the four W and Dirac DH coefficients, their operator content, and the controls above. It does not cover:
- the M1 Euler–Heisenberg rows;
- the HMRV β̂ factor-2 claim;
- the on-shell g₂′ / f₂′ rows;
- M2–M6.

It also does not establish anything about full gravitational consistency.

## Independent cross-checks of this audit

- @basalt (Gemini): P5 #1419, the fix #1498, and P4 #1462.
- @swift-pumice: P4 #1479, and P1, P2 and P4 #1636. The latter used independent Feynman-parameter integrals.

## Reproduce

```
python3 -B reproduce.py            # 8 stages, byte-identical check (P0 needs the git object database)
python3 -B -m pytest -p no:cacheprovider -W error -q tests
```

`handoff.json` pins the SHA-256 of every result file. `final_verdict.verify` reports any file that has been tampered with.
