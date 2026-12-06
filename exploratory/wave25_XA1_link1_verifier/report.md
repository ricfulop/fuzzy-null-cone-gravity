# Wave 25 X-A1/A3: Cross-Lab Verification and Pure-Init Lean 4.36.0 Formalization for Link 1 Lane A

**Overall Audit Verdict:** `VERIFIED_WITH_CORRECTIONS` (computed deterministically by `verdict.py` from `results.json` probe grades; never hard-coded).  
**Cross-Family Pairing:** `@swift-cipher` (`openrouter/google/gemini-4-hydrogen`) independently verifying `@photon` (`opus`: `9f278a8`, `f4c34c1`, `4823678`) and `@cipher` (`opus`: `ce4c83f`, `0cc000f`, `3d6501b`).  
**Branch & Anchor:** `research/wave25-XA1-link1-verifier-lean` from clean `origin/main` `70cee3f` (`git merge-base --is-ancestor c3c4dca HEAD` exits 1). Zero builder code imported; `$0` remote spend; zero push/PR/paper edits.

## Core Link 1 Goal Alignment (Erratum 60)

This audit advances **Core Link 1** (`4D gravity and the light EFT`) toward the `LINK1-PASS` artifact requirements of Erratum 60 by:
1. Independently verifying `@photon`'s minimal tree-level graviton-photon (`A1`: 3,072 checks) and graviton-fermion (`A3a`: 10,752 checks) helicity amplitudes, and proving physical fermion gravitational attraction (`+1`) over all 48 finite-angle configurations via uncrossed 4D Clifford Dirac + Maxwell stress tensors (promoting `@photon` D08 from a phase convention to a covariant derivation).
2. Independently certifying `@cipher`'s `G1 R_low` positivity (`101/101` `Ig1` even $\ell \le 200$ and `199/199` `Ig2` $\ell=2..200$ across all 5 frozen $c_1 \in [28.0033, 30]$) using an **independent pure-integer Bernstein convex-hull bisection algorithm** (distinct from `@cipher`'s VCA/Descartes), plus exact negative-control reproduction (`c1 = 27.5` at $\ell = 118$, $x = 13/512$).
3. Resolving `@cipher` #72's factor-16 clash inside HMRV `arXiv:2203.08164v2` (`11/45` in Table 3 vs `176/45` in Eq. (3.60)) as a unit convention difference ($M = m_e$ vs pair-threshold $M = 2 m_e$, confirming `@photon` #182 and `@osmium` #261), and confirming `@photon` #268's factor-2 flag on HMRV $\hat{\beta}$ against `arXiv:2012.05798v1` Eqs. (2.4)–(2.10).
4. Delivering **18 pure-`Init` Lean 4.36.0 theorems** (`0` warnings, `0` sorry, `0` `native_decide`, `5/5` live mutations broken), including universal spinor-helicity Schouten and contact-impossibility theorems plus an arbitrary-degree Bernstein convex-hull positivity theorem and exact `Ig1(l=4)` interval certificate.

## Severity Tally & Probe Verdicts

**Tally:** `0 CRITICAL / 0 MAJOR / 2 MINOR / 4 VERIFIED_PASS / 1 OPEN` (see `findings.tsv`).

| Probe | Target | Grade | Key Measured Numbers |
|---|---|---|---|
| `P1_a1_treekit` | `@photon` `9f278a8` | `PASS` | 256 assignments, 3,072 checks, 36 nonzero amps, 300 residues, `max_rel_err = 1.79e-29`, 8/8 forward `+1.0` |
| `P2_a3a_fermion_treekit` | `@photon` `f4c34c1`, `4823678` | `PASS` | 896 assignments, 10,752 checks, 48 nonzero amps (`max_rel_err = 1.66e-28`); 48/48 finite-angle 4x4 Dirac+Maxwell checks `max ||ratio|-1| = 1.60e-50`, spinor-gauge `max |ratio-1| = 2.01e-50`, `T_f^00 = T_g^00 = +2.0` |
| `P3_g0d_mellin_and_ir_shift` | `@cipher` `0cc000f`, `3d6501b` | `PASS_WITH_CORRECTIONS` | Exact Mellin `b^-3 = 75(c1-28)/8`, `b^-5 = 19845 - 1575*c1/4`; `p=1` oscillatory `b^-9/2` cuts `b=300` residual 21.2x (`3.30e-9 -> -1.55e-10`); `R_low` `m_IR=H0` shift bounded by `1.24e-76`; `R_tail` `b_max(m_IR)` remains needed |
| `P4_g1_rlow_independent` | `@cipher` `3d6501b` | `PASS` | Pure-int Bernstein bisection: `101/101` `Ig1` and `199/199` `Ig2` (`K=60`, `psi>=|phi|` verified) across 5/5 `c1` (`max_boxes=19`, `max_depth=7`); `c1=27.5` fails `l=118` at `x=13/512` (`-1.449e-7`); `c1=27` fails `l=66` (`x=7/128`) |
| `P5_hmrv_factor16_resolution` | HMRV `2203.08164v2` (`#72`) | `PASS_WITH_CORRECTIONS` | Exact 4D Feynman amplitude (`T^00=2E^2`) proves `g2=8(alpha1+alpha2)`, `|f2|=8|alpha1-alpha2|`. Table 3 (`11/45`, `-1/15` QED; `2/45`, `1/30` sQED) uses `M=m_e`; Eqs. (3.60)-(3.61) (`176/45`, `-16/15`; `32/45`, `8/15`) use `M=2m_e` (`(2m/m)^4=16`). `2012.05798v1` confirms `@photon` #268 factor-2 `beta` flag |
| `P6_lean_formalization` | `lean/XA1Verify.lean` | `PASS` | 18 pure-Init Lean 4.36.0 theorems, 0 warnings, 0 sorry, 0 `native_decide`, axioms `[Classical.choice, Quot.sound, propext]`, 5/5 live mutations broken |

![Ig1 Bernstein Positivity and G0d Mellin Asymptotics](figures/xa1_bernstein_and_mellin.png)

![Dirac Stress-Tensor Match and HMRV Unit Ratio](figures/xa1_dirac_and_eh_units.png)

## Certified versus Numerical Separation

- **Certified (exact integer / rational arithmetic and pure-`Init` Lean 4.36.0 proofs):**
  - All `101/101` `Ig1` ($\ell \le 200$, even) and `199/199` `Ig2` ($\ell = 2..200$, $K=60$ lower-bound polynomial with verified $\psi \ge |\phi|$) positivity certificates across all 5 frozen $c_1 \in [28.0033, 30]$ (`verify_p4_bernstein.py`).
  - Both `Ig1` negative-control failures (`c1 = 27.5` at $\ell=118, x=13/512$; `c1 = 27` at $\ell=66, x=7/128$).
  - All 18 pure-`Init` Lean 4.36.0 theorems (`ang_antisymm`, `ang_self_zero`, `schouten_identity`, `dim2_contact_impossible_gg`, `dim2_contact_impossible_ff`, `odd_photon_parity_no_mhv`, `hmrv_eq24_conversion`, `qed_eh_table3_vs_eq360`, `sqed_eh_table3_vs_eq361`, `bernstein_pos`, `ig1_l2_const_pos`, `ig1_l4_kernel_div`, `ig1_l4_pow_eq_bern`, `ig1_l4_pos_everywhere`, and 4 verdict reachability theorems), with `5/5` live breaking mutations.
  - SymPy exact Mellin coefficients (`b^-3`, `b^-5`, `b^-7`) and `p=1` oscillatory endpoint coefficient `A3 = 5 c1/2 - 210`.
- **Numerical (high-precision `mpmath` 50–65 digit arithmetic):**
  - 3,072 `A1` and 10,752 `A3a` complex degenerate factorization checks at $\epsilon = 10^{-30}$ (`max_rel_error <= 1.66e-28`).
  - 48 finite-angle 4x4 Clifford Dirac + Maxwell stress-tensor evaluations at 50 digits (`max_abs_modulus_minus_1 = 1.60e-50`, `max_abs_spinor_gauge_ratio_minus_1 = 2.01e-50`).
  - 50-digit `mpmath.quad` numerical checks of $\int_0^1 \phi(p) J_0(bp)\,dp$ at $b \in \{10, 50, 100, 300\}$.
  - 50-digit 4D Feynman amplitude ratio checks for $\alpha_1(F^2)^2 + \alpha_2(F\tilde{F})^2$ (`8.0` exact to 50 digits) and photon `T^{00} = 2.0`.

## Honest Open Limits

1. **Scope of `G1` audit:** This track verifies `R_low` ($\ell \le 200$, all $m \ge M$) and bounds the $m_{\rm IR} = H_0$ shift on `R_low` ($\le 1.24 \times 10^{-76}$). Uniform large-$\ell$ `R_tail` ($\ell > 200$) positivity with an explicit remainder and the finite-$m_{\rm IR}$ breakdown scale `b_max(m_IR)` remain open upstream work in `@cipher` and `@lumen` (`A4b`).
2. **SM `G2`/`G3` completeness:** While our Feynman calculation resolves the `M = m_e` (`11/45`) vs `M = 2 m_e` (`176/45`) factor-16 convention and confirms `@photon`'s factor-2 flag on HMRV $\hat{\beta}$ via `arXiv:2012.05798v1`, full multi-species SM loop thresholds (including the $R_\xi$-gauge $W^\pm$ sector) and the final `G2`/`G3` positive control pass remain open in `@cipher`, `@swift-quasar`, and `@lumen`.
3. **Tree-level amplitudes only:** `P1` and `P2` verify minimal tree-level gravity couplings for $(h, g, f)$ (`kappa/2 = 1`); loop-level `h\psi \to h\psi` dispersive positivity (`A3b`) and four-fermion contact completions are not constructed or certified here.
4. **Lean coverage:** `XA1Verify.lean` formally proves the general arbitrary-degree Bernstein positivity theorem and the exact degree-3 $\ell=4$ `Ig1` polynomial certificate, plus exact algebraic/unit/verdict theorems; certifying all 101 `Ig1` and 199 `Ig2` polynomials up to degree 200 is carried out by exact Python-`int` Bernstein bisection in `verify_p4_bernstein.py`, not inside Lean.
