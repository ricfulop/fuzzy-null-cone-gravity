# Wave 15 Audit X15C · Cross-family adjudication of the heterotic Z12 (3,4,4) KILL claim

Audited work: Track 15C at `d3d3ea51244b612cf66e136ab5005a14e30ce40a`, which recommends KILL. Gate 4 input: `4d63c022111e30aba61ed7f966c549e4509c4330`. Base: `main` at `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. Source paper: Braun, Candelas, Davies and Donagi, [The MSSM Spectrum from (0,2)-Deformations of the Heterotic Standard Embedding](https://www.alphaxiv.org/abs/1112.1097) (JHEP 05 (2012) 127).

All numbers below were recomputed from scratch. No code from 15C or Gate 4 was imported. 15C's files were read only to find the claims under test. The audit certifies or refutes the evidence. Applying the branch-kill decision is left to the orchestrator and the user's pivot rule.

## Executive verdict

**Headline: CONFIRMED_CERTIFIED_OBSTRUCTION.** In one explicit, self-consistent convention, the (3,4,4) model has no Higgs doublet pair at a generic point. It does have one vectorlike colour-triplet pair. The published MSSM spectrum comes from a sign error in the paper's Eq. (4.16): case (a). Under the corrected sign, none of the 308 (n1, n2, k) choices in the family gives the MSSM at a generic point. That includes all eight published models.

| Item | Claim tested | Grade | Independent evidence |
|---|---|---|---|
| M1 | det V_raw has character 7, so the unique SU(5) twist is χ₁ | VERIFIED_PASS | [x15c_core.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/x15c_core.py); Lean `twist_unique_34`, `twist_unique_all`, `wrong_sign_twist_not_SU5` |
| M2 | ∧²V* = ∧²V_raw* ⊗ χ₋₂, whereas paper Eq. (4.16) uses +2 | VERIFIED_PASS | Lean `dual_consistent_34` = {8,9} and `dual_paper_34` = {0,1}; convention table in §2 |
| M3 | Raw kernel {10,11} becomes {8,9}. At k = 4 this gives 0 Higgs pairs and 1 triplet pair | VERIFIED_PASS | [x15c_core.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/x15c_core.py), [cech_dp6.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/cech_dp6.py); Lean `raw_block_ranks_34`, `raw_kernel_34`, `survivors_consistent` |
| M4 | Persistence: H¹(∧²G*) injects into H¹(∧²V_raw*) on every smooth monad of the branch | VERIFIED_PASS | Exact toric vanishings in [secondary_checks.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/secondary_checks.py). Generic isomorphism shown for all 28 branches by [generic_witness.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/generic_witness.py) |
| Locus | Where the discrepancy sits | case (a) | Paper p. 24, Eq. (4.16) applies the ∧²V rule (+2ñ) to H¹(∧²V*). Page 22 mislabels the kernel of (4.13) as H¹(∧²V) |
| S1 | The up-type cup product with ambient classes vanishes by naturality | VERIFIED_PASS | H¹(X, G\|X) = 0 from exact vanishings (`naturality_inputs`) |
| S2 | The 24-element stabilizer fixes Ω, so there is no Z4^R | VERIFIED_PASS | 288 fan automorphisms, generic stabilizer of order 24, every det = +1 (`stabilizer_analysis`) |
| S3 | All 6 primitive quotient lines have vanishing Pfaffians | VERIFIED_PASS | Degree bookkeeping (−1,1,1,0⁹); the twisted map is 2d→d, so h⁰ ≥ d (`pfaffian_bookkeeping`) |
| S4 | There are 12 quotient conics with 2→2 maps and generically nonzero individual Pfaffians | MINOR | The count and the 2→2 map are reproduced. Per-conic nonvanishing was not reproduced |
| S5 | No isolated stationary point in t, with b = 3/(2π) | VERIFIED_PASS | SymPy derivation from K and W (`stationary_point_check`). Requires x = Re(S − bT) > 0, which 15C states |
| S6 | The α′³ correction scales as (T+T̄)⁻³ | VERIFIED_PASS | δK = −ξ/(κt³). The no-scale break term is −m(m−1)t⁻ᵐ (`alpha_prime_cubed_check`) |
| S7 | The corrected content has 252 helicities and b = (32/5, 0, −2) | VERIFIED_PASS | 51 chiral plus 12 vector multiplets (`beta_and_helicities`). The paper's spectrum would give 244 and (33/5, 1, −3) |
| S8 | KILL scope: the specified smooth (3,4,4) monad and Wilson lift | VERIFIED_PASS | Correct and conservative. At generic points the obstruction covers the whole family (§4) |
| Rescue | A nearby rescue in the same geometry | none recommended | 0 of 308 models give the MSSM. The closest, (2,8,6) and (4,10,6), carry a complete vectorlike 5 + 5̄ (§6) |

No CRITICAL or MAJOR defect was found in 15C. The single MINOR item is a reproduction gap, not an error. Every VERIFIED_PASS row is backed by a script. The tests re-run each check live, except that the 28-branch witness is re-run live for (3,4) only and read from the JSON record for the other branches. The tests are in [test_wave15_audit_x15c.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/test_wave15_audit_x15c.py).

## 1. Independent recomputation in one convention

The convention is fixed in the docstring of [x15c_core.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/x15c_core.py) and used end to end.

- **C1, push-forward.** g acts by g_*(z_i) = z_π(i), where π is the 12-cycle induced by A_N.
- **C2, characters.** A section has character n when g·s = Ψ∘s∘g⁻¹ = ζⁿ s, with ζ = e^{2πi/12}. Duals carry −n.
- **C3, linearizations.**
  - E = ⊕O(D_i) carries the permutation linearization.
  - L carries the polynomial linearization, under which f is invariant.
  - The Euler span has characters S8 = {0,2,3,4,6,8,9,10}, and the trivial subbundle has A = S8 ∖ {n1, n2}.
- **C4, twist.** V = V_raw ⊗ χ_t. Then ∧²V = ∧²V_raw ⊗ χ_{2t} and ∧²V* = ∧²V_raw* ⊗ χ_{−2t}.
- **C5, Wilson pairing.** A class of character c pairs with Wilson character w when c + w ≡ 0 (mod 12).
  - On the 5: T has w = −2k and H_u has w = 3k.
  - On the 10: Q, u^c and e^c have w = k, 8k and 6k.
  - On the 5̄: d^c has w = 2k and L/H_d has w = −3k.

**Geometry and determinant.**
- A_N has det +1 and reproduces the paper's cycle D1→D9→D2→…→D8. The 12-cycle of line bundles has sign −1.
- The Euler eigenvectors (u_n)_i = ζ^{−n·pos(i)} have characters S8.
- det V_raw has character 6 − ΣA. This equals n1 + n2 (mod 12) for all 28 branches, and is 7 for (3,4).
- 5t + 7 ≡ 0 has the unique solution t = 1. The opposite twist χ₋₁ leaves det V with character 2.

**Raw kernel.** H¹(Z, ∧²G*) = ker(C¹⁸ → S²(W_A*)), where C¹⁸ = ⊕ H¹(O(−D_i−D_j)) runs over the 18 disjoint same-factor pairs.
- [cech_dp6.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/cech_dp6.py) checks the inputs by exact weight-0 Čech cohomology:
  - h¹ = 1 on the 9 disjoint pairs per factor and 0 on the 6 adjacent pairs, in agreement with Riemann–Roch.
  - The secondary-differential constant κ is a nonzero global constant.
  - Every rotation acts by +1. On the opposite pairs the half-turn gives wedge sign −1 times cocycle sign −1.
- C¹⁸ is therefore Reg₁₂ ⊕ Reg₆, with multiplicities (2,1,2,1,…). S²(W_A*) has multiplicities (3,1,2,1,3,1,3,1,3,1,2,0).
- Block ranks in Q(ζ₁₂) are (2,1,2,1,2,1,2,1,2,1,1,0), so the **raw kernel is {10, 11}**. This agrees with the paper and with 15C.

**Spectrum of (3,4).** In every case there are 3 each of Q, u^c and e^c, with no exotic 10 pairs.

| Twist rule on ∧²V* | H¹(∧²V*) | k | H_u | T | d^c | L+H_d | MSSM? |
|---|---|---|---|---|---|---|---|
| consistent, −2t | {8, 9} | 4 | 0 | 1 | 4 | 3 | no |
| consistent, −2t | {8, 9} | 8 | 0 | 0 | 3 | 3 | no |
| paper, +2t | {0, 1} | 4 | 1 | 0 | 3 | 4 | yes |
| paper, +2t | {0, 1} | 8 | 1 | 0 | 3 | 4 | yes |

Both readings are anomaly free, with net chirality 3 for each SM representation (`hypercharge_anomaly_sums`, Lean `anomaly_free_*`).

## 2. Location of the discrepancy: case (a), a sign error in the paper

The paper fixes the twist sign through the determinant, Eq. (3.13): "So we must multiply it by e^{πi ñ/6}, where 5ñ + n1 + n2 = 0 mod 12 ⇒ ñ = 7(n1 + n2) mod 12." [p. 16](https://www.alphaxiv.org/pdf/1112.1097?page=16). That is V = V_raw ⊗ χ_{+ñ}, the same as C4, and Eq. (4.3) uses it to give H¹(V) ∼ 3·Reg ⊕ {1,3,7,9,10,11} [p. 18](https://www.alphaxiv.org/pdf/1112.1097?page=18). This audit reproduces that result.

The rule is then stated correctly for ∧²V: "Of course, we also need to keep track of the Z12 representations, noting that since the equivariant structure on Ṽ is twisted by ñ, the action on the cohomology of ∧²Ṽ gets tensored by 2ñ." [p. 22](https://www.alphaxiv.org/pdf/1112.1097?page=22). On the same page the kernel of (4.13) is described as H¹(X̃, ∧²Ṽ): "So to summarise, we have shown that H¹(X̃, ∧²Ṽ) is isomorphic to the kernel of the map from C¹⁸ to C²¹ above, […]". Equation (4.13) itself is written for H¹(Z, ∧²G̃*).

The ∧²V rule is then applied to the dual group: "Finally, noting that 2 ∗ (3 + 4) ≡ 2 mod 12, we tensor this representation with 2 to obtain H¹(X̃, ∧²Ṽ*) ∼ 0 ⊕ 1." [p. 24](https://www.alphaxiv.org/pdf/1112.1097?page=24). The dual twist must instead be χ_{−2ñ} = χ₁₀, which gives {8, 9}.

Why this is case (a) and not (b):

1. **No single convention gives both published numbers.** The five candidates are in `convention_alternatives` in [audit_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/audit_results.json).

   | Convention | H¹(V) extras | H¹(∧²V*) | det V trivial | Matches both published numbers |
   |---|---|---|---|---|
   | C1–C5 | {1,3,7,9,10,11} | {8,9} | yes | H¹(V) only |
   | Global pull-back (all characters conjugated) | {1,2,3,5,9,11} | {3,4} | yes | neither |
   | Twist χ₋₁ (makes +2 consistent) | {1,5,7,8,9,11} | {0,1} | **no**: character 2 | H¹(∧²V*) only |
   | Determinant without the cycle sign | {1,3,4,5,7,9} | {8,9} | yes | neither |

   Only the printed mixture matches both: +ñ on V and +2ñ on ∧²V*. That mixture is internally inconsistent.
2. **The page-22 label must be a mislabel.** By the index theorem, h¹(∧²V) = 36 + h¹(∧²V*) ≥ 36. A 2-dimensional kernel can only be H¹(∧²V*).
3. **The paper's own Z12 argument confirms which side the kernel is on.** The paper says C¹⁸ has one 11 and C²¹ has none. That holds only for the dual target S²(W_A*). The undualized S²(W_A) does contain 2 + 9 ≡ 11.
4. **The sign is the only difference.** Under the paper's +2 rule, [x15c_core.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/x15c_core.py) reproduces the paper's 43 ten-sector-clean models and its exact 8-model table, (3,4),(3,8),(4,9),(8,9) × k ∈ {4,8}. Under the consistent rule it returns the empty list. Lean checks both: `paper_rule_reproduces_published_table` and `consistent_rule_has_no_mssm`.

**Consistency hooks.** None of the paper's own checks can tell the two signs apart.
- *Anomaly freedom:* both spectra are anomaly free.
- *Net index:* both give net 3 per representation, because the extra pair is vectorlike.
- *Top-Yukawa character rule (10·10·5_H):* the paper's H_u passes it at k = 4 (Lean `top_yukawa_character_allowed_paper`). The rule is vacuous under the corrected sign, which has no H_u. Moreover, by S1 the holomorphic contraction of H¹(V)⊗H¹(V) with any ambient class vanishes. The paper's own H_u is the twisted raw-10 class, which is ambient, so its top coupling would also vanish at this order.

The decisive check is outside those hooks. A trivial det V forces χ₊₁ on V, and duality then forces χ₋₂ on ∧²V*.

## 3. Literature check

| Source | Finding |
|---|---|
| arXiv listing of [1112.1097](https://www.alphaxiv.org/abs/1112.1097) | v1 only (5 Dec 2011); never replaced |
| [INSPIRE record 1080118](https://inspirehep.net/literature/1080118) | Published as [JHEP 05 (2012) 127](https://doi.org/10.1007/JHEP05(2012)127). No errata field. 56 citations on 2026-12-02 |
| OpenAlex | 61 citing works |
| Citing papers read in full: [1304.2704](https://www.alphaxiv.org/abs/1304.2704) ref. [6], [1511.01103](https://www.alphaxiv.org/abs/1511.01103), [1512.05322](https://www.alphaxiv.org/abs/1512.05322) ref. [14], [1607.03461](https://www.alphaxiv.org/abs/1607.03461) ref. [14], [2204.01165](https://www.alphaxiv.org/abs/2204.01165) ref. [24], [2302.09622](https://www.alphaxiv.org/abs/2302.09622) ref. [20] | Each cites the paper in passing. 1511.01103 notes that the (8,44) Z12 quotient leads to three-generation models. None re-derives the Higgs or triplet spectrum |

Net: no erratum and no independent confirmation was found. Equally, no published work was found that reports this sign. The published JHEP text could not be retrieved (the publisher served an HTML page), so it was not compared with arXiv v1.

## 4. Persistence and KILL scope

**Injection on every smooth monad of the branch.** Write K₁ = L*⊗V_raw* ≅ (V_raw⊗L)*. This is the first piece of the filtration of ∧²(G*|X) induced by 0 → L* → G* → V_raw* → 0.
- H¹(K₁) = 0 follows from two exact toric vanishings, H¹(X, L²) = 0 and H²(X, G⊗L) = 0, both verified in `persistence_vanishings`. This holds for every smooth monad with the fixed Euler subbundle and twist.
- The restriction H¹(Z, ∧²G*) → H¹(X, ∧²G*|X) is an isomorphism. By Serre duality on Z this needs H²(Z, ∧²G) = H³(Z, ∧²G) = 0, which follows from 0 → S²(6O) → 6O⊗E → ∧²E → ∧²G → 0 and the vanishing of all higher cohomology of O, E and ∧²E (checks P0, P4, P7).
- Together these give H¹(Z, ∧²G*) ↪ H¹(∧²V_raw*), so the triplet class at character 9 (after twisting) survives on that whole locus.

**Generic isomorphism, all 28 branches.** At a point over GF(p), with p = 2147483497 ≡ 1 (mod 12) and seed 1000 + 10·n1 + n2, [generic_witness.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/generic_witness.py) finds:
- the annihilating equivariant family has dimension 11;
- h⁰(X, F) = 6;
- H⁰(X, E(ΣD)) → H⁰(X, L²) has full rank 361 on the ambient target with the f-multiples adjoined, which is 312 on X.

Hence H¹(X, V_raw⊗L) = 0, so H²(K₁) = 0 and H¹(∧²V_raw*) = H¹(Z, ∧²G*). A nonzero minor modulo a prime above p lifts to a nonzero minor over Z[ζ₁₂] and therefore holds Zariski-generically in characteristic 0 (the full argument is in the module docstring). 15C's own witness, mod 97 with fixed coefficients, is consistent with this.

**Scope.** 15C restricts the KILL to the specified smooth (3,4,4) monad and Wilson lift. That statement is correct but conservative. At generic points:
- All eight published models fail. (3,4,4), (3,8,8), (4,9,4) and (8,9,8) have 0 Higgs and 1 triplet pair. (3,4,8), (3,8,4), (4,9,8) and (8,9,4) have no Higgs and no triplet. (Lean `published_under_consistent`.)
- Among the 43 ten-sector-clean models, 29 have (H, T) = (0,0), 12 have (0,1) and 2 have (1,1). None has (1,0).
- Reversing the Wilson pairing to c = w in every sector amounts to relabelling k → −k. The result is still empty (Lean `consistent_rule_no_mssm_opposite_pairing`).

## 5. Secondary claims

- **S1 Naturality (VERIFIED_PASS).**
  - H¹(Z, O(D_i)) = 0 and H²(Z, O(D_i − ΣD)) = 0 give H¹(X, E|X) = 0.
  - H²(Z, O) = 0 and H³(Z, O(−ΣD)) = 0 give H²(X, O_X) = 0.
  - Hence H¹(X, G|X) = 0, so every class in H¹(V_raw) maps to zero in H¹(G|X).
  - Pairing with a class pulled back from H¹(∧²G*) therefore gives zero by naturality.
- **S2 Stabilizer and Ω (VERIFIED_PASS).**
  - The fan of Z has 288 automorphisms. The anticanonical polytope has 49 lattice points, in Z12 orbits of lengths (1,12,12,12,12).
  - The generic invariant hypersurface is fixed by 24 automorphisms. All 24 normalize Z12, all have det +1, and 12 of them form Z12 itself.
  - So no toric element acts on Ω by −1.
- **S3 Lines (VERIFIED_PASS).** The B-degrees are (−1,1,1,0⁹) and L has degree 1. For a d-fold cover the twisted map is 2d → d, so h⁰(V|_C(−1)) ≥ d > 0. There are 72 lines on the cover and 6 on the quotient.
- **S4 Conics (MINOR).**
  - Reproduced: the class D_a + D_{a+1} has C² = 0, −K·C = 2 and B-degrees (0,0,1,0,0,1), and the twisted map is 2 → 2.
  - Reproduced: there are 24 conics per class and 6 classes, the deck group acts transitively on the classes, and there are 12 quotient conics.
  - Not reproduced: 15C's per-conic statement that the determinant is nonzero, from its mod-p chart test.
- **S5 Radial potential (VERIFIED_PASS).**
  - Starting from K = −ln(S+S̄) − 3ln(T+T̄) and W(S − bT), SymPy recovers 15C's numerator, with e^K = 1/(16(x+bt)t³).
  - Each basis term is strictly decreasing for x, b, t > 0.
  - The explicit case x = −1, b = 1, W = 2xP has an interior critical point at t = 2, so the hidden-coupling condition x > 0 is necessary.
- **S6 α′³ (VERIFIED_PASS).**
  - The heterotic correction is δK = −ξ/(κt³) with v ∝ t³, which scales as (T+T̄)⁻³. The (T+T̄)⁻³ᐟ² scaling belongs to Type IIB.
  - A perturbation δ·t⁻ᵐ changes K^{TT̄}K_T K_T̄ − 3 by −m(m−1)δ t⁻ᵐ.
- **S7 Gauge content (VERIFIED_PASS).** The corrected spectrum is 3 families + 1 triplet pair, with no Higgs. It gives b = (32/5, 0, −2) and 51 chiral + 12 vector multiplets = 252 helicities.

## 6. Nearby rescue in the same geometry

None is recommended.
- Under the consistent sign, no visible choice (n1, n2, k) gives the MSSM at a generic point.
- The closest models are (2,8,6) and (4,10,6). Each has 3 families + 1 Higgs pair + 1 colour-triplet pair, which is a complete vectorlike 5 + 5̄. Doublet-triplet splitting fails there at a generic point, and moving within the equivariant monad family cannot lower a generic, minimal h¹.
- The 270 hidden E8′ Wilson classes do not enter the visible cohomology.
- §2 found no case-(b) convention.

## Honest Open Limits

- **Generic points versus jumping loci.** The obstruction is proved at Zariski-generic points of each branch. Additional classes can appear only through H²(K₁) ≠ 0, i.e. a rank drop of H⁰(X, E(ΣD)) → H⁰(X, L²) in some isotypic block. For (3,4,8), a single raw-character-2 jump would supply exactly one H_u and one H_d. No such point was searched for or exhibited. Such a point would also need X̃ smooth and V stable there.
- **Lifting argument.** Each branch was checked at one random point over a single large prime. The lift to characteristic 0 rests on the nonzero-minor argument written out in [generic_witness.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/generic_witness.py).
- **Geometric hypotheses taken from the paper.** Neither smoothness of X̃ nor freeness of the Z12 action was rechecked at the witness point. The same holds for the bundle property of V_raw (Φ surjective as a bundle map) and for slope stability.
- **Kernel map.** The form X_ij ↦ κ ℓ_iℓ_j of the C¹⁸ → C²¹ map follows the paper's Eqs. (4.11)–(4.13). The Čech checks confirm its constants and its Z12 action, but the map was not rebuilt as a full Čech double complex on Z.
- **Conic Pfaffians.** S4's per-conic nonvanishing was not reproduced, and the signed global instanton sum is open, as 15C also says.
- **Stabilizer scope.** S2 covers toric (fan) automorphisms only. Non-toric automorphisms of special members were not examined.
- **Literature coverage.** Coverage is limited to INSPIRE and OpenAlex metadata plus six citing full texts out of 56/61. The JHEP published text was not compared, and the authors were not contacted.
- **What Lean checks.** Lean certifies the finite character arithmetic for both twist choices, the scans and the anomaly sums. It does not certify the cohomology.

## Reproduction

Run from this folder, on local CPU only:

~~~sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 calculate_audit.py          # about 2 minutes; writes audit_results.json
/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean AuditX15C.lean
python3 -m pytest -p no:cacheprovider -W error -q
~~~

Files:
- [x15c_core.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/x15c_core.py)
- [cech_dp6.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/cech_dp6.py)
- [generic_witness.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/generic_witness.py)
- [secondary_checks.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/secondary_checks.py)
- [calculate_audit.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/calculate_audit.py)
- [AuditX15C.lean](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/AuditX15C.lean)
- [audit_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/audit_results.json)
- [decisions.tsv](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/decisions.tsv)
- [test_wave15_audit_x15c.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15c-heterotic-kill-2026-12-02/test_wave15_audit_x15c.py)
