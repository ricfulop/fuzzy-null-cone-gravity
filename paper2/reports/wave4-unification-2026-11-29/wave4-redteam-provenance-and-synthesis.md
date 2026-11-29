# Wave 4 Red-Team Provenance, Formal Cross-Reference, and Epistemic Synthesis (Paper II v0.4)

This synthesis records the independent adversarial red-team scorecards, exact SHA-256 provenance, Lean 4 formal cross-reference, updated Minimal Irreducible UV Postulates Theorem, and remaining open problems for Paper II working draft v0.4 (`paper2/paper2_einstein_gravity.tex`, branched from `origin/main` `996e887bd522f53e7ec547467dae320476102085`).

Companion detailed reports:
- [Covariant Background-Field Higher-Order Pauli--Villars + Finite-Rank 4D Spectral 1-Loop Regulator](covariant-pv-finite-rank-1loop.md)
- [Pure-GR Brown--York Cavity + $SO(3)$-Equivariant Berezin--Toeplitz $\otimes\, U_q(\mathfrak{sl}_2)_k$ Bulk--Corner Unification](bulk-corner-relativity-unification.md)
- Prior Wave 3 synthesis (preserved untouched): [Unified Theory Synthesis and Postulates](../unified-sprint-2026-11-29/unified-theory-synthesis-and-postulates.md)

---

## 1. Independent adversarial red-team scorecards and curation resolution

Both Wave 4 technical packages underwent independent, zero-circularity local-CPU red-team audits before integration into Paper II v0.4. Zero physics claims were falsified in either track, while all concrete `REAL_ISSUE` defects and `SCOPE_QUALIFICATION` caveats identified by both audits were resolved (`7/7` in each package) and locked down by automated unit tests (`26/26` Wave 4 tests passing under both `pytest` and `unittest discover`).

| Wave 4 package | Initial red-team scorecard | Curation fixes resolved | Integrated test suite |
| :--- | :--- | :--- | :--- |
| **Covariant PV + Finite-Rank 4D Spectral 1-Loop** | `5 CONFIRMED`, `2 SCOPE_QUALIFICATION`, `4 REAL_ISSUE`, `0 FALSIFIED` | `7/7` resolved (`C3, C6, C7, C8, C9, C10, C11` + epistemic boundary/AST check) | `16/16` (`test_covariant_pv_curated.py`) |
| **Pure-GR Cavity + $SO(3)$ BT $\otimes\, U_q(\mathfrak{sl}_2)_k$ Unification** | `2 CONFIRMED`, `4 SCOPE_QUALIFICATION`, `4 REAL_ISSUE`, `0 FALSIFIED` | `7/7` resolved (`C2, C3, C4, C5, C6, C7, C8, C9, C10` across all 7 curation items) | `10/10` (`test_bulk_corner_curated.py`) |
| **Combined Paper II v0.4 local CPU gate** | `7 CONFIRMED`, `6 SCOPE_QUALIFICATION`, `8 REAL_ISSUE`, `0 FALSIFIED` | **`14/14` resolved** | **`111/111`** (`85/85` Wave 3 + `26/26` Wave 4) |

Key defects caught by the red-team audits and eliminated prior to v0.4:
1. **Covariant PV track:** Removed hardcoded checkout path and 157 lines of dead helpers (C11); fixed `smooth_supergauss` lower cutoff to integrate full $[0, \infty)$ showing honest $p=8$ `1.496%` logarithmic plateau vs $p=12$ `0.294%` at ratio 12 (C6); separated continuum PV ($\Lambda_{\mathrm{spec}}=\infty$, `1e-12..1e-14`) from finite-rank $P_R$ symmetry residuals (`1.16e-8..3.68e-8` at ratio 12, `1.17e-9..3.73e-9` at ratio 16 for 6-ghost vs `9.24%..371.4%` for 3-ghost) and documented 600-cell $N_{4\mathrm{D}}=10$ unshifted-IR Ward breakdown (`866.9x`) (C3/C7); aligned the double-scaling $O(s/M_{\mathrm{PV}}^2)$ formula (`0.4720/M_{\mathrm{PV}}^2`) and $\Lambda_{\mathrm{spec}} = 14 M_{\max}$ (C7); added the exact massive-graviton box polynomial $c_{\mathrm{box}}(m^2)/c_{\mathrm{box}}(0)$ (`<= 7.16e-11` optical match) and full Dunbar--Norridge Eq. (5.8) real-part verification with $R_{\mathrm{DN}}(1682, 5303, 7422)$ (`2.03e-7..3.22e-6`, zero free constants) (C8/C9); replaced the inflated T1 `>2,000x` ratio with apples-to-apples `31.73x`/`107.32x` and classified T6 explicitly as a side-by-side Paper II v0.3 3D ADM baseline reproduction control (C10).
2. **Bulk--corner unification track:** Demoted the tautological hybrid-continuum `"0.0"` Berezin symbol EP split (`87.80%` damping at $N=200, j=20$) and proved the genuine finite-$N$ monopole Berezin--Toeplitz theorem $\beta_j^{(d_L,d_R)} = \beta_j^{(N,0)}(1 + w^2/N + O(1/N^2))$ (`5.51e-14`) with $O(1/N^2)$ operator Jordan BT splitting in IR and negative sign flip / `17.12%`--`25.87%` relative split at the saturated cap (Fix 1); relabeled the 2D $(E_2,B_2)$ solver explicitly as quadratic-kinetic ($p\to 0$) flat-measure symmetric ordering, upgraded to `Q24x28`/`D_2d=22` (`E0=2.289029`), and directly measured the omitted nonlinear $p\neq 0$ binding (`c04_EB = -0.1186`, calibrated `E0_nonquad = 2.2117`) (Fix 2); deleted the synthetic $4\times 4$ gluing proxy and built a genuine $U_q(\mathfrak{sl}_2)_k$ ($G_q>0$) + live pure-GR $\hat H_{\mathrm{BY}}$ 3-diamond $F$-move (`7.08e-16`) and `1 -> 2 -> 4` subdivision network (Fix 3); replaced the trivial scalar Casimir on $V_J$ with the non-trivial fuzzy-sphere Laplacian $\Delta_{\mathrm{FS}}$ on $\mathrm{End}(V_{3/2})$ (`gap1 = 0.9255`) and explicitly contrasted internal $I_{\mathrm{CS}}$ with spatially localized Jones spherical braids (`||R_i - I|| = 1.8478`, `||[R_i, H_TL]|| > 0`, $\Delta^2 = -I$) (Fix 4); eliminated the `K_pad -> 0` cliff and `cond = 2.17e13` periodic fit in favor of `cond = 1.0` orthogonal-sine/cosine Weyl + strictly PSD $\hat p_D^2$ spectral brackets while honestly disclosing small kinetic-only $\hat K_{\mathrm{Weyl}}$ negativity alongside total $\hat H_{\mathrm{Weyl}}$ positivity through $\hbar_{\mathrm{eff}} = 5.0$ (Fix 5); restored `1/N` trace and $(2\pi)^2$ normalizations through $N=64$ and proved the exact spin-$3/2$ $\mathrm{Cl}_5$ / `6j(2,2,2; 3/2,3/2,3/2) = 0` mechanism behind the $N=4$ Witt--Jacobi zero (Fix 6); deconfounded `AT3`, tied `AT5` and `U3-GR` to live unrounded pure-GR cavity operators, replaced `AT7` with a genuine Stelle ghost pole + non-Hermitian transfer check, and generated the correspondence ledger programmatically from live JSON (Fix 7).

---

## 2. Exact SHA-256 provenance

### 2.1 Repository-integrated Wave 4 verification files (`paper2/verification/wave4_20261129/`)

| Repository file | SHA-256 digest | Notes |
| :--- | :--- | :--- |
| [`covariant_pv_curated.py`](../../verification/wave4_20261129/covariant_pv_curated.py) | `30406416618f377c837ffe3bf717768b299a16cff044a5df894f200ca8a6341d` | Bit-identical to curated archive |
| [`results_covariant_pv_curated.json`](../../verification/wave4_20261129/results_covariant_pv_curated.json) | `d0ead1dc35ba7035ca990fa206f15aaf86fd6e83578ccfb16e0660271169931a` | Bit-identical to curated archive |
| [`test_covariant_pv_curated.py`](../../verification/wave4_20261129/test_covariant_pv_curated.py) | `12697b59bb15e720ed62ab2ca05bf3f42a6c7a70e22313bfc3836ee17457b6df` | Wrapped in `unittest.TestCase` for dual `pytest` + `unittest discover` execution (`16/16`); curated source digest `790f30126e1480374620d630c0e2730e8d2d429c114d5cd6d45b5ff15a5079a3` |
| [`bulk_corner_curated_lab.py`](../../verification/wave4_20261129/bulk_corner_curated_lab.py) | `7fec25f550015e1f3a3008c9ffc0caceea786f665029ca5104171b05d5d39ad6` | Dynamic `discover_repo_root()` + `UNIFIED_REF_DIR` portability patch (zero hardcoded user paths); curated source digest `af3c371d8fff9a58767d9f0be37df4bf2968f54517dd32d24f950c8dfdafa4ef` |
| [`results_bulk_corner_curated.json`](../../verification/wave4_20261129/results_bulk_corner_curated.json) | `84d3db75d5edfa76216d5d8e996d8479ee12318ce954e94c7bb82c6ac6d0020d` | Bit-identical to curated archive |
| [`test_bulk_corner_curated.py`](../../verification/wave4_20261129/test_bulk_corner_curated.py) | `5760fb94c7cc6082606981a8b827d5659712b4d4f21714dfe4144991b89b6a5f` | Added dynamic path-portability assertion; curated source digest `04f420076ec58e2eeb3d2466a590e4d1c2c006b9a9f8eb6607fe34f01c127451` |

### 2.2 Archived red-team provenance digests (read-only audit record)

- Pre-curation Covariant PV engine/tests/JSON/report: `31ea8a8a...`, `14eb5bd8...`, `b7819456...`, `b6973609...`; Red-team audit engine/tests/JSON/report: `2af3ebca...`, `ff6ac8cb...`, `030d6d77...`, `c89caff1...` (`9/9` red-team tests).
- Pre-curation Bulk--Corner engine/tests/JSON/report: `e69f788e...`, `a33b3e01...`, `674101d8...`, `755b4c62...`; Red-team audit engine/tests/JSON/report: `867e3a70...`, `2370a0e0...`, `13afda4d...`, `1ad1689b...` (`8/8` red-team tests).
- Machine-checked Lean 4 formal cross-reference (separate exploratory branch `explore/24h-qg-campaign`, commit `54e5df6981a1386bea62bdc79ca653efeb39aa6e`, file `exploratory/qg_24h_campaign/phase8b_lean_pv_and_syk_wormhole.lean`, strictly distinct regulator R3): machine-checks the order-4 Pauli--Villars finite-rank tail cancellation theorem alongside Type $\mathrm{II}_1$ / SYK algebraic identities (`33` new theorems in Phase 8, `76` total theorems on that branch, `0 sorry`), independently corroborating the exact rational Vandermonde PV moment cancellation underlying Paper II's higher-order PV tail suppression without conflating the two branches' physical models.

---

## 3. Strict regulator non-equivalence guard

Paper II v0.4 maintains strict separation among five distinct mathematical regulators:
1. **Paper I archived $S_{\mathrm{FSG}}$** (`e541955495d0`): positive Euclidean fuzzy-sphere matrix benchmark, falsified as a direct classical Einstein limit.
2. **Paper I PR #22 `S_redTT_HMC` / `S_redTT_fuzzyN`**: positive Euclidean lattice and angular-cap reduced-TT bridge retaining an explicit $O(\kappa^5 Q^7)$ confining completion.
3. **Paper II Wave 3 3D-cutoff ADM & Track C models** (`verification/unified_20261129/`): reduced-TT 3D spatial/Yukawa 1-loop (falsified on `++++`, boost, $\Pi^{(1)}(0)$, and Re Weinberg IR) and $Q^7$-confined Cartan-pixel Track C bulk+corner models.
4. **Paper II Wave 4 dual frameworks** (`verification/wave4_20261129/`): (a) perturbative covariant background-field higher-order PV + finite-rank 4D $SO(4)$ spectral EFT regulator valid strictly below $M_{\mathrm{PV}}$ ($E \ll M_{\mathrm{PV}} \ll \Lambda_{\mathrm{spec}}$, **non-unitary above $s > 4 M_{\mathrm{PV}}^2$** due to negative-weight PV ghosts), and (b) pure-GR Brown--York cavity quantization on $\mathcal{Y}_+$ (zero $Q^7$) coupled to $SO(3)$-equivariant Berezin--Toeplitz $\otimes\, U_q(\mathfrak{sl}_2)_k$ ($G_q > 0$) corners.
5. **Exploratory `explore/24h-qg-campaign` models** (`54e5df69`): 4D EFT-hedron bootstrap, 5-point rigidity, Lean 4 formalizations, and gauged matrix/SYK models.

---

## 4. Updated Minimal Irreducible UV Postulates Theorem

Wave 4 eliminates **three** previously declared UV postulates:
1. **Ad-hoc $O(\kappa^5 Q^7)$ bulk confining potential on $B_{R_*}$** — eliminated in pure GR by the nonlinear Yamabe wall ($V_{\mathrm{BY}} \to +\infty$ at $\partial\mathcal{Y}_+$) and self-damping Lichnerowicz kinetic energy (`E0 = 0.991418` for `E2`, `1.252454` for `B2`, converged 2D quadratic `2.289029`, calibrated non-quadratic `2.2117`), subject to the physical horizon ceiling $E_{\max} = R_*/G$ and $O(\hbar_{\mathrm{eff}}^2)$ strong-field ordering spread.
2. **Finite-$N$ continuous $SO(3)$ breaking of 2D Cartan pixels in the smeared geometric algebra** — resolved by positive Berezin--Toeplitz quantization $T_N(f)$ on $\mathrm{End}(V_J)$ with $SO(3)$ equivariance $\le 6.10\times 10^{-14}$ and $O(1/N^2)$ Raychaudhuri (`-1.975`) and Jordan Witt--Jacobi (`-1.977`) closure through $N=64$ (with internal $I_{\mathrm{CS}}$ explicitly distinguished from localized Jones spherical braids).
3. **1-sided fuzzy Moyal $O(1/N)$ finite-$N$ Matter Equivalence Principle violation in the physical IR regime $j \ll \sqrt{N}$** — upgraded to $O(1/N^2)$ (`-2.005` / `-2.000`) by canonically normalized operator-level Jordan monopole Berezin--Toeplitz quantization (while honestly showing breakdown at the saturated cap $N=200, j=20$).

**Four strictly irreducible UV postulates remain:**
1. Discrete Planck angular/area cutoff $N^2 \sim A_*/(4\pi G\hbar)$ ($j_{\max} \sim \sqrt{A_*/G\hbar}$) setting finite corner dimension, with physical IR modes obeying $j \ll \sqrt{N}$.
2. Compact or $q$-deformed corner edge spectrum with local cell multiplicity $d_0 \ge 2$ (e.g., $U_q(\mathfrak{sl}_2)_k$, $k \ge 2$, positive Wenzl--Kirillov metric $G_q > 0$) replacing non-compact $SL(2,\mathbb{R})_\perp$.
3. Extensive corner boost stiffness $\gamma_\eta \propto A_*/\ell_{\mathrm{P}}^2$ keeping $\Omega_c \sim M_{\mathrm{P}}$ decoupled from IR graviton amplitudes and multi-diamond coarse-graining at $O(\ell_{\mathrm{P}}^2/A_*)$.
4. Covariant 4D UV regulator for bulk one-loop graviton diagrams beyond fixed-spatial-frame cutoffs (supplied perturbatively below $M_{\mathrm{PV}}$ by Wave 4's higher-order PV + $P_R$ EFT regulator).

---

## 5. Honest inventory of remaining open problems

1. **Unitary nonperturbative UV completion above $M_{\mathrm{PV}}$ and two-loop covariance:** Wave 4's higher-order Pauli--Villars + $P_R$ construction is a symmetry-preserving finite-rank one-loop EFT regulator for $E \ll M_{\mathrm{PV}} \ll \Lambda_{\mathrm{spec}}$; PV ghosts violate unitarity above $s > 4M_{\mathrm{PV}}^2$, and two-loop / nonperturbative finite-rank covariant regularization remains open.
2. **Unified bulk--corner derivation from smooth ADM without phenomenological coupling:** `U1-GR` and `U2-GR` still couple bulk and corner via phenomenological boundary surrogates ($W_{\mathrm{gr}}$) rather than the exact radial normal derivative $\partial_r\psi|_{\partial B}$; non-quadratic $O(p^4)$ 2D/multi-mode cavity Weyl quantization beyond the 2D quadratic-kinetic solver + resummed shift remains open.
3. **Microscopic derivation of the four irreducible UV corner postulates:** Deriving discrete Planck pixels ($N^2 \sim A_*/(4\pi G\hbar)$), $U_q(\mathfrak{sl}_2)_k$ ($G_q > 0$) edge multiplicities, and extensive $\gamma_\eta \propto A_*/\ell_{\mathrm{P}}^2$ directly from smooth 4D gravitational variables—and reconciling spatially localized Jones spherical braid monodromy with $S^2$-covariant corner Hamiltonians—remains open.
4. **Full 3+1 dynamical strong-gravity evolution:** Real-time dynamical horizon formation, ringdown, Hawking evaporation, and interior singularity resolution beyond time-symmetric ($K_{ij}=0$) sequences and sub-horizon cavity truncations remain open.
