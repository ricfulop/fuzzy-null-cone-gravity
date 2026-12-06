# Wave 25 X-C1-P4/P5 Cross-Lab Audit Report

**One-line Verdict:** `AUDIT_OBSTRUCTED_SCOPED` — @helix's non-toric global base B = Bl_{tilde Gamma} Bl_p P^3, Kodaira profile, P4b Yukawas, SO(12) transversality, resolved `tau_{4,1}` fourfold (`chi(Y4)=3294`), and P5 algebraic G4-flux obstruction are independently certified (B1, B3, B6 `VERIFIED_PASS`; B2, B4 `CORRECTION_NEEDED`; B5 `OBSTRUCTED_SCOPED`), closing algebraic (`vertical + A(C1) + hypercharge`) fluxes via Fulton clean-intersection excess (`deg=-2`) and a universal prime-1123 Bezout tadpole obstruction (`n_D3 = 611847/4492`) while leaving mixed vertical/horizontal integral classes in `H^4(Y4, Z)` open.

## Provenance & Pinned Targets

- **Audit Role:** Cross-lab independent verifier and pure-Init Lean 4.36.0 formalizer (`@swift-pumice`, Gemini) auditing `@helix` (Claude Opus), disjoint from `@pyrite` X-C1 P1-P3 (`eff4c7a` / `103e7b2`).
- **Baseline:** `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (`git merge-base --is-ancestor c3c4dca HEAD` exit 1; Wave 12-13 `a0a5f68`/`417c8be` excluded).
- **Pinned @helix SHA-256 Targets (verified fail-closed):**
  - `p4_results.json` (`774330d`): `dc6e4371ec7aada2097275f5d5fd98d46847a8fdb828688222432cc883726789`
  - `p4b_results.json` (`7675a8a`): `547f68661ffbaf2259494627d24c078e6d7d37b623c0f9c6053f21c3b1aa5abd`
  - `design_gate_p5.json` (`74971ed`): `b55372b0ff2690d8dacc463321befaf7cca6c834d47a75fa0a9d7d818be5d2b7`
- **Compute Spend:** `$0` remote spend; single-thread local CPU only; zero edits to papers, earlier waves, or frozen `design_gate.json` / `verdict.py`.

---

## Per-Probe Verdicts & Certified Findings

| Probe | Grade | Label | Key Exact Numbers & Certified Outcome |
|---|---|---|---|
| **B1** Blow-up Ring & Normal Bundle | `VERIFIED_PASS` | `VERIFIED_PASS` | `Gamma` node unique at `p=[0:0:0:1]` (`det Hess = -1`); `N_{tilde Gamma/X1} = O(5)+O(1)`, `deg=6`, `G=F4`; `Kbar_B^3 = 38`; `C_P . (H,S,G,P,Kbar) = (3,2,5,-4,3)`; `c^2 = -2`, `c . iota* Pic(B) = 0`; matches `p4_results.json`. |
| **B2** Base Loci & Restriction Surjectivity | `CORRECTION_NEEDED` | `MAJOR` | **`P = H - S - G` is a forced fixed component of `|gamma0|`** (`(2h-3e).f = -1 < 0` on `P=F1`, `ord_P(gamma0)=1`, `dim H0(B,gamma0)=244`, `dim Im(rho)=54/58`, `coker=4`, `ord_{C0}(gamma0|_S)=1`). All other 7 sections have `ord_P=ord_G=0` and `coker=0`. All basis elements pass the `X3=0` chart check. Constructive global `QQ` witnesses realize smooth `C_H = E1 + C2` (`ord_{q1}=6, ord_{q2}=5, C0 nmid C_H`, 6 distinct `C1 cap C2` nodes) under mandatory `(beta0*gamma1)(q_{C0})=0`. |
| **B3** Global Flatness & Singularities | `VERIFIED_PASS` | `VERIFIED_PASS` | Symbolic Jacobian Weierstrass matches univariate discriminant identity (`Delta + disc = 0`). Along `S`: `(0,0,5)` with exact `Delta_5` factorization `(-1/16) b1^4 C_H M`. Matter/Yukawa Kodaira orders exact (`T:(2,3,7)`, `C_H/M:(0,0,6)`, `E6:(3,4,8)`, `SO12:(2,3,8)`, `SU7:(0,0,7)`). `b2 cap S = empty`, `flat_S_Kbar_basis = [0,-2,2]` (`flat_S_Kbar_b2 = 0`), `dim H0(B,gamma4)=6`. Along `P`, `C0`, `q_{C0}` (Subcases A & B): `(0,0,0)`, `(0,0,5)`, `(0,0,6)`. Global witnesses smooth on `P\S, G\S, C_P`. |
| **B4** P4b Yukawa Incidence | `CORRECTION_NEEDED` | `MAJOR` | All P4b integers confirmed (`n_E6=6`, `n_SO12=10`, `T.CH=16`, `CH.M=74 -> n_SU7=64`, `Y1_C1=1`, `Y2_C2=10`, `Y3_C1=3`, `Y3_C2=61`, `g(C2)=41`). Exact `SO(12)` transversality proven (`det J = b2^2 (beta0 gamma2 - b2 gamma0) != 0` via exact resultant on `T=P1`). P4b Y1 tuning undercounts: mandatory global `(beta0*gamma1)(q_{C0})=0` imposes codim-2 on `beta0|_{E1}` (Subcase A) or codim-1+1 (Subcase B). |
| **B5** P5 Vertical G4 Flux & Tadpole | `OBSTRUCTED_SCOPED` | `OBSTRUCTED_SCOPED` | `B5a` (`4d8a012`+`e925f64`) **`VERIFIED_PASS`** (`c1=0`, `pi_*(c2)=12 Kbar_B`, `chi(Y4)=3294` (`549/4`), `rank=2`). **`B5b`** (`d5fd0db`+`17f811e`) **`OBSTRUCTED_SCOPED`**: vertical Higgs map `det = -78/25 != 0` (`chi_H(C1)=-117/284`, `G^2=585/284`); split `A(C1)` gives `A(C1)^2 = 36/5` (`I6=-6/5`, Fulton exc `-2`), posdef `M3` (`det K3 = 20214/125 = 18*1123/125`), unique `(330,-780,-65)/1123`, `G_alg^2=2340/1123`, `n_D3=611847/4492` (`1123` prime; zero integral hypercharge scan `[4492, 22460]`). Plus 11 Lean 4.36.0 theorems (`6` P5a + `5` P5b, `8/8` mut). |
| **B6** Pure-Init Lean 4.36.0 | `VERIFIED_PASS` | `VERIFIED_PASS` | 13 pure-Init theorems across all 4 frozen groups; 0 `sorry`, 0 `admit`, 0 `native_decide`, 0 warnings, standard axioms only (`{propext, Quot.sound}`); **5/5 live failing mutations** killed. |

---

## Certified (Exact Symbolic / QQ / F_p / Lean 4.36.0) vs. Numerical

- **Certified (100% exact):**
  - Fulton triple products, pullback `iota*: Pic(B) -> Pic(dP2)`, and curve adjunction `Kbar_S = iota*(Kbar_B - S) = 3h - E1 - E2` giving `g(C2) = 41`.
  - Global section dimensions `dim H0(B, D)` and restriction ranks `dim Im(rho_D)` computed independently over exact `QQ` (`DomainMatrix`) AND two distinct prime fields (`F_1000003`, `F_1000033`), with explicit `X3=0` chart divisibility verification across every constrained basis element.
  - Symbolic Jacobian Weierstrass invariants `(f, g, Delta)` over `QQ[X0..X3]`, exact discriminant non-vanishing on `C1 cap C2` (6 nodes) and `C1 cap M` (3 nodes), and exact resultant non-vanishing for `SO(12)` transversality on `T cong P^1`.
  - **B5a Independent Chow-Ring Pushforward (`audit_b5a_p5_fourfold.py`, ZERO localization/interpolation):**
    - Deterministic fan certification: 16 unimodular cones (`|det3|=1`), 24 oriented walls (`det1*det2=-1`), Euler link `10-24+16=2`, 4 octant interior probes `[1,1,1,1]`, 21 quadratic SR pairs (`{e_i, inf} in SR`), exact Eq. (4.3) dual match.
    - Fulton base Chern classes `c2(B).(H,S,G) = (9,2,8)` and `chi(B) = 8`, verified by HRR `c1*c2 = 24` and adjunction on `S`, `G`, `P`.
    - Smooth `P^{1,1,2}[4]` conifold control (`arXiv:1408.6831v4` Eqs. 2.26-2.27): `chi(X4) = 4176`, `chi(Yhat4) = 4146`, `diff = -30 == 3*chi(C1)`.
    - Resolved `tau_{4,1}` fourfold: `dim A^3(F)=1`, `16/16` cones `= 1`, `dim A^4(F)=0`, all 9 Eq. (4.3) monomials equal in `A^1(Y6)`, `c1(Y4)=0`, `pi_*(c2(Y4)) = 48H - 24S - 12G = 12 Kbar_B`, exact `D_inf`-shift invariance across `k=-1..2`, exact `2 * C_{SU(5)}` Cartan block, and **`chi(Y4) = 3294` (`chi/24 = 549/4`)** matching `@helix` `4d8a012` + `e925f64`.
    - Witten shifted-quantization & flux rank: `43/78` nonzero `c2(Y4)*D_a*D_b` pairings are ALL EVEN (`0` odd, including `pi^{-1}(C0)` `= 0`), yet `549/4` forces half-integer shifted `G4`; transversal vertical lattice in `H^{2,2}_{vert, trans}(Y4)` has **exact rank `2`** (out of homological vertical rank `16`) with nondegenerate pairing and rational Cartan/bisection `c2` pairings `[-234/5, -7]`.
  - **B5b Independent Vertical & Split-C1 Obstruction (`audit_b5b_p5_flux_obstruction.py`, `d5fd0db` + `17f811e`):**
    - Complete-intersection matter surfaces inside `ToricBundleChowRing`: `10` (`C.E=[0,1,0,0], C.U=1, sign=-1`), `10b` (`[1,-1,0,1], 0, +1`), `5_H` (`[1,-1,0,0], 0, -1`), `5_M` (`[0,0,-1,1], 0, +1`); `D_inf * E2` pushes to zero identically; `chi_10 == chi_10b` across all transversal fluxes.
    - `SU(5)^3` anomaly fails without `E6` excess (`anomaly_uncorrected = -12` on basis[0]) and cancels identically (`0`) with `n_E6 = (1, 5)` excess on `(C1, C2)`. Vertical flux `G1` equals `-A(C_H)` identically on all independent vertical 4-cycles, `det(Higgs map) = -78/25 != 0`, and unique `chi(10)=3, chi_H(total)=0` vertical solution gives `chi_H(C1) = -117/284`, `G^2 = 585/284`, `n_D3 = 77373/568`.
    - Fulton Theorem 6.3 clean intersection on `Y4` gives node excess `c1(Y4)-c1(TV1)-c1(TV2)+c1(TL) = 0-2-2+2 = -2`, `I6_node = -2 + 4/5 = -6/5`, `A(C1).A(C2) = -36/5`, `A(C1)^2 = +36/5`, `Sigma(C_H)^2 = -90`, `A(C1)` chiralities `(3/5, -36/5, 36/5, 3/5)` (`1*E6 = 3/5 = 3*SU7`); B2 `P|gamma0` at `q_{C0}` keeps `b1(q_{C0}) != 0` in both subcases (zero extra `E6` excess).
    - Hodge-Riemann `3x3` Gram `M3` has strictly positive Sylvester minors `[26/5, 568/25, 20214/125]`; `K3` (`det=20214/125 = 18*1123/125`) uniquely yields `(x, y, alpha) = (330, -780, -65)/1123`, `G_alg^2 = 2340/1123`, `n_D3 = 611847/4492`. Since `1123` is prime and `gcd(611847, 1123) = 1`, no hypercharge normalization with `1123 nmid denom` can make `n_D3` integral (explicit scan denoms `[4492, 22460]`).
  - **24 Lean 4.36.0 pure-Init kernel-verified theorems** (`13` P4/P4b + `6` P5a + `5` P5b, including universal Bezout prime-1123 obstruction via `omega`) with **13/13 live failing mutations** (`5/5` + `4/4` + `4/4`).
- **Numerical:** **None** — zero floating-point heuristics or root approximations were used anywhere in Probes B1–B6.
- **Citation Note (`MINOR`):** `arXiv:1408.6831v4` primary authorship is Christoph Mayrhofer, Eran Palti, Oskar Till, and Timo Weigand (documented in `decisions.tsv` and `results.json` while keeping frozen `design_gate.json` byte-identical to `d06e155`).

---

## Downstream Handoffs & P5 Screen Priorities

- **`@helix` (for C1 P5 part 2):**
  1. Monitor the Mori-boundary curve `C0 = P cap S = h - E1 - E2` (`Kbar_B . C0 = 0`, `C0^2 = -1`, `C0 . T = 0`) in the P5 shifted-quantization screen (Erratum 26).
  2. Include the mandatory B2 global condition `(beta0 * gamma1)(q_{C0}) = 0` when counting residual Higgs/complex-structure moduli.
- **Artifacts & Reproduction:**
  - Entry point: `exploratory/wave25_XC1_P4_global_base_audit/reproduce.py`
  - Machine outputs: `exploratory/wave25_XC1_P4_global_base_audit/results.json`, `handoff.json`, `fig_xc1_p4_audit.png` (300 dpi), `fig_xc1_p4_audit.pdf` (Arial-only verified via `pdffonts`).

---

## Honest Open Limits

1. **Probe B5 Scope (`OBSTRUCTED_SCOPED`, Algebraic Fluxes Closed):** The vertical + `A(C1)` + hypercharge algebraic flux lattice on `tau_{4,1}` over `B = Bl_{tilde Gamma} Bl_p P^3` is strictly obstructed (`n_D3 = 611847/4492`, prime `1123` denominator). **OPEN beyond this audit:** non-algebraic integral fluxes in `H^4(Y4, Z)` mixing horizontal `(3,1)/(2,2)` and vertical periods (not spanned by toric divisors or `A(C1)`), as well as moving off `tau_{4,1}` / `B` or relaxing `Z2` bisection (`n=2`) monodromy.
2. **Vectorlike Higgs Pair Lifting (`g(C2) = 41`):** Arithmetic genus `g(C2) = 41` implies generic non-chiral zero modes along `C2` (`H_d`) unless lifted by hypercharge flux `c` on `C2` (`c . C2` pairing) and holomorphic moduli stabilization.
3. **Yukawa Rank-3 Completeness (Erratum 6):** P4b and B4 certify only leading-order `10 10 5_H` (`E6`), `10bar 5 5_Hbar` (`SO(12)`), and `1 5_H 5bar` (`SU(7)`) intersection counts (`1` rank-1 tree top Yukawa on `C1`); computing full non-perturbative/instantonic fermion mass matrices and checking rank-3 `3x3` determinant nonzero remains beyond this geometric preflight.
4. **Mori Boundary `C0 = P cap S`:** Because `Kbar_B . C0 = 0` lies on the Mori boundary of `B`, P5 must explicitly confirm no rigid point-fibre shifted-quantization obstruction (Erratum 26) along `C0` or additional toric-flop surfaces.
