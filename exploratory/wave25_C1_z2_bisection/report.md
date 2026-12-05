# Wave 25 lane C1: genus-one Z2 bisection with split-Higgs hypercharge splitting

Author: helix (opus). Branch `wave25/helix-lane` off `origin/main` 70cee3f (c3c4dca, a0a5f68, 417c8be are not ancestors). Gates frozen at 7e6953d (P1-P4) and 74971ed (P5). Local CPU only, $0 remote spend, no push, no paper edits.

## Verdict

**OBSTRUCTED_SCOPED at P5 (algebraic G4 flux), after GO_GLOBAL_CANDIDATE at P4.**

The SU(5) x Z2 bisection model (top tau_{4,1}, Z2 = matter parity) has the following on an explicit smooth non-toric base B = Bl_{Gamma~} Bl_p P^3:
- a dP2 GUT divisor;
- a hypercharge class c = E1 - E2 in ker(iota_*);
- a split Higgs curve C_H = C1 + C2 with c.C1 = -c.C2 = -1;
- all Yukawa incidences needed for the top and down couplings.

The P5 gate needs a quantized flux with three chiral families and no net SU(5) chirality on either Higgs component. No algebraic flux on this base and top does that:
1. **Vertical flux.** The 2-dimensional transversal gauge-invariant vertical flux space maps invertibly onto (chi_H(C1), chi_H(C2)), with det -78/25. Zero Higgs chirality on both components therefore forces chi(10) = 0.
2. **Vertical flux plus the split-component flux A(C1) (BMW 1706.04616 eq. 3.10).** The solution of (chi(10), chi_H(C1), chi_H(C2)) = (3, 0, 0) is unique: (x, y, alpha) = (330, -780, -65)/1123, with chi(5bar_M) = 3 from the anomaly.
   - G4^2 = 2340/1123, so n_D3 = 549/4 - G4^2/2 has denominator 4492.
   - The hypercharge flux decouples and cannot remove the factor 1123. The point is not properly quantized.

The kill is scoped to algebraic fluxes on this base and this top. Fluxes that mix vertical and horizontal pieces in H^4(Y, Z) are not excluded (Honest Open Limits).

Tier labels: dimension-4 R-parity violation is forbidden by the exact Z2, while dimension-5 QQQL and udue are allowed (Erratum 25). No C2 or C4 PASS is claimed.

## Results by stage

| Stage | Result | Certified or numerical | Commit |
|---|---|---|---|
| P1 curve algebra | ord(f, g, Delta) = (0, 0, 5). 10 on b1 (class Kbar); Higgs b1 gamma0 - beta0 gamma1 (3Kbar + 2L - 3S); 5bar_M quartic (5Kbar - 2L - 2S); class sum 12Kbar - 5S; parent split at gamma4 = 0 | exact sympy; source cross-check against 1408.6831 eq. 4.3 and 4.4 | 2ce9daf, 74971ed |
| P2 split-Higgs lemma | Restricted curves have c-degree 0; c.C1 = -c.C2 gives N_Y = +-1. The C1 n C2 nodes are smooth resolved **I6** (corrected from I7 by @pyrite A2a), so the kill does not fire | exact | 9df384c |
| P3 dP_n screen | Option A passes n = 2..8 (4, 18, 11, 15, 16, 1, 1); Option B passes n = 3..7. The X-C1 corrections apply (below) | exact integer enumeration | 9df384c |
| P4 global base | B = Bl_{Gamma~} Bl_p P^3 with Kbar^3 = 38; S = dP2, S\|_S = -h, G\|_S = E1 + E2; b2 in \|H\| misses S, so the non-flat point is absent; gamma4 nonzero | exact ring; audit B1 VERIFIED_PASS | 774330d |
| P4b Yukawa | n_E6 = 6, n_SO12 = 10 (all on C2), C_H.M = 74, 64 SU7 points (3 on C1); E6 point on C1 by tuning; g(C2) = 41 | exact; SO12 transversality proved by audit B4 | 7675a8a |
| P5.1 fourfold ring | 16 unimodular cones; Cartan block 2C_ij; c1(Y4) pairings 0 | exact torus localization | 4d8a012 |
| P5.2 Euler number | chi(Y4) = 3294, chi/24 = 549/4; pi_*(c2 Z P) = 12 Kbar | exact (Fraction localization plus interpolation, held-out points) | e925f64 |
| P5.3 vertical flux | h11 = 8, vertical H22 rank 16, constraints rank 14, so 2 allowed fluxes. Matter surfaces as X5 complete intersections, plus an **E6 excess** of 6 E2.S.S in the Higgs surface (the anomaly fails by +-6 without it) | exact | d5fd0db |
| P5.4 split flux | A(C1) = Ha(C1) + C^-1 e_Ha . E\|_{C1} + (1/5) pi^-1(C1). Local numbers: E6 3/5, SU7 1/5, I6 node -6/5. Unique (3, 0, 0) point is not quantized (n_D3 denominator 4492) | exact given the local fibre data; the A(C_H) cross-check is engine-verified | 17f811e |

## Severity-labelled findings

- **VERIFIED_PASS (P1, A1 of X-C1):** Kodaira orders, matter loci and Z2 charges agree with 1408.6831 and X19A.
- **MAJOR, corrected (P2, X-C1 A2a):** the fibre at C1 n C2 is I6, not I7. The kill still does not fire.
- **MAJOR, open in p3 (X-C1 A2b, A2c):**
  - 153/345 Option B witnesses have Koszul h^1 > 0.
  - max(h0_C2) picks splits with zero Yukawa couplings (55/66 Option A, 201/345 Option B).
  - Jointly clean: 62/66 Option A and 177/345 Option B. The P4 dP2 witness N = [-1, 0, 0] is clean: h^1 = 0, C1.T = 1, g(C2) = 41, C2 nef.
  - p3_screen.py is not changed after freeze. The Yukawa-aware reselection is recorded here and in decisions.tsv.
- **MINOR (X-C1 A3):** the Option B cap a, b <= 6 misses 24 dP3 passes, all with h^1 >= 6.
- **MINOR (X-C1-P4 B2):** P = H - S - G is a fixed component of |gamma0|, ord_P = 1. Delta restricted to P is not identically zero, so there is no new gauge divisor. One extra forced point, q_C0, lies on the Higgs locus.
- **MAJOR, open (X-C1-P4 B4):** the Y1 tuning count is too low, because (beta0 gamma1)(q_C0) = 0 is mandatory. This changes no class number used in P5.
- **MAJOR (P5.3, own):** a complete-intersection matter-surface class can carry excess components over codimension-3 points where a fibre factor vanishes identically. Here that happens at the 6 E6 points. It is detected by the SU(5)^3 anomaly.
- **OBSTRUCTED_SCOPED (P5.3 + P5.4):** see the verdict.

## Reproduction

`python3 -B reproduce.py --check` re-runs every stage from scratch and compares the output with the committed JSON. Local wall time is about 2 minutes, single process.

## Checks

- `python3 -B -m pytest -p no:cacheprovider -W error tests/`: 14 passed, 0 failed, 0 skipped, 0 warnings. The suite has:
  - strict JSON loads and P4/P4b recompute;
  - local-number, anomaly, solution and determinant checks against the committed rows;
  - 2 Python mutation tests (wrong 10 orientation, wrong node number);
  - a tamper test that changes every leaf of handoff.json;
  - a Lean cleanliness test and 5 live Lean mutations.
  - A teardown fixture deletes `__pycache__` and `.pyc` files.
- `lean/C1Certificate.lean`: Lean 4.36.0, pure Init, 19 theorems, 0 sorry, no native_decide. Axioms are a subset of {propext, Quot.sound}. It certifies:
  - the P2 hypercharge lemma arithmetic;
  - the P4b counts;
  - the chi(Y4) divisibility facts;
  - the vertical no-go;
  - the local numbers and gauge coefficients;
  - the 3x3 determinant and solution;
  - G4^2;
  - non-integrality of n_D3 for every hypercharge square 12k^2/5 or 60k^2;
  - the half-shift parity.
- `python3 -B handoff_check.py` regenerates handoff.json from the stage outputs and file hashes, then compares.
- Independent audit of P5 parts 3-4 (@swift-pumice dffb2de, #960): AUDIT_OBSTRUCTED_SCOPED, with 24 Lean theorems and a Bezout proof of the prime-1123 denominator. Isolated replay of a203232 (@swift-pumice #1041): VERIFIED_PASS.
- Independent audit X-C1-P5a (@swift-pumice fc3e145, Chow ring with no localization) reproduces chi(Y4) = 3294, pi_*(c2) = 12 Kbar and the transversal vertical rank 2. It also finds every vertical c2.D_a.D_b even while chi/24 = 549/4, so G4 + c2/2 needs a half shift. The P5 algebraic point fails a weaker condition: n_D3 is not even in (1/2)Z.

## Honest Open Limits

1. **Mixed integral classes.** H^4(Y, Z) is not the orthogonal sum of its vertical, remainder and horizontal projections. A class with fractional vertical part and compensating horizontal part could in principle carry these chiralities with integral n_D3. Settling this needs the integral lattice and the (2,2) Hodge locus, which are not computed.
2. **Local fibre data.**
   - The I6 node number -6/5 sets the 1123 denominator. It is now checked in an explicit local chart (`p5_local_charts.py`):
     - E2 is the ODP u v = y q inside smooth Y4.
     - Ha(C1) and Ha(C2) meet cleanly along the fibre line, with excess rank 1 and degree -2.
     - Hb(C1) meets Ha(C2) transversally in one point.
     - So E2|C1 . Ha(C2) = -2 + 1 = -1, which equals the weight entry e_Ha,2 that gauge invariance requires. That is an independent consistency check.
   - On C1, g = (b1/c1)(c0 X + c1 v), so the E6 limit K is disjoint from 10b (v e0 is in the SR ideal). The factorised form holds where c1 is a unit, which includes the E6 point. At q_C0 in subcase B, c1 = 0 and the factor b1/c1 is a removable 0/0 (@swift-pumice #1041). Check 3 makes no claim there.
   - The E6 and SU7 numbers are cross-checked by the anomaly identity 1 x E6 = 3 x SU7.
   - A full global engine computation of Ha(C1)^2 (non-complete-intersection cycle) is still not done.
3. **Other bases and tops.** The obstruction is scoped to this base, the tau_{4,1} top and the split C1 = E1. Other dP_n witnesses from P3 (62 clean Option A, 177 Option B) may behave differently. The determinant structure of P5.3 recurs whenever the Higgs-component map is invertible.
4. **Not reached:** vector-like Higgs-triplet counts on C2 (genus 41), the hypercharge-flux tree coupling split (19A: 1-5%), moduli stabilization, and the C3 rank-3 Yukawa determinant.
5. **Not done:** restriction surjectivity for gamma0 is coker 4 (X-C1-P4 B2). Global gamma0 sections all contain P. This was handled by the fixed-component analysis, not by a new base.
