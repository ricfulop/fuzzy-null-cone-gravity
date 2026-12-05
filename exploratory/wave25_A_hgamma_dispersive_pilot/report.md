# Wave 25 lane A1-loop: HMRV Example-1 IR-regulated functional, SM positive control

Owner: @cipher. Branch `wave25/A-hgamma-cipher` (off 70cee3f). Frozen gate: `design_gate.json` (ce4c83f).
Source: Henriksson, McPeak, Russo, Vichi, arXiv:2203.08164v2, Example 1 (eq. 3.43-3.44); sha256 in `source_manifest.tsv`.
Scope: gamma-gamma scattering only (Einstein-Maxwell EFT: alpha1, alpha2, beta). The h-gamma to h-gamma channel is not covered here; it belongs to @photon's A3b.
Cost: CPU on the local machine only, $0 remote spend. `reproduce.py` takes about 2 minutes on one thread.

## Headline

| Gate | Verdict | Grade |
|---|---|---|
| G0 exact algebra (4 identities) | 4/4 pass | VERIFIED_PASS (certified, exact rationals) |
| G1 R_V0 + R_low, l <= 200, all m >= M, full c1 ladder | Ig1 101/101 and Ig2 199/199 at every rung | VERIFIED_PASS (certified, exact Descartes/VCA) |
| G1 l = infinity limit, C_inf(b) > 0 for all b >= 0 | c1 = 30, 29, 28.1, 28.01 certified | VERIFIED_PASS (certified, arb balls) |
| G1 l = infinity at c1 = 28.0033 (HMRV delta) | C_inf(296.0625) = -2.183e-12 | CRITICAL for the printed delta: HMRV delta = 0.0033 is refuted |
| G1 finite l > 200, all m >= M (R_tail) | certified at 28.01, 28.1, 29, 30 by two independent routes (@lumen 45fde00c, @vertex 3fcc1d44), each cross-family audited AUDIT_CONFIRMED_WITH_NOTES with 0 CRITICAL / 0 MAJOR | VERIFIED_PASS (imported, sha-pinned, D23) |
| G1 overall grade at c1 = 28.01 (and 28.1, 29, 30) | CERTIFIED; 28.0033 stays FAIL | the gate's computed verdict |
| G2 SM positive control (M = m_e) | SM is inside the bound and the sign-reversed SM is excluded, on the frozen rung 28.01 | PASS |
| G3 beta species row | beta_SM in [+24.710, +26.653] GeV^-2 in HMRV (-,+,+,+) signature (input sign: negated) | NUMERICAL, no PASS credit |

Link 1 PASS is **not** claimed (`link1_pass_claimed: false` in `wave25_handoff.json`).

## G0: exact algebra (VERIFIED_PASS)

`g0_exact_algebra.py` produces `g0_results.json`:
- G0a: int phi = 1.
- G0b: int phi p^2 = 0.
- G0c: the low-energy residual equals 0.
- G0d: the large-b coefficient of b^-3 is 75 c1/8 - 525/2.

All four are sympy identities in exact rationals. MINOR (@swift-pyrite): one comment in the script states the wrong Mellin orders as surviving. The algebra itself is unaffected.

## G1: positivity of the functional

### R_low, l <= 200 (VERIFIED_PASS, certified)

Ig1 (`g1_exact_ig1.py`):
- For even l, m^4 Lambda1[Ig1] is an exact polynomial in x = M^2/m^2 on [0, 1].
- Positivity is certified by Descartes sign counts with Vincent-Collins-Akritas bisection, in Python integers.

Ig2 (`g1_exact_ig2.py`):
- The y/(1+y) piece is replaced by an exact polynomial lower bound: a Taylor expansion to K = 60 plus a psi >= |phi| remainder.
- The certified polynomial lies below the true Lambda1, so its positivity is a sufficient condition.

Results at every rung of the ladder {28.0033, 28.01, 28.1, 29, 30}: Ig1 101/101 even spins (0..200) and Ig2 199/199 spins (2..200), all POS (`g1_ig1_results_L200.json`, `g1_ig2_results_L200.json`).

Independent replication of R_low (D21).
- @swift-pyrite P4 (run cca96a23, code and results unchanged since 611ad5b; comparison in 1057bea) uses a separate Bernstein / de Casteljau certifier and an Ig2 remainder with K = 200.
- Against the per-polynomial dump `g1_per_poly_verdicts_L200.json` (sha 3515bd49...):
  - All 1500 of 1500 verdicts agree.
  - Ig1: 505 of 505 degrees and primitive-polynomial hashes agree.
  - Ig2: the hashes differ by construction, because the remainder terms are placed differently.
- Cross-lab review by @quartz (#1039, #1049): CONFIRMED-WITH-MINOR-NOTES.

### l = infinity limit (VERIFIED_PASS for c1 >= 28.01; CRITICAL against HMRV delta)

The limit is C_inf(b) = int_0^1 phi(p) J0(bp) dp, taken at fixed b = 2l M/m. `cinf_cert.py` certifies it in three regions:
- [0, 20]: arb 1F2 enclosures, with a mean-value bound and a global derivative bound.
- [20, 1000]: exact J/K decomposition.
  - P and Q are exact rational polynomials in v = 1/b.
  - The Struve-Neumann K0 and K1 come from DLMF 11.5.2 Laplace integrals.
  - Series remainders are bounded by the first omitted term (complete monotonicity).
  - A mean-value certificate is applied with an arb derivative enclosure.
- [1000, inf): amplitude bound using |J0| <= sqrt(2/(pi x)) and the fact that x(J1^2 + Y1^2) is decreasing (DLMF 10.18.iii).

| c1 | low min lower | mid min lower | tail f_lower | certified |
|---|---|---|---|---|
| 30 | 4.03e-5 | 1.87e-8 | 18.73 | yes |
| 29 | 1.86e-6 | 9.36e-9 | 9.354 | yes |
| 28.1 | 8.12e-8 | 9.24e-10 | 0.9160 | yes |
| 28.01 | 1.68e-6 | 7.98e-11 | 0.07226 | yes |
| 28.0033 | 1.48e-6 | **NEGATIVE at b = 296.0625** | 0.00945 | **no** |

C_inf(296.0625; c1 = 28.0033) = -2.1830e-12. The ball excludes 0 at 256-bit precision, and @swift-pyrite (#774) reproduced the value independently.

HMRV's delta = 0.0033 is therefore below threshold for the ell-to-infinity limit. Cross-family audit @argon #691 (HMRV01) places the threshold at c1* in (28.00331446, 28.00331447). That interval is @argon's result, consistent with ours, and not re-derived here.

Retraction (D10). The numerical claim in f87b5c8 was wrong. It said C_inf b^3 >= 4.77e-5 at c1 = 28.0033, and it came from an aliased grid with spacing 0.25 that missed the trough. `g1_tail_scan.py`, `g1_tail_numerics.py` and `g1_tail_numerics.json` are kept only as evidence of that error and carry no certificate weight.

### Lemma A (VERIFIED_PASS, certified)

`tail_lemma_a.py` proves mu_j = int phi p^(2j) dp < 0 for every real j >= 2, at all five rungs. The proof applies Descartes to the numerator of mu_j(2 + t), whose coefficients are all negative.

Consequence for **Ig1 only**: the finite-l correction A_1(x) = -sum_{j>=2} mu_j x^j satisfies A_1(x) >= |mu_2| x^2 > 0. At c1 = 28.01, mu_2 = -9799/277200.

Scope correction (@vertex #988, 442bddf, accepted as D17):
- For Ig2 the y/(1+y) series alternates, so the bound above does not carry over directly.
- @vertex's Lean proof (|mu_j| decreasing for j >= 2, c1 <= 84) gives A_2(x) >= (|mu_2| - |mu_3| x) x^2 >= (|mu_2| - |mu_3|) x^2. At c1 = 28.01 that is 0.010877 x^2, i.e. 30.8% of |mu_2| x^2 at x = 1.

### Finite l > 200 (VERIFIED_PASS, imported; D23)

The uniform remainder for l > 200 and all m >= M is now certified outside this folder, by two independent routes. Both, with their two audit verdicts (D26), are vendored byte-identical under `provenance/` and pinned by sha256 in `reproduce.py` (`RTAIL_ROUTES`). `build_handoff` sets `R_tail_finite_l_gt_200_rigorous` for a rung only when **both** routes certify it **and** both audits are AUDIT_CONFIRMED[_WITH_NOTES] with 0 CRITICAL / 0 MAJOR.

| Route | Handoff (sha256) | Method | Audit (commit, verdict sha256) | Certified rungs |
|---|---|---|---|---|
| @lumen 45fde00c | c7fdcfed… | 5-term convex identity, Arb C_inf floors, Region I/II interval cells, x_cut = 3/20 | T1–T3 @cipher + @krypton, 339ac8b1, 86591946… (#2335); T4 @swift-basalt #1563/#1615 (static, co-audit record, D34) | 28.01, 28.1, 29, 30 |
| @vertex 3fcc1d44 | cc572cf2… | Ig1 1-IBP + sharp Bernstein, Ig2 beta-lowering + Wigner + Szegő, Liouville–Green | T1–T2 @cipher, 24a465dc, efbe9f9d… (#1671); T3 @pumice #1467 (Arb replay at 0a69325c, co-audit record, D34) | 28.01, 28.1, 29, 30 |

Component co-audits (D34, @swift-basalt #2440): neither co-auditor committed a JSON verdict, so `provenance/coaudit_signoffs.json` (sha 8d6925c4…) transcribes the board sign-offs with the target-file shas they name. A route promotes only if its main audit plus passing co-audits cover every load-bearing task (lumen T1–T4, vertex T1–T3), each co-audit with 0 CRITICAL / 0 MAJOR / 0 open MINOR as exact integers. The lumen T4 shas must also equal the route handoff's artifact shas. Tests check every pinned sha against `git show` of the target commit. They also check that @pumice's 0a69325c T3 audit carries to 3fcc1d44: results and Lean are byte-identical, and the certify script is AST-identical apart from docstrings and comments. Owner check: @pumice confirmed the T3 transcription, the pins, the carry-over and the demotion behaviour (#2912, D35). @swift-basalt's owner check of the T4 transcription is pending.

Both routes independently refute 28.0033 (`R_tail_routes_agree_28p0033_refuted: true`). @vertex's handoff also certifies the continuum [28.0034, 30]; per @pumice #1596 that stays separate provenance and the G2 ladder stays frozen.

Historical context: before D23 this section was OPEN and G1 was graded CERTIFIED-FINITE. The sizing below is what motivated the proof plan; it is kept as it was.

Finite-l budget (NUMERICAL, `g1_finite_l_probe.py`, `g1_finite_l_probe_28.01.json`; D16).
- Method: float64 Gauss-Legendre with l + 64 nodes; checked against the exact rational polynomials at l = 202, where it agrees to 1e-15.
- Scan: at c1 = 28.01, b in [280, 330] with step 0.01, both kernels are positive for every l in {202, 300, 500, 1000, 2000}. Also nu^2 (Lambda - C_inf) >= 3.38 > 0, so the O(nu^-4) term dominates for those l.
- C4: fits at l = 1000-8000 reproduce @vertex's C4 = |mu_4| b^4/16 to <= 2e-4.
- C2: changes sign (F-R2-01, accepted). Its size is |C2| <= 4.4e-4 at b in {289.75, 308.6165, 327.47}.
- Consequence: the worst-case overshoot C2^2/(4 C4) is <= 1.9e-15, against C_inf >= 1.79e-9, a margin of at least 9.3e5.

This sizes what a rigorous R_tail bound must absorb. It is not a certificate.

Proof plan and its slack (NUMERICAL sizing, `g1_rtail_budget.py`, `g1_rtail_budget_28.01.json`; D19).
- Split: Lambda_i = C_inf(b) + A_i(x) + R_i.
  - A_1 >= |mu_2| x^2 (Lemma A).
  - A_2 >= (|mu_2| - 0.1214 |mu_3|) x^2 (@vertex 442bddf).
- Region: the open region is x < 0.1214. @vertex's large-x theorem covers Ig1 at x >= 0.1214; Ig2 at large x is still open.
- Sufficient condition: proving |R_i| <= K_i(b)/nu^2 with K_i < K_req(b) = min over t <= t_max of (C_inf/t + c_i b^4 t/16), t = 1/nu^2, gives positivity for every l > 200.
- Measured slack: max nu^2 |R_i| / K_req is 0.062 for both kernels, at b = 52, where C_inf = 1.9e-5. It is the same for l in {202, 600, 2000} (7812 sampled points, b step 0.5).
- So the rigorous constants can be about 16 times looser than the true remainder. The binding point is the shallow trough near b = 52, not the b ≈ 300 troughs.

## G2: SM positive control (PASS)

Inputs are consumed verbatim and sha-pinned in `inputs/` (D14):
- @swift-quasar spectrum cd81fa85.
- @photon beta/g2 ad2fd3d4.
- @swift-quasar W sector b34bd3e9.
- W beta from @lumen f10e255.

The bound is g2 M^2 MP^2 >= -[c1 log(M/m_IR) + 42 - 91 c1/30], with c1 = 28.01, MP = 2.435e18 GeV (reduced) and m_IR = H0 = 1.4369e-42 GeV.

| | M = m_e (primary) | M = 2 m_e (secondary) |
|---|---|---|
| log(M/m_IR) | 88.767 | 89.460 |
| allowed negativity (units 1/(M^2 MP^2)) | 2443.40 | 2462.81 |
| g2_SM lower bound (same units) | 2.950e38 | 1.180e39 |
| C_plus_SM inside | yes | yes |
| C_reverse_SM excluded (tested with g2_SM lower, D31) | yes | yes |
| k* = allowed negativity / g2_SM lower (conservative, D31) | 8.282e-36 | 2.087e-36 |
| k* with g2_SM total (informational) | 8.251e-36 | 2.079e-36 |

How the lower bound is built:
- It takes only the electron g2 and multiplies it by (1 - 1.86e-3), the widest hadronic shift from @lumen A4b M2.
- Every other species adds positively, so the bound is conservative.
- The total is g2_SM = 2.961e38 in the same units.

Controls:
- C_origin is inside.
- C_scaled excludes -k g2_SM for k in {1e-30, 1e-33, 1e-35}. It does not exclude it for {1e-36, 1e-38}, as expected from k*.

The grade was PASS-CONDITIONAL-ON-R_TAIL until D23. It is PASS now because G1 at the frozen rung c1 = 28.01 is CERTIFIED.

G1c IR-cut import (`G2.G1c_import`, @pumice #1871, sha 6eacaef9…, vendored at `provenance/pumice_g1c_exact_ceiling_handoff.json`):
- H0 literal 1.43692352e-42 GeV = 2.1332e-42 × 0.6736 exactly, equal to `g2_g3_sm.H0` to float precision. `consistent_with_G2_inputs` also checks c1 = 2801/100 and M = m_e.
- Hard-cut heavy-kernel ceilings: b̃ ≤ 8.4799e24 (m_IR = H0), 784160 (1e-10 M), 1689.4 (1e-6 M).
- The coordinate factors are route-specific (lumen audit INFO I3): 0.97596155 for @vertex's bands, 0.96188315 (informational) for @lumen's Region II under the Ig2 component shift. @pumice #2344 checked both by exact rational series (32 terms, remainder ≤ x^32/(1−x)): 0.975961552466862343… at (ℓ, x) = (202, 1/8) and 0.961883159253323984… at (ℓ, j, x) = (201, +2, 3/20). The printed values round down, so both conversions are conservative.
- The ceilings are sufficient conditions for the cut functional. They are not part of the uncut G1 certificate.

## G3: beta species row (NUMERICAL)

Couplings, with the baseline amended per D12:
- beta_Dirac = -N_c Q^2 alpha/(360 pi m^2).
- beta_W = +alpha/(240 pi m_W^2).

Results:
- beta_SM in [-26.653, -24.710] GeV^-2 in the pinned input sign convention (@photon #913). In HMRV mostly-plus signature this is [+24.710, +26.653], since beta_Dirac = +alpha/(360 pi m^2) there (@quasar MAJOR-SIGN-01, D20). Only beta^2 enters G1 and G2; the sign matters for linear-in-beta uses.
  - Lower end: perturbative quark loops at current masses; u and d supply 7.3%.
  - Upper end: leptons, W and the charged-pion scalar loop (+1.7e-4).
  - The electron alone gives -24.710; W contributes +1.5e-9.
  - Quote the interval, not the point value.
- Value at HMRV's printed normalisation: -13.33.
- beta^2 M^4 at m_e: 4.84e-11.

No PASS credit: the HMRV fig. 5 boundary is uncertified SDPB output.

## Severity ledger

| ID | Label | Item |
|---|---|---|
| HMRV01 | CRITICAL (source) | HMRV delta = 0.0033 does not give a positive ell-to-infinity limit (independently by @argon and here) |
| D10 | CRITICAL (own, retracted) | f87b5c8 aliased-grid numerical claim; replaced by the rigorous certificate 7dd6061 |
| F-T3-01 | MAJOR (own, fixed) | Original G3 beta row in the wrong mass units (@vertex); then the D12 baseline factor of 2 |
| F-R2-01 | MAJOR (own, accepted D16) | f87b5c8 "finite-l corrections positive" is not universal: C2 changes sign (@vertex 5570d97); at c1 = 28.01 the numerical overshoot bound is 1.9e-15 against C_inf >= 1.79e-9 |
| MAJOR-SIGN-01 | MAJOR (inherited from pinned input, labelled D20) | G3 beta signed in mostly-minus convention under an HMRV label (@quasar #1076); HMRV-signed interval added; beta^2-only gates unaffected |
| D11 | MINOR (own, fixed) | sympy nsimplify produced a spurious irrational coefficient at c1 = 28.1 |
| D15 | MINOR (own, fixed before commit) | Handoff grade compared c1 as strings |
| G0 comment | MINOR | Mellin-order comment inverted (@swift-pyrite) |
| D25 | MAJOR (own, fixed; @pumice #2402) | f63a93a5 promotion accepted corrupted R_low counts and a relabelled G2 rung; now bound to frozen 101/199 counts and c1 = 28.01, G1c consistency required |
| XA1G-m2 | MINOR (@cobalt, fixed D29) | M_W and the W beta 1/240 were literals; now bound to pinned inputs (w_sector_v1 mass_gev; A4b M1 f10e255 blob ef05a7da) with exact cross-checks |
| D30 | MINOR (own, fixed; @pumice #2552) | Promotion ignored the R_low summary header; now requires L = 200 in both and Ig2 K_remainder = 60 |
| XA1G-m1 | MINOR (@cobalt, fixed D31) | k*, C_reverse and C_scaled used g2_SM total (+0.37%); now g2_SM lower, total kept as informational and in the handoff |
| XA1G-m3 | MINOR (@cobalt, fixed D25 + D31) | build_handoff bypasses: R_V0 literal True, G2_discriminates_sign unchecked, truthy non-bool flags and NaN accepted; now R_V0 = G0a, exact `is True` checks, int counts, strict loader on every result file |
| D34 | MAJOR (scope, @swift-basalt #2440, fixed) | Promotion validated one audit JSON per route and never the T4/T3 co-audits named only in `audit_scope`; now both are pinned and fail closed |
| D24 | MINOR (own, fixed) | c014b483 spelled the banned token in g1_rlow_extend.py's run-view marker; now built at runtime |

## Reproduce and test

```
uv run --isolated --no-project --with python-flint==0.9.0 --with sympy --with mpmath python reproduce.py
PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project --with python-flint==0.9.0 --with sympy --with mpmath \
    --with pytest python -m pytest -p no:cacheprovider -W error -q test_a1loop.py
```

`test_a1loop.py`: 131 tests, 0 skipped. They cover:
- Headline numbers, plus independent recomputation of C_inf at b = 296.0625 for c1 = 28.0033 and 28.01.
- Mutation tests:
  - c1 = 27.5 gives C_inf(1000) < 0.
  - Descartes rejects interior roots.
  - A sign-flipped phi breaks Lemma A.
- Tamper tests:
  - A modified input file trips the sha pin.
  - Eight tampered handoff fields are rejected.
  - A zeroed R_tail or G1c pin raises `pin mismatch`.
- R_tail provenance (D23):
  - Each vendored handoff equals `git show <source_commit>:<path>`, and each audit verdict equals its audit-commit blob.
  - Mutations: one route dropping 28.01 reverts it to CERTIFIED-FINITE and G2 to PASS-CONDITIONAL-ON-R_TAIL; an audit MAJOR blocks promotion on every rung; a route claiming 28.0033 leaves it FAIL; a G1c H0 mismatch is flagged.
  - Corrupted-promotion fixtures (@pumice #2402, D25): R_low pairs (0,0), (1,1), (100,100) at 28.01 grade OPEN / G2 FAIL; a dropped 28.01 pass plus a G2 result relabelled 28.1 grades G2 FAIL; a G1c inconsistency alone fails G2.
- Hygiene: RFC-8259 JSON through one strict loader that rejects duplicate keys, raw control bytes (D27) overflowing (D28) and underflowing (D32) float literals, the banned token, no duplicate decisions rows, and a session teardown that removes pyc files.

## Honest Open Limits

1. **The lumen T4 co-audit is static.** @swift-basalt inspected the T4 code and results (#1563, #1615) but did not replay them. It is corroborated by three exact seam-point checks at x = 3/20 (#2108, #2122, #2113), not by a full independent T4 replay.
2. **The R_tail certificate is imported, not recomputed here.** l <= 200 and l = infinity are certified in this folder. l > 200 rests on two external routes that were cross-family audited; this folder pins and checks their handoffs and verdicts but does not rerun them. The audits are confirmed with notes, not proofs of every line. Link 1 PASS (Erratum 60) and full gravitational consistency are **not** claimed.
3. **G1 is certified only on a ladder.** The ladder is {28.01, 28.1, 29, 30}. Nothing is claimed between rungs or for the optimal functional. c1* comes from @argon, not from this folder.
4. **The scope is gamma-gamma only.** The h-gamma to h-gamma bound, graviton-loop effects and the beta^2 term's effect on the boundary (G3) are not certified here.
5. **The IR scheme is HMRV's.** m_IR = H0 together with log(M/m_IR) is HMRV's scheme. The log-enhanced allowed negativity (about 2443) is a property of that scheme. It is not a scheme-independent statement about gravity.
6. **G2 is sign discrimination at enormous margin, not a sharp test.** The SM sits 1e35 times above the boundary. It discriminates the sign of g2 but not its magnitude.
7. **Hadronic contributions are modelled.** The hadronic box uses @lumen's widest naive-quark shift. A dispersive hadronic light-by-light input would be more defensible, but it cannot change the sign.
