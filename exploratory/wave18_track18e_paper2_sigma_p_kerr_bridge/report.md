# Wave 18 Track 18E: the Kerr wall response from Paper II's projected self-energy

**Verdict: GO_DEGENERATE.** Paper II's Σ_P has an exactly zero dissipative density on every Kerr port band, so γ_ℓm = 0 for (2,2), (2,1) and (3,3). This holds for every Q_* > Q_c ≤ 3.7e-80 and every B_ext, N and g. The resulting wall is lossless (|R_w| = 1) and fails the erratum-15 gain screen in all 6 event-channel pairs, so Σ_P yields no admissible derived echo. **Recommendation: KILL** the derived-echo line. This is a recommendation; the decision belongs to the orchestrator.

- Branch: `research/wave18-track18e-paper2-sigma-p-kerr-bridge-2026-12-03`, from `35f67a9beda43ede9f3e26620517ffbb4a975e1b` (quarantine check `git merge-base --is-ancestor c3c4dca HEAD` exits 1).
- Everything here is reproduced by `python3 reproduce.py` on local CPU in about 2.6 minutes (158 s at a 1-minute load near 20). Tests: `test_track18e.py`. Lean: `lean/Track18E.lean`. Handoff: `wave19_handoff.json`.
- Regulator scope (erratum 8):
  - The projector P_{N,B} = 1_[0,B](Q̂_N) is Paper II's occupation-budget regulator, a bootstrap truncation. It is not Paper I's nonlinear regulator, and nothing here equates them.
  - Every statement concerns Paper II's finite interacting Wigner-6j probe sector and its stated limits. None of it is a statement about full gravitational consistency.

## Per-task verdicts

| Task | Verdict | Key numbers |
|---|---|---|
| T1 reproduce Paper II | **REPRODUCED** (VERIFIED_PASS) | n_ext = 2497. ‖Σ_P(E0)‖ = 0.1604771169 / 0.1321015675 / 0.0252588584 at B = 6 / 14 / 24 (published 0.1605 / 0.1321 / 0.0253). Missed shift 0.1586897313 / 0.1304164396 (published 0.1587 / 0.1304). Bounds 0.7334 / 0.2092 / 0.0265. Max resolvent-identity error 1.21e-14 over the 10 budgets. The copied and independent routes differ by ≤ 3.6e-15 |
| T2 fix g | **g FREE** (OPEN) | Paper II fixes only g = c_g κ/R = c_g 4√2 π s^(-1/2); c_g is not derived. g = 0.08 corresponds to s = 49348 c_g². Recorded as D05 before T3 |
| T3 dissipative density | **−Im Σ_P(ν+i0) = 0 for every ν < edge(B), edge(B) > B** (VERIFIED_PASS) | edge = 6.5 for B ≤ 6; 8.4167, 10.1, 14.125, 18.0556, 24.0152 at B = 8, 10, 14, 18, 24. Lorentzian port maximum ∝ ε (6.32e-11 at ε = 1e-10, B = 6). The box kernel gives exactly 0 in every configuration. Three implementations agree to ≤ 4.7e-14 |
| T4 Kerr port | **γ_ℓm = 0, C = 0 (Drude), all three channels, both events, all spins** (VERIFIED_PASS, conditional on C1–C4) | log10 s = 80.556 / 80.936. Port bands in cost units: ν_max ≤ 11.34 under the geometric maps, so B = sQ_* lies above them for Q_* > 3.7e-80. Spin scan of 18 spins across the critical bracket (0.748, 0.7495): γ = 0 below, inside and above it |
| T5 go/no-go | **GO_DEGENERATE** (γ = 0 is finite as B_ext → ∞ and independent of Q_* for Q_* > Q_c) | Toy sweep of 1944 evaluations: 0 violations of the rule "zero ⇔ z_max + w < edge". B_ext spread 1.1e-16. The Q_* dependence is a single step, located by B = sQ_* (tex 78) and s = πR²/ℓ_P² (tex 67) |
| T6 template | **Produced, not injectable**: lossless wall, gain screen FAIL 6/6 (MAJOR) | Passivity PASS, causality PASS, classical null R = 0 PASS. sup\|L\| = b = 1.00117 / 1.0000025 / 1.0000209 (GW150914 2,2 / 2,1 / 3,3) and 1.00531 / 1.0000063 / 1.000162 (GW190519). Not among the 64 robust rows; same class as the 24 gain-flagged exclusions |

**Severity tally:** CRITICAL 0, MAJOR 2, MINOR 4, VERIFIED_PASS 6, OPEN 5.

## Findings

| ID | Label | Finding |
|---|---|---|
| F1 | VERIFIED_PASS | Paper II's interacting sector is reproduced exactly by two routes: the byte-identical copied script, and an independent exact-Racah build with 50-digit pole sums and secular roots (`data/paper2_reproduction.json`). |
| F2 | VERIFIED_PASS | Structural support theorem. QHQ is diagonal in Paper II's probe-pair model, with E_q = cost > B. So Σ_P(z) = \|probe⟩⟨probe\| Σ_q \|V_q\|²/(z − E_q), and its spectral measure is supported in [edge(B), B_ext], where edge(B) = min{cost > B} ≥ max(B, 6.5). It follows that −Im Σ_P(ν + i0) = 0 for every ν < edge(B), at every N, B_ext and g. |
| F3 | VERIFIED_PASS | Erratum 20 cross-check. Three implementations: A (sparse LU), B (Lanczos continued fraction) and C (exact pole sum on an independent builder). They agree to ≤ 4.7e-14 relative on Re and −Im, at the paper rule and at B_ext = 26 and 80 with the full channel rule. Builders A and C agree label by label: energies to 3.6e-15, \|V\|² to 1.4e-15. |
| F4 | VERIFIED_PASS | Port mapping (17E conventions, D11–D13). Under λ ∈ {r_+, R_A, 1/(2πT_H)} the 2,2 / 2,1 / 3,3 port bands (gain band, echo window [0.03, 2.39962], 2,2 ringdown) map to \|ν\| ≤ 11.34 cost units. Under the Tolman-blueshift stress map they reach ≤ 1.9e41. Q_c = max (E0 + λ\|k\|_max)/s = 3.74e-80 (geometric maps) and 3.12e-40 (all maps). |
| F5 | VERIFIED_PASS | Passivity and causality hold structurally. Σ_P is the Cauchy transform of a positive measure (Herglotz), so Z = i c Σ_P has Re Z ≥ 0 in the upper half-plane. On the port band Re Z = 0 exactly, giving \|R_w\| − 1 ≤ 3.3e-16 numerically. The classical null Z = 1 gives R = 0 and sup\|L\| = 0. Lean proves the Cayley facts. |
| F6 | VERIFIED_PASS | Q_* and B_ext sweeps. With B = sQ_* and Paper II's requirement Q_* > 0 (tex 78), γ_port = 0 for every Q_* > Q_c and is exactly B_ext-independent (spread 1.1e-16 over B_ext = 26 to 160). |
| M1 | MAJOR | **The Σ_P-derived wall fails the erratum-15 gain screen in 6/6 event-channel pairs.** A unimodular wall has sup\|L\| = b > 1 on the superradiant band (b from 17E; for every a > 0 by superradiance). 17E's admissible Ohmic window (γ_min, γ_max) has γ_min between 1.27e-6 (GW150914 2,1) and 2.65e-3 (GW190519 2,2) across the six pairs, so it excludes γ = 0 (Lean: `ohmic_window_excludes_zero`). The derived response coincides in class with the gain-flagged Ohmic γ = 0 and gapped family-D rows. It lies outside the 64 robust rows, whose gain margins are 0.0396 to 0.806. The 24 excluded rows have margins −0.00532 to −0.00117. The derived GW150914 / GW190519 2,2 margins, 1 − b = −0.00117 / −0.00531, coincide with them. |
| M2 | MAJOR | **Paper II's Σ_P(E0) is not uniform in B_ext once the code caps are lifted.** Under the full channel rule (2 ≤ j ≤ N−1, any k with cost ≤ B_ext): Σ_Q\|V_q\|² ∝ B_ext^2.99, Re Σ_P(E0) ∝ B_ext^2.01 (−0.179 at B_ext = 26 up to −9.42 at 160, B = 6), and the Prop.-2 bound ‖PHQ‖²/d grows with it. The published numbers belong to the capped truncation (j ≤ 6, k ≤ 19). This affects only the reactive part, the phase of R_w (0.29 → 1.75 → 2.92 rad at B_ext = 26, 60, 160), not γ. Paper II supplies no counterterm. |
| m1 | MINOR | Naming: Σ_P is Paper II's **Proposition 2** (`prop:resolvent`, tex 170–177). The brief and X17E call it "Proposition 1", but Paper II's Proposition 1 (tex 149) is the constraint Schur reduction. The object is unambiguous. |
| m2 | MINOR | n_ext = 2497 depends on the code caps 2 ≤ j1, j2 ≤ 6 and k ≤ 19 in `projection_and_constraint_defects.py`, which the tex (line 189) does not state. |
| m3 | MINOR | The ε → 0 and B_ext → ∞ limits do not commute for Lorentzian regularization: at fixed ε the port tail grows as ε B_ext^1.09. A fixed-ε reading would invent a B_ext-dependent γ. The compact box kernel has no such tail, and the verdict uses only the ε → 0 limit at fixed B_ext plus the box kernel. |
| m4 | MINOR | Above the edge the coarse-grained density is width-dependent (pure-point measure). Gaussian max/min over 8 < ν < 58 grows from 322 at w = 0.5 to 1.35e25 at w = 0.02 (full rule, B_ext = 120, B = 6). In the toy regime where a port window overlaps the edge, γ depends on w (0.053 / 0.106 / 0.337 for w = 0.5 / 0.1 / 0.02). Neither is reachable physically, since B ~ 1e80. |
| O1 | OPEN | c_g in g = c_g κ/R is not derived (Paper II's 25-monomial Bondi–Sachs cubic action is not projected onto this channel). The verdict uses only g-independent quantities: every scan scales as g². |
| O2 | OPEN | The finite-temperature (KMS at T_H) Lehmann response of the retained sector PHP is outside Σ_P. Paper II's toy Fock space (probe plus pairs) cannot host it. Boltzmann estimate e^{−E0/(λT_H)} = e^{−6π} ≈ 6.5e-9 for the probe under the modular map (not a certified bound). |
| O3 | OPEN | The reactive part (Re Σ_P, the phase of R_w) has no Paper II normalization (see M2). |
| O4 | OPEN | Paper II gives no map from cost units to Kerr frequency. The verdict holds for any λ with E0 + λ·max\|k\| < sQ_*. That covers every geometric map for Q_* > 3.7e-80, and the blueshift-stress map for Q_* > 3.1e-40. |
| O5 | OPEN | The probe-port coupling normalization c(ν) > 0 is not fixed. Only the zero set of −Im Σ_P enters the verdict, so c(ν) cannot change it. |

## Reading the pre-registered criterion

X17E's criterion, verbatim from `wave18_handoff.md` at 7ad0669 (lines 25 and 27). The JSON copy, `inputs/wave18_handoff_7ad0669.json` (`go_no_go`), words it slightly differently with the same content.
- **Go:** γ is finite as B_ext → ∞ and independent of Q_*, up to a power that a Paper II relation fixes.
- **No-go:** γ depends on Q_* or B_ext, and no Paper II equation fixes them. In that case, retire the derived-echo line.

Measured: γ_ℓm = 0 exactly.
- It is finite and B_ext-independent (structural; numerically spread 1.1e-16).
- It is independent of Q_* for all Q_* > Q_c (power 0).
- The single Q_* step at Q_c is fixed by three Paper II relations:
  - B(s) = sQ_* with Q_* > 0 (tex 78);
  - s = πR²/ℓ_P² (tex 67);
  - Proposition 2's analyticity of Σ_P off spec(QHQ) (tex 176).

The Go clause is therefore met, but with γ = 0. That is the lossless wall erratum 15 already excludes, hence **GO_DEGENERATE** (D20). Reading it as NO-GO, because no admissible echo results, gives the same recommendation.

Relation to erratum 21:
- "No derived echo" was CONDITIONAL on Σ_P. Σ_P is now computed, and the condition resolves to no derived echo from Σ_P, under C1–C4 of the handoff.
- γ = 0 is trivially invariant under F ↦ uF, so the scaling theorem's scope restriction no longer leaves room for a Σ_P-derived echo.
- No event count is quoted as an event property. The spin dependence is structural (γ = 0 for every a). The gain failure holds for every a > 0 by superradiance.

## Recommendation: KILL (derived-echo line)

Self-contained evidence:
1. Σ_P has zero dissipative weight below edge(B) > B (F2, Lean `boxSum_zero_below_support`, three implementations).
2. B = sQ_* ≥ 1e80·Q_* lies far above every Kerr port band for any Q_* > 3.7e-80 (F4).
3. The derived wall is therefore lossless, and every lossless wall fails the gain screen (M1, Lean `gain_screen_fails`).

The 64 robust rows, 16 thermal rows and 8 null controls are unchanged. Echo searches stay phenomenological, consistent with O33 (Gate 5's falsifier weight on w(z)/BAO).

**Decisive Wave 19 bridge computation:**
- Derive c_g from Paper II's Bondi–Sachs cubic action.
- Compute the finite-temperature (KMS at T_H) response of the retained sector PHP on the multi-graviton Fock space at growing (N, B = sQ_*).
- The derived-echo line can reopen only if that response has nonzero coarse-grained dissipative weight at the port frequencies, with a Paper-II-fixed normalization. That object lies outside Σ_P.

## Definition-of-Done gates

- **Gate 4** (non-perturbative UV or causal-diamond bridge), diamond branch: moved, negatively. Wave 16 left R(ω) as a non-unique family needing γ_ℓm. This track shows Paper II's Σ_P fixes γ_ℓm = 0 uniquely (up to the undetermined reactive phase, M2), and that this value is inadmissible. The open blocker becomes O2 together with O1.
- **Gate 5** (derived pre-registered falsifiers): no derived echo template exists. The gate stays OPEN (phenomenological), as O33 already records.
- No gate closes.

## Certified results (Lean 4.36.0, pure Init)

`lean/Track18E.lean` holds 10 theorems:
- `cost_gap_graviton` (2k·ω ≥ 6k, i.e. ω ≥ 3 for j ≥ 2, k ≥ 1);
- `cost_gap_scalar` (ω ≥ 7/2);
- `pair_threshold` (pair cost ≥ 13/2);
- `boxSum_zero_below_support`;
- `lorentz_tail`;
- `passive_iff`;
- `lossless_wall`;
- `classical_null`;
- `gain_screen_fails`;
- `ohmic_window_excludes_zero`.

Lean status:
- Compile exit 0, 0 warnings, 0 errors, no sorry, no native_decide.
- Axioms exactly {propext, Classical.choice, Quot.sound}.
- 6 of 6 live mutations rejected: gap 6k→7k, scalar 7k→8k, support lemma without the half-width, b ≥ 1, b > 0, and lossless with Re Z = 1.

Coverage:
- It covers every finite algebraic step of the verdict.
- It does not cover Wigner symbols, the Feshbach identity in infinite dimensions, limits, the Kerr exterior or superradiance (b > 1 is a hypothesis).

## Numerical results

![Reproduction of Paper II](figures/fig1_reproduction.png)

**Figure 1.** Paper II reproduction: ‖Σ_P(E0)‖, the missed shift and the bound against B for both routes, with the published values.

![Dissipative density](figures/fig2_dissipative_density.png)

**Figure 2.** Dissipative density.
- **(a)** −Im Σ_P(ν+iε) on the port grid (paper rule, B = 6) for ε = 1e-2, 1e-4 and 1e-6. The 2,2 gain band (areal-radius map) and the support edge 6.5 are marked. Below the edge the curve falls in proportion to ε.
- **(b)** Box-kernel coarse-grained density (w = 0.5, 0.1; full channel rule, B_ext = 120, B = 6). It is zero below the edge and width-dependent above it.

![Convergence](figures/fig3_convergence.png)

**Figure 3.** Convergence:
- **(a)** ε-linearity of the maximum below the edge of −Im Σ_P(ν+iε), for the paper rule at B = 6, 14 and 24 and the full rule at B_ext = 160.
- **(b)** B_ext growth at B = 6 of \|Re Σ_P(E0)\| (log-log slope 2.01), ‖PHQ‖² = Σ_Q\|V\|² (2.99) and S2(E0), the ε-slope of −Im Σ_P (1.09). The Lorentzian tail at fixed ε shares the 1.09 exponent.
- **(c)** N convergence of Re Σ_P(E0): relative difference 0.033 / 0.0094 / 0.0020 for N = 32 / 64 / 128 against N = 256 (B_ext = 60).

![Go/no-go sweep](figures/fig4_go_nogo.png)

**Figure 4.** Go/no-go geometry.
- **(a)** The support edge min spec(QHQ) against the toy budget B = sQ_*, with the GW150914 2,2 port windows under the three geometric maps (solid: gain band; dashed: echo window).
- **(b)** Q_c for each event-channel pair under the geometric and blueshift-stress maps, with the probe-retention threshold 3/s, on a log10 Q_* axis.
- **(c)** The maximum port frequency in cost units against remnant spin (2,2 gain band and echo window), with the critical spin and the probe cost E0 = 3 marked.

![Gain screen](figures/fig5_gain_screen.png)

**Figure 5.** Gain screen for the derived lossless wall on the 2,2 superradiant band: \|L\| − 1 = \|R_bh\| − 1 from 16E's Teukolsky grids, for (a) GW150914 and (b) GW190519_153544. sup\|L\| = 1.0011744 and 1.0053142, so the screen fails; the classical port gives L = 0. The 2,1 and 3,3 failures use 17E's barrier gains (`data/kerr_port.json`).

Data files:
- `data/paper2_reproduction.json`
- `data/dissipative_density.json`
- `data/kerr_port.json`
- `data/go_nogo.json`
- `data/lean_status.json`

The numerical claims are measured, not certified. They are:
- all reproduction values;
- implementation agreement;
- the B_ext and N exponents;
- the toy sweep;
- the barrier gains, which come from 17E's validated Teukolsky data (`inputs/`, D15). No Kerr code is run here (erratum 7).

## Handoff

`wave19_handoff.json` (schema `wave18_track18e_wave19_handoff_v1`) contains:
- the criterion, the Paper II relations used, conditions C1–C4 and per-port blocks (γ, uncertainty 0, Drude C = 0, |R_w|, b, sup|L|, gain margin, passivity, causality, classical null, bank class, inject = false, Q_c);
- the reactive-part caveat and the decisive Wave 19 computation;
- `headline_sha256`.

`test_track18e.py` recomputes the headline from the data files. It fails if any serialized headline field is altered: all leaves are checked. **Usage: do not inject.**

## Honest Open Limits

- **The model is Paper II's.** H0 = Q̂_N and a probe coupled only to pairs (C1, C2) are Paper II's specification. A generator that does not commute with Q̂_N, or a QVQ coupling of size g‖QVQ‖ ≥ B − z_max, would need structure Paper II does not provide.
- **Zero temperature.** Σ_P is a zero-temperature Feshbach object. Thermal (KMS) Lehmann contributions of PHP are not computed, and the e^{−6π} figure is an estimate, not a bound (O2).
- **g, c(ν), λ and the reactive part are not fixed by Paper II** (O1, O3–O5). The verdict uses only the zero set of −Im Σ_P, which none of them can move. The template's phase is still undetermined, and Re Σ_P(E0) diverges as B_ext^2.01 under the full channel rule (M2).
- **Truncations.** The full channel rule lifts j ≤ 6 and k ≤ 19 but keeps Paper II's exclusion of scalar j1 ∈ {0, 1}, and N ≤ 256, B_ext ≤ 160. Including j1 ∈ {0, 1} would lower the pair threshold to 4.0 but cannot move the support below B.
- **Gains come from 17E/16E data.** They are reused, not recomputed: no independent Teukolsky run in this track. The general-spin gain failure rests on the superradiance theorem.
- **Bitwise reproducibility.** Two full runs give byte-identical outputs with two exceptions: the runtime field, and the trailing digits of the ~1e-14 resolvent-identity residuals, which vary with multithreaded BLAS reduction order (D24). The handoff stores that residual to 2 significant figures, so `wave19_handoff.json` and the figures are run-to-run identical.
- **Scope.** This is a finite-model computation with a Paper II regulator (erratum 8). It says nothing about Paper I's nonlinear regulator or about full gravitational consistency. A Q_* below 3.7e-80, or a frequency map with λ above about 1e79, would reopen a sliver the verdict does not cover.
