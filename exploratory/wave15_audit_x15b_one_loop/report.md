# Wave 15 Audit X15B · Track 15B one-loop IR-matched graviton positivity

Branch `research/wave15-audit-x15b-one-loop-2026-12-02` from `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. Local CPU only, \$0 remote spend. The audit rebuilds the finite-transfer moment system from scratch. It reads Track 15B, Gate 2 and Track 15A outputs only as data and imports none of their code. Every exact statement reads binary64 inputs as the dyadic rationals they denote. [Engine](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/ircore.py) · [Exact tools](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/exact.py) · [All results](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/audit_results.json)

## Executive verdict

**Headline witness grade: VALIDATED_IR_MATCHED_WITNESS.** The grade covers the finite capped moment relaxation only.

- Track 15B's 8× witnesses at \(q_0=4\times10^{-4}\) are exact. The audit's independent rebuild reproduces them, and its own exact witnesses exist at R = 8 and 10, 8× and 16×.
- The witness reference is IR-matched: \(q_0=4E^2\) with \(E=p_{\min}=0.01\).
- Feasibility at that reference survives the checks below. It does not need high spins or large impact parameters.

| Check at \(q_0=4\times10^{-4}\) | Range tested |
|---|---|
| Spin completion | uncut, J ≤ 600 |
| Paper II diamond truncation | \(b_D\ge60/M\) |
| IR resolution | \(0.001\le E\le0.012\) |
| Contact basis | 9-direction general basis |
| Cap power | \(x^{-3}\) |
| Heterotic \(g_0\) | fixed at \(2\zeta(3)+1\) |

**The \(q_0=10^{-4}\) obstruction: not physical.**

- *Converged* in the mass grid (1× to 16×), the cap power and the smearing floor.
- *Not converged* in spin support. On the uncut system it disappears once every spin through J = 130 (R = 8) or J = 150 (R = 10) is kept.
- With complete spins it survives only under the Paper II causal-diamond truncation, and only when both of these hold:
  - \(b_D<j_{0,1}/\sqrt{q_0}=2.405/\sqrt{q_0}\);
  - \(q_0/E^2\lesssim1.4\), i.e. the reference sits at the IR resolution scale.

Inside that window the audit certifies it in Lean with every ray in the file. The window is an IR-edge artifact of the regulated problem, not a constraint on the EFT.

**General full-EFT no-go: no.** Nothing here amounts to a general no-go. Every exclusion found needs two things: an impact-parameter truncation below the reference's own Bessel zero, and a reference transfer at the IR resolution. The uncut complete-spin system admits exact witnesses at every \((q_0,E)\) tested, including \(E>p_{\min}\).

| Probe | Item | Grade | Evidence (own script, run cleanly) |
|---|---|---|---|
| P1 | Born eigenvalues \(h^{(0)}_J=-2H_J\) and \(h^{(4)}_{n+4}=-H_n-H_{n+8}+(-1)^nB(8,n+1)\) | VERIFIED_PASS | exact rationals for J ≤ 40 in both channels; Legendre and \(y^8\)-Jacobi normalisations exact |
| P1 | Cut-matched interference; \(\operatorname{Im}L_x=-\pi\) on the physical rim | VERIFIED_PASS | upper-rim Im equals \(\lambda x[\ln(x/E^2)P+H_x[P]]\) to 1.0e-13 (s rim) and 1.4e-13 (u rim) |
| P1 | Endpoint scheme against the BKZ App. F one-loop GR amplitude | VERIFIED_PASS | partial-wave projections of the F.35 discontinuities equal \((\lambda x)^2(L+h_J)^2/\{2,4\}\) to ≤ 3.9e-6 at \(E=10^{-3}\), sign +1 |
| P1 | \(g_0\) induces \(H_7s\); the induced directions leave the symmetric 4-basis | VERIFIED_PASS | exact sympy; 363 s/140 |
| P1/P3 | 9-direction general contact basis | VERIFIED_PASS | \(q_0=10^{-4}\) stays infeasible (phase-I); \(4\times10^{-4}\) keeps an exact witness at 4× and 8× |
| P2 | 15B 8× witnesses exact | VERIFIED_PASS | 38/46 equalities exact, sha256 match, scalar slack 1.7e-11 |
| P2 | Rebuild equals 15B's assembled data | VERIFIED_PASS | ≤ 7.5e-14 relative on every row family at 8× and 16× |
| P2 | Audit's own exact witnesses at \(q_0=4\times10^{-4}\) | VERIFIED_PASS | R = 8, 10 at 8× and 16×; \(g_0\) from −21.8 to +4.5 |
| P3 | Deficits 0.0444104 and 0.0347074 with the 1e-9 ball | VERIFIED_PASS | own LP and 15B's separators agree with 15B to 1e-9 at 1×/4×/8×, both modes |
| P3 | 15B `Wave15.lean` | MINOR | see the Farkas section |
| P3 | Audit Lean certificate | VERIFIED_PASS | 5951 rays, every contraction computed by the kernel; 0 warnings; clean axioms; four live mutants rejected |
| P4 | 15B: the \(q_0=10^{-4}\) obstruction "survives every cutoff in [10, 500]/M" | **CRITICAL** | false with complete spins: ends at \(b_D=2.405/\sqrt{q_0}\), between 240.5 and 252.5 |
| P4/P5 | Uncut \(q_0=10^{-4}\) exclusion | MAJOR | spin-truncation artifact, matching Track 15A |
| P4 | Obstruction locus | VERIFIED_PASS | tracks \(q_0/E^2\) (≲ 1.4) together with \(b_D\sqrt{q_0}<2.405\); halving \(p_{\min}\) leaves it unchanged |
| P5 | J = 192 penalty 0.06238; 15A's 0.0607 | VERIFIED_PASS | cut-matched 0.0623809 and bare 0.0606882; 30-digit mpmath agrees to 1e-15 |
| P5 | Uncut 16× Gate 2 rule (J ≤ 192), \(q_0=10^{-4}\) | VERIFIED_PASS | exact witnesses, R = 8 and 10, both modes |
| P6 | Partial-wave normalisation and perturbativity screen | MINOR | rows match independent quadrature to 3e-10; the continuous peak exceeds the sampled one by 46%; all < 1/2 |
| P6 | \(g_0\) versus the heterotic tree \(2\zeta(3)+1\) | VERIFIED_PASS | \(g_0=3.404\) is feasible with both-channel screen 0.074; \(g_0\) is not pinned |
| P7 | Gauge line \(1/\alpha_4=4v/g_s^2\) (15B) | MAJOR | stated conventions give \(v/g_s^2\), which is 15C's tree piece |
| P3 | Cap power \(x^{-4}\) versus \(x^{-3}\) | MINOR | deficit 0.04441 → 0.04435 |

Notes on the table:
- *P1 endpoint scheme.* "Sign +1" means the u-channel projection enters with a positive sign.
- *P2 witnesses.* The spread of \(g_0\) shows that the witnesses do not pin \(g_0\).
- *P3 deficits.* 15B's separators were contracted with the audit's rebuild.
- *P5 J = 192.* 15A's 0.0607 is the bare-mode cost of a different separator, so the two numbers do not disagree.
- *P6 heterotic \(g_0\).* \(g_0\) was fixed and the other three contacts left free. \(g_0\) between −25 and 23.3 is also feasible.
- *P7 gauge line.* With 15B's coefficient, the same conventions would give \(G_N=\alpha'\alpha/2\) instead of the textbook \(\alpha'\alpha/8\).

## Probe 1 · Interference cut and Born eigenvalues

**Born eigenvalues.** The finite Einstein Born eigenvalues come from exact polynomial division of \([P_J(2y-1)-1]/(1-y)\) and \([y^7P^{(0,8)}_n(2y-1)-1]/(1-y)\). They equal \(-2H_J\) and \(-H_n-H_{n+8}+(-1)^nB(8,n+1)\) for every J ≤ 40. Examples: \(h^{(0)}_2=-3\), \(h^{(0)}_4=-25/6\), \(h^{(4)}_4=-363/140\).

**Discontinuities.** The reconstructed \(F_{\rm cut}\) has \(L_x=\ln(-x/E^2)\), with \(\operatorname{Im}L_x=-\pi\) on the physical upper rim. Its s- and u-rim discontinuities equal the optical cross term to 1e-13.

**Scheme check.** The audit transcribed the BKZ one-loop GR amplitude (arXiv:2103.12728, App. F) and dropped \(1/\epsilon\) at \(\mu=E\). It then projected both discontinuities on partial waves with the forward cut \(-t\ge E^2\). The results equal the endpoint-scheme prediction \((\lambda x)^2(L+h_J)^2/2\) (equal) and \(/4\) (opposite) to ≤ 3.9e-6 at \(E=10^{-3}\). The residual grows with J, as an \(O(E^2)\) edge term would.

So the source arc and the cut-matched dressing share one IR scheme. This is what "IR-matched" requires of the interference. The \(g_0\) running direction is exactly \(H_7s=363s/140\). All four induced directions lie outside the crossing-symmetric 4-basis, as 15B states. Adding the five general directions changes no verdict. [Probe 1](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/probe1_cut.py) · [Results](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe1.json) · [General basis](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe3_general.json)

## Probe 2 · Exact witnesses

**15B's witnesses on 15B's own data.** The audit's Fraction verifier checked 15B's 8× witnesses on 15B's assembled data:

- Every equality holds exactly: 38 rows at R = 8 and 46 at R = 10.
- Scalar slack is 1.68e-11; the PSD and cap minors are 2.3e-20.
- Equal-helicity screens are 0.0881 and 0.0796. The opposite channel adds 0.0122 and 0.0108.

**Rebuild comparison.** The audit's rebuild differs from 15B's assembly by at most 7.5e-14 relative, on every family, at 8× and 16×. 15B's weights solve the rebuild to 5e-11 in floats and become exact after a rational repair of at most 1e-6.

**The audit's own witnesses** at \(q_0=4\times10^{-4}\), E = 0.01:

| R | Grid | \(g_0\) | Screen |
|---|---|---|---|
| 8 | 8× | 4.52 | 0.080 |
| 8 | 16× | −21.76 | 0.041 |
| 10 | 8× | −6.31 | 0.024 |
| 10 | 16× | −21.45 | 0.056 |

[Probe 2](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/probe2_witness.py) · [Results](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe2.json) · [Witness R8](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/witnesses/own_R8_x8_q4.json)

## Probe 3 · Farkas deficits and Lean

**Deficit reproduction.** The audit's own restricted LP and exact projection reproduce 15B's deficits at \(q_0=10^{-4}\). The robust values (1e-9 ball) are:

| R | Mode | Deficit |
|---|---|---|
| 8 | cut-matched | 0.0444104 |
| 8 | bare | 0.0446678 |
| 10 | cut-matched | 0.0347074 |
| 10 | bare | 0.0368488 |

These match to 1e-9 at 1×, 4× and 8×. 15B's own rational separators also annihilate the rebuild's contact columns to 3e-19 and give the same deficits.

**15B's `Wave15.lean`.**
- It compiles in 46 s with 0 warnings and clean axioms. Its six no-go theorems quantify over every weight denominator and every perturbation in a 1001-unit ball. They are non-vacuous.
- Two mutants (raised cap, shrunk ball) are rejected.
- *MINOR:* each ray enters as a single precomputed contraction. The contraction and the omitted non-adverse rays are trusted from Python.

**The audit's own certificate** is `AuditX15B.lean`.

*Data:*
- The diamond-regulated, complete-spin system at \(q_0=10^{-4}\), E = 0.01, R = 8, cut-matched, 1× masses.
- Every J ≤ 600 with \(2J/\sqrt x\le100\): 5951 rays.
- Each ray carries all eleven integer row entries at scale \(10^{10}\) and a rounded-up cap.

*What the kernel checks:*
- It computes every contraction itself.
- It checks that the exact dyadic contact columns are annihilated.
- It checks the budget inequality with an 11-unit ball, which covers the 1e-9 ball plus rounding.

*What the theorem covers:* every weight denominator D ≥ 1, every data refinement T ≥ 1, every true ray and source within the ball, and every integer contact vector. Rational contact coefficients reduce to this by clearing denominators into D and T.

*Build and tests:*
- Pure `Init`. 105 s under load. 0 warnings, no `sorry`, no `native_decide`. Axioms [propext, Classical.choice, Quot.sound].
- Four mutants are compiled live from pytest, and each fails at its intended theorem: flipped source, ball raised to 5e-3, separator shifted by one unit, part budget misclaimed by one unit.
- Its certified margin is 0.0443870, against 0.0443874 on float data.

[Probe 3](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/probe3_farkas.py) · [Lean certificate](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/lean/AuditX15B.lean) · [Generic proof](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/lean/Core.lean.txt) · [Renderer](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/lean_cert.py)

## Probe 4 · The \((q_0,E)\) map on complete spins

**Setup.**
- Grid: \(q_0\in\{1,1.5,2,3,4,8\}\times10^{-4}\), \(E/M\in\{0.005,0.01,0.02\}\), \(p_{\min}=0.01\le\sqrt{q_0}\), R = 8.
- Three spin regimes:
  - Gate 2's spin rule;
  - complete spins J ≤ 600, uncut;
  - complete spins with the Paper II diamond projection \(b_D=100/M\).
- That projection is a bootstrap truncation, distinct from Paper I's nonlinear regulator.

![(q0, E) feasibility on three spin regimes](figures/irmap_complete_spin.png "R = 8, 4× masses, cut-matched. Green cells hold exact rational witnesses. Orange cells hold exact Farkas deficits.")

**Uncut complete spins.** Exact witnesses exist at every one of the 18 points at 4×, and at all 16 of the 18 8× points that finished. The 1e-4 and E = 0.02 exclusions of the truncated map disappear.

**Diamond complete spins** (4× and 8× agree to 1e-4). Every point is feasible at E = 0.005. At E = 0.01 only \(q_0=10^{-4}\) is excluded (0.04441). At E = 0.02 every reference is excluded, with deficits from 1.106 at \(10^{-4}\) to 0.0039 at \(8\times10^{-4}\).

**What the obstruction tracks.** Three controls separate the candidate scales:

| Control | Change | Result |
|---|---|---|
| E-scan (8×, Gate 2 spins) | lower E at \(q_0=10^{-4}\) | feasible for E ≤ 0.0085 (\(q_0/E^2\ge1.38\)); excluded at E = 0.01 and 0.012 |
| \(p_{\min}=0.005\), E = 0.01 | halve the smearing floor | \(q_0=10^{-4}\) still excluded with an almost unchanged deficit, 0.04432 |
| \(p_{\min}=E=0.005\) | move to a new absolute scale | excluded at \(q_0=E^2=2.5\times10^{-5}\) (0.066); feasible at \(2E^2\) and above |

So within the IR-safe smearing \(E\le p_{\min}\), the obstruction tracks \(q_0/E^2\), with boundary \((q_0/E^2)_*\in(1,1.4]\). It does not track a fixed smearing transfer.

The critical diamond cutoff tracks a fixed impact-parameter scale, the first Bessel zero of the reference factor. For \((q_0,E)=(10^{-4},0.01)\), \((2\times10^{-4},0.02)\) and \((4\times10^{-4},0.02)\), the exclusion ends between 1.00 and 1.10 times \(2.405/\sqrt{q_0}\).

**Mechanism.** In the uncut problem the rescue comes from rays with \(2J\sqrt{q_0/x}\gtrsim2.4\). For those rays \(P_J(1-2q_0/x)\approx J_0(b\sqrt{q_0})\) has changed sign, and their (2J+1)-enhanced caps pay the deficit.

**The \(E>p_{\min}\) regime.** When the smearing window extends below the IR resolution, the regulated problem gives erratic exclusions. For example, \(p_{\min}=0.005\), E = 0.01 excludes \(q_0=4\times10^{-4}\) by 0.0006. This regime is not IR-safe.

**IR-safe prescription:** \(E\le p_{\min}\) and \(q_0\ge2E^2\), plus \(b_D>2.405/\sqrt{q_0}\) whenever a diamond is imposed. 15B's \(4\times10^{-4}\) witness satisfies the first two and needs no diamond, so it is IR-matched.

[Probe 4](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/probe4_irmap.py) · [Uncut map](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe4_cmapU4.json) · [Diamond maps](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe4_cmapD8.json) · [p_min control](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe4_pminmap.json) · [Farkas scan](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe4_scan.json)

## Probe 5 · Spin support, J = 192 and the diamond cutoff

![Spin cutoff and diamond cutoff](figures/spin_and_diamond_cutoff.png "Left: uncut deficit against the spin cutoff (every J kept), R = 8, 8× masses. Right: diamond-projected deficit against the cutoff in units of 2.405/sqrt(q0).")

**Spin convergence, uncut, 8× masses, \(q_0=10^{-4}\).**
- The R = 8 deficit stays at 0.0444 through J ≤ 110. It falls to 0.0149 at J ≤ 124. From J ≤ 130 on, exact witnesses exist.
- R = 10 needs J ≤ 150; its deficit is 0.0012 at J ≤ 130.
- The worst ray at the turnover is the equal-helicity J = 120–130 state at threshold. That is where \(P_J(1-2q_0/x)\) first vanishes at \(x\approx M^2\).
- At \(q_0=4\times10^{-4}\) every spin cutoff from 96 to 600 is feasible at R = 8.

**Gate 2's own 16× rule (J ≤ 192)** gives exact witnesses at \(q_0=10^{-4}\) and \(4\times10^{-4}\) for both R and both modes, as Track 15A found.

**The J = 192 ray.** 15B's 4× separators were contracted on the audit's 16× rebuild. The worst ray is J = 192 at \(x=1.0042\), \(b=383.19\). Its penalty is 0.0623809 (cut-matched) and 0.0606882 (bare), with 30-digit mpmath agreement to 1e-15. The total adverse budget is 138, so the separators fail by far more than one ray.

**Diamond cutoffs at \(q_0=4\times10^{-4}\).** Exact witnesses exist for \(b_D\ge60\). \(b_D=45\) is phase-I infeasible and \(b_D=30\) is exactly excluded (0.0064). This settles 15B's unresolved 45/M runs.

[Probe 5](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/probe5_spin.py) · [J = 192](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe5_j192.json) · [Critical cutoff](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe5_bcrit.json) · [Diamond](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe5_diamond.json)

## Probe 6 · Perturbativity and normalisation

**Normalisation.** The contact partial-wave rows \(a_J=\lambda c_Js^{n+4}/(2(2J+1))\) match a direct Gauss–Legendre projection to 3e-10. The projection uses \(a_J=\frac1{32\pi}\int dz\,d^J(z)\,M\) with \(M=8\pi G\,s^4P\) (equal) or \(8\pi G\,u^4P\) with \(d^J_{44}\) (opposite), and \(G=\lambda\). Units are gap \(M=1\) with \(8\pi G\) stripped, the same as main's Attack 1 benchmarks.

**Perturbativity.** In the 16π convention, elastic unitarity bounds \(|{\rm Re}\,a_J|\le1/2\). Over a continuous scan \(s\in(0,1]\), every witness has max \(|a_J|\) between 0.026 and 0.126. 15B's R = 8 witness peaks at 0.126 near \(s=0.87\), between the 0.75 and 1 samples.

**Heterotic benchmark.** With \(g_0\) fixed and the other contacts free, these are all exact witnesses at \(q_0=4\times10^{-4}\), 8×, under the both-channel screen ≤ 0.25:

| \(g_0\) | Note | Screen |
|---|---|---|
| \(2\zeta(3)+1=3.404\) | heterotic tree | 0.074 |
| \(2\zeta(3)=2.404\) | Type II | 0.074 |
| 0 | | 0.075 |
| 23.27 | | 0.073 |
| −25 | | 0.082 |

15B's \(g_0\simeq23.3\) and 10.7 are feasibility examples, not predictions. The system at this order does not bound \(g_0\). The heterotic point lies inside it, and inside main's Attack 1 std island (\(g_0\le35.29\)).

[Probe 6](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/probe6_perturb.py) · [Results](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe6.json)

## Probe 7 · Gauge line

**Conventions:**
- \(2\kappa_{10}^2=(2\pi)^7\alpha'^4g_s^2\);
- the level-one heterotic relation \(\kappa_{10}^2=(\alpha'/4)g_{10}^2\);
- \(V_6=(2\pi\sqrt{\alpha'})^6v\).

**Derivation.** With these conventions sympy gives \(1/\alpha_4=v/g_s^2\) and \(G_N=\alpha'\alpha_4/8\), the textbook heterotic relation. 15C's tree piece \(v/g_s^2\) is right. 15B's \(4v/g_s^2\) is four times too large, and with the same \(\kappa_4\) it would imply \(G_N=\alpha'\alpha_4/2\).

**Windows at \(\alpha=1/25\), \(g_s<1\):**

| Gauge line | Window | Status |
|---|---|---|
| 15B, \(4v/g_s^2\) | \(0<v<6.25\) | wrong normalisation |
| Tree only, \(v/g_s^2\) | \(0<v<25\) | correct |
| 15C, with \(+6t\), \(v=3t^3\) and \(t>1\) | \(3<v<14.78858\) (\(t_*=1.7019039\)) | conditional |

The 15C window is the one to use. It is conditional on the \(6t=\tfrac12c_2(TX)\cdot J\) threshold coefficient, which this audit did not re-derive. [Probe 7](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/probe7_gauge.py) · [Results](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-audit-x15b-one-loop-2026-12-02/results/probe7.json)

## Next-wave recommendation

**IR prescription.**
- Smear only above the IR resolution: \(E\le p_{\min}\), preferably \(E\le0.85\,p_{\min}\).
- Choose \(q_0\ge2E^2\).
- Demonstrate reference independence by scanning \(q_0/E^2\in[2,16]\).
- Keep the cut-matched dressing. Its scheme agrees with the BKZ amplitude.

**Grid and spin support.**
- Use complete spin sums. Either keep every J ≤ 600, or use a uniform large-J representation that matches \(P_J(1-2q/x)\to J_0(b\sqrt q)\) onto the eikonal tail.
- Use ≥ 8× masses with 16× spot checks, and impact support beyond \(3/\sqrt{q_{0,\min}}\).
- Retire the Gate 2 anchor rule.

**Diamond truncation.**
- If the Paper II diamond is imposed, report \(b_D\sqrt{q_0}\) against 2.405.
- Label the result a bootstrap-truncation statement. It is never Paper I's regulator.

**Perturbativity.** Screen both channels on a continuous \(s\) grid.

**Genus-1 interface.** The compactification tracks must supply:
- the Z12-quotient four-graviton genus-1 finite remainder, projected onto the MHV helicity operators (the 4 symmetric plus 5 general directions) in the same endpoint scheme at \(\mu=E\), with its massless and finite-mass subtractions;
- the B−F supertrace and the light spectrum below the gap;
- the gap ratio \(M/M_{\rm osc}\) with the conversion \((M/M_{\rm osc})^{6+2n}\);
- stabilised \((g_s,t)\) on the gauge line \(1/\alpha=v/g_s^2+6t\), with the threshold coefficient derived.

## Honest Open Limits

- **Finite relaxation only.** Every statement concerns a capped moment relaxation: R = 8 or 10 Chebyshev smearings, finite mass and impact grids, and diagonal unitarity caps. Inelastic channels, the contact–contact cut, two loops and full unitarity are absent. A feasible witness is not a consistent UV completion and proves nothing about full gravitational consistency.
- **Lean scope.** The Lean certificate covers the 1× diamond relaxation. The 4× and 8× diamond results are exact-rational Python checks. The reduction from the joint SOCP to the restricted relaxation is argued and asserted in Python, not formalised.
- **Unprojected arc.** The diamond projection keeps the unprojected lower arc, as 15B notes. A causal-diamond dispersion relation would need a projected arc.
- **Phase-I verdicts are not certificates.** Some verdicts are phase-I distances only: the general basis at \(q_0=10^{-4}\), and \(b_D=45\) at \(4\times10^{-4}\).
- **Cap normalisation.** The audit derives \(x^{-3}\) from its ray normalisation, against Gate 2's \(x^{-4}\). Convention factors of 2 (identical particles, \(S=1+2ia\)) were not resolved. Both only move deficits by 0.15%.
- **Perturbativity screen.** It covers tree contact partial waves only; graviton-pole and loop partial waves are not included.
- **Heterotic comparison.** It tests \(g_0\) alone. The heterotic \(g_2,g_3,g_4\) and genus-one data were not imposed.
- **Gauge adjudication.** It rests on the stated conventions. The \(+6t\) threshold coefficient was taken from 15C.
- **Scheme check energy.** It was run at \(E=10^{-3}\), not at E = 0.01.
- **IR-unsafe regime.** The \(E>p_{\min}\) exclusions are erratic and were not resolved.
- **Incomplete runs.** The machine ran at load 35–60.
  - The truncated 8× map stopped at its 30-minute limit after 35 of 36 points.
  - The auditor stopped two runs and recorded them from their logs:
    - the 8× uncut complete-spin map, after 16 of 18 points (all feasible; E = 0.02 at \(q_0=4\) and \(8\times10^{-4}\) missing);
    - the spin scan, after 56 of 72 rows (R = 10 at \(q_0=4\times10^{-4}\) has only J ≤ 96, feasible).
