# Wave 19 Audit X19F: blind DESI DR3 BAO pre-registration, derived-falsifier inventory and GW250114 echo freeze

**One-line verdict.** 19F's freeze is clean and its prediction is correct. The frozen BAO rule is **NEAR-POWERLESS**: it rejects ΛCDM with probability $2.9\times10^{-4}$ when the Union3 C4 point is true, so it earns no Gate 5 credit as a falsifier. No inventory entry is ready, and the echo freeze is valid apart from two labeling fixes.

- **Auditor:** claude-opus-5.5, effort xhigh (cross-family). The audited work was authored by gpt-6.2-sol.
- **Audited commits:** freeze `32bc5ed9e914aef5ce9a6117e986ad224ed83d60`, tip `567343196e6643a46c98015ede4d27d5ce97ee2d`.
- **Branch:** `research/wave19-audit-x19f-dr3-bao-and-derived-falsifiers-2026-12-03`, from `35f67a9`.
- **Blinding (binding on this audit too):** no DESI DR3-or-later BAO measurement was downloaded or opened. Only release metadata (titles, ids, dates) was read.

| Task | Verdict | Key numbers |
|---|---|---|
| (a) Blinding | **CLEAN** | The freeze holds the whole rule. The tip only adds 8 files, and all 11 freeze files are byte-identical at the tip. Zero DR3 values in the folder. Zero DESI DR3-or-later titles on 2026-12-03T19:48:12Z. |
| (b) Prediction | **CONFIRMED** | Fresh CAMB: $21.998395\pm0.115196$. Planck chain: $21.996164\pm0.115239$. CAMB-free analytic: $22.005403\pm0.115019$. The rise 0.10697 → 0.11520 comes from correlations. |
| (c) Power | **NEAR-POWERLESS** | P(reject ΛCDM \| Union3) = $2.87\times10^{-4}$ (route A) and $8.9\times10^{-7}$ (route B). The likelihood ratio carried by the expected NEITHER outcome is 1.0007. Best blind addendum: 1.78% (ΛCDM rejected if Union3 is true) and 1.21% (Union3 rejected if ΛCDM is true). |
| (d) Inventory | **NONE-READY CONFIRMED** | 17 rows, 0 ready; 19 of 19 spot checks found at the cited commits. Closest entry: `cosmo` (non-phantom sign), which needs a derivation, not a cheap computation. |
| (e) Echo freeze | **VALID** | GWOSC GW250114_082203 v2 (GWTC-5.0) lists H1/L1 4,096 s strain, and the 3/3 pinned hashes match 17F. Two MINOR labels: the 76.6 SNR is GstLAL (the GWOSC headline is 78.6, MBTA), and "default" XPNR is not GWOSC's preferred PE. |
| (f) Tally and Gate 5 | **0 CRITICAL / 1 MAJOR / 4 MINOR / 18 VERIFIED_PASS / 5 OPEN** | Wave 20 Gate 5 action: carry the constraint-reduced Kerr response to an absolute GW250114 strain band, freezing every choice before solving and pre-registering a kill criterion. |

## Scope and method

Independence rules for the computations:

- No Track 19F code was imported. The frozen decision rule was rebuilt from the text of `protocol.json` at the freeze.
- 19F code ran in exactly two places: its own pytest suite, in a fresh clone at `5673431` (task 6), and its `handoff.py`, imported from a `git archive` copy for the live mutation tests.
- The quarantined commits `c3c4dca`, `a0a5f68` and `417c8be` were never read, based on or executed.

Files in this folder:

| Area | Files |
|---|---|
| Prediction | `camb_path.py`, `prediction.py`, `bao_core.py` |
| Power and addendum | `power.py`, `addendum_spec.py` |
| Blinding, inventory, echo | `audits.py` |
| 19F rerun | `hygiene_19f.py` |
| Figures | `figures.py` |
| Lean | `X19F.lean` |
| Handoff | `handoff.py` |

`reproduce.py` runs everything.

## (a) Blinding — CLEAN

**VERIFIED_PASS.** The freeze commit `32bc5ed` alone contains the complete decision rule:

- **Observable:** combined LRG3+ELG1, open bin $0.8<z<1.1$, $z_{\rm eff}=0.934$, $D_M/r_d$.
- **Routes** A and B, each with its covariance scenarios.
- **Four references:** ΛCDM and the C4 DES-SN5YR, Pantheon+ and Union3 points.
- **Cutoff and slots:** a local cutoff of 3.584693σ, with familywise α divided "by 8 (2 routes times 4 references)".
- **Five labels**, including `HOLD_INELIGIBLE`.

Commit `5673431` only adds files (8 status-A entries), and all 11 freeze files are byte-identical at the tip. See `blinding_audit.json`.

**VERIFIED_PASS.** No DR3 or later measurement value appears anywhere in the 19F folder:

- A regex scan of every text blob at the tip found 0 matches.
- The inputs are DESI DR2, the Planck 2018 archive and 17F's fits.
- `dr3_preregistration.json` is rebuilt deterministically from those hash-pinned inputs; 19F's own `test_numeric_rebuild` passes in a clean clone.

**VERIFIED_PASS.** This audit re-checked the public status independently on 2026-12-03T19:48:12Z (`tools/release_titles.py`, output `release_status_audit.json`):

- **DESI release index** (https://data.desi.lbl.gov/doc/releases/): EDR, DR1 and DR2 only. DR9 is the Legacy imaging release.
- **arXiv Atom title queries:** 8 queries returned 154 entries. The DESI labels in titles were DR1 and DR2 only, and there were zero DR3-or-later title hits.
- **"DESI DR3" in abstracts:** two papers matched (2610.20977, 2603.09973). Their titles describe a neutrino-mass method and next-generation forecasts. By policy their abstracts were not opened.
- **Raw responses** were hashed and discarded.

**MINOR (process).** The freeze is a local commit. Its author and committer dates are self-asserted, and no third-party timestamp exists. Today blinding rests on the commit preceding the release plus the recorded release checks.

- **Recommendation:** obtain an external timestamp of the freeze hash before DR3 is public, for example by publishing the SHA-256 of `dr3_preregistration.json`.
- That step needs push or publication authority, so it is the orchestrator's decision.

## (b) Prediction — CONFIRMED

**VERIFIED_PASS, numerical.** Three independent routes reproduce 19F's Planck-only $D_M(0.934)/r_d$:

| Route | Center | SD | vs 19F (21.998395 ± 0.115200) |
|---|---:|---:|---|
| Fresh CAMB 2.0.5 script, Richardson Jacobian (0.1/0.2σ) | 21.998395 | 0.115196 | center identical; SD −0.004% |
| Official Planck chain, 25,225 weighted samples, own distance integrator, chain $r_{\rm drag}$ | 21.996164 | 0.115239 | −0.019σ; SD +0.034% |
| CAMB-free analytic ($\theta_{\rm MC}$ inversion, Aubourg $r_d$) | 22.005403 | 0.115019 | +0.032% center offset from the $r_d$ fit; SD −0.16% |

Validation of the routes:

- **Distances:** the own-code $D_M$ matches the chain's CAMB $D_M(0.51, 0.61, 2.33)$ to within $3\times10^{-5}$.
- **Sound horizon and θ:** on random chain samples, $\theta_{\rm MC}$ is reproduced to $1.1\times10^{-5}$ and $r_s(z_{\rm drag})$ to $1.5\times10^{-5}$.
- **Linearity:** the chain SD (0.115239) equals the linear-regression SD (0.115238). The nonlinear residual SD is 0.00057, so linear propagation is adequate.
- **Step size:** the CAMB SD moves from 0.115200 to 0.115252 as the Jacobian step grows from 0.05σ to 0.5σ (19F quotes 0.00005135).

**Why 0.10697 became 0.11520.** The gradient is $J=\partial(D_M/r_d)/\partial(\omega_b,\omega_c,100\theta_{\rm MC})$.

1. 17F used the rounded Planck Table 2 errors (0.00015, 0.0012, 0.00031) with no correlations. That gives 0.106955 with this audit's gradient (17F: 0.106970).
2. Replacing the rounded errors with the chain's marginal SDs gives 0.105110 (−0.001845). 19F quotes 0.1051120.
3. Restoring the correlations gives 0.115196 (+0.010086). The correlations are $\omega_b$–$\omega_c$ −0.526, $\omega_b$–θ +0.388 and $\omega_c$–θ −0.343.

The variance terms are:

- $\omega_c$: 0.010529
- $\omega_c\times\theta$: +0.001562
- $\omega_b\times\omega_c$: +0.000569
- θ: 0.000492
- $\omega_b\times\theta$: +0.000091
- $\omega_b$: 0.000028

The positive $\omega_c\times\theta$ cross term (a negative correlation multiplying opposite-sign gradients) is the main reason for the increase. 19F's 0.11520 is the correct propagation; 17F's 0.10697 understated the error by 7.1%.

**VERIFIED_PASS.** Tracer, bin and $z_{\rm eff}$ match the published DESI DR2 BAO paper (arXiv 2503.14738, HTML v1–v3, hashes in `input_manifest.json`):

- **Table 3:** LRG3+ELG1, $0.8<z<1.1$, 4,540,343 redshifts, $V_{\rm eff}=14.8$ Gpc³. This matches 19F's `dr2_gpc3` = 14.8.
- **Table 4:** LRG3+ELG1 at $z_{\rm eff}=0.934$, $D_M/r_d=21.576\pm0.152$, $D_H/r_d=17.641\pm0.193$, $r=-0.416$.
- **Likelihood file:** the entry used is 21.57564 ± 0.161782, entry index 5 (0-based) of 13. 19F's MINOR m1 (0.161782 vs 0.152) is confirmed.
- **DR2 residual:** −2.1286σ against the Planck-only prediction with the likelihood error, or −2.2147σ with the Table 4 error.

**VERIFIED_PASS, numerical.** The C4 reference values at $z=0.934$ (17F best fits with $A_L$ free, from `7623682`) are:

| SN sample | Fresh CAMB | Analytic cross-check |
|---|---:|---:|
| Union3 | 21.663136 | 21.670253 (same +0.033% offset as ΛCDM) |
| DES-SN5YR | 21.670974 | — |
| Pantheon+ | 21.685646 | — |

All three match 19F. These CPL points are point hypotheses fitted with $A_L$ free. They are not a detection and not evidence of phantom physics, and every such statement must carry the $A_L$ caveat and name its SN sample.

## (c) Power — NEAR-POWERLESS

**VERIFIED_PASS, numerical (reproduction).** This audit rebuilt the frozen rule from the protocol text. Two parts of it:

- **Conditional moments:** $b=\rho\sigma_Y/\sigma_2$, $m=bx+(1-b)\hat\Theta$, $s^2=\sigma_Y^2(1-\rho^2)+(1-b)^2P$, with the max-variance envelope over the ρ band, the 0.02 kernel pad, the residual-row bound $h=0.02\sigma_Y$, and the route A hull with the Planck-only anchor.
- **Reproduction:** with 19F's Jacobian the acceptance edges match to $5.2\times10^{-11}$, and with this audit's Jacobian to $8\times10^{-6}$. All 16 outcome probabilities in 19F's forecast table agree to $10^{-9}$.

**MAJOR (19F M1 confirmed and sharpened).** The frozen rule cannot discriminate ΛCDM from the Union3 C4 CPL point.

| Route | P(reject ΛCDM \| Union3) | P(reject ΛCDM \| ΛCDM) | P(reject Union3 \| ΛCDM) | LR of NEITHER |
|---|---:|---:|---:|---:|
| A (disjoint increment) | $2.87\times10^{-4}$ | $7.3\times10^{-5}$ | $1.04\times10^{-3}$ | 1.00072 |
| B (full, DR2-conditioned) | $8.9\times10^{-7}$ | $2.7\times10^{-7}$ | $8.6\times10^{-6}$ | 1.00001 |

How to read this:

- The outcome that almost surely occurs (NEITHER_REJECTED) has the same probability under both hypotheses to within 0.07%. Observing it carries no information.
- Using the Table 4 error instead changes route A power to $2.89\times10^{-4}$.
- Route A power is flat in the assumed DR3 volume: $1.7$–$3.0\times10^{-4}$ for an increment of 0.4–4 DR2 volumes (Figure 2).
- 19F's report says "Gate 5 gains a blind prospective observational rule". The rule is prospective, but it is not a falsifier. It should be filed as a consistency check with no Gate 5 credit.

**Attribution.** The baseline is route A power when the Union3 C4 point is true. Turning off all four factors raises power from $2.87\times10^{-4}$ to 0.0635, a gain of 2.345 decades. The Shapley shares in $\log_{10}$ power are:

| Factor | Decades | Share |
|---|---:|---:|
| DR2-conditional selection guard | 1.140 | 49% |
| Eight slots | 0.812 | 35% |
| Two-sided cut | 0.269 | 11% |
| 0.02 kernel pad | 0.124 | 5% |

The waterfall (Figure 1) is:

1. Frozen rule: $2.87\times10^{-4}$.
2. Drop the guard: $5.30\times10^{-3}$.
3. Drop the pad: $7.05\times10^{-3}$.
4. One slot instead of eight: 0.0377.
5. One-sided: 0.0635.

Every step after the first is **invalid given the observed DR2 vector**. With a Planck-only null, the conditional size given DR2 is 2.46% against a nominal 0.135%.

**Most of the loss is intrinsic, not a design flaw.** In the target bin:

- **Before DR2:** the Planck ΛCDM prediction and Union3 differ by $\Delta=-0.3353$, which is 1.46 forecast SDs for route A.
- **After DR2:** conditioning on DR2's low value (−2.13σ) moves the ΛCDM latent to $21.768\pm0.061$. Only 31% of the separation survives, 0.504 SD in both routes. DR2 has already spent the information.
- **Exact scaling:** for fixed point hypotheses in one bin, the conditional separation obeys $D^2=(r-1)\Delta^2/\sigma_2^2$, where $r=V_3/V_2$. It grows only with the volume beyond DR2 (certified in Lean).
- **Assumed DR3 error:** route A is flat in volume. The best single-bin conditional test reaches only 0.45% at 3σ one-sided.

**Best blind addendum (proposal only; 19F's freeze is untouched).** The spec is `addendum_proposal.json`, with its evaluator in `addendum_spec.py`:

- **Statistic:** a DR2-conditional directional (Fisher-discriminant) test on all 13 DR2-layout entries.
- **Slots:** 2 one-sided slots at the same familywise $2\Phi(-3)$, so the cut is $z=3.000$.
- **ρ envelope:** minimum over the band [0.60, 0.85].
- **Cross-covariance:** $K(\rho)=\rho\,(C_2\#C_3)$, the matrix geometric mean, which stays PSD for every ρ < 1.
- **Systematics:** 0.1% per entry plus a coherent 0.1% scale mode, added as covariance.
- **HOLD conditions:** a layout mismatch, $|\Delta z_{\rm eff}|>0.02$, or $C_2-C_3\not\succ0$.

Its power, with Monte Carlo of 400,000 draws:

| Design | Reject ΛCDM \| Union3 | Reject Union3 \| ΛCDM | Size (ΛCDM) | D |
|---|---:|---:|---:|---:|
| **Proposed addendum** | **1.78%** (±0.02%) | **1.21%** | $5.8\times10^{-4}$ | 1.271 |
| same, ρ known (no envelope) | 3.40% | — | $1.4\times10^{-3}$ | 1.271 |
| same, worst-case aligned 0.1% bias bound | 0.34% | — | $3.5\times10^{-5}$ | 1.312 |
| 2-dof $(w_0,w_a)$ χ² on the conditional residual | 2.89% | — | $2.7\times10^{-3}$ | λ = 1.71 |
| single bin, conditional, 2 one-sided slots | 0.11% | — | $3.1\times10^{-4}$ | 0.474 |
| addendum at 2.5σ / 2.0σ (larger size) | 7.5% / 21.2% | — | $4.1\times10^{-3}$ / $2.1\times10^{-2}$ | 1.271 |

Sensitivity of the addendum:

- **True ρ:** at 0.60 the power is 3.9% and the size $1.3\times10^{-3}$, which is nominal. At 0.85 the power is 0.7%.
- **DR3 volume:** $V_3/V_2=1.4$ gives 0.4% and $V_3/V_2=2.0$ gives 4.5%.
- **Matched C4 ΛCDM point null:** 3.2%.
- **Other alternatives:** D = 1.10 for DES-SN5YR and 0.89 for Pantheon+.
- **Signal direction:** 99.2% of the ΛCDM–Union3 signal lies in the $(w_0,w_a)$ span.
- **Volume needed for D = 3** (50% power at 3σ): about 5.0 DR2-volumes of new data beyond DR2 with systematics, or 4.7 without. That is about 7× the 19F central increment.
- **Expected likelihood ratio:** the median Union3/ΛCDM ratio from the increment is only about 2.2 ($D^2/2=0.81$).

**Conclusion:** the addendum is about 60× better than the frozen rule but still weak. DR3 BAO is not a decisive Gate 5 falsifier for these references. If registered, it belongs in the consistency-check column, frozen before DR3.

## (d) Derived-prediction inventory — NONE-READY CONFIRMED

**VERIFIED_PASS.** All 17 rows of `inventory.tsv` are `ready = no`. 19F's criteria are a distinctive theory-derived observable, a normalized physical scale, a defensible total error, a specified external dataset and a predeclared discrimination threshold. These are the right three gates the brief names (normalization, total error, external data), plus a fixed test.

**VERIFIED_PASS.** All 19 spot checks were found by literal match in the cited commits (`inventory_audit.json`, with line numbers):

| Area | Checked value | Source commit |
|---|---|---|
| C5 Wilson window | Tree $g_0=0.0375643$ at $r=0.5$; witnesses VALIDATED_FINITE_ONLY | X16C `33bf4aa` |
| IKKT, X17D | SU(3) −8.46128485904, 2.36040006537, 17.9999999852; SU(4) 10.7867059753 | `8cdf148` |
| X18E bridge | Pair–triple edges 2.7397 / 2.1409 | `d6ece4d` |
| X18E bridge | Gain screen fails in 6/6 event-channel pairs | 18E `785bef6` |
| Proton decay | Pion $|\lambda'\lambda''|<3.506\times10^{-25}$ at 2 TeV (band 2.87–4.51) | X16B `dd4807d` |
| Proton decay | Kaon $2.430\times10^{-24}$ | 16B `8b739c2` |
| Proton decay | $8.403\times10^{35}$ yr benchmark | X15D `2d9ff53` |
| Proton decay | Y₃₁ ratio ≥ 11/5 | X18A `3dd2915` |
| Cosmology | $1+w\ge0$ "by construction" | X15E `47eb843` |
| Cosmology | The three C4 $(w_0,w_a,A_L)$ points | 17F `7623682` |
| Echo (19F m2) | Ranks 0.870623 and 0.987885 | X17F `ef74368` |

The proton benchmark keeps its caveats: $M_X=M_{12}$ is assumed, not derived, and Y₃₁ tree unification is excluded (erratum 22).

**MINOR.** Row `cosmo` calls the $w\ge-1$ statement a "Conditional identity". X15E's source wording is "by construction" of the 15A/15E relaxation ansatz. It is a property of an ansatz, not a derived identity.

**Closest to ready: `cosmo`, the non-phantom sign.**

- **What it already has:** it is the only class with a sign-level discriminant (a verified phantom epoch of a non-interacting component would falsify the ansatz), a frozen statistic (17F's $A_L$-free CPL comparison) and public data.
- **What is missing:** a derivation, not a cheap computation. It must show that the Paper I/II dark entropy *is* the dark-energy component, that it is non-interacting, and that its real-time law is monotone.
- **Current status of the data:** with $A_L$ free the phantom preference is only Q = 5.4 (DES-SN5YR, about 1.8σ) and 2.1 (Pantheon+, about 0.8σ). It is not a detection.
- **Cheap path:** no inexpensive computation makes any entry ready. The Kerr echo row is further away, because it lacks $c_g$ and the port normalization (erratum 23, O38 HOLD).

## (e) Echo freeze — VALID

**VERIFIED_PASS.** GWOSC event API metadata for GW250114_082203 (`inputs/`, sha256 in the manifest):

- **Catalog:** version 2 is GWTC-5.0 (version 1 was O4_Discovery_Papers). GPS 1420878141.2.
- **Strain:** eight 4,096 s products from GPS 1420877824 (H1/L1 × 4/16 kHz × gwf/hdf5). 19F's two 4 kHz HDF5 URLs appear verbatim.
- **Pipeline SNRs:** cWB 72.8, GstLAL 76.6, PyCBC 77.7, MBTA 78.6.
- **Final mass:** source-frame 62.9 M☉ in the preferred PE.

**VERIFIED_PASS.** The pinned hashes were recomputed from git objects (3/3 match):

- the bank catalog `echo_template.json` at `7ae8031`: `d0c157a7…`;
- the classification `wall_principle_handoff.json` at `37eb226`: `2443ada8…`;
- `falsifier_dossier_v2.json` at 17F `7623682`: `05cc5c99…`.

The 32/8/4/12 family is exactly the GW150914 branch of the 17E classification. The two events together give the erratum-21 totals 64/16/8/24.

**VERIFIED_PASS.** The preflight is a binding gate:

- "Freeze input hashes and run preflight before evaluating echo scores."
- "Require 0.64 <= median remnant spin <= 0.74", with HOLD and no alternate bank on failure.
- "Missing inputs, failed exchangeability, or incompatible catalogs trigger HOLD rather than substitutions."
- At least 370 independent windows (erratum 16), and `data_or_echo_statistic_access: false`.

There is no echo evidence for GW150914 or any event in this program.

**MINOR.** 19F's freeze correctly says "GWOSC catalog v2, GstLAL", but `wave20_handoff.json` carries `network_snr: 76.6` without the pipeline label, while the GWOSC headline value is 78.6 (MBTA). **Fix:** carry `snr_source` into the handoff.

**MINOR.** The operands say "v2 default C00:IMRPhenomXPNR". GWOSC marks C00:IMRPhenomXPHM-SpinTaylor as preferred; XPNR is `is_preferred: false`.

- The source-frame final masses are 62.9 (XPHM-SpinTaylor) and 62.4 (XPNR), a 0.8% difference inside the frozen ±5% mass scan. The choice is valid but the word "default" is wrong.
- **Fix:** pin the PE label and its sample-file hash at preflight.

## Task 6: Hygiene of 19F

**VERIFIED_PASS.** From a fresh clone at `5673431` with 19F's pinned environment:

- **pytest:** 13 passed, 0 failed, 0 skipped, 0 warnings.
- **Lean:** `Freeze.lean` compiles with 7 theorems, no sorry, no native_decide, and "does not depend on any axioms" for all 7. The three live Lean mutations are inside 19F's passing test.
- **Mutations:** 5 serialized fields were mutated and all 5 were caught: the prediction, the cutoff (3.584693 → 3.0), a forecast probability, the Planck σ, and the frozen reference value (the last breaks 4 tests).
- **Ancestry:** `35f67a9` is an ancestor; the quarantined commits are not.
- **Mirror:** byte-identical to the clone (`diff -r` exit 0).
- **Files:** zero control characters and zero banned-token hits in 19F's 19 files.

This audit's own test suite re-runs a live mutation of five 19F handoff fields through 19F's `check_handoff`.

## (f) Severity tally per 19F claim, and the Wave 20 Gate 5 action

| 19F claim | Audit label | Note |
|---|---|---|
| V1 release check | VERIFIED_PASS | Independent re-check. Process MINOR: no external timestamp. |
| V2 observable | VERIFIED_PASS | Matches DR2 Tables 3–4. |
| V3 prediction 21.99840 ± 0.11520 | VERIFIED_PASS | Three routes. |
| V4 CPL points | VERIFIED_PASS | $A_L$ caveat carried. |
| V5 conditioning algebra | VERIFIED_PASS | Rebuilt from text; edges to $5\times10^{-11}$. |
| V6 Bonferroni 3.584693 | VERIFIED_PASS | |
| V7 echo data | VERIFIED_PASS | Two MINOR labels (SNR pipeline, preferred PE). |
| V8 tests and Lean | VERIFIED_PASS | 13/0/0/0; 7 theorems; 5/5 mutations caught. |
| M1 forecasts | CONFIRMED and sharpened → **MAJOR** | NEAR-POWERLESS, no Gate 5 credit. |
| M2 inventory | CONFIRMED | MINOR wording in row `cosmo`. |
| m1 0.161782 vs 0.152 | CONFIRMED | Immaterial ($2.89\times10^{-4}$). |
| m2 X17F ranks | CONFIRMED | Found at `ef74368`. |
| O1 volume and overlap | AGREED | Frozen power is flat in volume. |
| O2 Wave 20 action | AGREED with additions | See below. |
| O3 open limits | AGREED | |

### Findings register

| Label | Count | Findings |
|---|---:|---|
| CRITICAL | 0 | — |
| MAJOR | 1 | The frozen BAO rule is near-powerless and should carry no Gate 5 falsifier credit. |
| MINOR | 4 | No external timestamp on the freeze. Echo handoff SNR without its pipeline label. "Default" XPNR is not GWOSC's preferred PE. The `cosmo` row's "identity" wording. |
| VERIFIED_PASS | 18 | Freeze completeness; no DR3 values; independent release check; CAMB route; chain route; analytic route; 17F→19F decomposition; DR2 table row; C4 references; frozen-rule reimplementation; Bonferroni cutoff; inventory 0/17 with 19/19 spot checks; strain products; pinned hashes; bank family; 19F pytest and Lean; 5/5 mutations; ancestry, mirror and control characters. |
| OPEN | 5 | Listed under Honest Open Limits. |

**Single most decisive Wave 20 Gate 5 action (recommendation; the orchestrator decides).** Carry Paper II's constraint-reduced Kerr retarded response through to an **absolute GW250114 strain band** under a freeze-before-solve protocol:

- Fix the mode, matching surface, $c_g$ and port normalization, and the subtraction prescription before solving.
- Pre-register a kill criterion: if the regulator-stable band lies below the 17F-calibrated sensitivity, the line yields only an upper-bound consistency statement.

This is the only inventory line that could become a theory-derived falsifier on existing public data. It is gated on Gate 1 supplying $c_g$ and the normalization (erratum 23, O38). In parallel, and at no compute cost, the orchestrator may register the multi-bin BAO addendum before DR3, explicitly as a consistency check. Runner-up line: derive the non-phantom sign (`cosmo`).

## Certified versus numerical

**Certified** (exact; Lean 4.36.0, pure Init, `X19F.lean`, 11 theorems, 0 warnings, 0 sorry; axioms ⊆ {propext, Classical.choice, Quot.sound}):

1. **Nested-increment identity.** If $br=1$, then $(1-b)^2=(r-1)\,b(1-b)$. Hence $D^2=(r-1)\Delta^2/\sigma_2^2$ for fixed point hypotheses.
2. **Slots.** $2\times4=8$, and the per-tail α of 2 one-sided slots is 8× that of 8 two-sided slots.
3. **Guard edge.** The guard's lower edge 20.980771 lies below the Planck-only anchor's lower edge (21.157), so the guard sets route A's lower edge.
4. **Union3 gap.** The Union3 conditional mean lies 3.4–3.5 forecast SDs above that edge. With the normal tails supplied as hypotheses, route A power is below $3.38\times10^{-4}$.
5. **Labels and envelope.** The outcome labels are exhaustive, and the min-over-band rule is sound and monotone in the threshold.

Five live mutations break compilation:

- $r-1\to r-2$;
- the edge 20.980771 → 21.2;
- 3.5 → 3.44 SDs;
- 8 → 7 slots;
- the tail bound $3.38\times10^{-4}\to1.4\times10^{-3}$.

The Lean does not cover the Gaussian model, CAMB or Planck propagation, the Monte Carlo, erfc, DR3 eligibility, or any physics statement.

**Numerical:** every prediction, power, attribution and Monte Carlo number above, and the echo and inventory checks (literal matches and hashes).

## Gates, handoff and reproduction

**Definition-of-Done gates:**

- **Gate 5** does not move. The audit withdraws the implied falsifier credit for the frozen BAO rule and supplies a ready-to-freeze addendum, worth at most consistency-check credit.
- **Gates 1–4** are untouched.

**Handoff:**

- `x19f_audit_handoff.json` (every leaf is checked against its sources)
- `addendum_proposal.json`
- `power_audit.json`
- `prediction_independent.json`
- `echo_audit.json`
- `inventory_audit.json`
- `blinding_audit.json`
- `hygiene_19f.json`

To reproduce, run from this folder with the thread caps OMP/OPENBLAS/MKL = 2 and TORCH = 4:

```sh
python3 -I -B reproduce.py
uv run --isolated --no-project --with camb==2.0.5 --with numpy==2.3.4 --with scipy==1.16.2 --with pytest==8.4.2 python -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

- **OPEN (DR3 layout).** DR3's likelihood layout, its $z_{\rm eff}$ values and its overlap with DR2 are unknown. The addendum's HOLD conditions may trigger. Its power assumes $V_3=\tfrac53V_2$ and a Gaussian nested-estimator model.
- **OPEN (systematics).** The addendum's 0.1% same-kernel systematic (per entry plus coherent) is assumed, not measured. Under a worst-case aligned bias bound, power drops to 0.34%.
- **OPEN (release check).** The check covers the DESI release index and indexed arXiv titles only. It cannot prove that no unpublished or unindexed DR3 result exists. Two abstracts that mention DESI DR3 were deliberately not opened.
- **OPEN (echo preflight).** The remnant-spin gate (0.64–0.74), the detector-frame mass rendering and the 370-window requirement can only be checked at preflight with PE samples and strain, which this audit did not access.
- **OPEN (DR2 error).** The cause of the DR2 likelihood-file error (0.161782) differing from Table 4 (0.152) is not identified. It is immaterial to every verdict here.
- **Scope.** The power verdict is relative to the Union3 C4 point with $A_L$ free; DES-SN5YR and Pantheon+ are closer to ΛCDM and give lower power. The phantom preference is not a detection. Paper I and Paper II regulators are distinct, and nothing here is a proof of full gravitational consistency.
