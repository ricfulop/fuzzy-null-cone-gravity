# Wave 23F | Kappl et al. heterotic orbifold re-vacuum

**Recommendation: KILL the 15 frozen active-invariant strata with their recorded discrete elements and prescribed matter and Higgs charges.** All 15 pass leading-order D-flatness with abelian rank eight. All 15 fail the exact component-level remnant check. The obstruction occurs before the degree-six F-term and mass screens and is independent of perturbative order.

| Task | Verdict | Evidence |
|---|---|---|
| 0 · Design and reachability | PASS | 4 recorded R runs and 11 parity runs frozen, no extension. Published masses and rank control reproduced at their historical cut. Negative fallback fails D1 as designed. |
| 1 · D1 | PASS, 15/15 | Positive rational powers of the listed hidden invariants give the Fayet–Iliopoulos charge. The invariant weight matrix has exact rank 8 on every row. |
| 1 · S1 | FAIL, 15/15 | Two nonzero hidden SU(3) baryons require different multisets of eigenphases from a single hidden rotation. |
| 2 · F1 | NOT REACHED, 15/15 | Zero witnesses pass D1 and S1. No F-term rank or vacuum is assigned to these supports. |
| 3 · M1 and M2 | NOT REACHED, 15/15 | Candidate Hessians have the same entry condition. The published control is evaluated separately. |
| 4 · C4, C3 and C1 | NOT REACHED | No qualifying light-spectrum witness. Tier B and stabilization are OPEN. |

| Finding | Severity | Result |
|---|---|---|
| F01 | CRITICAL | Invariant neutrality allows a lift of the charges on the composite operators but gives an incompatible elementary action on the two required SU(3) determinants in all 15 frozen strata. |
| F02 | VERIFIED_PASS | Exact leading-order D-flat certificates and full abelian breaking for 15/15 strata independently of the discrete-remnant condition. |
| F03 | VERIFIED_PASS | Published control reproduces abelian rank 7, Higgs rank 5 and triplet rank 3 at the historical dressing cut. |
| F04 | MAJOR | The first mass for the published triplet direction labelled 1 is at total degree 7. The degree-six rank is 2. |
| F05 | MINOR | Deleting the charged singlet n1 from z4r-8 still leaves an exact D-flat certificate of rank 8. The frozen fallback negative control drops rank from 8 to 7 and fails D1. |
| F06 | VERIFIED_PASS | The anomaly residues expected to vanish in the audit do vanish on the example lifts of the invariant constraints, including the R squares. |
| F07 | OPEN | Component strata with a listed invariant set to zero, other discrete actions, and moduli and vacuum dynamics remain outside the certified result. |
| F08 | MINOR | A Lean mutation child briefly overlapped the replacement Lean check during a restart. The overlap was about seven seconds. The orphan was terminated and the completed verification was serial. |

**CRITICAL** 1, **MAJOR** 1, **MINOR** 2, **VERIFIED_PASS** 3, **OPEN** 1.

## Frozen inputs and controls

The frozen witness lists and discrete nine-vectors were read from the two X23D JSON outputs at commit `6030ce743e0110a3a203144025da68faa69af79e`. Each list, run index and file digest is in [design_gate.json](design_gate.json). Replay checks that every success row is present. The branch starts at `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. The design commit is `24abaf6` and the control commit is `f98c9bf`.

The spectrum comes from exact mass-shell and projection arithmetic using 23D's `marked_model.py` and `mass_shell.py` at commit `591e08c949ff337291a8f61a1ec7aa08998abb38`. The model inputs and label identifiers are read by Git object from that commit. The label matching uses E.2's hidden slots in the order z, y and physical hypercharge opposite the printed column. Computed weights, their hidden representations and their space-group labels supply the certificates. They do not take the printed charges as proof. The run uses the same zero-discrete-torsion convention as the spectrum replays and finds 92 chiral irreps, 178 weights and 18 roots. The abelian hypercharge level is $5/3$.

[Kappl et al.](https://www.alphaxiv.org/abs/1012.4574) provides the marked embedding and VEV patch, especially E.3–E.5 and D.3/D.8. The pinned PDF URL is [arXiv:1012.4574v1](https://arxiv.org/pdf/1012.4574v1) and its SHA-256 is `13bac25b3cc57564a044b4f2b8a6268470f248db18bb360d5da279c1d58fd7cf`. [Lee et al.](https://www.alphaxiv.org/abs/1009.0905) gives the R-fermion and mixed-anomaly convention. [Luty and Taylor](https://www.alphaxiv.org/abs/hep-th/9506098) gives the classical holomorphic quotient and zero-moment-map representative used below. The three papers were retrieved and checked through alphaXiv.

The published mass control enumerates sorted dressings by meet-in-the-middle charge matching. It requires vanishing full gauge weight, twist sum zero, three doubled plane charges summing to $(2,2,2)$ modulo 4, and vanishing net localization for some representative of each free orbit. Hidden gauge contractions use Kronecker and Levi-Civita tensors and are restricted to the marked nonzero components. All enumerated states in the control have zero left-moving oscillator excitations. These are generic ranks under the stated selection-rule model. Worldsheet correlator magnitudes or additional cancellations are outside this control. A maximum matching bounds the rank from above. For each block a sampled integer matrix with that pattern gives the matching rank over both $10^9+7$ and $10^9+9$, and exactly over the rationals. The Higgs rank is 5 at both cuts. The triplet rank is 3 at the historical six-insertion cut and 2 at total degree 6. The first-degree matrix and rank witnesses are in [controls.json](controls.json).

The abelian control uses the full marked component Cartan rank of 10 and subtracts the three Cartan generators of the fully broken hidden SU(3) and SU(2) factors. Their breaking follows from the spanning x and y VEVs. The corresponding null direction $Q_{ex}$ annihilates every marked component. Adding $n_1$ to this patch increases the rank by one. Deleting it returns the rank to seven, a negative D1 control through its rank clause. This instructive augmented patch is only a control. Its full D-flatness is not assumed. The prescribed z4r-8 deletion remains D-flat because the other charged fields compensate. A synthetic diagonal rank control, a zero F polynomial and neutral anomaly/VEV data exercise GO-WITNESS, HOLD and KILL in the classifier.

## D1 · Exact FI and non-abelian certificates

Write $p$ for the reconstructed gauge weights and $T=\sum p$ for the massless chiral trace including multiplicities. Choose FI units in which the D equation is $\sum p|v|^2+T=0$. The printed anomalous generator is $t_A=T/6$, so the FI term has positive $t_A$ projection. Every row of the rational certificate satisfies $\sum_i e_i q(I_i)=-T$, with each $e_i>0$. The LP only proposes coefficients. Verification recomputes all 16 charge sums with exact rational arithmetic. The central charges $q(I_i)$ are sums of the constituent mean weights.

Each $I_i$ is a singlet field, an SU(3) meson or baryon, or an SU(2) determinant in the y or z factor. The listed contractions are nonzero polynomials. Their product with positive integer powers after clearing denominators is a semi-invariant $P$ of weight $-L T$ for a positive integer $L$. Introduce an auxiliary singlet of weight $+L T$ to apply the zero-level holomorphic quotient to its invariant product with $P$. The product is nonzero at a generic point. The polystable orbit in the quotient fibre meets the canonical moment-map zero and retains every factor of the product as nonzero. The auxiliary modulus is nonzero there. Rescale the original field norms by $1/(L|s|^2)$ to solve the physical FI equation. This gives a D-flat representative on each active-invariant stratum with all three hidden moment maps zero.

Every frozen list contains a nonzero x baryon and nonzero y and z determinants. These break the hidden nonabelian factors at the level of charged VEVs. Their invariant charge spans have rational rank 8 and are orthogonal to $Y$. Thus the sole surviving abelian gauge generator is hypercharge. This argument treats the D terms in the leading orbifold effective theory with canonical matter moment maps. It is an exact existence certificate for that regime, with no explicit complex scalar coordinates claimed.

## S1 · Elementary VEV phases obstruct the recorded remnants

The discrete coordinates used here are three doubled plane charges, the two twist bits, and $n_1,n_3,n_5,n_2+n_4+n_6$ in the free-orbit space-group convention. All quantities in the remnant certificate are phases in turns. If $u$ is the gauge lift in the `4p` basis, an elementary weight has phase $4p\cdot u+d/N$ where $d$ is the recorded geometric character and $N$ is 4 or 2. The constraints use exact neutrality of every listed invariant and the prescribed observable phases on the 15 matter and two Higgs multiplets.

Subtract the abelian/geometric phase of $x_1$ from each $x_i$ phase. Since all five x fields transform as the same hidden fundamental, subtracting their weight vectors at matched hidden weights cancels the hidden Cartan contribution. For each of the four contrasts the certificate gives an integer combination of the charge constraints that equals the exact contrast vector. Adding the geometric phase difference fixes its residue for every compatible lift. [witnesses.json](witnesses.json) contains the row weights, right-hand sides and sparse integer combinations. The example lift is included as a separate check of the composite phase equations.

If the remnant fixes the elementary VEVs, a hidden SU(3) rotation must act on the $x_i$ VEV with eigenphase given by the negative of its abelian/geometric phase. A nonzero baryon determinant uses three linearly independent eigenvectors, so the three associated phases exhaust the eigenphase multiset of that same rotation, including multiplicities. This necessary condition also holds for a nondiagonal hidden rotation. Both baryons share $x_1$, so their relative multisets must agree. Their certified values differ in every run.

| Frozen runs | Phases of $x_1 x_4 x_5$ relative to $x_1$ | Phases of $x_1 x_2 x_3$ relative to $x_1$ | D1 | S1 |
|---|---|---|---|---|
| R 8, 15, 19 | $(0,0,0)$ | $(0,1/4,3/4)$ | PASS | FAIL |
| R 10 | $(0,1/2,1/2)$ | $(0,1/4,3/4)$ | PASS | FAIL |
| Parity 0, 1, 2, 4, 6, 7, 8, 10, 12, 13, 14 | $(0,0,0)$ | $(0,1/2,1/2)$ | PASS | FAIL |

The mixed anomaly calculation counts fermion phases with twice the Dynkin index and includes the R-gaugino term. The abelian gauge contribution uses the continuous trace factorization $2\,\mathrm{Tr}(p)/24$. The gravitational sum includes the gravitino, gauginos and the neutral $S,T,U$ fermions. The anomaly phases of each example invariant lift are zero modulo one for all five nonabelian factors and gravity, so the R squares and the parity actions meet the listed anomaly residue checks at that level. None of these lifts can fix the elementary VEVs in the frozen strata because of the determinant obstruction.

## Core Link 3 and handoff

C2 and exact C4 tier A have no surviving witness in the frozen class. D1 advances the leading-order breaking calculation, while S1 closes the conjunction for these strata before the candidate spectral calculation. C3 is unevaluated on W. The six perturbative geometric moduli and the dilaton remain without a stabilization certificate, and there is no F-flat direction count on a surviving candidate. C1, C4 tier B and C5 remain open.

The stop recommendation applies to W at the frozen degree-six evaluation, and its operative obstruction precedes that cutoff. It is the second negative result under the brief’s scoped two-strike rule. The program decides whether to adopt the recommendation. The project can use the scoped result to decide whether to prioritize the [1102.3595 vacuum](https://www.alphaxiv.org/abs/1102.3595) of [0911.4905](https://www.alphaxiv.org/abs/0911.4905). The brief estimates two local CPU core-hours for that replay and identifies a reported rank-two down and lepton Yukawa handicap. This track did not validate the fallback.

Replay from this folder. The source Git objects must exist in the project repository. From the mirrored folder the replay can find the user's project checkout or an explicit `WAVE23F_SOURCE_REPO`.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 -B reproduce.py
python3 -B lean_replay.py
pytest -p no:cacheprovider -W error -v
```

The Lean exporter groups identical certificates across the recorded runs. The Lean file checks concrete charge sums for the FI semi-invariants, the integer phase relations, failure of the two baryon multisets to coincide, and the subgroup anomaly residues. It formalizes arithmetic on exported inputs. The spectrum derivation, moment-map existence argument and eigenvector argument are given outside Lean. Three live edits to the FI exponents, phase equations and anomaly data must cause compilation to fail.

The machine handoff is [wave24_handoff.json](wave24_handoff.json). Its field-by-field mutation checks use independently specified expected rows. [mass_matrices.json](mass_matrices.json) preserves the positive control and records the empty candidate set. [superpotential.json](superpotential.json) records the same eligibility decision. [decisions.tsv](decisions.tsv) logs the methodological choices. Only local CPU was used, with no remote spend, push or PR.

## Honest Open Limits

The result concerns the active-invariant loci in W, defined by every listed invariant being nonzero, and the recorded discrete parts with the specified observable charges. It leaves open loci where a listed invariant vanishes even when its constituent fields stay active. Other discrete actions and other supports were outside the frozen search. The result establishes neither a model-wide exclusion nor a scoped F-term or light-exotic obstruction. For the published control, the generic ranks refer to the selection rules and the historical truncation. Actual correlators, nonperturbative effects, moduli stabilization and proton lifetimes remain open.
