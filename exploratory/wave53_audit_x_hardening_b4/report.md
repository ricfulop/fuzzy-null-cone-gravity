# Wave 53 Track 1A independent adversarial audit

**REFUTED for the combined closure-and-hardening verdict.** The unchanged reducer accepted an impossible negative absolute Ward residual and an ablation trace norm of 3 for density operators. The pin CLI accepted a recorded declaration count of zero alongside the unchanged nonempty pinned declaration list. These are direct semantic contradictions. The independent finite physics probes passed their numerical thresholds. [Frozen gate](design_gate.json) · [Evidence record](results/evidence.json)

## Custody and Probe A

The local audit branch was cut directly from PR #107 at `09fb05bf13a8d0df4755512c61eb9338217d6476`. Its first commit was `ac580d78f3740833b46999583a93efadd8969bbd`. All four excluded ancestors are absent. The target's single-branch fresh clone reproduced a 40 + 40 file mirror, 13/13 pytest, 10/10 Level-4 cases, 5/5 G02 variants and 38/38 PR #103 tampers. The unchanged target checker executed the historical suites in its own child processes. The temporary clone was removed. [Target replay log](results/target_replay.json)

The 18 fresh Level-5 cases ran in isolated child processes through the target reducer, schema evaluator or pin CLI. The target accepted 12 and rejected 6. L01 and L04 modify existing physics fields and retain a closed verdict. L07 replaces the Lean source digest with a syntactically valid but incorrect digest. L08 removes the per-theorem mutation ledger while retaining the asserted kill count. L09 changes the plotted Regge maximum to 2.1 and passes the schema evaluator's figure-data subgate. L10 and L11 contradict the count and role sidecars. L03, L05, L06 and L12 add fields that the relevant entry point does not bind. L02 checks signed slope range handling. A negative slope is mathematically possible, so L02 by itself does not falsify an upper bound. The test matrix distinguishes existing-field contradictions, sidecar lineage checks and ignored fields. Full archived-file replay and its other cross-checks have a wider scope than any single verifier entry point. [Fixture implementation](audit_target.py) · [Per-case results](results/level5.json)

![Accepted and rejected fresh fixtures](figures/01_level5.png)

## Probe B4a · Horizon operators

Independent 60-digit Hermitian eigendecomposition and sparse generator reconstruction covered both area rungs and both dimensions, with 24 operators and zero skips. The maximum identity-split cross-driver entry error was 1.061e-23 for both evr–evd and evr–evx. The whole-operator relative discrepancy against the 60-digit result was 2.057e-16. The result uses maximum-entry error normalized by the maximum reference entry per operator. The relative error for the isolated tiny perturbation reached 3.501e-15, while its absolute cross-driver discrepancy was 1.570e-23. Phase fixing cancels algebraically in each rank-one projector. The observed within-block spectral gap was at least 0.8200. The canonical prescription therefore passes on these separated finite blocks. The computation supplies no uniform claim for ill-conditioned clusters or unrelated regulator limits. [Independent solver](horizon.py) · [Spark results](results/spark_core.json)

![Horizon driver difference by area and dimension](figures/02_horizon.png)

## Probe B4b · Page observables

For the covariant basis transformation, write the joint state as a coefficient matrix C. Under U on the interior and V on radiation, C becomes U C V^T, so the radiation density matrix becomes V rho V^dagger. This follows step by step when the generator, active projector, initial state, scrambler and each swap transform with the same change of basis. The entropies, pure-state mutual information and unhalved ablation trace norm then follow from unitary invariance. Across 512 rotated pairs the largest sampled spread was 7.417e-14 (trace norm), with 4.441e-15 for mutual information. Rotating Lx alone kept the label splitting fixed, yielded nonzero commutators with that splitting and produced signed step-7 ablation shifts spanning zero for all four configurations. This operation changes the Hamiltonian family.

I reversed the first two emission swaps at fixed Hamiltonian, initial state and active-sector schedule. Full step-7 mutual information and ablation trace norm changed in all four configurations. At (W,k) = (292,16638), the former rose from 1.368980 to 2.586747 nats and the latter moved from 1.991386 to 1.950027. The signed mutual-information ablation changed from +0.013297 to -0.025556 nats. This tests one explicit alternate emission protocol. [Independent protocol](page_check.py) · [Spark results](results/spark_core.json)

![Step-7 observables when reversing the first two emissions](figures/03_page_protocol.png)

## Probe B4c · Six-point amplitudes

Eight fresh rational split-signature configurations covered all three sectors in MHV and NMHV. The exact calculation compared all 120 ordered choices of fixed legs, summing both permutations of the two KLT bases for each choice. The independent component amplitudes used a Grassmann projection of the tree superamplitude. The Ward calculation used explicit vector polarizations, a dimensionally reduced scalar current and an open Weyl line, with longitudinal insertions on the applicable double-copy factors. Ward and basis residuals were exactly zero. [Exact currents](amplitude.py) · [Matter Ward currents](matter_ward.py) · [Component extraction](components.py)

The single-soft leading, subleading and neutral-photon Low checks yielded zero at the tested coefficient extraction. The largest simultaneous like/opposite-helicity residuals were 4.626e-53 and 4.008e-51. For the consecutive limits, the largest mixed commutator residual was 3.856e-25. The 2-to-1 and nested collinear residuals were at most 1.305e-12 and 3.793e-10. The three-particle pole residue residual was at most 1.594e-25. The coefficient checks use rational interpolation and fixed hierarchies near the limits. [Limit definitions](amplitude_limits.py) · [Spark results](results/spark_supplement.json)

In 48 production rows and 192 sampled slopes, the specified gamma-ratio dressing gave a largest local slope of 1.999090204933584. The largest bare tree slope was 2.000104317781865, for the fermion sector at transfers (-0.4, -0.3, -0.25) and width 1. The sub-two claim applies to the specified dressed ansatz and grid. [Production kinematics and dressing](regge_check.py) · [Spark results](results/spark_supplement.json)

## Probe C · Lean and live pins

Direct Lean 4.36.0 compilation ran with one job and warnings treated as errors. All 36 target theorems had empty axiom sets, zero imports, zero unfinished proofs and zero warnings. Every target theorem is a closed Boolean predicate over literal witnesses. The file formalizes the advertised checks on those values. It does not derive the numerical values from the model, express a quantified Page covariance theorem or prove the continuum dynamics. The target's own 36 live mutations were killed inside the fresh replay. [Statements with source line numbers](results/target_lean.json) · [Independent compiler wrapper](lean_and_pins.py)

All 12 live declaration digests matched and covered 320 declarations, with zero sorries, zero axioms and zero service writes. Seven records matched the pinned index head as well. Five indexed heads had advanced, including one external repository and four records from the project repository. All three entropy pins matched both the declared head and digest. This is current index-head drift with unchanged measured declaration signatures. [Read-only ledger](results/live_pins.json)

## Probe D · Counterfactuals and audit certificate

The labels were instantiated as F0 with the archived physics and independent Probe C, F1–F3 with one independent B4 pillar substituted into F0 in a, b, c order, and F123 with all three substituted. I retained the archived reducer controls and custody metadata in all five. The unchanged target reducer returned PARTIAL_BOUNDARY4 in all five when the GigaLean count required matching live heads. All three physics checks passed in F123. Substituting the 12 matching declaration digests for the seven exact-head matches gives BOUNDARY4_CLOSED_AND_HARDENED in the added sensitivity case. The archived control also closes. This sensitivity result is diagnostic and cannot override fresh Level-5 false acceptances. [Counterfactual inputs and verdicts](results/counterfactuals.json)

The independent Pure Init certificate compiled 25 closed theorem witnesses, zero imports, zero unfinished proofs, zero warnings, and empty axiom sets. All 25 semantic mutations were killed by Lean, using one false-conclusion mutation per theorem with its original proof retained. [Certificate](lean/Wave53XHardeningB4Audit.lean) · [Mutation ledger](results/audit_lean.json)

## Compute and portable reproduction

Both Spark snapshots are direct children of the authorized slim base, with one CPU worker, OpenBLAS and OpenMP set to two threads, and zero paid spend. Each admitted memory above 117 million KiB. Peak RSS was 289,062,912 bytes for the core run and 22,335,488 bytes for the supplement. The log packets were recovered in ordinal order and cross-checked by original length and SHA-256. The archived payloads carry experiment, run, snapshot and packet digests. [Core ledger](results/spark_core.json) · [Supplement ledger](results/spark_supplement.json)

Run the following from either copy in the repository. The checker needs Lean 4.36.0, Pillow and the Poppler font and text utilities. Setting LEAN_BIN can select the Lean binary explicitly.

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```

The offline check replays the fresh verifier cases, all counterfactuals, both pinned compiler checks and the audit certificate mutations. It checks the full payload, Git scope, frozen digests and figure properties. The archived target fresh-clone transcript preserves the broader historic replay. The three figures contain only embedded Arial, and each preview was checked visually at 300 dpi. Both audit copies passed the checks, including in a fresh single-branch clone with a simulated squash. The temporary clone was removed.
