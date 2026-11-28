# Prepared single m=2 angular weak-slot snapshot

Status: preparation only; this snapshot has not been run. This uses the original metric-coefficient Einstein-Hilbert Galerkin regulator, distinct from the reduction-first Gaunt candidate.

The parent run `dad3db0d-37f6-4550-8a96-94f545efeb43`, from frozen source `7041d493cb075d39ea8b54a4929a7a9ddf93f736`, passed the m=2, r=3/2 actual-profile pointwise real-field phase diagnostic. Its authenticated [result archive](m2-realfield-pass/README.md) is reviewed checkpoint `999de480d8f2ab490247520affcc987e611b085c`. It established 1,212 component identities, 336 guarded complex terms, 64 pointwise real-channel identities, 64 imaginary-zero identities, an actual imaginary-function wrong-sign control and 80 quadrature ladders. It did not export raw angular slots. This child adds that independent interface at the same fixed point.

## Fixed snapshot and raw-slot arm

Exactly L=2, m=2, r=3/2, epsilon=1/4. Guard the ordered spatial labels `lambda_2_2`, `X_2_2`, `V_polar_2_2`, `V_axial_2_2`, `C_polar_2_2`, `C_axial_2_2` and the single lapse label `a_2_2`. No m=1 half-root helper is used.

Build raw 00/01/10/11 density and radial-flux slots with unchanged `fixed_density_and_flux_slots`, differentiating symbolic-r tensors before exact fixed substitution. Evaluate four families through unchanged `evaluate_slot_family`: potential density and flux are each 6x6, lapse density and flux each 1x6, in every derivative slot. Assert keys and dimensions. These are 336 raw scalar matrix entries, distinct from the 336 actual-profile pair terms in the phase core. Each entry uses strict final QQ[x] real/imaginary normalization, exact endpoint/interior denominator-root exclusion and the unchanged 24/48/96 Gauss-Legendre dx/2 ladder. Preserve existing Hermiticity and left-derivative flux structural-zero gates.

Persist each completed raw family as an explicitly partial record with mode, labels and fixed scope. Slots progress starts before symbolic slot construction. Partial families alone do not establish an accepted snapshot.

## Reuse of the independent phase core

Mechanically extract the accepted verifier body after controls and before aggregate export into `evaluate_m2_realfield_core(output_dir, started, controls)`. Preserve its operation order and assertions: fixed sector; per-column actual-profile construction; independent dense construction; compaction after differentiation/substitution; 1,036 per-column plus 176 dense component checks; 16 block/family pairs; 336 individually guarded complex terms; 16 complex and 64 real quadrature ladders; 64 signed-channel identities and 64 imaginary-zero proofs; a nonzero imaginary-function witness and wrong-sign rejection; the final rectangular matrix gate.

The standalone phase wrapper retains setup, controls, result schema, partials, export and success signal. Controls are also extracted mechanically. The extracted bodies must match the accepted AST. All earlier scientific helpers remain unchanged.

The core returns its serializable phase result, native 2x2 direct complex family matrices and the existing numerical value/derivative lists from the actual-profile builders. These vectors were evaluated from exact profile expressions; they are not themselves symbolic exact quantities. Return labels and guard alignment: two families per side, six spatial values and derivatives, one lapse value and derivative. Do not recompute profiles, coefficients or jets in the snapshot wrapper. The real arm independently builds dense sums before tensor differentiation; its lapse phi derivative projects i*m*scalar before realification.

Run controls once, export raw slots, call the core once and compare all 16 direct family entries with contractions of independent raw order-96 matrices. Potential blocks use `combine_slot_matrices` with left/right spatial vectors; lapse blocks use `combine_lapse_matrices` with lapse/right-spatial vectors. Preserve the scaled 2e-10 comparison gate. Do not call the older uncompacted `realfield_oracle` or duplicate the actual-profile oracle.

Keep phase-only negative slot/snapshot flags nested under the phase result. The snapshot top level records raw slot export and one snapshot. Phase partials retain their own narrow scope. This mode emits neither the standalone phase success metric nor its aggregate result file. The embedded phase elapsed time is measured from phase-core entry; snapshot elapsed time includes all stages.

## Output and acceptance

Default-off mode: `m2-single-snapshot-probe`. Plan: setup 1, controls 3, slots 4, realfield 16, reconstruction 16, export 1. Report `completed_slot_families`, `completed_realfield_family_pairs`, `pointwise_identity_count`, `completed_reconstruction_checks`, `completed_snapshots` and elapsed time. Keep quadrature refinement and reconstruction errors in separate metrics.

Validate all counts before writing `m2-single-snapshot-m2-r3_2.json` and then `m2-single-snapshot-checks.json`; emit `m2_single_snapshot_passed=1` only after both writes. Serialize all complex and realified slot families, labels, dimensions, refinement metadata, Hermiticity/structural-zero residuals, 16 reconstruction entries, native profile values, nested phase evidence and profile-span determinants, source hashes and dependency versions.

Slot ab means left derivative order a and right derivative order b, conjugating the left profile. The weak-form map is P=B11, Q=B01, R=B10, S=B00. Positive-sine realification is `[Re H, Im H; -Im H, Re H]`. Four exact phase roots correspond to eight physical phi nodes at m=2.

Quadrature is 24/48/96 with scaled 48/96 threshold 2e-10; reconstruction also uses 2e-10. Preserve potential Hermiticity 2e-9 absolute, structural zeros 1e-11 and real-field matrix 1e-9. All values must be finite. Refinement indicators are empirical diagnostics, not rigorous integration error bounds; exact pointwise identities are separate algebraic checks.

## Resources, approval and scope

One local scientific CPU process, 300-second wall cap and 2 GiB sampled process-group RSS ceiling. The memory ceiling is sampled, not a hard OS limit. Isolated Python 3.12, NumPy 2.3.5 and SymPy 1.14.0; physics modules and fixed launch command are unchanged. Parent phase cost was 113.591 s; added raw-slot work is unmeasured, so completion within 300 s is not promised.

Standing user instruction: “you dont need to ask me for approval till 10am” (`msg_908bb84e`), ending at 2026-11-28T15:00:00Z / 10:00 America/New_York. The literal quote is retained because the UI may expand the reference to the following assistant reply. No GPU, remote or additional spending authority is implied. Output is isolated to `m2-single-snapshot-runtime`. Frozen run sources and archives remain untouched.

A pass would establish one angular snapshot and its declared reconstruction/phase checks. It would not establish the six-case export, remaining m=1 or m=2,r=2 snapshots, radial coefficient functions, a radial operator, a physical endpoint domain, finite K/E/D, kernel preservation, rank/spectrum, an admissible seed, nonlinear consistency or regulator equivalence. Journal submission remains held; no remote publication is part of this preparation.

Design reviews `msg_2c4ec03b` and `msg_e215eca3` are GO. See the accompanying static-preflight and design-review records for the final frozen source audit.
