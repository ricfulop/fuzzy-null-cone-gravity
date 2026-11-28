# Complete N=3 null-shift coefficient atlas

Run `66ccad59-1427-48a7-9ac9-4148e8b6694f` at source `91642c87ac632240b5e037a5e927cfd1a376804c` exported the complete coefficient atlas and exited 0. Independent scientific and provenance reviews accepted the coefficient-map result. Their references and scope are recorded in [review-notes.json](review-notes.json). The supervisor recorded 77.870336 seconds, one local scientific invocation, an empty final process group, and no cleanup or relay errors.

## Executed coverage

The result covers all **78 retained input columns**, including temporal fields, and the **160 possible discarded degree-3/4 labels** for each of the three descriptors $w n_i K_z$. The three maps contain **459 nonzero rational-complex entries**: x=186, y=186, z=87. These are coefficient-space counts, not physical degrees of freedom.

Every column passed full angular reconstruction and the four-metric differentiated reconstruction identity with independent radial $w'$; all 234 rotation columns had zero discarded coefficients. The four exact-normalization controls and the transverse tensor phase anchors passed. All seven independent control groups passed, including six low-harmonic fixtures, the complete 22-input axisymmetric regression, complex conjugacy, transverse phases and three deliberately damaged coefficient maps.

The [final index](outputs/null-shift-atlas.json) authenticates the catalog and all 78 column JSONs. Its SHA-256 is `9c517b664eb714d06215580ce8c6b060577c44cd5c586487ecc1202caae757c9`. The final supervisor marker binds execution and metrics records. Source snapshots include ten local files and two pinned historical references, all identical to their owning Git blobs and before/after hashes. The child and engine logs contain the same 1106 raw progress events.

## Repair and scope

The [prior attempt](../oblate-null-shift-atlas-reconstruction-failure-2026-11-28/README.md) failed after seven columns and remains preserved. This fresh invocation completed with the same harmonic formulas, descriptors, identities and catalog, after the [reviewed exact-comparison repair](../oblate-null-shift-atlas-normalization-preparation-2026-11-28/README.md). The old run did not print its residual; success of this repair does not retrospectively reconstruct that missing diagnostic.

The atlas supplies discarded coefficient maps only. It does not evaluate an Euler residual on a new admissible history, establish another nonlinear obstruction by itself, classify constraints, select a canonical boundary domain or count physical modes. Any subsequent mixed-tangent argument must supply its separate admissibility and Noether proof.

## Archived evidence

The archive preserves the raw child and engine logs, 80 output files, 12 source/reference snapshots, supervisor records and safe framework sidecars. It excludes parent launch-environment records. The sampled maximum group RSS was 100679680 bytes across 264 samples. Archival used file reads, standard-library JSON parsing, hashing and comparisons only; no scientific module was imported and no calculation was rerun.
