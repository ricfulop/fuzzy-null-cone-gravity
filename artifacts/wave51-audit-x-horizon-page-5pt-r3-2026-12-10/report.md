# Wave 51 Track 9 independent audit of the area-scaled horizon and five-point bridge

**Verdict — AMENDED.** The unchanged R3 scientific reducer returned `HORIZON_5PT_R3_VERIFIED` on the archived packet and on each of the four independent replacement packets. The replacement calculations preserve the registered compact, residue, and production Regge results. Amendments concern payload authenticity, the Page basis and dense-driver conventions, persistent boost leakage, finite-energy Regge overshoot, and the threshold used to classify A13. [Audit decision](results/verdict.json) · [Replacement packets](results/repairs.json)

The audit used the squash merge `4b25cbf21277e8771a0e5bfd1f920d5859507fee` and froze its three Task‑0 files at `9b4f74df8f31f3b183541b11542d6347c40bd7f5`. The independent physics drivers use the stated group-theory, disk-integral, supersymmetry, and quadrature definitions. The source Python reducer ran unchanged in separate child processes. H3 runs the live gate and inherited phase model as named dependencies. [Task‑0 design](design_gate.json) · [Custody](results/source_custody.json)

## A. Isolated source replay and tamper matrix

The isolated merged checkout passed all 139 R3 tests, with 63 source files and 63 byte-identical mirror files. The Spark payload SHA‑256 was `9e573262e7e9ac04bf981aefbfef236baecb25a0d6271df6908f1a1bba09c1c6`. The decompressed transport SHA‑256 was `d54813b9ad55da6aee203a29f6a0f7467d9ac9b1728f8d7ded9a89dab1c54504`. Portable replay passed, including 98 Lean theorems and 116 rejected statement mutants. Unchanged Git-aware replay exited 1 at the source Task‑0 ancestry assertion. The squash merge omitted that historical commit from its ancestry. The audit compared its three frozen blobs and the source compute snapshot blobs directly against the merged checkout and verified equality. The isolated checkout was used read-only. [Source custody](results/source_custody.json) · [Custody checker](custody.py)

| Attack | Unchanged R3 outcome |
| --- | --- |
| Break the H1 closed-form scalar | Invalid, closed form differs |
| Scale both measured H1 defects by $10^{-3}$ and recompute the packet hashes | Verified |
| Inflate the commutator series while retaining its slope | Obstructed by the final/control ratio |
| Alter only a KLT exact entry or determinant | Invalid, exact/float or determinant inconsistency |
| Replace the KLT off-diagonal by zero in both matrices and give the coherent determinant $1/32$ | Verified |
| Alter only the final Regge scalar | Invalid, scalar differs from final local slope |
| Replace the first local slope by $-99$ | Verified |
| Replace the first local slope by $2$ | Obstructed by Regge overshoot |
| Forge AMD-01 bounds digest | Invalid, gate pin differs |
| Forge a Wilson value, submitted parameters and negative margin while preserving status | Verified |
| Report coupled rejection in both units on the two noncanonical in-scope rungs | Verified, the reducer only requires admission at the canonical rung |
| Change serialized payload bytes, payload checksum, or transport checksum alone | Invalid, byte or checksum mismatch |
| Replace run UUID and source commit consistently in both transport records and recompute checksums | Verified |

The forged packets demonstrate which fields the reducer binds to each other. The live gate replay and Git-aware provenance checks are additional controls. The self-consistent attack results establish a reducer-level verification limit. [Tamper ledger](results/tamper.json) · [Child-process harness](packets.py)

## B. Compact rotation and Page ablation

At 60 digits on all 15 areas, the doublet compact commutator and adapted intertwiner fell from $6.635\times10^{-5}$ and $4.692\times10^{-5}$ to $2.511\times10^{-13}$ and $1.775\times10^{-13}$, respectively. The ordinary Clebsch–Gordan intertwiner retained $A^{-1}$ scaling. The fixed $k=4$ commutator approached $2-\sqrt{3}$. The compact commutator spectrum can be compared before fitting an intertwiner. The adapted chart has a Gram defect that falls quadratically. In the compressed spin-$3/2$ shell, an independently adapted $0\oplus1\oplus2\oplus3$ weight-space chart reached raising and lowering defects $8.557\times10^{-12}$ and $5.659\times10^{-13}$ at the largest area, with largest chart condition number 1.00214. Raising and lowering leakage from that shell decayed as $A^{-1}$. The axial boost leakage in the doublet stayed at 1.20185 and transverse boost leakage approached the same floor. The projected results support a compact intertwiner and expose persistent leakage when the Lorentz generators are included. [Rotation rows](results/rotation.json) · [Higher-shell rows](results/h1_extension.json)

| Species $W$ | Cavity $k$ | LAPACK signal (nats) | Canonical $L_z$ signal (nats) | Range across 32 rotated bases (nats) |
| --- | --- | ---: | ---: | ---: |
| 292 | 16,638 | 0.10014 | 0.05889 | 0.03156–0.10767 |
| 292 | 4 | 0.09392 | 0.05762 | 0.02832–0.10726 |
| 411 | 23,419 | 0.07094 | 0.07924 | 0.02725–0.10491 |
| 411 | 4 | 0.07326 | 0.07306 | 0.02418–0.09650 |

Signal is the maximum absolute full-minus-ablated entropy across the eight-emission trajectory, with one physical scrambling seed per species. The random draws act separately in the two raw degenerate cell eigenspaces. All 128 rotated pairs gave a positive signal above $10^{-6}$, and the signed step-7 difference changed sign in every row. The largest LAPACK-to-canonical full-trajectory difference was 0.09074 nats. The fixed coordinate initial state, scrambler, emission map, and Brown–York label term were retained when reassigning the raw eigenbasis. The label term splits the two raw degenerate pairs by 2.03731 and 2.62848 in the simulation’s units. The resulting curves measure the protocol’s basis sensitivity. [Page trajectories](results/page.json)

![Compact defects and Page ablation](figures/cavity_page.png)

*Panel a uses deterministic norms. Panel b shows the 32 basis rotations per row, with horizontal offsets used for display. The LAPACK and canonical results share each row’s scrambling seed.* [Vector PDF](figures/cavity_page.pdf)

Spark executed 12 matrices at each of $2^{21}$ and $2^{22}$, with dimensions 396 and 342 and zero skips. The matched-driver errors were $5.5511\times10^{-17}$ at both rungs. Using SciPy’s evr driver on the sparse side and NumPy’s driver on the dense side yielded $1.5989\times10^{-14}$ and $1.5100\times10^{-14}$, above the $5\times10^{-15}$ gate. The comparison tolerance is conditional on the solver choice. [Matched-driver ledger](results/spark_ledger.json) · [Cross-driver ledger](results/spark_cross_solver.json)

## C. Four- and five-point amplitudes

Independent Grassmann component extraction followed by weighted Jacobi projection recovered all 50 exact registered residue matrices at $n=1,\ldots,5$. The $n=1,J=3$ determinants were $+1/72$ for type II KLT and $-1/90$ for the R2 linear-pole control. Exact rational Schur elimination found positive semidefinite blocks in the additional SU(4) corners and the sampled mixed and equal-helicity combinations. The incoming $h^+\gamma^\pm$ tests require the elastic forward crossing sign. Omitting that sign from the bare spinor expression gives negative diagonal elements in those isolated channels. The Friedrichs discontinuity was reconstructed at the seven specified positive-axis points by summing residues with positive weights $(\rho(s/n))s^2/n^3$. The least floating-point eigenvalue was $-3.82\times10^{-18}$, within roundoff. [Exact and smeared residues](results/four.json)

Each identity was evaluated at eight fresh rational split-signature kinematics in both forms. Ward momentum insertions into the color currents gave exact zero for the diffeomorphism and $U(1)$ channels. Worst residuals were $4.44\times10^{-22}$ for Weinberg, $1.66\times10^{-9}$ for Cachazo–Strominger, $2.43\times10^{-36}$ for the leading Low check, $1.14\times10^{-11}$ for collinear factorization, and $7.12\times10^{-12}$ for the consecutive BMS check. The leading Low prediction vanishes because all hard legs are neutral. Extracting the coefficient tests for an unexpected pole relative to a nonzero finite photon amplitude. The coarse BMS hierarchy instead gave $4.03\times10^{-4}$. Tightening the inner step and lengthening the disk expansion suppressed this numerical contamination. F2 retains the archived permutation residuals and the source-defined Regge validation packet. The independent disk validation uses its own energy and tension grid. [Fresh kinematics and residuals](results/five.json) · [Cachazo–Strominger](https://www.alphaxiv.org/abs/1404.4091) · [Klose et al.](https://www.alphaxiv.org/abs/1504.05558)

The Gauss connection expansion uses a finite-product recurrence for each daughter coefficient. The independent direct disk evaluation uses the central-negative cyclic gauge and sums the convergent ${}_3F_2(1)$ series with a separately expanded tail checked at doubled cutoffs. The omitted $hh\,\gamma\,\psi\bar\psi$ sector was evaluated with a central photon and with a central fermion. Across the sampled transfers, widths and production contours, the largest local slopes were 1.50058 and 1.25237 for those two orderings, and 1.99813 across all sectors. No production-grid row reached 2. Changing maximum contour displacement from 0.15 to 0.35 at $w=2$ shifted the tested slopes by at most $1.05\times10^{-6}$. The Task‑0 field named registered tension deformation records 0.35. F2 follows the source’s 0.15 contour, and the 0.35 value is the audit’s separate stress condition. [Regge measurements](results/regge.json) · [Mafra, Schlotterer and Stieberger](https://www.alphaxiv.org/abs/1106.2646)

Direct disk secants over $S=100,250,625$ show prescription dependence. At $w=1,T=2$, the largest secants reached 2.8510 across all sectors, 2.4918 for the central photon, and 2.3122 for the central fermion. At $T=2-0.15i$, the corresponding maxima at $w=1$ were 2.7318, 2.3726 and 2.1930. These are pre-asymptotic intervals at fixed sampled tensions. At $S=625,w=1$, the central-photon relative expansion error was 6.35% at $T=2$, versus $5.12\times10^{-7}$ at $T=2-0.15i$. A 112-digit reevaluation of the width-1 witness reproduced the logged binary64 magnitudes. At $S=64$ the exact tension integrals at real and displaced contours differed by $1.05\times10^{-3}$ at $w=2$ and $3.09\times10^{-5}$ at $w=3$ using 24 nodes. At $w=1$ the real integral changed by 136% from 12 to 24 nodes. The unresolved real quadrature there cannot separate contour bias from quadrature error. [Direct and expanded disk values](results/regge.json)

![Production Regge slopes and direct disk error](figures/regge_prescriptions.png)

*Panel a shows fixed tension at $(t_1,t_2)=(-0.002,-0.0015)$. Dotted, solid and dashed curves represent $w=1,2,3$. Panel b uses $(-0.4,-0.3)$, with orange, blue and green for $w=1,2,3$. Marker shape identifies tension. Error values compare order-six expansion to the directly summed disk amplitude. Both panels are deterministic.* [Vector PDF](figures/regge_prescriptions.pdf)

## D. Wilson matching and A13

A $\tanh$ change of variables in the Friedrichs moments gave $g_0=0.5408789139340$, $g_2=0.2020287785474$, and $g_3=0.1934930643972$, with agreement at 58 and 78 digits. In the on-shell tensor normalization of R3, $c_{R^2F^2}=c_{h\psi}=g_0$. The on-shell amplitude fixes a tensor coefficient. Ricci- and equation-of-motion terms in an off-shell basis can redistribute Wilson coefficients without changing that amplitude. Varying the number passed to the live gate probes the gate’s numerical dependence on the mapping. The pinned AMD-01 bounds digest was `eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`. The matched vector was admitted at the three in-scope rungs in both unit conventions with minimum margins 108.13 and 277.97. The two heavy rungs failed closed. Multipliers from $-2$ to $1000$ in the displayed sweep left those statuses unchanged. [Wilson and live gate evidence](results/eft.json)

At $\alpha=1000.5$, the pinned A13 root mass $1.0492224237\times10^{16}$ GeV sits below $\Lambda_{\rm sp}(411)=3.9890272957\times10^{16}$ GeV. The root collision energy is approximately $0.1363 M_P$. The inherited $J=2$ phase reaches $2|\delta|=1$ at $1.00892M_P$ for $W=411$, $1.00808M_P$ for the $W=292$ calibration, and $1.00889M_P$ for the prior calibration. The perturbative species classification survives thresholds 0.1 through 2 over those calibrations. At threshold 0.01 the eikonal boundary is near $0.10M_P$, which flips the classification. The canonical phase evaluated at the A13 collision energy is 0.01869, giving the approximate crossover threshold for that model. [A13 threshold evidence](results/eft.json)

## Counterfactuals with the unchanged R3 reducer

| Packet | Scientific substitution | R3 result |
| --- | --- | --- |
| F0 | Archived payload and transport | Verified |
| F1 | Independent rotation and LAPACK Page trajectories, matched-driver Spark comparison | Verified |
| F2 | Exact and smeared residues, fresh identities, production-grid Regge slopes at source settings | Verified |
| F3 | Independent Wilson moments, live gate scores, independently bracketed phase threshold | Verified |
| F123 | F1, F2, and F3 together | Verified |
| F1 canonical sensitivity | Canonical Page coordinates with source R2 control still pinned | Partial, `page_control` |
| F1 cross-driver sensitivity | Different LAPACK drivers with source tolerance still pinned | Partial, `dense` |

The additional mixed sector, alternative Regge widths and contours, and finite-energy direct secants are domain extensions. Substituting them for the registered high-energy slopes would change the frozen measurement definition. The comparison keeps the source reducer and its registered scope intact. [Counterfactual verdicts](results/repairs.json)

## Spark and local verification

The matched Spark snapshot `a55690f8892bef31f44e5ff0d44d67c3e078df07` used a 20,091-byte gzip archive. Run `0ae8bdcb-077d-484d-8f2e-85754dafc49b` admitted at 122,455,484 KiB available, peaked at 115,296 KiB summed RSS, and took 0.856 s in the supervisor. It returned two lossless chunks and payload SHA‑256 `9984c39dc612f4ea27c28dd6afc482a607e0c1fcad64ba2f2574c88af22d3234`.

The cross-driver snapshot `0183fc05978a494599684f2433766dedc4ef1208` used a 20,073-byte gzip archive. Run `50b1ea6f-9ca8-4b4f-917a-301d13a28227` admitted at 122,340,592 KiB available, peaked at 115,604 KiB, and took 0.877 s. Its three chunks yielded payload SHA‑256 `21f18468e140704e245eebd5cd88620d094414181356c4bb333ba5655f7972b9`. Each successful run used one supervised worker and two BLAS and OpenMP threads on `spark-0808` at \$0. The initial attempt `b63eda92-f8c1-4e45-960d-704779e16f73` stopped at a LAPACK workspace error. No scientific result was taken from that attempt. The successful snapshots descend directly from the isolated slim compute base. [Matched-driver ledger](results/spark_ledger.json) · [Cross-driver ledger](results/spark_cross_solver.json)

The audit’s pure-Init Lean 4.36.0 file compiled with `lean -j1`, zero imports, zero sorry, zero warnings, and only standard axioms. All 15 live false-statement mutations were rejected. All 22 audit tests passed with warnings treated as errors. Both PDF figures embed Arial and both 300 dpi PNGs were inspected. Reproduce the archived checks with the commands below, run from either copy of the audit. Supply the pinned checkout via `--source` to replay the source reducer against the archive and counterfactuals. `--git` adds commit, snapshot, frozen-blob, scope and mirror checks from the committed branch. [Lean evidence](results/lean.json) · [Reproduction](reproduce.py)

```sh
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```

## Honest open limits

- The nested spin-shell projections and finite-dimensional Page protocol test particular truncations, clocks, and basis choices. The counting regulator and the compact intertwiner do not provide a derivation of the full dynamical Lorentzian corner algebra.
- The positivity results cover the specified tree-level finite residue blocks and sampled flavors and helicities. The fresh identities use split-signature rational kinematics and neutral hard legs for the leading Low test. The real positive-axis Friedrichs check is a compactly smeared discontinuity calculation.
- Finite daughter orders and sampled Regge secants leave the uniform asymptotic remainder and the pointwise real-axis bound open. The exact finite-energy overshoots are scoped to the listed offsets, tensions, and energy intervals.
- Wilson matching is on shell in the regulated weak-coupling EFT. A13 inherits the phase model, the finite root scan, the impact choice, and the definition of an eikonal threshold.
- Paper I and Paper II use distinct nonlinear regulators. The audit establishes finite-model statements and supplies no nonperturbative four-dimensional gravitational consistency claim.
