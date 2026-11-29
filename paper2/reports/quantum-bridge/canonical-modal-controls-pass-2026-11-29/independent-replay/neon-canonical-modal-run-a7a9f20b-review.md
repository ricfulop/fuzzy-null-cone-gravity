# Independent Saved-JSON Arithmetic Audit: Run `a7a9f20b-5cc8-4a5c-a78e-0e0978a16f80` (`CANON-MODAL-RUN-ACCEPT1`)

**Verdict:** **EXACT ARITHMETIC GO (downstream of saved catalog inputs).** Independent stdlib `Fraction`-only replay of the whitelisted saved JSON/JSONL artifacts from run `a7a9f20b-5cc8-4a5c-a78e-0e0978a16f80` (frozen `99b3f6305bffa4eb6a67e4da7c33a1fbf30a0893`) completed in `0.087 s` with **0 discrepancies** across all 150 Cartesian reconstructions, 60 encountered angular norm rows, 870 harmonic orthogonality pairs, 3 case support summaries, 100 $M^T G M$ entries, and 50 $P' = M^T P$ shear profiles.

**Owned review bundle** (`artifacts/coordination/original-goals-sprint-2026-11-28/canonical-modal-run-a7a9f20b-review/`):
- Standalone replay script: <file path="artifacts/coordination/original-goals-sprint-2026-11-28/canonical-modal-run-a7a9f20b-review/replay_audit.py" /> (SHA256 `2d9999af0b3c6bd00523070c5e7c42fa87353c74593b0ee246f423adc108d0d6`)
- Compact structured audit output: <file path="artifacts/coordination/original-goals-sprint-2026-11-28/canonical-modal-run-a7a9f20b-review/replay-audit-output.json" /> (SHA256 `fc740a74131f6cf3150590a38daca4ce9d80db7eca55e1a32d30c2dc0a044a42`)
- This report: <file path="artifacts/coordination/original-goals-sprint-2026-11-28/canonical-modal-run-a7a9f20b-review/neon-canonical-modal-run-a7a9f20b-review.md" />

**Reproduction command** (isolated Python `3.13.7 -I -B`, stdlib only, zero project/scientific imports, reads only 5 whitelisted arithmetic/ledger JSON files):

```sh
python3 -I -B /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/coordination/original-goals-sprint-2026-11-28/canonical-modal-run-a7a9f20b-review/replay_audit.py
```

---

## 1. Replayed Arithmetic Verification (All Checks Pass, 0 Discrepancies)

1. **All 150 Cartesian reconstructions & independent scalar derivations (`150/150` exact):**
   - For all 3 cases $\times$ 10 ordered sources (`E0..E4, B0..B4`) $\times$ 5 profile kinds (`component_0..2`, `divergence`, `radial_dot`), `radial_dot` $X_\alpha(x)=\sum_i x_i P_{\alpha,i}(x)$ and Gaussian-envelope `divergence` $(\sum_i \partial_i P_{\alpha,i}(x) - 2\beta X_\alpha(x))e^{-\beta r^2}$ ($\beta=1$) were derived directly from stored `source_vectors_b1` and cross-checked by direct product rule.
   - Reconstructing $\sum_{\ell,m} H_{\ell m}(x)\sum_k c_{\ell,m,k}(x^2+y^2+z^2)^k$ from saved `profiles` and `encountered_harmonic_polynomials` matches the expected Cartesian polynomials across **3,414 total monomial union keys** with `0` mismatches, `0` floats, `0` duplicate/unsorted keys, and `0` stored zero coefficients. Every per-profile field in `modal_plan` and `profile_comparison_rows` reconciles identically.

2. **All 60 encountered angular norms & solid harmonics (`60/60` exact; `870/870` orthogonality pairs exact):**
   - Counts: `0` modes in `pure_momentum_axis`, `30` in `monopole_mixed`, `30` in `monopole_mixed_sheared`.
   - Every saved $H_{\ell m}(x,y,z)$ matches an independent first-principles Rodrigues / Condon–Shortley construction identically (`60/60`), is homogeneous of exact degree $\ell$, and satisfies $\nabla^2 H_{\ell m}=0$.
   - Exact monomial sphere-moment integration $\frac{1}{4\pi}\int_{S^2} H_{\ell m}(\hat n)^2\,d\Omega$ equals closed-form Condon–Shortley $h_{\ell m}$, `angular_norms_over_4pi`, and `norm_comparison_rows` (`60/60`). All distinct off-diagonal pairs satisfy $\frac{1}{4\pi}\int_{S^2} H_{\ell m}(\hat n)H_{\ell' m'}(\hat n)\,d\Omega = 0$ (`435` pairs per nonzero case; `870/870` exact). Mode sets agree identically across saved harmonics, norm tables, norm rows, and `support.all_modes`.

3. **Support summaries (all 30 per-source 7-field, all 3 per-case 16-field, and aggregate):**
   - `pure_momentum_axis`: all 10 sources exact zero (`exact_zero_source_indices = [0..9]`), all `max_ell = None`, degree `0`, `0` modes, `0` retained modal terms.
   - `monopole_mixed` and `monopole_mixed_sheared`: all 10 sources nonzero; measured `component max ell = 5` (Cartesian degree `10`, `30` modes with $\ell\le 5$, $|m|\le \min(\ell,3)$), `divergence max ell = 4` (degree `11`, `17` modes), `radial_dot max ell = 4` (degree `11`, `17` modes), `scalar max ell = 4`. Retained modal terms match `modal_work.retained_modal_terms`: `0`, `535`, and `619`.
   - Aggregate `measured_support_aggregate` matches across all 7 degree/$\ell$ fields. Saved JSON rational bit-lengths peak at `14` bits (`10080/11` norm at $\ell=5,|m|=3$; `13` bits in modal profiles/derived scalars; `11` bits in `source_vectors_b1`/harmonics), consistent with the driver's `21`-bit intermediate verifier peak and `16`-bit modal-work diagnostic (`fischer_internal_bits_unchecked = true`).

4. **Shear congruence ($100/100$ entries) & modal linearity ($50/50$ profiles):**
   - $M = I_{10} + \frac{1}{2} E_{0,1} - \frac{1}{3} E_{7,8}$ and $M^{-1}$ satisfy $MM^{-1}=M^{-1}M=I_{10}$.
   - All `100/100` entries of $M^T G M = G'$ match identically. Base `gram_bar` is strictly diagonal (and identical between `pure_momentum_axis` and `monopole_mixed`); sheared $G'$ exercises nontrivial off-diagonal entries $G'_{0,1}=G'_{1,0}=189/8$ and $G'_{7,8}=G'_{8,7}=-693/8$ plus shifted diagonals $G'_{1,1}=G_{1,1}+\frac{1}{4}G_{0,0}$ and $G'_{8,8}=G_{8,8}+\frac{1}{9}G_{7,7}$.
   - All `30/30` stored Cartesian source components satisfy $b'_{a,i}=\sum_b M_{ba} b_{b,i}$, and all `50/50` modal profiles satisfy $P'_a = (M^T P)_a$ over **619 total $(\ell,m,k)$ union entries** (`0` mismatches, `0` cancelled-to-zero entries), matching every field of `shear_verification.rows`. All 10 profiles in actively sheared columns (`E1`, `B3`) change nontrivially; all 40 profiles in the 8 unmixed columns remain identical.

5. **Exact zero retention & final coverage:**
   - All 150 profile slots are retained without omission: `94` nonzero and `56` exact-zero (`50` in `pure_momentum_axis` under a positive-definite diagonal Gram matrix; `3` in `monopole_mixed` and `3` in `monopole_mixed_sheared`: `B1.component_2`, `B1.divergence`, `B1.radial_dot`, reflecting purely azimuthal $xy$-plane $B_1$).
   - Replay file SHA256s/bytes (`4c22a946...`, `4f02ef17...`, `14ba0b74...`) and `canonical-modal-control-progress.jsonl` (`87f06cb9...`, `32592` bytes, `58` sequential events) reconcile identically with `canonical-modal-control-results.json` (`cases_completed=3`, `profiles_verified=150`, `norms_verified=60`, `shear_profiles_verified=50`, `passed=true`, `final_checks_passed=true`, `incomplete=false`, `archived_targets_used=false`).

---

## 2. Scope Boundary: Stored Replay vs. Source-to-Catalog Obligation

- **Proven by this offline replay:** Exact rational arithmetic and schema integrity **downstream** of the saved `source_vectors_b1`, `gram_bar`, and `encountered_harmonic_polynomials` (plus independent first-principles verification of the 60 saved Condon–Shortley solid harmonics).
- **Not proven by this offline replay:** The **upstream source-to-catalog obligation** — that saved `source_vectors_b1` and `gram_bar` were generated by unmodified frozen `five_polarizations` / `tensor_from_labels` / `higher_local_geometry` / `prepare_spatial_canonical` under the authorized runtime envelope. Lifecycle, source-hash pinning, RSS/wall telemetry, and archival provenance remain owned by root's separate audit and are not duplicated here.
- **Unchanged scientific caveats:** All 8 downstream outputs (`g_York`, `g_total`, `kappa`, `Ec`, `gram_square_energy`, `u4`, `independent_H6`, `four_graviton_amplitude`) remain unavailable; `full_functional_validation`, `physical_error_certified`, and `cap_adequacy_measured` remain `false`.
