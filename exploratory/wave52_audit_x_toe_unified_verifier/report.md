# Wave 52 Track 3 (`W52-XTOE-UNIFIED-VERIFIER`): Cross-Family Adversarial Audit of PR #103 and PR #102

**Audit verdict:** **`AMENDED`** (`0` physical refutations; `7` verified hardening, diagnostic-attribution, tolerance-coupling, and cross-document amendments).  
**Target commit:** `d72982ad3dec5f288629544fb86376539a8b541c` (PR #103, `W52-TOE-UNIFIED-VERIFIER`, verdict `PINNED_FINISH_LINE_A_VERIFIED`).  
**Companion commit:** `74904d8400f0533c614cd59daa371146d9be1227` (PR #102, `W52-PAPER5-AND-MAP-V16`).  
**Immutable Task-0 freeze:** `d41ce6f001897a4e807ca66f29d0020ed762b59c` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` byte-unchanged through final `HEAD`).  
[Frozen gate](design_gate.json) · [Frozen reducer](verdict.py) · [Audit verdict](results/verdict.json) · [Probe A](results/probe_a.json) · [Probe B](results/probe_b.json) · [Probe C](results/probe_c.json) · [Probe D](results/probe_d.json)

## 1. Executive Summary

All physical and mathematical claims certified in PR #103 hold under independent cross-family re-computation on `spark-0808` (`$0` paid spend), isolated fresh-clone replays of PR #103 and PR #102, read-only `api.gigalean.org` declaration verification, and independent Lean 4.36.0 zero-axiom compilation. All five counterfactual repair sets (`F0`, `F1`, `F2`, `F3`, `F123`) close as `PINNED_FINISH_LINE_A_VERIFIED` through PR #103's unchanged frozen reducer (`aa315ea98b0089ef0f9098322c3f10f1d464c602a847522399bb7f15db689766`).

The audit assigns **`AMENDED`** rather than `VERIFIED` because seven concrete, reproducible non-physical gaps were proven:

1. **Level-4 reducer coverage gap (`G01`–`G10`):** `10/10` fresh Level-4 adversarial tampers targeting PR #103's newly introduced card fields and sidecar JSONs survive PR #103's frozen `verdict.py` unchanged (`PINNED_FINISH_LINE_A_VERIFIED`). On `card`, `verdict.py` checks only 4 `canonical_parameters` keys and 2 Horizon provenance commits, while `24/38` of PR #103's own tamper vectors rely solely on the pinned source SHA-256 lock rather than physical or structural checks.
2. **Level-4 secondary-checker gap (`G02`):** Replacing `results/gigalean_crossref.json` declarations with a single fabricated theorem and valid 64-hex digest (`"a" * 64`) survives both `verdict.py` and `gigalean_crossref.py --check` (`returncode = 0`), because `gigalean_crossref.py` validates schema/hex syntax rather than declaration digests or `sorry_count`.
3. **Live `spark-0808` LSODA diagnostic attribution:** PR #103's report attributes the 8 Fortran `lsoda-- warning` lines to the `no_2to2` fallback. Live OS-fd isolation on `spark-0808` proves the `no_2to2` LSODA fallback emits `0` machine-step warnings (`n in [0, 32]` is never negative), while all five independent high-precision solvers agree on $T_{\rm frag} = 6.1221291479 \times 10^8\,\mathrm{GeV}$ to $3.01 \times 10^{-10}$ relative. The 8 Fortran lines at `r1 = -0.1119762314579D+01` originate from `kinetic.py`'s LSODA cross-check starting at $x_0 = \ln(M_{\Phi_1}/T_{\rm frag}) = -1.119762314579$.
4. **RGE-to-VL tolerance coupling inside PR #103:** `scientific_replay.py` admits `rel_tol = 5e-7` on freshly solved RGE masses $(M_D, M_Q)$, whereas `verdict.py` enforces `rel = 2e-8` on `fresh["rank"]` against `fixed_M_D_GeV` and `fixed_M_Q_GeV` (bypassed in PR #103 because `scientific_replay.py` feeds archived `evidence.json` masses into `_rank2_vl_widths_and_fcnc`). Evaluating the independent mass-basis/CKM width matrix (`decay_audit.py`) at the pinned `fixed_M_D/M_Q` agrees to $1.7 \times 10^{-15}$ (closing `F1`/`F123`), whereas propagating Spark `coupled_flow.py`'s valid $6.12 \times 10^{-8}$ RGE shift into `fresh["rank"]` triggers a false-positive `"VL width replay"` rejection.
5. **PR #102 vs PR #103 Regge source distinction:** All 31 shared numerical and structural invariants match within display rounding, except PR #103 quotes the primary Horizon R3 maximum local Regge slope (`1.9980665003`) while PR #102 quotes the X-Horizon R3 audit maximum (`1.99813`, $\Delta = +6.35 \times 10^{-5}$; both strictly below `2`).
6. **PR #102 single-branch clone portability:** In a strict single-branch clone of `main` without unreachable excluded-branch objects, PR #102's `verify_facts.py:426` calls bare `git merge-base --is-ancestor` expecting exit code `1` and fails with exit code `128` (PR #103 avoids this via `cat-file`/`rev-list`). Once the four excluded commits exist as unmerged local objects (`HEAD` unchanged), PR #102 passes `reproduce.py --check` (`exit 0`).
7. **External index lag disclosure:** Live `api.gigalean.org` indexes `ricfulop/fuzzy-null-cone-gravity` at PR #100 (`b2ac9714176dbbc3a8415a0509b8a2edc3650be9`), matching PR #103's disclosure; all four pinned own-repo files are byte-identical from PR #100 through PR #103 with `0` sorries.

## 2. Probe A: Isolated Fresh-Clone Replay, Cross-PR Consistency, and Level-4 Tamper Suite

In a fresh isolated single-branch clone of `d72982ad3dec5f288629544fb86376539a8b541c` (removed after replay):

- **PR #103 (`exploratory/wave52_toe_unified_verifier/`):** `44/44` pytest passed, `reproduce.py --check` exited `0`, `91/91` zero-axiom Lean 4.36.0 theorems and `91/91` live mutations killed, byte-identical mirror (`32` files), and exact frozen Task-0 SHA-256 digests (`design_gate.json` `e5f764cb...`, `verdict.py` `aa315ea9...`, `tests/test_gate.py` `014637b6...`).
- **PR #102 (`exploratory/wave52_paper5_and_map_v16/`):** `22/22` pytest passed, byte-identical mirror (`22` files). Strict single-branch `reproduce.py --check` exited `1` at `verify_facts.py:426` (`excluded ancestry c3c4dca4...: 128`); after fetching the four excluded commits into unmerged detached refs (`HEAD` unchanged), `reproduce.py --check` exited `0` (`20/20` Lean theorems, `20/20` live mutations killed, exact PDF bytes, headless browser checks passed).
- **PR #102 vs PR #103 reconciliation:** `31/31` shared invariants consistent (`parameter_sha256`, `amd_bounds_sha256`, $W=411$, $g_*=186$, $\mathrm{Str}=-129$, $50$ KLT blocks, $+1/72$ det, $343/343$, $125/125$, $0/27$, $72/72$ AMD-01, $8/8$ controls, $128$ Page rotations, $M_U$, $\Lambda_{\rm sp}$, $A_{\min}$, $A_{13}$ root, Theorem A UV edge, $\sin\delta$, $\Delta N_{\rm eff}$, $T_{\rm dec}$, $n_s$, $r$, $A_s$, $f_a$, $m_a$, $\Omega_a h^2$, spurion shift). Campaign Lean ledger reconciles cleanly: $8{,}804$ (through PR #101) $+ 20$ (PR #102) $+ 91$ (PR #103) $= 8{,}915$ theorems (excluding this audit's `31` local theorems).
- **38/38 PR #103 tamper replay:** Isolated child calls to unchanged PR #103 `verdict.py` rejected `38/38` vectors: `14/38` caught by physical/structural/cross-binding checks (`F01, F02, F04, F05, F07, F08, F09, F10, H01..H06`) and `24/38` caught solely by the `pinned content:` SHA-256 digest lock (`T1..T4, E01..E18, F03, F06`).

| Vector | Target surface in PR #103 | `verdict.py` (`aa315ea9...`) | Secondary checker | Secondary disposition |
| --- | --- | --- | --- | --- |
| `G01` | `card.quarantine` (W1/W2/W4/Theorem A cleared) | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `toe_unified_verify.py --check` | `CLOSED` (`artifact drift`) |
| `G02` | `results/gigalean_crossref.json` (fabricated theorem + 64-hex fake SHA) | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `gigalean_crossref.py --check` | **`SURVIVED`** (`rc = 0`) |
| `G03` | `card.pillars.4_Eikonal_3PM` (`A3/A4/A5/A7/A13` altered) | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `toe_unified_verify.py --check` | `CLOSED` (`artifact drift`) |
| `G04` | `card.spark_replay_summary` (counts corrupted) | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `toe_unified_verify.py --check` | `CLOSED` (`artifact drift`) |
| `G05` | `no_2to2_LSODA_fallback_calls` zeroed in `card` + `fresh` | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `toe_unified_verify.py --check` | `CLOSED` (`artifact drift`) |
| `G06` | `card.provenance` PRs `86, 88, 90, 100, 101` forged | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `toe_unified_verify.py --check` | `CLOSED` (`artifact drift`) |
| `G07` | `card.calibration` `W292/W411` scaling distorted | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `toe_unified_verify.py --check` | `CLOSED` (`artifact drift`) |
| `G08` | `card.pillars.3_Scattering` (`c_hh = c_R2 = 1.0`) | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `toe_unified_verify.py --check` | `CLOSED` (`artifact drift`) |
| `G09` | `results/lean_audit.json` (`sorryAx`, `sorry = 1`) | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `lean_certificate.py --check` | `CLOSED` (`artifact drift`) |
| `G10` | `results/figure_data.json` (numerical series distorted) | `SURVIVED` (`PINNED_FINISH_LINE_A_VERIFIED`) | `make_figures.py --check` | `CLOSED` (`artifact drift`) |

## 3. Probe B: Independent Numerical Cross-Check on DGX Spark (`spark-0808`, `$0` Spend)

The accepted replay executed on `spark-0808` (`aarch64`, `$0` paid spend, wall time `489.55 s`) from a separate slim compute snapshot (`ec063016660e55d1a8ea9c1aa238e7d2d6e018a6`, direct child of slim base `1f63a926e7cb3d70c21635b74ee96f8847aefbf9`, `647,749` gzipped bytes `< 2.5 MB`, never merged into `research/*`). Experiment ID: `fd4c33a5-c340-453b-b438-66d7ac38e96a`; accepted run ID: `757edc62-0e1e-4489-a709-58f9e8a6dc45`; transport SHA-256: `86f2996aaf2a69ab6dbf67476c5c2221e368aad2be3e1c9ebb53f9d33727f487`; payload SHA-256: `c4b3f48c8141919d9e78e972b47f5688a4bcc8c5be3c42a8fbca39c9abf07340`. All `23/23` frozen scientific checks passed.

| Run ID | Slim snapshot commit | Outcome |
| --- | --- | --- |
| `a9784590-570a-4197-a6e6-73d7a3dbc6b9` | `3b59957976c6b9f80003684b4b453ab329d779c0` | Cancelled (serial `rge18` exceeded target wall budget; parallelized to 9 workers). |
| `09696376-bf66-47af-b58c-e1bb1f0601fd` | `e6d9b08f0c2451858cbd6a03c70bafefb12c3d60` | Stages 1–5 (`rge18`, `amd98`, `klt50`, `species11`, `area_kA`) passed; SciPy 1.11.4 `Radau` hit zero-rate plateau at $n=0$ in `no2to2_hp`. |
| `757edc62-0e1e-4489-a709-58f9e8a6dc45` | `ec063016660e55d1a8ea9c1aa238e7d2d6e018a6` | **Accepted:** all 6 stages completed (`489.55 s`), all `12` chunk digests, `6` payload digests, and `23/23` scientific checks verified. |

| Stage | Independent engine & coverage | Measured agreement vs PR #103 | Frozen tolerance |
| --- | --- | --- | --- |
| `rge18` | `coupled_flow.py`: 18 points (9 split `r_QD = 12`, 9 controls `r_QD = 1`) | `9/9` split pass, `0/9` control pass; max rel diff $M_U = 2.67 \times 10^{-9}$, $M_D = 6.78 \times 10^{-8}$, $M_Q = 6.78 \times 10^{-8}$, $\min\lambda_H = 5.66 \times 10^{-11}$ | $\le 5 \times 10^{-7}$ |
| `amd98` | Live `uv_eft_gate.py` (`BOUNDS_SHA256 = eef277c3...`): all 98 payloads | `98/98` status match, `90/90` protected $c_{hh} = c_{R^2} = 0$, max margin diff `0.0` | $\le 2 \times 10^{-9}$ |
| `klt50` | `four.py` Grassmann + SymPy + exact rational $\mathrm{LDL}^T$ over $\mathbb{Q}$ | `50/50` exact matrix match, `50/50` exact rational PSD over $\mathbb{Q}$, $n=1, J=3$ normalized det `1/72` | Exact `1/72` |
| `species11` | `spark_probe.py`: 11 roots ($\alpha = 10.5\dots 1000.5$) + `W292/W411` | `11/11` roots (`0.0` rel diff), $\alpha=1000.5 \Rightarrow 0.0043082847 M_P$, $\sqrt{411/292}$ rel err `0.0`, $1{,}163{,}623 < 1{,}177{,}177.75 < 2^{21}$ | $\le 5 \times 10^{-8}$ |
| `area_kA` | `cavity.py` (60 dps): 15 rungs $A = 2^{10}\dots 2^{24}$, $k(A) = A/4$ | `15/15` rungs (`0.0` rel diff), final doubling ratio `3.9999962` ($O(A^{-2})$), $c_{\log} = -1.50000503$ | $\le 10^{-9}$ |
| `no2to2_hp` | 5 independent solvers (`Radau_ultra`, `Radau_hp`, `BDF_hp`, `DOP853_hp`, `LSODA_hp`) | 5-solver max rel spread $3.01 \times 10^{-10}$ (all `0` warnings); vs PR #103: $6.57 \times 10^{-11}$; vs R5: $2.25 \times 10^{-10}$ | $\le 10^{-8}$ / $\le 10^{-6}$ |

**High-precision `no_2to2` solver forensic proof:** Because $\Gamma_{\rm tot} \equiv 0$ identically on the pre-broken plateau $n \in [0, n_{\rm bw} \approx 13.3988743368]$ ($b_w \le 10^{-6}$), starting SciPy 1.11.4 `BDF` at $n = 0$ triggers `RuntimeWarning: divide by zero encountered in scalar divide` (reproducing PR #103's exact `6` fallback calls). Advancing analytically across the zero-rate plateau to $n_{\rm bw}$ eliminates all warnings; all five solvers converge on unmodified `model.rhs` (`Radau_ultra` $6.122129147898 \times 10^8\,\mathrm{GeV}$, `Radau_hp` $6.122129147898 \times 10^8$, `DOP853_hp` $6.122129148089 \times 10^8$, `LSODA_hp` $6.122129148253 \times 10^8$, `BDF_hp` $6.122129146058 \times 10^8$), proving PR #103's $T_{\rm frag} = 6.1221291475 \times 10^8\,\mathrm{GeV}$ has zero solver artifact. Live OS-fd probes on `spark-0808` confirm `no2to2_lsoda` emits `0` Fortran lines, whereas `kinetic_lsoda` emits the exact 2 × 4 = `8` Fortran `lsoda-- warning` lines at `r1 = -0.1119762314579D+01` ($x_0 = \ln(M_{\Phi_1}/T_{\rm frag}) = -1.119762314579$).

## 4. Probe C: Read-Only External Pin Audit, Zero-Axiom Lean Audit, and Regulator Separation

- **Strictly read-only `api.gigalean.org` audit (`0` VBM writes):** All `9/9` records in PR #103's `results/gigalean_crossref.json` verified live (`4` `leanprover-community/physlib` at `7e0bd142f6b8a8cb93a262a176659e99affa052e`, `1` `TauCetiProject/TauCeti` at `ba0390d8fd9facf55f1932147519a0b3d99fe411`, `4` `ricfulop/fuzzy-null-cone-gravity` at `b2ac9714176dbbc3a8415a0509b8a2edc3650be9`): `100%` declaration `signature_sha256` match, `0` sorries, and `0` custom axioms across all `265` declarations.
- **Local PR #103 Lean 4.36.0 audit:** Independently compiled `exploratory/wave52_toe_unified_verifier/lean/ToEUnifiedMaster.lean` (`11e11d2d...`) via `lean -j1 -DwarningAsError=true`: `0` imports, `0` sorries, `0` warnings, and strictly empty `#print axioms` on all `91/91` theorems.
- **Regulator separation and scope audit (`9/9` checks passed):** Across `paper1/README.md`, `paper2/README.md`, PR #102, and PR #103, the Paper I finite-matrix nonlinear regulator, the Paper II continuum/Gaunt projected nonlinear regulator, the RG energy scale `k`, and the integer cavity quantum-group level `k(A)` remain strictly distinct and are never equated; Moonshot `W1`/`W2`, `W4` structural walls, Theorem A UV edge (`193.4054`), and open 4D dynamical gravitational consistency remain explicitly quarantined.

## 5. Probe D: Counterfactual Repair Sets and Audit Lean 4.36.0 Certificate

All five counterfactual repair sets executed in isolated child processes against PR #103's unchanged frozen `verdict.py` (`aa315ea98b00...`):

| Set | Independent substitution | PR #103 `verdict.py` outcome |
| --- | --- | --- |
| `F0` | PR #103 archived baseline packet | `PINNED_FINISH_LINE_A_VERIFIED` |
| `F1` | Independent Spark 18-pt RGE + mass-basis `decay_audit.py` VL widths + 50 KLT + 11 species + 15 area `k(A)` | `PINNED_FINISH_LINE_A_VERIFIED` |
| `F2` | Independent Spark `Radau_ultra` `no_2to2` + 24-variant stress/quadrature/wall + 4-history kinetics | `PINNED_FINISH_LINE_A_VERIFIED` |
| `F3` | Independent Spark 98 live AMD-01 scores + Probe C 9/9 read-only pins & 91/91 zero-axiom Lean | `PINNED_FINISH_LINE_A_VERIFIED` |
| `F123` | Joint `F1 + F2 + F3` independent Probe B/C substitution | `PINNED_FINISH_LINE_A_VERIFIED` |

Additional frozen-reducer diagnostics:
- **Pinned-digest sensitivity probe** (`sources.desert.rge.M_U *= 1 + 1e-12`): rejected solely by `"pinned content: desert"`.
- **RGE-to-VL tolerance mismatch probe** (propagating Spark `coupled_flow.py` $6.12 \times 10^{-8}$ shift in $M_D, M_Q$ into `fresh["rank"]`): rejected by `"VL width replay"` (`rel = 2e-8` vs PR #103's `5e-7` RGE tolerance).

**Audit Lean 4.36.0 certificate:** Pure-`Init` [Wave52XToEVerifier.lean](lean/Wave52XToEVerifier.lean) (`667cb2ed...`) compiles with `lean -j1 -DwarningAsError=true` with `0` explicit imports, `0` unfinished proofs, `0` warnings, strictly empty axioms (`[]`), `31/31` theorems proved, and `31/31` (`100%`) live semantic mutations killed ([lean_audit.json](results/lean_audit.json)).

## 6. Figures and Portable Offline Verification

All three figures embed Arial only (`pdffonts` verified), export `300 dpi` PNGs, contain zero banned text tokens (`pdftotext` verified), and were visually inspected for label overlap and clipping ([figure_data.json](results/figure_data.json)):

| Figure | PDF | PNG |
| --- | --- | --- |
| PR #103 38-vector tamper partition and Level-4 (`G01`–`G10`) matrix | [PDF](figures/01_tamper_and_level4.pdf) | [PNG](figures/01_tamper_and_level4.png) |
| High-precision 5-solver `no_2to2` convergence and `W292/W411` species roots | [PDF](figures/02_no2to2_and_species.pdf) | [PNG](figures/02_no2to2_and_species.png) |
| Independent Spark parity vs tolerances and 60-digit area-scaled `k(A)` convergence | [PDF](figures/03_spark_parity_and_area.pdf) | [PNG](figures/03_spark_parity_and_area.png) |

From the committed lane, its byte-identical mirror (`artifacts/wave52-audit-x-toe-unified-verifier-2026-12-10/`), or a fresh single-branch clone simulating squash-merge onto `d72982ad3dec5f288629544fb86376539a8b541c`:

```shell
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```
