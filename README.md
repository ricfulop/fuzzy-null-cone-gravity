# Quantum Gravity

**Author:** Ric Fulop, Center for Bits and Atoms, Massachusetts Institute of Technology (under Prof. Neil Gershenfeld's supervision).

This repository houses four research manuscripts, `193` zero-`sorry` Lean 4 formal proofs (`200` public Lean declarations across this repository and archived campaign branches), certified 4D graviton S-matrix and matrix-model bootstrap suites, nonperturbative GPU/CPU verification labs, and the December 1, 2026 MIT presentation bundle.

> **Scientific Scope:** Every manuscript and verification report distinguishes formally proved theorems, certified numerical dual bounds, and open physical frontiers. Do not equate the distinct nonlinear regulators across papers or waves, and do not extrapolate finite-dimensional or semiclassical checks into an unconditional proof of full 4D quantum gravity.

---

## Research Manuscripts (164 Pages in This Repository)

| Manuscript | Folder | Read PDF | Highlights & Verification |
| :--- | :--- | :--- | :--- |
| **Paper I** — *A Finite-State Model of Quantum Gravity in a Causal Diamond* | [`paper1/`](paper1/) | [Reading PDF](paper1/paper_reading.pdf) · [Technical PDF](paper1/paper.pdf) (`36p`) | Finite-state matrix benchmark; `69` zero-`sorry` Lean 4 proofs; `84× H100/H200` nonperturbative 4-point HMC (`2.31M` configs); `119/120` OS reflection-positivity checks · [README](paper1/README.md) |
| **Paper II** — *Toward Interacting Einstein Gravity from Finite Causal-Diamond States* (**Draft v0.5.2**) | [`paper2/`](paper2/) | [Working Draft v0.5.2 PDF](paper2/paper2_einstein_gravity.pdf) (`61p`) | Exact `10^-15` 5-helicity KLT for Bondi–Sachs & $\bar\gamma=e^Q$ ADM; `2e-7` covariant 6-ghost PV 1-loop match to Dunbar–Norridge; pure-GR Dirichlet Brown–York cavity coercivity ($E_{\max}=R_*/G$, 4/4 Yamabe ray crossings); $SO(3)$-equivariant $U_q(\mathfrak{sl}_2)_k$ corners; `0.0040%` Page greybody; **`200/200` local CPU tests passing** · [README](paper2/README.md) |
| **Paper III** — *Finite-$N$ Gauged Thermal KMS Bootstrap for $SU(3)$ Matrix Quantum Mechanics and BMN Fuzzy Spheres* | [`paper3_su3_kms/`](paper3_su3_kms/) | [Manuscript PDF](paper3_su3_kms/su3_thermal_kms_bootstrap.pdf) (`23p`) | Exact finite-$N$ Cayley–Hamilton & coset-superselection closure (`829x–52,122x` bound collapse); `18` zero-`sorry` Lean 4 proofs; `99,124`-state $SU(2)$ 3-matrix ED; certified BMN KMS separation & emergent thermal attraction · [README](paper3_su3_kms/README.md) |
| **Paper IV** — *Four-Dimensional Graviton S-Matrix Bootstrap, Non-String Causality Obstructions, and Black-Hole Entropy Ceilings* | [`paper4_4d_graviton_bootstrap/`](paper4_4d_graviton_bootstrap/) | [Manuscript PDF](paper4_4d_graviton_bootstrap/four_d_graviton_bootstrap.pdf) (`44p`) | Zero-truncation & non-projective 4D spinning bootstrap (`4,926` certified solves); 110-digit 4-gate kill of `14/14` KLT tree families; `0/17` AS/IDG/LW/Fakeon 4D causality audit (2-Point Spin-2 Stieltjes Obstruction); No Pure-Gravity $2\to N_{\mathrm{BH}}$ Self-Completion (`M_new <= 0.6016 M_Pl,std` at `R=12`, zebra dissolution, `-42.1%` island) · [README](paper4_4d_graviton_bootstrap/README.md) |

---

## MIT Presentation Bundle (December 1, 2026)

All presentation materials live in [`presentations/mit-2026-12-01/`](presentations/mit-2026-12-01/):

- **Slides (28 pages, Arial-only, visually audited):** [PDF](presentations/mit-2026-12-01/MIT_Quantum_Gravity_Talk_2026-12-01_v2.pdf) · [Editable PPTX](presentations/mit-2026-12-01/MIT_Quantum_Gravity_Talk_2026-12-01_v2.pptx) · [Interactive HTML Deck](presentations/mit-2026-12-01/mit_presentation_slides_v2.html)
- **Interactive Campaign Explorer (20 clickable nodes):** [Campaign Visual Map HTML](presentations/mit-2026-12-01/campaign_visual_map_v2.html)
- **Spoken Script & 7-Question MIT Physicist Q&A:** [Narrative & Script](presentations/mit-2026-12-01/MIT_Presentation_Narrative_and_Script_v2.md)
- **Audited Telemetry & Moonshot Ledgers:** [`campaign_metrics_audit_v2.json`](presentations/mit-2026-12-01/campaign_metrics_audit_v2.json) · [`moonshots_results.json`](presentations/mit-2026-12-01/moonshots_results.json)

---

## Key Breakthroughs & Exploratory Suites ([`exploratory/`](exploratory/))

Beyond the four compiled manuscripts, [`exploratory/`](exploratory/README.md) contains 13 complete, audited verification suites (`Attacks 1–4`, `Sprint 2 Fronts 1–4`, and `Moonshots 1–5`) with code, Lean 4 proofs, `report.md`, `decisions.tsv`, and 300-dpi Arial figures:

### 1. Operator-Algebraic & Cavity Quantum Gravity Unification (Lean 4 Verified)
- **Observer-Dressed Crossed-Product Type $\mathrm{II}_1$ Resolution** ([Sprint 2 Front 4](exploratory/observer_dressed_typeII1_prop3/report.md) · [Lean 4](exploratory/observer_dressed_typeII1_prop3/observer_dressed_prop3.lean), `5` theorems `0 sorry`): Smooth Gamma thermal clocks crush Paper II's 2-body IR Lorentz boost compression defect by **`8.5 × 10^7×`** (`7.33 → 8.58e-8`) while simultaneously tightening Type $\mathrm{II}_1$ Generalized Second Law accuracy by **`57×–135×`** across all four horizon pulses.
- **Unified Dressed Cavity–Corner Synthesis & Postulate Reduction** ([Moonshot 3](exploratory/unified_cavity_ii1/report.md) · [Lean 4](exploratory/unified_cavity_ii1/unified_cavity_ii1.lean), `17` core theorems / `24` declarations `0 sorry`, `7/7` pytest): Welds the smooth-Gamma Type $\mathrm{II}_1$ clock onto Paper II's pure-GR Dirichlet Brown–York cavity ($0 \le H_{\mathrm{BY}} \le R_*/G$) and braided $U_q(\mathfrak{sl}_2)_k$ corners — **eliminating Paper II Postulate P1** (deriving Planck pixel cap, $\ell_{\max}\sim\sqrt{A_*/G\hbar}$, $k=G E_{\max}^2/(\gamma\hbar)$, $j_{\max}=k/2$) and **deriving Postulate P3 extensivity** (reducing 4 UV postulates to 2). Simultaneously achieves exact Kaul–Majumdar $c_{\log} = -3/2$, **`1.30 × 10^{10}×`** double-cutoff cavity boost collapse (`7.457 → 5.73e-10`), live cooled-pulse GSL (`2.73e-14`), positive Euclidean glued transfer operator $T_{\mathrm{glue}} \succeq 7.97\times 10^{-14}$ (`dim = 108`), and a **`65,536`-dim unitary Page curve** purifying to **`4.44e-16` nats**.

### 2. Certified 4D Graviton S-Matrix & Causality Landscape
- **Minimal 4D Greyzone Inverse-Design** ([Moonshot 1](exploratory/nonstring_4d_graviton/moonshot1_minimal_greyzone/report.md), `1,795` solves, `675` Farkas/conic witnesses): Every sub-linear spin trajectory ($\gamma \in \{0.50, 0.75\}$) is **Farkas-infeasible everywhere (`0.0000`)** on `vs64/96/128`, flipping sharply at **$\gamma_c = 1.0$** (`vs128` crosses Virasoro–Shapiro $\alpha_{\mathrm{VS}}=2.0$ at `M_gap = 0.1949 M_Pl,std`); hard spin cutoffs $J_{\max,\mathrm{grey}} \le 12$ fail across `11/11` grids; removing elastic reflectivity ($\rho_{\max} = 1.0$) triggers a **`>14.5×` first-order reflective-mirror cliff**, tightening refined `R = 12` by `40.8%` to **`0.3565 M_Pl,std`** (`-70.0%` `g_0^max`).
- **Deep Non-Perturbative 4D QG Master Scorecard** ([Moonshot 4](exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/report.md), `48` Modal CPU workers, `70`-digit verification): Coupled vertex-dressed AS/FRG hits strict obstruction **`Phi_min = 1.8003 > 0`** (`93,850` DE evals; $f = F(\sigma_3)/\sigma_3$ strictly violates spin-2 unitarity `min Im a_2 = -0.2952`); anomalous dimension **$\eta_N = 0$ is the unique knife-edge** ($\eta_N < 0$ forces exact Oehme–Zimmermann $\int_{0^+}^\infty \sigma = -1$ to `1.30e-68`, collapsing to exact Stelle ghost at $\eta_N = -2$; $\eta_N > 0$ drives Regge $\alpha_{\max} = 2 + \eta_N > 2$); exact Fakeon/Lee–Wick single-wavepacket Ehrenfest–Wigner advance **`2*sqrt(2*pi) = 5.013257 sigma_t`** (`3.62e-71`, `b_macro = 8.36/M` at `G_N s = 5000`); across **26 models**, only String Theory (`Type II` 6/6, `Heterotic` 6/6) passes (`0/24` non-string/IR-EFT); discovered an exact physical-sheet UHP complex mass pole in 4D Benincasa–Dowker Causal-Set $g_4^{\mathrm{BD}}(s)$ at **`s_* = (25.3840 + 3.7952 i)/l_rho^2`**.
- **Basis-Independent Regime-II Cauchy, Finite-Width Survivors, & Non-10D 4D Helicity Windows** ([Moonshot 2](exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth/report.md), `10/10` verified): Cured Front 1's Hurwitz failure in the Hodges/BGK $W_{12|345}$ basis (`VS - EH` passes `5.84e-5`), keeping all-level ($n\to\infty$) Regime II honestly **OPEN**; under crossing-symmetric second-sheet widths (exact Herglotz lower bound `c_Gamma >= 0.2500`), **`VS + 5.0 H_3^{(2)}`** passes 5/5 gates and raises the unitarity ceiling (`3.85 → 4.53`) while **Second-Sheet Ghost Persistence** kills `Coon q=0.85` and `Curved n^{0.85}` (`0/20`); uncovered **3 genuinely new non-10D 4D helicity-split / $w_{1+\infty}$ UV windows** (80-digit $2\times 2$ PSD inside Attack 1 bounds).

### 3. Finite-$N$ Matrix Quantum Gravity & Emergent 4D Spacetime
- **4-Matrix Mini-IKKT / $D=4$ $\mathcal{N}=1$ SUSY Matrix Model** ([Moonshot 5](exploratory/mini_ikkt_4d_bootstrap/report.md) · [Lean 4](exploratory/mini_ikkt_4d_bootstrap/mini_ikkt_4d_theorems.lean), `8` theorems `0 sorry`, `72` Modal H100/A100 GPU ensembles): Commuting BPS cores cancel $+4gr$ linear confinement identically (**`1.58e-15`**), exposing strictly attractive $-3/8\,Y_4^{\mathrm{core}}/r^3$; Lean 4 proves the $SU(2)$ emergent-4D rank-3 obstruction ($\det_{4\times 4} G = 0$) vs. $SU(3)$ 4D separation; `15.4×` Pure $SO(4)$ YM KMS tightening with **36/36** interacting GPU averages strictly inside certified KMS bounds; exact quaternionic SUSY ($\det\mathcal{M} \ge 0$ to `1.8e-12`) inflates $\lambda_1$ `5.2×–7.4×`; Myers flux drives a **`>1000:1` $(3+1)$D spatial-to-temporal split** at $N=16$; honestly finds that while the bosonic spin-2 quadrupole is the lightest quadratic mode (`m_2/m_0 = 0.720`), it remains strictly gapped and grows with $N$.

---

## Local Build & Verification (CPU & Lean 4 — Zero GPU Launches)

All local commands run strictly on CPU without launching remote GPU jobs (GPU sweeps require explicit compute authorization):

```bash
# Paper I (build PDFs)
cd paper1 && pdflatex paper.tex && pdflatex paper.tex && pdflatex paper_reading.tex && pdflatex paper_reading.tex

# Paper II v0.5.2 (build 61p PDF & verify 200/200 local CPU tests — see paper2/README.md)
cd paper2 && pdflatex paper2_einstein_gravity.tex && pdflatex paper2_einstein_gravity.tex

# Paper III (23p) and Paper IV (44p)
cd paper3_su3_kms && pdflatex su3_thermal_kms_bootstrap.tex && pdflatex su3_thermal_kms_bootstrap.tex
cd paper4_4d_graviton_bootstrap && pdflatex four_d_graviton_bootstrap.tex && pdflatex four_d_graviton_bootstrap.tex

# Exploratory Lean 4.36.0 proofs (0 sorry) and local CPU pytest suites
lean exploratory/observer_dressed_typeII1_prop3/observer_dressed_prop3.lean
lean exploratory/bmn_3mat_kms_bootstrap/bmn3_su2_su3_theorems.lean
lean exploratory/unified_cavity_ii1/unified_cavity_ii1.lean
lean exploratory/mini_ikkt_4d_bootstrap/mini_ikkt_4d_theorems.lean
pytest -v exploratory/bmn_3mat_kms_bootstrap/test_bmn3_algebra.py \
          exploratory/unified_cavity_ii1/test_unified_cavity_ii1.py \
          exploratory/mini_ikkt_4d_bootstrap/test_mini_ikkt_4d.py
```

---

## Repository Organization & Branch Conventions

- Keep changes for each paper isolated to its own folder (`paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/`). Cross-paper or root edits must be intentional and described in the pull request.
- Exploratory verification suites live under [`exploratory/`](exploratory/), and presentation bundles under [`presentations/`](presentations/mit-2026-12-01/).
- Full commit-level history for earlier campaign checkpoints (including the `76` Lean 4 theorems on `explore/24h-qg-campaign` and the individual `explore/attack*`, `explore/sprint2-*`, `explore/moonshot*`, and `manuscripts/paperA-su3-kms-and-paperB-4d-graviton` branches) is preserved on `origin`.

## License

MIT License — see [LICENSE](LICENSE).
