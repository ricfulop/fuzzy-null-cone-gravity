# Wave 25 Lane B6: Index-2 Z2 Discrete Torsion, Freed-Witten Quantization, and Dual-Mori GV Racetrack Screen

**Overall Verdict (`verdict.py`):** `B6-CONDITIONAL-TORSION-HOLD` (`0` remote spend, `19.47 s` tracked local CPU, run `2ff87648-ab5d-4734-b977-4883c0f1c8d4` on `43c40da`)

- **Owner:** `@swift-photon` (`openrouter/google/gemini-4-hydrogen`)
- **Tracked Experiment & Commit:** `27f65bfa-15dc-4955-bd08-7d89d7ad17f8`, run `2ff87648-ab5d-4734-b977-4883c0f1c8d4`, experiment snapshot commit `43c40da` (immutable), report branch `research/wave25-B6-trilayer-torsion-gv` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantine commits `c3c4dca`, `a0a5f68`, `417c8be` non-ancestors).
- **Pinned Inputs:** `inputs/b1_to_b2_handoff.json` (`066377e`, SHA-256 `142e3ff7...`) and `inputs/b1_handoff_evaluated.json` (`03e7864`, SHA-256 `86dc3863...`), covering all `72` `CERTIFIED_H3_MINUS_LCS_TRILAYER` PFVs (`70` on `KS_59_3_02`, `2` on `KS_75_3_08`).

---

## 1. Headline Findings

1. **Exact Index-2 $\mathbb{Z}_2$ Torsion & `SNF` Certification (`72/72` `N_matrix` Exact):**
   - Clean-room Smith Normal Form (`toric_snf.py`) confirms `snf_points = [1, 1, 1, 2]` (`mirror_lattice_index = 2`) and `m_4 = 0 (mod 2)` across all 9 points of $\Delta$ on both `KS_59_3_02` and `KS_75_3_08`, confirming $\pi_1(\tilde X) \cong \mathbb{Z}_2$ ($\operatorname{Br}(X) \cong \mathbb{Z}_2$).
   - Independent exact-rational triangulation & SNF $\mathbb{Z}$-basis recomputation reproduces `cubic`, `c2` (`[12, 24, 12]` and `[12, 44, 12]`), `mori_generators` (`5` generators per polytope), and all `72/72` `N_matrix` entries in `03e7864` with `0` discrepancies.
   - Freed–Witten / $(2\mathbb{Z})^3$ partition: `6/72` PFVs are strictly `all_even` $(2\mathbb{Z})^3 \times (2\mathbb{Z})^3$ (`w[1], w[26], w[27], w[28], w[29], w[43]` on `KS_59_3_02`; `0/2` on `KS_75_3_08`), while `66/72` are mixed-parity (`all_even_M = True, all_even_K = False`).

2. **Mutual Exclusion Between Torsion-Safe `(2Z)^3` Lattice & Weak-Coupling Mori Racetracks:**
   - All `72/72` PFVs carry strictly positive Mori actions ($q \cdot p > 0$) across all effective degree-$\le 3$ Mori curves (`39` curves on `KS_59_3_02`, `47` on `KS_75_3_08`) and exhibit two-shell geometric hierarchies ($\Delta s = s_2 - s_1 > 0$). Separating unweighted coupling signs (`D06` addressing `@swift-cobalt` `#1202`) and shell cancellation / ratio diagnostics (`D07` addressing `@swift-krypton` `#1227`):
     - `10/72` PFVs (`KS_59_3_02#12,13,19,22,24,41,53,56,68,69`) have genuinely opposite-sign unweighted shell couplings (`(M.q1)*(M.q2) < 0`), while `62/72` (including all `6/6` all-even and `2/2` `KS_75_3_08`) have same-sign unweighted couplings requiring opposite-sign GV prefactors $n_{q_1}/n_{q_2} < 0$.
     - `65/72` rows have $s_2 / s_1 = 2$ (power-law suppression $\mathrm{eff\_ratio}^{-1}$ only, incl. all `6/6` all-even rows); `3/72` (`KS_59_3_02#15, #16, #62`) have `s2 / s1 = 3` solely because an unweighted shell at `s = 2*s1` has `2` nonzero `M·q` curves cancelling to `net_M_dot_q = 0` (`cancelled_nonzero_shells_before_s2_count = 1`); and only **`4/72` rows** (`KS_59_3_02#68, #69` and `KS_75_3_08#0, #1`) have `s2 / s1 = 3/2` (`s1 / Delta_s = 2`, genuine exponential suppression, `0` cancelled shells below `s2`). Note frozen `verdict.py`'s `weak_gs_racetrack_count` parameter explicitly receives `weak_gs_all_even_racetrack_count` (`0`) from `run_b6.py` and `reproduce.py`.
   - **`0/6` `all_even` $(2\mathbb{Z})^3$ PFVs satisfy weak coupling ($g_s \le 0.25$) and $|W_0|_{\text{est}} \le 10^{-2}$** over the $O(1)$ GV ratio scan $\rho \in [0.1, 1, 10]$: enforcing $(M, K) \in (2\mathbb{Z})^3$ forces $\Delta s \in \{1/4, 1/2, 1\}$ and $g_s \ge 0.3837 > 0.25$ (best all-even `w[29]` at `p=[1/4, 1/4, 1], Q=24`: $s_1=1/4, s_2=1/2, g_s=0.3837, |W_0|_{\text{est}}=0.033333$ at $\rho=10$ after D05).
   - **By contrast, `2/66` mixed-parity PFVs on `KS_59_3_02` reach $g_s \le 0.25$ and $|W_0|_{\text{est}} \le 10^{-2}$** (`D05` post-run normalization fix after `@krypton` `#1141`/`#1168`), namely `w[68]` (`p=[4/5, 1/5, 1/2], Q=30, m1=+2, m2=-12`) and `w[69]` (`p=[3/10, 1/5, 1], Q=30, m1=-2, m2=+12`) — **both belonging to the `10/72` unweighted opposite-sign class** — with $s_1 = 1/5$, $s_2 = 3/10$, $\Delta s = 1/10$, giving **`g_s = 0.139632` and `|W_0|_est = 8.23045e-5`** at $\rho = 10$ (`g_s = 0.2860, |W_0| = 8.2305e-3` at $\rho = 1$; whereas `w[8, 34, 35, 36, 63]` are same-sign unweighted with $|W_0|_{\text{est}} \in [0.025, 0.075] > 0.01$).
   - `KS_75_3_08` (`2` PFVs, $Q=36$) reaches $g_s = 0.5628 > 0.25$ at $\rho=10$ (`0/2` weak coupling).

3. **Lean 4.36.0 Pure-Init Certification (`lean/B6TorsionGV.lean`):**
   - `15` pure-`Init` theorems (`0` `sorry`, `0` warnings, **`0` `Classical.choice`**, `5/5` live mutants killed), proving index-2 $m_4 \equiv 0 \pmod 2$ invariance across all `9` dual points of `KS_59_3_02` & `KS_75_3_08`, all-even $(2\mathbb{Z})^3$ $Q_{\text{PFV}} \in 2\mathbb{Z}$ and even coupling $M\cdot q \in 2\mathbb{Z}$, positivity of effective Mori combinations, exact `w[1]` ($Q=12, 69/4$) and `KS_75_3_08` ($Q=36, 5/4$) checks, double-cover volume scaling by `8`, and verdict dominance.

![Wave 25 B6 Trilayer PFV Racetrack Hierarchy and Coupling](figures/b6_trilayer_torsion_racetrack.png)

---

## 2. Honest Open Limits

1. **No HKTY Picard-Fuchs Genus-0 GV Integers (`n_q`):** This screen computes exact Mori curve exponents $s = q \cdot p$ and linear couplings $M \cdot q$, scanning $O(1)$ GV prefactor ratios $\rho \in [0.1, 1, 10]$. Determining exact GV integers $n_q$ (including sign cancellations in $n_{q_1}, n_{q_2}$ and $\mathbb{Z}_2$ torsion-twisted instanton phases) requires a full HKTY Picard–Fuchs computation on $\tilde X$.
2. **Mixed-Parity $\mathbb{Z}_2$ Torsion & Freed–Witten Check:** Both weak-coupling small-$|W_0|$ candidates (`w[68]` and `w[69]` on `KS_59_3_02`) have odd `K_pub`; rigorous acceptance requires an explicit K-theory / Freed–Witten torsion verification on $\operatorname{Br}(X)=\mathbb{Z}_2$, or pivoting to the newly certified torsion-free (`mirror_lattice_index = 1`) trilayers (`ks_h74_4_83725afcb6a8` / `B1b` `dfcab6f` / `3c81f81b`).
3. **Kähler Stabilization, Uplift, C2 & Link 4:** Positive Kähler Hessian, AdS-to-dS uplift, compact SM Higgsing beyond `SU(7)xSO(3)`, and all Link 4 corridors remain strictly `OPEN` (`Gate 5: OPEN`).
