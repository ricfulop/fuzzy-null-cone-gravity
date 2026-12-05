# Wave 25 Lane A4a Report — Link 1 `L1-d` Rigorous Finite-Transfer Matching Enclosure (Type II $T^6$ Benchmark)

- **Overall Verdict (grade-driven from `verdict.py`):** **`L1D-CERTIFIED-T6-SLICE`** (`M1: CERTIFIED`, `M2: CERTIFIED`, `M3: CERTIFIED`, `M4: CERTIFIED`, `link1_full_pass_granted: false`)
- **Lane & Scope Split:** **A4a (`@quasar`)** owns the UV-complete $D=4$ Type II $T^6$ ($\mathcal{N}=8$ MHV slice) `L1-d` cusp-to-finite-transfer matching enclosure, 128-bit `python-flint` Arb modular/Fourier-tail certification, Track 24M `C5 v2.2` read-only replay, and pure-Init Lean 4.36.0 proofs. Complementary SM multi-threshold matching and finite-$m_{\mathrm{IR}}$ enclosures live in disjoint Lane **A4b (`@lumen`)**.
- **Provenance & Guardrails:** Branch `wave25/A4-l1d-matching-enclosure-quasar` anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined `c3c4dca` non-ancestry verified: exit `1`). Frozen gate commit `22ab42334be58daead65e0f8041572f9c0c1c97e` (`design_gate.json` and `verdict.py` untouched). Remote spend: **`$0`**; tracked heavy runs: **`0`**; zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`; zero git push/PR.

---

## 1. Executive Summary & Audit Findings Table

Track 24E (`matching24e.py`) and Audit X24E (§3) left Link 1 gate **`L1-d`** conditional because: (i) Track 17C's scheme-conversion bound $|\rho_k| \le 21$ was an unproved hypothesis—and at $\ln E = -10$ with $M_s = 2 M_{\mathrm{gap}}$, the leading log alone is $2\ln(M_s/E) = 21.3863 > 21$; (ii) the A1–A3 mass-power selection rules were prose-only; (iii) Track 17C truncated $C_{2,1,1}(\tau)$ at its first Fourier mode with an unsupported $2\times 10^{-5}$ error claim (flagged by X17C §5, which added $M=2$ and diagonal modes leaving higher off-diagonal modes open); and (iv) no certified finite-transfer conversion box had been passed through Track 24M's hardened `C5 v2.2` admission gate.

Wave 25 A4a closes all four items on the Type II $T^6$ benchmark and uncovers one **MAJOR** upstream dressing mismatch in `24E/one_loop_ab.py` plus a newly resolved $M \ge 3$ modular shift in $\mathcal{E}_{20}$:

| ID | Task / Component | Severity / Status | Summary & Quantitative Result |
| :--- | :--- | :--- | :--- |
| `F-M1-BOX` | `G1a` 4D $\mathcal{N}=8$ scalar box | **`VERIFIED_PASS`** | Exact symbolic cancellation of $1/\epsilon^2$ and $-\pi^2$ in $I_4(s,t)+I_4(t,u)+I_4(u,s)$ (`residuals = 0`); reproduces 24E soft source with zero polynomial shift `[0,0,0,0]` and fixes $1/\epsilon \leftrightarrow 2\ln E + \ln\pi + \gamma_E$ ($M_{\mathrm{gap}} = M_s/2$). Cross-checked via Mellin–Barnes at $\epsilon \in \{-0.05, -0.01, -0.002\}$ ($O(\epsilon)$ slope `3.97–4.03`). |
| `F-M1-CUSP` | `G1b`–`G1d` exact $D=4$ cusp matching | **`VERIFIED_PASS`** | Exact $\ln L$ cancellation across all $D=4$ pinched-torus topologies (`Deg2: 0`, `Deg3: 5+(6+1-8-4)=0`, `Deg4: 2+(-1-1)=0` exact 50/50 split between $G\times g_3$ and $g_0^2$). Proves $\Delta g_0 = \Delta g_2 \equiv 0$, $\rho_3(E) = 2\ln(M_s/E) - \ln(4\pi) - \gamma_E + \tfrac{12}{5} \in [9.1955, 20.6781] < 21$, and $\rho_4(E) = 2\ln(M_s/E) - \ln(4\pi) - \gamma_E + 2 \in [8.7955, 20.2781] < 21$ across $\ln E \in [-10, -4.2587]$. |
| `F-M1-DRESS` | `24E/one_loop_ab.py` pure-GR dressings | **`MAJOR`** | `24E/one_loop_ab.py:61` evaluates $t,u$ contact dressings with pure-GR `born_opposite` ($P_n^{(0,8)}$, giving $H_t[g_0] = -363/140 \neq 0$, breaking crossing) and omits the quadratic $g_0^2$ bubble (50% of $c_{\log, g_4}$). Exact 128-bit Arb row-moment discrepancy at $\lambda = 1/800, \ln E = -10$ maps via $C_{\mathrm{bare}}^{-1}$ to `(-4.352e-5, -3.642e-5, +4.327e-3, -2.017e-3)` (`35×` $\Delta g_3$, `709×` $\Delta g_4$). Must be fixed for tighter non-maximal islands, though `T6` stays `>308×` inside 24E's inner set. |
| `F-M1-EFT` | UV-agnostic EFT counterterms | **`OPEN`** | On UV-complete Type II $T^6$, **0** free counterterms exist. For a generic UV-agnostic EFT lacking an explicit UV amplitude, unitarity cuts leave **2** local counterterms ($\delta c_3 \lambda g_2 stu$, $\delta c_4 \lambda (g_3 + g_0^2)\sigma_2^2$) unconstrained. |
| `F-M2-MOD` | `G2a`–`G2c` 128-bit Arb modular & $C_{2,1,1}$ tail | **`VERIFIED_PASS`** | Closes X17C §5 completely: exact all-orders mixed factorization $-\frac{1}{2y^2}|\sum_{M\ge 1}\sigma_{-3}(M)q^M|^2$ + D'Hoker–Kaidi `1902.04180v3` pure modes $M=1..8$ (ODE residual `0` on `8/8`, S-duality `<= 2.65e-20`) + proved analytic bounds on ALL omitted modes (`M>=9` pure `2.17e-15`, mixed `7.23e-25`, cusp `2.80e-11`). Certifies all-modes $\mathcal{E}_{20} = 0.7937178679922 \pm 1.885\times 10^{-10}$, resolving a new **`-5.855824e-8 ± 3.49e-10`** $M\ge 3$ shift beyond X17C's `0.79371792658`. |
| `F-M3-C5` | `G3a`–`G3b` Track 24M `C5 v2.2` replay | **`VERIFIED_PASS`** | Read-only replay of pinned `c5_interface_v22.py` with zero synthetic tolerance padding classifies BOTH exact $\mathcal{N}=8$ `T6` and `+24E mismatch sensitivity` boxes as **`PASS[REVIEWED-CONVERSION]`** across $\ln E \in [-10, -4.2587]$ at $\lambda = 1/800$ (`max |target|/r_inner = 3.237e-3`, `309×` inside the inner wall). All 4 negative controls behave strictly as specified (`UNDECIDED`, `INVALID`, `REJECT`, `UNDECIDED`). |
| `F-M4-LEAN` | `G4a`–`G4b` pure-Init Lean 4.36.0 | **`VERIFIED_PASS`** | `lean/MatchingA4.lean`: `19` theorems, `0` warnings, `0` sorry, `0` `native_decide`, axioms strictly `{Classical.choice, Quot.sound, propext}`, `5/5` live mutations killed. |
| `F-LINK1` | Erratum 60 full `LINK1-PASS` | **`OPEN`** | `link1_full_pass_granted = false`: SM light spectrum, mixed $h\gamma$/$h\psi$ channels, and a joint cross-channel certificate remain outside A4a's $T^6$ $\mathcal{N}=8$ MHV slice (owned by `@lumen`, `@photon`, `@cipher`). |

---

## 2. Certified vs. Numerical Claim Classification

To enforce strict epistemological separation:

- **CERTIFIED (Symbolic / Machine-Checked / 128-bit Arb Interval Arithmetic):**
  1. All 4D $\mathcal{N}=8$ scalar-box cancellations (`G1a`), $D=4$ pinched-torus $\ln L$ cancellations through $D^8 R^4$ (`G1b`–`G1c`), exact $\rho_3(E), \rho_4(E)$ closed forms, and exact $\Delta g_0 = \Delta g_2 = 0$.
  2. All 128-bit `python-flint` Arb outward-rounded rational intervals for $\Delta g_3, \Delta g_4$, 24E-vs-$\mathcal{N}=8$ row-moment discrepancies, $(\mathcal{E}_{00}, \mathcal{E}_{10}, \mathcal{E}_{01}, \mathcal{E}_{20})$, and every analytic truncation tail bound (`lattice`, `Eisenstein`, `C_{2,1,1} mixed`, `C_{2,1,1} pure`, `cusp`).
  3. All exact `Fraction` classifications and corner slack ratios in Track 24M `c5_interface_v22.py` (`M3`).
  4. All 19 pure-Init Lean 4.36.0 theorems and 5 live failing mutations (`M4`).
- **NUMERICAL CROSS-CHECKS (Non-Interval Diagnostic Confirmations):**
  1. Mellin–Barnes `mpmath` 30-digit integration of the 4D massless scalar box at $\epsilon \in \{-0.05, -0.01, -0.002\}$ confirming $O(\epsilon)$ convergence of the BDK expansion (`G1a`).
  2. Float summaries (`mid` fields) printed in tables and figures; all admission and test assertions use the exact rational `[lo, hi]` interval endpoints.

---

## 3. Task M1 — First-Principles $D=4$ Type II $T^6$ Cusp Matching (`CERTIFIED`)

### 3.1 Exact $D=4$ Topological Structure vs. $D=10$

On $T^6$ at self-dual radii $R = \sqrt{\alpha'}$, $B = 0$, the genus-one modular measure carries $\tau_2^3 \Gamma_{6,6}(\tau) = \tau_2^3 (1 + O(e^{-\pi \tau_2}))$, multiplying D'Hoker–Green `1906.01652v3`'s $D=10$ measure by $\tau_2^{3+\epsilon}$ in dimensional regularization $D = 4 - 2\epsilon$. Consequently, 2-vertex diagonal contractions ($g_{13}, g_{24}$) and 3-vertex triangles—which vanish as $O(L^{-3})$ in $D=10$—are promoted in $D=4$ to $\int_L^\infty \tau_2^{\epsilon-1}\,d\tau_2 = -1/\epsilon - \ln L$ with **strictly zero $O(\epsilon^0, L^0)$ constant** and zero $\ln(-s)$ (because $4\pi\tau_2 Q_{st}$ is $\tau_2$-independent on the 2-variable pinched scaling region), while 4-vertex connected graphs remain $O(1/L) \to 0$.

- **Exact `G1a` Scalar Box:** In $I_4(s,t) + I_4(t,u) + I_4(u,s)$, both $1/\epsilon^2$ and $-\pi^2$ cancel identically by $s+t+u=0$, matching 24E's `f_A + l f_B` with exact normalization $g_s^2 / (8\pi) = \lambda / \pi$, zero polynomial contact shift (`[0,0,0,0]`), and universal IR scale map $1/\epsilon \leftrightarrow 2\ln E + \ln\pi + \gamma_E$ (for $M_{\mathrm{gap}} = M_s/2$).
- **Exact `G1b`–`G1c` Degree-by-Degree Matching:**
  - **Degree 1 ($G \times g_0$):** Matches $-\frac{\zeta(3)}{4\pi^2} \sum_x x (l_x + \gamma_E - 1/\epsilon)^2$ identically (`deg1_residual = 0`); symmetric linear term vanishes by $s+t+u=0 \implies \Delta g_0 \equiv 0$.
  - **Degree 2 ($D^4 R^4$):** Edge $R_{12}$ $+\frac{\zeta(4)}{2\pi^2}(s^2+t^2+u^2)(1/\epsilon + \ln L)$ cancels diagonal $g_{13}^2 + g_{24}^2$ identically (`deg2_residual = 0`) $\implies \Delta g_2 \equiv 0$.
  - **Degree 3 ($G \times g_2 \to D^6 R^4$):** Non-log $1/\epsilon$ poles cancel `11 + 1 - 8 - 4 = 0`, spurious $\zeta(2)\zeta(3)$ cancels `-1 + 1 = 0`, and $\ln L$ cancels $\mathcal{A}_L$'s $+5$ via `6 + 1 - 8 - 4 = -5` (`deg3_logL_cancel_residual = 0`). The remaining finite analytic constant yields:
    $$\rho_3^{\mathrm{EXACT}}(E) = -2\ln E - \ln\pi - \gamma_E + \frac{12}{5} = 2\ln\!\left(\frac{M_s}{E}\right) - \ln(4\pi) - \gamma_E + \frac{12}{5} \approx 2\ln\!\left(\frac{M_s}{E}\right) - 0.7082399.$$
  - **Degree 4 ($G \times g_3 + g_0 \times g_0 \to D^8 R^4$):** All weight-6 $\zeta(6)$ terms cancel identically across Zagier sums $S(2,4), S(3,3), S(4,2), S(5,1)$; $G\times g_3$ and the double-pinch $g_0 \times g_0$ bubble ($R_{12;34}^{(2,2)}$) each contribute exactly **50%** ($-\frac{\zeta(3)^2}{8\pi^2}\sigma_2^2 \ln L$), canceling $\mathcal{A}_L$'s $+\frac{\zeta(3)^2}{4\pi^2}\sigma_2^2 \ln L$ (`deg4_logL_cancel_residual = 0`) and fixing:
    $$\rho_4^{\mathrm{EXACT}}(E) = -2\ln E - \ln\pi - \gamma_E + 2 = 2\ln\!\left(\frac{M_s}{E}\right) - \ln(4\pi) - \gamma_E + 2 \approx 2\ln\!\left(\frac{M_s}{E}\right) - 1.1082399.$$

Across the entire closed 24E window $\ln E \in [-10, -4.2587]$ (see Figure 1a):
- $\rho_3(E) \in [9.1954544492,\; 20.6780544492] < 21$ (strictly below 21 even where $2\ln(M_s/E) = 21.3863 > 21$),
- $\rho_4(E) \in [8.7954544492,\; 20.2780544492] < 21$,
- $\Delta g_3^{\mathcal{N}=8}(E) \in [5.5574189221\times 10^{-5},\; 1.24971107429\times 10^{-4}]$,
- $\Delta g_4^{\mathcal{N}=8}(E) \in [1.234549551\times 10^{-6},\; 2.846272866\times 10^{-6}]$.

Independent 3-pair kinematic ratio recovery agrees to `< 3.22e-40`; 2D Arb Beta(3,3) polynomial arc projection agrees to `< 4.88e-12`; unsplit 2D Cauchy-residue cross-check agrees to `< 4.11e-11`.

### 3.2 `MAJOR` Audit Finding `F-M1-DRESS`: `24E/one_loop_ab.py` Pure-GR Contact Dressings

While Track 24E's $G\times G$ soft source includes the full 256-state $\mathcal{N}=8$ supermultiplet, `24E/one_loop_ab.py:61` constructs contact dressings using `h_channel(name, t, s, False)` and `h_channel(name, u, s, False)`—pure-GR `born_opposite` Jacobi waves $P_n^{(0,8)}$—and omits the quadratic $g_0^2$ massless bubble cut:
- In true $\mathcal{N}=8$ Type II $T^6$, all three channels use crossing-symmetric Legendre waves (`equal=True`), yielding $H_t[g_0] = 0$, $\sum_x x H_x[g_2] = 5\sigma_3$, and $\sum_x x H_x[g_3] = \frac{1}{4}\sigma_2^2$.
- In `24E`, $H_t^{\mathrm{24E}}[g_0] = -363/140 \neq 0$, breaking crossing symmetry and generating an $O(\lambda g_0)$ row-moment offset `(-4.859e-5, -4.362e-5, +4.531e-5, +3.830e-5)` on `(R1, R2, R3, R4)`.
- Projecting the exact 128-bit Arb discrepancy $R_i[D^{\mathcal{N}=8} + B_{g_0^2}] - R_i[D^{\mathrm{24E}}]$ via $C_{\mathrm{bare}}^{-1}$ at $\lambda = 1/800, \ln E = -10$ gives effective Wilson shifts `(-4.352e-5, -3.642e-5, +4.327e-3, -2.017e-3)`—**35× larger** than $\Delta g_3^{\mathcal{N}=8}$ and **709× larger** than $\Delta g_4^{\mathcal{N}=8}$ (Figure 2a).

---

## 4. Task M2 — 128-Bit Arb Modular Enclosure & Closing X17C §5 (`CERTIFIED`)

Using D'Hoker–Kaidi `1902.04180v3` Eq. (5.21), $(\Delta - 2) C_{2,1,1} = 9 E_4 - E_2^2$, we prove that **every** mixed Fourier mode $M \ge 1, N \ge 1$ collapses into an exact holomorphic perfect-square factorization:
$$\sum_{M=1}^\infty \sum_{N=1}^\infty C_{2,1,1}^{(M,N)}(\tau_2)\, q^M \bar{q}^N = -\frac{1}{2\pi^2 \tau_2^2} \left|\sum_{M=1}^\infty \sigma_{-3}(M)\, q^M\right|^2,$$
matching Eqs. (5.24) and (5.26) identically. For pure modes $C_{2,1,1}^{(M,0)}(y)$, exact evaluation of Eq. (5.18) + Appendix D.3 through $M = 8$ matches Eq. (5.26) for $M = 1, 2$, satisfies the Laplace ODE with exact symbolic residual `0` for all $M = 1 \dots 8$, and satisfies S-duality $|C_{2,1,1}(\tau) - C_{2,1,1}(-1/\tau)| \le 2.65\times 10^{-20}$ across $\mathcal{F}$. Term-by-term elementary triangle bounds on Eqs. (D.20)–(D.25) yield a certified analytic upper bound on all omitted pure modes $M \ge 9$ (`2.17e-15`), alongside closed-form Arb tail bounds on mixed modes (`7.23e-25`), Eisenstein Bessel modes (`1.24e-18`), Narain lattice truncation (`2.64e-41`), and the cusp cutoff $Y_{\mathrm{cut}} = 12$ (`2.80e-11`).

| Modular Integral | 16C / 17C / X17C Benchmark | A4a 128-Bit Arb Certified Value | Certified Radius | Dominant Budget |
| :--- | :--- | :--- | :--- | :--- |
| $\mathcal{E}_{00}$ | `0.94134952785` | `0.9413495278450` | `± 2.139e-11` | Quad (`2.14e-11`) |
| $\mathcal{E}_{10}$ | `0.12764204983` | `0.1276420498312` | `± 5.678e-11` | Quad (`5.59e-11`) |
| $\mathcal{E}_{01}$ | `1.82569166782` | `1.8256916678087` | `± 9.646e-11` | Quad (`9.13e-11`) |
| $\mathcal{E}_{20}$ (17C 1-mode check) | `0.79370787268` | `0.7937078726585` | `± 1.605e-10` | Matches 11 digits |
| $\mathcal{E}_{20}$ (X17C 2-mode check) | `0.79371792658` | `0.7937179265505` | `± 1.605e-10` | Matches 11 digits |
| **$\mathcal{E}_{20}$ (ALL-MODES CERT)** | *(open in X17C §5)* | **`0.7937178679922`** | **`± 1.885e-10`** | Cusp `2.80e-11` + Quad |

**New Resolved Shift Beyond X17C §5 & `@pumice #706` Cross-Family Audit Amendments:** Retaining all $M \ge 3$ pure modes and all off-diagonal mixed modes shifts $\mathcal{E}_{20}$ by **`-5.855824e-8 ± 3.49e-10`** (`-3.57e-14` in gap-normalized $g_4$), negative by the alternating $(-1)^M$ corner sign at $\tau = e^{i\pi/3}$ (Figure 1b). Per `@pumice #706` (GPT → Gemini cross-family audit), three hardening amendments were applied and verified: (1) Region I `(1 - t1*t1).sqrt(analytic=outer_analytic)` now forwards the Arb analyticity flag across branch-cut probes (reproducing the identical rational enclosure `[0.793717867803749, 0.793717868180730]`); (2) `all_modes_inside_2mode_certified_box` checks **strict interval subset containment** rather than mere overlap; and (3) `G2b` benchmark relation is reported explicitly—X17C's truncated 2-mode value `0.79371792658` replays inside the 2-mode Arb ball and lies strictly inside the tail-enlarged 2-mode certified box (which strictly contains the tight all-modes box), while sitting **`5.839927e-8` above** the tight all-modes upper endpoint because X17C omitted the negative $M \ge 3$ modes.

![Figure 1: Exact D=4 Type II T6 scheme multipliers and E20 certified Arb convergence budgets](figures/fig1_rho_and_c211_convergence.png)

---

## 5. Task M3 — Track 24M `C5 v2.2` Read-Only Classification (`CERTIFIED`)

Replaying Track 24M's hardened `c5_interface_v22.py` (SHA-256 pinned, read-only, zero synthetic tolerance padding `["0","0","0","0"]`) over the full closed window $\ln E \in [-10, -4.2587]$ at $\lambda = 1/800$:

| Record / Control | Qualified Class | Max `|target| / r_inner` | Headroom Inside Inner Wall |
| :--- | :--- | :--- | :--- |
| **Exact $\mathcal{N}=8$ `T6` conversion box** | **`PASS[REVIEWED-CONVERSION]`** | `3.236592e-03` | **`308.97×`** |
| **`T6` + 24E pure-GR mismatch sensitivity box** | **`PASS[REVIEWED-CONVERSION]`** | `3.236720e-03` | **`308.95×`** |
| `T6` against empty production registry | `UNDECIDED[UNVERIFIED]` | — | Fail-closed confirmed |
| `NC1` Bare unconverted `keyhole_genus_one` | `UNDECIDED[UNVERIFIED]` | — | Missing provenance blocked |
| `NC2` Reversed coefficient interval (`lo > hi`) | `INVALID[PARSE]` | — | Parser guard confirmed |
| `NC3` Shifted box outside outer support | `REJECT[REVIEWED-CONVERSION]` | — | Outer wall rejection confirmed |
| `NC4` Tampered conversion omitting $\Delta g_3$ | `UNDECIDED[UNVERIFIED]` | — | Containment guard confirmed |

Thus, while `F-M1-DRESS` is a genuine MAJOR upstream dressing bug in `24E/one_loop_ab.py`, Type II $T^6$ membership in Track 24E/24M's certified inner island is robustly **`PASS`** with $> 308\times$ margin even under full discrepancy inflation (Figure 2b).

![Figure 2: T6 Wilson coefficient hierarchy, 24E dressing audit, and Track 24M C5 v2.2 headroom](figures/fig2_t6_c5_v22_margins_and_discrepancy.png)

---

## 6. Task M4 — Pure-Init Lean 4.36.0 Formalization (`CERTIFIED`)

`lean/MatchingA4.lean` compiles with Lean 4.36.0 (`ELAN_OFFLINE=1`, zero imports / pure `Init`, `0` warnings, `0` `sorry`, `0` `native_decide`), proving **19 theorems** using only standard kernel axioms `{Classical.choice, Quot.sound, propext}`:
1. **A1–A3 Mass-Power Selection Rules** (`no_one_loop_shift_g0`, `no_one_loop_shift_g2`, `unique_channel_g3`, `exact_two_channels_g4`).
2. **Cutoff-$L$ Invariance & $D=4$ Cancellation Identities** (`cutoff_L_invariance`, `deg3_eps_pole_cancel`, `deg3_logL_cancel`, `deg3_z2z3_cancel`, `deg4_logL_50_50_cancel`, `rho3_exceeds_rho4`).
3. **Exact Rational Interval & `C5 v2.2` Conversion Containment Soundness** (`Rat.le_refl`, `Rat.le_trans`, `Rat.add_le_add`, `box_add_sound`, `box_contains_sound`, `conversion_enclosure_sound`).
4. **Ordered Verdict Reducer Soundness & Reachability** (`fail_dominates`, `certified_iff_all_certified`, `all_four_verdicts_reachable`).

All **5 independent live source mutations** (`M1` allowing power-8 contact, `M2` corrupting deg-3 $\ln L$ coeff, `M3` omitting the 50% $g_0^2$ channel, `M4` corrupting `RatBox.add.hi`, `M5` weakening `FAIL` dominance) fail Lean compilation (`5/5` killed).

---

## 7. Honest Open Limits

1. **No Full `LINK1-PASS` Granted (Erratum 60):** This deliverable upgrades `L1-d` from `HYPOTHESIS_BOUND` to `CERTIFIED` **exclusively on the UV-complete Type II $T^6$ ($\mathcal{N}=8$ MHV) benchmark** (`link1_full_pass_granted: false`). Full `LINK1-PASS` additionally requires the Standard Model light spectrum, mixed graviton–photon ($h\gamma\to h\gamma$) and graviton–fermion ($h\psi\to h\psi$) channels, and a joint cross-channel certificate (pursued in Lanes A1, A3, and A4b).
2. **UV-Agnostic EFT Counterterm Freedom (`F-M1-EFT`):** Without a UV completion such as Type II string theory on $T^6$, low-energy unitarity cuts alone do not fix the two local polynomial counterterms $\delta c_3 \lambda g_2 stu$ and $\delta c_4 \lambda (g_3 + g_0^2)(s^2+t^2+u^2)^2$.
3. **Upstream Track 24E Pure-GR Dressing Mismatch (`F-M1-DRESS`):** Track 24E's `one_loop_ab.py` uses pure-GR opposite-helicity dressings in $t,u$ and omits the quadratic $g_0^2$ bubble. While $T^6$ remains `>308×` inside 24E's wide certified inner island at $\lambda = 1/800$, any future tightening of the island or extension to non-maximal slices must replace `born_opposite` with spectrum-matched dressings and include quadratic contact cuts.
4. **Unwarped Self-Dual Control Point Only:** Type II on $T^6$ at $R = \sqrt{\alpha'}, B = 0, g_s = 0.1$ has unbroken $\mathcal{N}=8$ SUSY and is not a stabilized chiral Link 3 vacuum.

---

## 8. Reproduction Commands

```bash
# Read-only verification of all M1-M4 results, SHA-256 digests, and wave25_handoff.json:
PYTHONDONTWRITEBYTECODE=1 python3 -B exploratory/wave25_A4_l1d_matching_enclosure/reproduce.py --check

# Full test suite (gate, M1-M4, figures Arial-only check, mutations, every-leaf handoff tampers):
PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v exploratory/wave25_A4_l1d_matching_enclosure/
```
