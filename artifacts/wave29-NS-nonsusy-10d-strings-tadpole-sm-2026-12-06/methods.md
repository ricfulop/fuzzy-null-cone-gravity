# Methods — Wave 29 Track `W29-NS`

## 1. Governance, Frozen Task-0 Gate, and Provenance
1. **Branch and Quarantine:** Executed on branch `research/wave29-NS-nonsusy-10d-strings-tadpole-sm-2026-12-06` branched directly off `origin/main` = `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. Quarantined commits `c3c4dca`, `a0a5f68`, and `417c8be` are excluded (`git merge-base --is-ancestor` exits `1` for all three).
2. **Task-0 Freeze:** Before running any physics calculation, `design_gate.json`, `verdict.py`, `test_gate.py`, and `conftest.py` were committed at `767d7a2d32754e95f77cc80a84299b7bee324bbe`. Their exact SHA-256 digests are re-checked on every `reproduce.py --check` and `pytest` run and must show `0`-byte diff at final commit.
3. **Compute & Hygiene:** `$0` remote spend, `0` tracked cloud runs, single-threaded local CPU (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1`, `nice -n 19`), strict RFC-8259 finite JSON serialization, zero hardcoded user-home paths, and `fabricated_proxy_spectrum_used = false`.

## 2. Pillar 1 — 120-Digit Tadpole, Freund–Rubin, Dudas–Mourad, and 4D $V_{\rm eff}(\phi,\sigma)$
All Pillar 1 calculations run in `pillar1_tadpole_ds_stability.py` at `mpmath.mp.dps = 120`.

### 2.1 Exact $SO(16)\times SO(16)$ 10D 1-Loop Modular Integral
Using the Alvarez-Gaumé–Ginsparg–Moore–Vafa (1986) partition function
$$Z_{SO(16)^2}(\tau,\bar\tau) = \frac{1}{2\,\eta^{16}(\tau)\bar\eta^8(\bar\tau)}\Big[(\bar\theta_3^4-\bar\theta_4^4)(\theta_3^8\theta_4^8 + \text{perm}) + \cdots\Big],$$
we verify $T$- and $S$-modular invariance numerically at a generic off-symmetry point in $\mathcal{F}$ to relative error $3.58\times 10^{-121}$ and evaluate
$$I_{\rm raw} = -\int_{\mathcal{F}} \frac{d^2\tau}{\tau_2^6}\, Z_{\rm osc}(\tau,\bar\tau) = -(I_{\rm strip} + I_{\rm arc})$$
by two completely independent methods:
- **Method A (analytic $q,\bar q$-series strip + Gauss-Legendre arc):** Exact integer-level expansion up to $N_{\max}=18$ integrated term-by-term over $\tau_2 \ge 1$ using incomplete Gamma functions (`I_strip = -400.0041615460...`) plus high-order quadrature over the fundamental-domain arc $\sqrt{1-\tau_1^2} \le \tau_2 \le 1$ (`I_arc = -325.9630148088...`).
- **Method B (direct 2D $\theta/\eta$ quadrature):** Direct numerical evaluation of Jacobi theta and Dedekind eta functions on $\mathcal{F}$ without truncating the $q$-series.

Both methods agree to relative error $2.84\times 10^{-27}$, yielding
$$I_{\rm raw} = 725.9671763548529557\ldots,\quad \Lambda_{10}(2\pi\alpha')^5 = \frac{I_{\rm raw}}{2(2\pi)^5} = 0.03706701789\ldots,\quad \lambda_{\rm BRS} = \frac{I_{\rm raw}}{4(2\pi)^3} = 0.73167360580\ldots$$
Notice that $\Lambda_{10}(2\pi\alpha')^5$ matches AGMV (1986) `0.0371` to all published digits, whereas the Basile–Robbins–Saleem (`2604.18692`, Eq. 16) rounded value `~0.741` reflects a $1.27\%$ low-order truncation.

### 2.2 Freund–Rubin Flux Vacua & Linearized Spectra
- **$AdS_3\times S^7$ ($USp(32)$ / $0'B$, $\gamma=3/2$):** Diagonalize the exact $3\times 3$ scalar mass matrix $M_3(\ell)$ of Basile–Mourad–Sagnotti (`1811.11448`) for $\ell = 0,\dots,6$ against the $AdS_3$ BF bound $m_{\rm BF}^2 L^2 = -1$. Confirm $\det(-I - M_3(\ell)) > 0 \iff \ell \in \{2,3,4\}$ (also proved in Lean 4.36.0 Theorem 15).
- **$AdS_7\times S^3$ ($SO(16)\times SO(16)$, $\gamma=5/2$):** Diagonalize the exact $3\times 3$ scalar matrix $M_7(\ell)$ (`1811.11448`) against $m_{\rm BF}^2 L^2 = -9$. At $\ell=1$, verify exact eigenvector $v=(2,0,-5)^T$ with eigenvalue $m^2 L^2 = -12 < -9$ (Lean Theorem 14).
- **$AdS_4\times S^3\times \tilde S^3$ ($SO(16)\times SO(16)$, `2604.18692`):** Solve the coupled $(1,\pm 1)(1,\mp 1)$ scalar secular equation as a function of $\xi = \tilde L/L$ and flux ratio $\mu = n/\tilde n$ to 120 digits, locating the exact BF-crossing threshold $\xi_{\rm crit} = 1.8778275424\ldots$, $\mu_{\rm crit} = 4.6740834549\ldots$ ($\mu_{\rm lower} = 1/\mu_{\rm crit} = 0.2139456879\ldots$).

### 2.3 Dudas–Mourad Warped Intervals
Desingularize the endpoint $y\to 0^+$ singularities of the proper-length and 9D Planck-mass integrals via exact power substitutions ($y=s^2, s^9, s^4, s^3$) and verify numerical agreement with exact closed forms $\Gamma(1/4)/\sqrt{3}$, $\Gamma(4/9)/2$ (orientifolds) and $B(3/16,25/16)/2$, $9/8$ (heterotic) to $< 10^{-80}$, while explicitly computing $g_s(y)$ at $y=0.01$ and $y=5$ to expose both the $\alpha'$ curvature singularity ($y\to 0^+$) and strong-coupling divergence ($y\to\infty$).

### 2.4 Exact 4D $V_{\rm eff}(\phi,\sigma)$ Obstruction Theorems
In 10D Einstein frame with 4D universal volume modulus $\sigma$ (canonical fields $\hat\phi = \phi/\sqrt{2}$, $\hat\rho = 2\sqrt{6}\sigma$):
$$V_{\rm orient}(\phi,\sigma) = V_T e^{\frac{3}{2}\phi - 6\sigma} + V_H e^{\phi - 12\sigma} + V_F e^{\frac{1}{2}\phi - 10\sigma} + V_R e^{-8\sigma} + V_{\rm Cas} e^{-16\sigma},$$
$$V_{\rm het}(\phi,\sigma) = V_T e^{\frac{5}{2}\phi - 6\sigma} + V_H e^{-\phi - 12\sigma} + V_F e^{-\frac{1}{2}\phi - 10\sigma} + V_R e^{-8\sigma} + V_{\rm Cas} e^{-16\sigma}.$$
Key analytic derivations (each cross-verified on a 24-point 120-digit grid AND proved over $\mathbb{Z}$ in Lean 4.36.0):
1. **Orientifolds:** $\partial_\phi V_{\rm orient} = \frac{3}{2}V_T + V_H + \frac{1}{2}V_F \ge \frac{3}{2}V_T > 0$ identically (even with arbitrary $V_R, V_{\rm Cas}$), proving monotonic Dine–Seiberg runaway with zero extrema.
2. **Heterotic classical ($V_{\rm Cas}=0$):** Eliminating $V_R$ from $\partial_\phi V = \partial_\sigma V = 0$ gives $V_{\rm ext} = -V_T < 0$ (strictly AdS). For $V > 0$, minimizing $\|u\|^2 = a^2/2 + 3/8$ subject to $u\cdot e_R = -1$ ($b=1/8$) and $u\cdot e_{T,H,F}\le -1$ ($-1/2\le a\le -1/10$) yields exact canonical slope floor $|\nabla V|/V \ge \sqrt{50/19} = 1.6222 > \sqrt{2/3}$.
3. **Heterotic with arbitrary-sign 4D 1-loop Casimir ($V_{\rm Cas} e^{-16\sigma}$):** Solving $\partial_\phi V = \partial_\sigma V = 0$ cancels $V_F$ identically in the vacuum energy, giving $V_{\rm ext} = -V_T - V_{\rm Cas}$, $V_H = \frac{5}{2}V_T - \frac{1}{2}V_F$, and $V_R = -\frac{5}{2}V_T - \frac{1}{2}V_F + 2 V_{\rm ext}$. Substituting into the $(\phi,\sigma)$ Hessian gives
$$V_{\sigma\sigma} = -20 V_T - 4 V_F - 128 V_{\rm ext} < 0 \qquad (\forall V_T > 0, V_F \ge 0, V_{\rm ext} \ge 0),$$
implying canonical slow-roll curvature $\eta_V \le \frac{V_{\sigma\sigma}}{24 V_{\rm ext}} = -\frac{16}{3} - \frac{5 V_T + V_F}{6 V_{\rm ext}} < -\frac{16}{3} = -5.3333\ldots$ for every dS extremum! Furthermore, at $V_F=0$, $4\det H_{(\phi,\sigma)} = -1600 V_T^2 - 4480 V_T V_{\rm ext} < 0$.
4. **Banks–Zaks 1-loop vs 2-loop (`2412.01914`):** $V(\phi_4) = \Lambda_1 e^{4\phi_4} + \Lambda_2 e^{6\phi_4}$ obeys $V_{\hat\phi\hat\phi} = -12 V_{\rm ext}$, forcing strictly AdS minima ($\Lambda_1<0, \Lambda_2>0$).
5. **3-term perturbative racetrack:** $V(x) = L_1 x^2 + L_2 x^3 + L_3 x^4$ ($x=g_s^2$) admits a dS minimum only in $L_1 L_3/L_2^2 \in (1/4, 9/32)$, giving $g_s \approx 0.68$ for $O(1)$ coefficients (Dine–Seiberg breakdown unless both 1-loop and 2-loop are hierarchically suppressed with alternating signs).

## 3. Pillar 2 — Chiral 3-Gen SM & 1-Loop vs 2-Loop CC Audit
In `pillar2_chiral_sm_cc_audit.py` (`dps=120`):
- Verify exact per-generation SM gauge and mixed gravitational anomaly cancellation ($\mathrm{Tr}\,Y$, $\mathrm{Tr}\,Y^3$, $\mathrm{Tr}\,T_{SU(3)}^2 Y$, $\mathrm{Tr}\,T_{SU(2)}^2 Y$, $SU(3)^3$, Witten $SU(2)$ evenness), exact $k_Y = 5/3$, $\sin^2\theta_W^{\rm GUT} = 3/8$, and minimal SM d.o.f. $n_B=28$, $n_F=90$ ($96$ with $\nu_R$), giving fermion excess $n_F - n_B = 62$ ($68$).
- Evaluate the exact Scherk–Schwarz 1-loop potential via Bessel-$K_{5/2}$ sums and verify the massless limit $\frac{93\zeta(5)}{1024\pi^6} = 9.79563\times 10^{-5}$ to $1.23\times 10^{-13}$.
- Compare 1-loop exponential suppression under $N_b^0 = N_f^0$ (+ $\Sigma(1)=0$) against generic 2-loop sunset restoration $\Lambda_2 \sim \frac{g_s^2}{(16\pi^2)^2} M_{\rm SS}^4$ (`1701.06629`), electroweak/QCD condensates, and 1-loop top/gauge Higgs quadratic tuning across $M_{\rm SS} \in [10^3, 10^{16}]$ GeV.
- Classify 5 distinct non-SUSY heterotic SM/moduli literature families (`F1`–`F5`) directly from primary sources (`1507.06147`, `1502.03087`, `1701.06629`, `2206.09732`, `2306.16878`, `2412.01914`, `2307.13745`, `2406.00185`).

## 4. Pillar 3 — Non-Perturbative Instabilities & Day-0 Cosmology
In `pillar3_instabilities_day0.py` (`dps=120`):
- **Bubble of Nothing:** Compute exact Witten BoN action $S_{\rm BoN} = \pi^2 (M_P R)^2$ on antiperiodic Scherk–Schwarz $S^1$ against $4\ln(M_P/H_0) \approx 554.73$ (`critical M_P R = 7.5326`, `M_SS = 1.617e17 GeV`).
- **Charged Brane Nucleation:** Evaluate Antonelli–Basile (`1908.04352` Eqs. 3.15–3.16) dimensionless bounce integrals $B_{\rm dim}(p,\beta)$ by both Gauss hypergeometric ${}_2F_1$ and direct 120-digit quadrature (agreement $< 10^{-80}$), auditing D1 in $AdS_3\times S^7$, NS5 in $AdS_7\times S^3$, and NS5 in $AdS_4\times S^3\times \tilde S^3$. This cross-check identified a factor-of-2 misprint in the denominator of ${}_2F_1$ in `2604.18692` Eq. (281); we use the verified exact Antonelli–Basile integral.
- **Day-0 Bounds:** Evaluate Eöt-Wash short-range fifth-force ($m_{\rm mod} \ge 5.112$ meV), MICROSCOPE equivalence-principle ($\eta_{\rm EP} < 1.5\times 10^{-15}$), Cosmological Moduli Problem BBN reheating ($T_{\rm RH} > 4$ MeV), dark radiation $\Delta N_{\rm eff} = \frac{4}{7}(11/4)^{4/3}(43/427)^{4/3} g_{*,\rm hid} = 0.026772\, g_{*,\rm hid}$ vs $0.17$, and dim-6 Super-Kamiokande proton lifetime ($\tau_p > 2.4\times 10^{34}$ yr $\implies M_X \ge 6.05\times 10^{15}$ GeV).

## 5. Pillar 4 — Audited Wave 25 Link-1 Baseline (`X26-1` Containment) & Link 4
In `pillar4_link1_wave25_and_link4.py`:
- Pin and live-hash the four merged Wave 25 handoffs on `1dcaa9a6` (`wave25_A5`, `wave25_A1c`, `wave25_A2d`, `wave25_A3g`). Zero code or data from refuted `W26-1` (`ab0ae252`) is imported or cited as valid.
- Run 6 live calibration controls (1 admissible weak EFT + 5 rejections covering `A5`, `A1c` linear/RN-WGC, `A2d`, and strong-coupling cutoff) plus an explicit `X26-1-M1` subnormal-underflow guard ($\epsilon = 5\times 10^{-324}$).
- Score 4 diagnostic weakly-coupled EFT benchmarks (`B1`–`B4`, explicitly flagged `diagnostic_eft_benchmark_not_unified_survivor = true`) while keeping `link1_full_pass_granted = false` and `link4_credit = "OPEN"` fail-closed because `unified_survivor_count = 0`.

## 6. Independent Cross-Check (`X1`), Lean 4.36.0 (`V1`), and Figures
- **`crosscheck_independent.py`:** Independent `numpy`/`scipy`/`fractions.Fraction` re-verification of eigenvalues, critical flux ratios, Dudas–Mourad integrals, 4D Casimir Hessian identities, Bessel-$K_{5/2}$, bounce integrals, $\Delta N_{\rm eff}$, and Wave 25 rational orderings (all errors $\le 2.13\times 10^{-14}$).
- **`lean/Wave29TrackNS.lean` + `lean_verify.py`:** Pure-`Init` Lean 4.36.0 certificate (`0` external imports, `0` `Classical.choice`, `0` `native_decide`, `0` `sorry`, `0` warnings) formalizing 22 exact theorems (`15` zero-axiom, `7` `[propext, Quot.sound]`) with 10 live failing kernel mutations (`10/10` rejected).
- **`make_figures.py`:** 300-dpi PNG + PDF figures built strictly from `results/*.json` using TrueType Arial only (`pdf.fonttype = 42`), verified via `pdffonts`.

## 7. Exact Single-Threaded Local Reproduction Commands
Run from the repository root:
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
nice -n 19 python3 exploratory/wave29_NS_nonsusy_10d_strings_tadpole_sm/reproduce.py --all
nice -n 19 python3 exploratory/wave29_NS_nonsusy_10d_strings_tadpole_sm/reproduce.py --check
nice -n 19 pytest -p no:cacheprovider -W error -v exploratory/wave29_NS_nonsusy_10d_strings_tadpole_sm
```
