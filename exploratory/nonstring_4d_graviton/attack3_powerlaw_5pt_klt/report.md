# Attack 3 Report: Non-Ultrasoft Power-Law Amplitudes & $D=4$-Exclusive Positivity Against the 5-Point KLT Gram Matrix

## 1. Executive Summary & Sharp Quantitative Obstruction Theorem

We parameterized and audited every open non-ultrasoft, power-law, $q$-deformed, $D=4$-exclusive negative/alternating satellite, multi-scale sandwich, curved, accumulation-point, and doublet-split gravitational tree amplitude of the four-graviton form $M_4(1^- 2^- 3^+ 4^+) = s^4 f(s, t, u)$ ($8\pi G = 1$, $M_{\mathrm{gap}}^2 = 1$) at **110-digit `mpmath` precision** (with independent `dps=120` and `dps=140` cross-checks), enforcing **all four gates simultaneously**:

- **Gate 1 (Multi-Dimensional Partial-Wave Unitarity, $n \le 120$):** Exact non-negativity of scalar $D=4$ Legendre $P_J$, KLT spinning Wigner-$d^J_{2,2}$, graviton Wigner-$d^J_{4,4}$, and higher-dimensional $D=6$ ($G_J^{(6)}$) & $D=10$ ($G_J^{(10)}$) partial waves.
- **Gate 2 (Regge Boundedness, Hard Scattering, & Dispersion Arcs):** Fixed-$t < 0$ Regge intercept $j(t) \le 2$, vanishing $s^2$ Regge arc deficit $\Delta_{\mathrm{arc}} = 0$, positive Shapiro eikonal phase, zero forward superconvergence defect $\sum n\,\delta R_n(0) = 0$, absence of tachyons/complex poles/physical branch points, contrasted against fixed-angle hard scattering.
- **Gate 3 (Multi-Particle Factorization & 5-Point KLT Gram Positivity):** Exact 5-point double-pole factorization $M_5^{\mathrm{KLT}}$, coupled $2\times 2$ $(|hh\rangle, |h\sigma_1\rangle)$ Gram PSD up to $n \le 20$ (Type II Virasoro–Shapiro verified as positive control to $\ge 102$ digits), Rank-1 Sylvester $(|hh\rangle, |hhh(K_3)\rangle)$ positivity, real polynomial root structure, KLT/$SL(2,\mathbb{C})$ worldsheet factorization, BCJ crossing, and 6-point single-graviton rank-1 factorization.
- **Gate 4 (Commit `5706406` Non-SUSY 4D Bootstrap Island):** Inclusion of $(g_0, a_3^2)$ inside commit `5706406`'s non-SUSY 4D gravitational bootstrap bounds (`std_R12`, `no_j0_R10`, `bh_matched_eta085`).

### Sharp Quantitative Obstruction Theorem (Attack 3 Main Result)

No non-string single-graviton tree amplitude among the audited power-law (`2408.03362`), Coon/$q$-deformed (`2508.09246`), $D=4$-exclusive alternating satellite, multi-scale sandwich, curved, accumulation-point, or doublet-split families passes **all four gates simultaneously under KLT/worldsheet/$\delta M_5 = 0$ multi-particle factorization**:

1. **Power-Law CHR Family $M_{\lambda, \rho}$ (`2408.03362` Eqs. 7, 10, 23):** Passes all 5 Gate 1 channels up to $n \le 120$ for generic $\lambda > 0$, yet **fails Gate 2 + Gate 3 at every $\lambda \ne 1$**:
   - For $0 < \lambda < 1$, the first Regge trajectory violates $j_1(t) = 4 - 2\lambda + 2\lambda t \le 2$ ($j_1(0) = 3.00$ at $\lambda = 0.5$, measured $j(-0.37) = 2.6587 > 2$), flips the Shapiro dispersion sign, and breaks Gate 4 near $\lambda \to 1/3^+$ ($g_0(\lambda=0.36, \rho_*) = 207.90 > g_0^{\max,\mathrm{BH}} = 141.58$).
   - For $\lambda > 1$ (even on the Regge-tuned slice $\rho = \rho_*(\lambda) = \frac{3\lambda - 1}{2\lambda}$ giving $s^0$ fixed-angle hard scattering with slope $+0.039$), an exact un-Reggeized $1/p^2$ $B_2$ arc deficit persists ($\Delta_{\mathrm{arc}}(2, \rho_*; p^2=0.07) = +12.5313$), pinning $j(t) \approx 2.0$ ($1.9969, 1.9918, 1.9813$ at $t=-0.15,-0.37,-0.80$) with negative Shapiro sign $\operatorname{Im}(s^4 f/s^2) = -0.00349 < 0$ ($t=-0.37, R=80$).
   - For all $\lambda \ne 1$, 4-point BCJ color-kinematics crossing fails ($\delta_{\mathrm{BCJ}}(0.5) = 0.1964$, $\delta_{\mathrm{BCJ}}(2.0) = 0.3544$, vs $6.78 \times 10^{-75}$ at $\lambda = 1$).
2. **CHR Rational $stu$-Pole Limit (`2408.03362` Eq. 26):** Fails **Gate 1** (nonlocal infinite-spin tower at $m^2=1$, $a_{J=20} = 1.809 \times 10^{-15} > 0$), **Gate 2** (un-Reggeized $s^2/p^2$ arc), and **Gate 3** (no $t$-$u$ local factorization).
3. **Coon & Dual-Resonant $q$-Deformed Double Copies (`2508.09246` App. D):**
   - For $0 < q < 1$ (concave $[n]_q$ spectrum), squared Coon double copies pass scalar $D=4$ Legendre $P_J$ positivity (as well as $D=6, 10$ up to $n \le 120$), **yet fail Gate 1 $D=4$ spinning Wigner-$d^J_{2,2}$ and $d^J_{4,4}$ positivity** ($n=3$ for $q=0.85, \delta=0$; $n=2$ for $q=0.85, \delta=1$ and $q=0.70$; $n=5$ for $q=0.95$).
   - For $q > 1$ (convex $[n]_q$), the amplitude passes Gate 1 all 5 channels through $n \le 40$, **yet fails Gate 2 via a physical $t$-channel branch point** at $t_{\mathrm{bp}} = -1/(q-1)$ ($-4.0$ at $q=1.25$, $-2.0$ at $q=1.50$).
   - **Both** $0 < q < 1$ and $q > 1$ **fail Gate 3** via 4-point KLT $t \leftrightarrow u$ zero-locus asymmetry ($0.5029$ at $q=0.85$, $0.6500$ at $q=1.25$, $0$ iff $q=1$) and 5-point nonlinear Regge Mandelstam conservation breaking ($0.2416$ at $q=0.85$, $0.5376$ at $q=1.25$, even though 5-point open planar cyclic identity Eq. A13 holds to $1.43 \times 10^{-29}$).
4. **Regge-Rescued 3-Scale Sandwiches (+, -, +):** Exploit the $D=4$ gap to pass Gate 1 in all $D=4$ channels ($n \le 120$, while failing $D=6, 10$ at $n=2, 3$), Gate 2 ($j(-0.37) = 1.443 < 2$), and Gate 4 ($g_0 = 3.2830$), **yet are killed unconditionally by Gate 3's Rank-1 Sylvester Theorem** at $(m^2 = \lambda_2, J=0)$: $\det G = -210.4950$ ($\lambda_{\min}/G_{11} = -53{,}637$) for `Sandwich_1_2_3`/`1_2_4` and $\det G = -1162.3161$ ($\lambda_{\min}/G_{11} = -4.819 \times 10^6$) for `Sandwich_1_3_4`.
5. **Curved, Accumulation-Point, & Bespoke `2508.09246` Eq. 9 Spectra:** Concave $\mu(n) = n^\gamma$ ($0 < \gamma < 1$) and accumulation $\mu(n) = 1 + \delta(1 - n^{-p})$ expose a general **concave-spectrum $D=4$ spinning theorem**: they pass scalar $D=4$ $P_J$ (plus $D=6, 10$ for $n^{0.85}$ and $1 + 3(1-1/n)$) while failing spinning $d^J_{2,2}, d^J_{4,4}$ ($n=12, 23$ for $n^{0.85}$; $n=4$ for $1+3(1-1/n)$) and failing Gate 2/3. `Bespoke_Eq9` fails all Gate 1 channels by $n=5\text{--}14$ and has complex Regge trajectories $\alpha(-0.5) = -\delta \pm i/\sqrt{2}$.
6. **Positive Doublet-Split VS ($w_1 = w_2 = 0.5, \epsilon > 0$):** Passes Gates 1, 2, 4 and sectorwise 5-point Gram, **yet is killed at Gate 3 by 6-point single-graviton factorization**, exposing a rank-2 graviton defect $\Delta_{6\mathrm{pt}} = \frac{1}{4}(M_1 - M_2)^2 = 2.661040 \times 10^{-4} > 0$ at $\epsilon = 0.05$.
7. **Power-Law Hypergeometric $F_{\mathrm{VS}} + c H_\gamma^{(2)}$ & Subleading Satellite $F_{\mathrm{VS}} + c S_{2,4}$ (Sharp Scope Boundary):**
   - Pass **Gate 1 exclusively in $D=4$ up to $n \le 120$** with a $1.129 \times 10^5\times$ window ratio for $H_3^{(2)}$ ($D=4$ $c \in [-10.0, +11.1875]$ vs $D=10$ $c_{\max} = 9.9113 \times 10^{-5}$, confirmed at `dps=140` to $6.69 \times 10^{-17}$), **Gate 2** (genuine power-law fixed-angle decay $s^{-0.41}, s^{-1.92}, s^{-3.46}$ for $\gamma = 3, 2, 1$, Regge $j(-0.37) \le 1.053 < 2$, $\Delta_{\mathrm{arc}} = 0$, forward zero-sum $\sum n\,\delta R_n(0) \to 0$), and **Gate 4** ($g_0 = 2.4945, a_3^2 = 0$ inside all Commit `5706406` islands).
   - **Obstructed in Gate 3 against every KLT / $SL(2,\mathbb{C})$ / $\delta M_5 = 0$ 5-point realization** by three independent invariants: (i) complex $n=2, 3$ residue roots ($-1 \pm i\sqrt{c/30}$ for $S_{2,4}$ at $c>0$, four complex roots at $n=3$ for $c<0$), (ii) exact algebraic uniqueness theorems ($2k+m=1$ forces $k=0, m=1$ Virasoro–Shapiro, whereas $S_{k,k+m}$ has $2k+m \ge 6$; $SL(2,\mathbb{C})$ weight sum $n_s+n_t+n_u = 3k = 1$ has no integer solution), and (iii) massless $s_{23}\to 0$ mismatch on $\delta M_5 = 0$ ($2.963 \times 10^{-4}/c$ for $S_{2,4}$ and $4.969 \times 10^{-4}/c$ for $H_3^{(2)}$), even though the subleading $(|hh\rangle, |h\sigma_1\rangle)$ Gram block stays PSD up to $n=20$ when $\delta M_5 = 0$. **Scope boundary (open):** our proof rules out any KLT, worldsheet, or $\delta M_5 = 0$ completion; whether an ad-hoc non-KLT, non-worldsheet 5-point amplitude $\delta M_5 \neq 0$ with $n$-dependent shifted double residues can cancel both the complex root-pair factorization defect and all $n \ge 2$ coupled Gram minors remains mathematically open.

---

## 2. Complete Four-Gate Obstruction Scorecard

| Family | Group | Gate 1 ($n \le 120$) | Gate 2 (Regge / Hard) | Gate 3 (5-pt KLT / Gram) | Gate 4 (`5706406` Island) | Verdict |
|---|---|---|---|---|---|---|
| Type II Virasoro–Shapiro | Control | PASS ($\min D=4: 2.19\times 10^{-45}$, all 5 ch) | PASS ($j(-0.37)=1.2472$, $\Delta_{\mathrm{arc}}=0$) | PASS (190 blocks PSD, lead $|\det_{\mathrm{rel}}| \le 9.52\times 10^{-103}$) | PASS ($g_0=2.4041, a_3^2=0$) | **PASS_ALL_4_GATES** |
| Heterotic String ($p=1$) | Control | PASS ($s$: all +; $t$ $d_{44}$ min $1.66\times 10^{-13}$) | PASS ($j(-0.37)=1.2301$) | PASS (string worldsheet / SUSY-broken Heterotic) | PASS ($g_0=3.4041, a_3^2=0$) | **PASS_STRING_CONTROL** |
| CHR $M_{\lambda=0.5, \rho=1}$ | Group (a) | PASS all 5 ch ($D=4, 6, 10$) | **FAIL** ($j_1(0)=3.00 > 2$; Shapiro flip) | **FAIL** (BCJ defect $= 0.1964$) | PASS ($g_0=2.51$) | **RULED_OUT** |
| CHR $M_{\lambda=2.0, \rho_*}$ | Group (a) | PASS all 5 ch ($n \le 120$) | **FAIL** ($\Delta_{\mathrm{arc}}(p^2=0.07)=12.53$; hard $+0.04$) | **FAIL** (BCJ defect $= 0.3544$) | PASS ($g_0=1.49$; fails $\lambda\to 1/3^+$) | **RULED_OUT** |
| CHR Rational $stu$-pole (Eq. 26) | Group (a) | **FAIL** (nonlocal spin tower $J \ge 20$) | **FAIL** (un-Reggeized $s^2/p^2$ arc) | **FAIL** (nonlocal $t$-$u$ pole, no KLT) | PASS ($g_0=2.25$) | **RULED_OUT** |
| Coon Double Copy ($q=0.85$) | Group (a) | PASS $D=4\ P_J$; **FAIL** $d_{22}, d_{44}$ @ $n=3$ | PASS logarithmic softness | **FAIL** (4pt $tu$-asym $0.5029$, 5pt Mand. $0.2416$) | PASS ($g_0 \approx 2.99$) | **RULED_OUT** |
| Dual-Resonant Coon ($q=1.25$) | Group (a) | PASS all 5 ch $n \le 40$ (min $d_{22}=1.15\times 10^{-46}$) | **FAIL** (physical $t_{\mathrm{bp}}=-4.0$ branch pt) | **FAIL** (4pt $tu$-asym $0.6500$, 5pt Mand. $0.5376$) | N/A (non-analytic $t=-4$) | **RULED_OUT** |
| Power-Law $F_{\mathrm{VS}} + c H_{\gamma=3}^{(2)}$ | Group (a)/(b) | **$D=4$-EXCL PASS**: $c\in[-10.0, +11.19]$ vs $D_{10}=9.91\times 10^{-5}$ | PASS ($j(-0.37)=1.05 < 2$; hard slope $-0.41$) | **OBSTRUCTED** for KLT/$SL(2,\mathbb{C})$/$\delta M_5=0$ | PASS ($g_0=2.494, a_3^2=0$) | **KLT_OBSTRUCTED_ONLY** |
| Subleading Sat $F_{\mathrm{VS}} + c S_{2,4}$ | Group (b) | **$D=4$-EXCL PASS**: $D_4[-3.262, 2.545]$ vs $D_{10}[-0.126, 0.175]$ | PASS (subleading $s^{2t}$, $\Delta_{\mathrm{arc}}=0$) | **OBSTRUCTED** for KLT/$SL(2,\mathbb{C})$/$\delta M_5=0$ | PASS ($g_0=2.4159, a_3^2=0$) | **KLT_OBSTRUCTED_ONLY** |
| Regge-Rescued Sandwich `(1,2,3)` | Group (b) | $D=4$-EXCL PASS ($D_4=\text{True}, D_{10}=\text{False}$) | PASS asymptotic Regge ($j(-0.37)=1.443$) | **FAIL** Sylvester rank-1 $\det = -210.50 < 0$ | PASS ($g_0=3.2830$) | **RULED_OUT** |
| Bespoke Eq. 9 ($\delta=20$) | Group (c) | **FAIL** all channels @ $n=5$ ($d_{22}$ @ $n=4$) | **FAIL** complex $\alpha(-0.5) = -20 \pm 0.707i$ | **FAIL** complex spectrum / no KLT | N/A (ghosts $n \le 10$) | **RULED_OUT** |
| Curved Concave $\mu = n^{0.85}$ | Group (c) | PASS $P_J, D_6, D_{10}$; **FAIL** $d_{22}$ @ $n=12$, $d_{44}$ @ $n=23$ | **FAIL** curved Regge-zero inconsistency | **FAIL** no linear KLT | N/A (spinning ghosts) | **RULED_OUT** |
| Accumulation $\mu = 1+3(1-1/n)$ | Group (c) | PASS $P_J, D_6, D_{10}$; **FAIL** $d_{22}, d_{44}$ @ $n=4$ | **FAIL** UV accumulation point | **FAIL** no 5-pt KLT | N/A (spinning ghosts) | **RULED_OUT** |
| Positive Doublet VS ($\epsilon=0.05$) | Group (c) | PASS all 5 ch $n \le 120$ | PASS ($j \le 2, \Delta_{\mathrm{arc}}=0$) | **FAIL** 6-pt rank-2 graviton $\Delta_{6\mathrm{pt}}=2.661\times 10^{-4} > 0$ | PASS ($g_0=2.4404$) | **RULED_OUT** |

---

## 3. Gate 0: High-Precision Positive Control Verification (Type II VS & String Controls)

Before testing any deformation, our 110-digit Gauss–Jacobi quadrature kernel (`mp_core.py`) and closed-form 5-point KLT spinor-helicity engine were calibrated on **Type II Virasoro–Shapiro** ($n=1..120$ across all 5 channels, $n=2..20$ coupled $2 \times 2$ Gram matrices), **Heterotic** ($p=1$, `2201.06602` Eq. 4.2), and tachyon-subtracted **Bosonic** ($p=2$):

- **Gate 1 ($n \le 120$):** Type II VS is strictly positive in all 5 channels (`D4_s` min `2.1936e-45` at `(n=120, J=238)`, `D4_d22` min `1.3998e-46`, `D4_d44` min `9.2298e-48`, `D6_s` min `1.3189e-43`, `D10_s` min `8.2482e-41`). `Heterotic` passes all $s$-channel waves (`n<=120`) and all $t$-channel `D4_d44` waves (`min_norm = 1.66e-13`).
- **Gate 3 (5-Point Type II VS Coupled $2\times 2$ KLT Gram, $n \le 20$):**
  - Exact 5-point double-pole residue `res_M5_VS_dp_s12_n_s45_1` matches the closed-form $G_{12}$ integrand `vs_2x2_residues_closed` across $n=2..20$ to **`1.5228583e-109`** relative error at `dps=110` (and **`1.32036e-119`** in independent `dps=120` verification).
  - Across all **190** $(n, J)$ blocks ($n=2..20, J=2..2n-2$ even): all **19** leading Regge blocks ($J = 2n-2$) saturate Rank-1 factorization to **$\ge 102$ digits** (`max |det_rel| = 9.5188829e-103`, `min lmin_rel = -8.5668975e-103` at `dps=110`; **`2.14218e-118`** for $n \le 6$ at `dps=120`); all **171** subleading blocks ($J < 2n-2$) are strictly positive definite (`min det_rel = 0.7393162`, `min lmin_rel = 0.7310005` at $n=20$); and all $J=0$ scalar blocks are strictly positive.
- **Gate 4 EFT Coeffs:** `g0 = 2.4041138063191885` matches $2\zeta(3)$ to **`2.131e-107`**, `a3_sq = 4.320e-107`, inside all Commit `5706406` bounds (`std_R12`, `no_j0_R10`, `bh_matched_eta085`, `susy_R10_p0995`). `Heterotic` sits at $(3.4041, 0)$ (inside all islands), while `Bosonic` sits at $(4.4041, 1.0)$ (inside non-SUSY islands, outside SUSY `a3^2=0`).

---

## 4. Gate 1: $D=4$-Exclusive Positivity Windows ($n \le 120$), Precision Floor, & Spinning $d^J$ Obstruction

### 4.1 $D=4$ vs. $D=6, 10$ Window Divergence and `dps=140` Cross-Check

For $F_{\mathrm{VS}} + c\,\delta F$, projecting residues across $n = 2..120$ at 110 digits establishes dramatic dimensional separation:

| Perturbation | $D=4$ Scalar $P_J$ $[c_{\min}, c_{\max}]$ | $D=4\ d^J_{2,2}$ $[c_{\min}, c_{\max}]$ | $D=4\ d^J_{4,4}$ $[c_{\min}, c_{\max}]$ | $D=6\ G_J^{(6)}$ $[c_{\min}, c_{\max}]$ | $D=10\ G_J^{(10)}$ $[c_{\min}, c_{\max}]$ | Gap ($D_4/D_{10}$) |
|---|---|---|---|---|---|---|
| $S_{2,4}$ | $[-3.262195, +2.545455]$ | $[-10.091897, +5.211268]$ | $[-20.181818, +8.040750]$ | $[-0.716808, +0.935961]$ | $[-0.125759, +0.174911]$ | **$19.32\times$ width** |
| $S_{3,5}$ | $[-2.710317, +2.505855]$ | $[-9.275840, +6.048564]$ | $[-24.830326, +10.632286]$ | $[-0.438231, +0.616834]$ | $[-0.045873, +0.049378]$ | **$54.76\times$ width** |
| $S_{4,6}$ | $[-2.037649, +2.206414]$ | $[-7.516245, +6.010748]$ | $[-22.118768, +11.788861]$ | $[-0.256727, +0.382883]$ | $[-0.016863, +0.015558]$ | **$130.9\times$ width** |
| $H_{1.0}^{(2)}$ | $[-10.000000, +3.629630]$ | $[-15.714286, +7.573099]$ | $[-20.181818, +11.891572]$ | $[-3.295455, +1.319444]$ | $[-0.483798, +0.424242]$ | $15.01\times$ width |
| $H_{2.0}^{(2)}$ | $[-10.000000, +6.322581]$ | $[-15.714286, +13.850267]$ | $[-20.181818, +22.820712]$ | $[-6.000000, +2.235294]$ | $[-3.333333, +0.707071]$ | $4.04\times$ width |
| $H_{3.0}^{(2)}$ | **$[-10.000000, +11.187509]$** | $[-15.714286, +20.667815]$ | $[-20.181818, +28.722568]$ | $[-6.000000, +0.953732]$ | **$[-3.333333, +9.9113 \times 10^{-5}]$** | **$112{,}876\times$ $c_{\max}$** |

Even more strikingly, per-level $c_{\max}(n)$ in $H_{3.0}^{(2)}$ *grows* to $+57.158673$ ($n=100$) and $+66.112464$ ($n=120$) in $D=4$ $P_J$, while monotonically collapsing in $D=10$ to $+1.472700\times 10^{-4}$ ($n=100$) and $+9.911312\times 10^{-5}$ ($n=120$), giving a per-level separation of $6.67\times 10^5\times$ at $n=120$! Independent re-computation at **`dps=140`** agrees with the stored `dps=110` bounds at $n=100$ and $n=120$ to **`1.80e-17` (`D4_s`)** and **`6.69e-17` (`D10_s`)** relative discrepancy (full IEEE float64 machine precision).

Furthermore, LP optimization over alternating multi-satellites (`c_vec = [0.5, -0.350846, 0.02, -0.02, 0.02]` across $(k,m)=(2,2),(3,2),(4,2),(3,3),(4,3)$) passes all three $D=4$ channels up to $n \le 120$ (`min_norm > 0`), while failing both $D=6$ (`-0.006129` at $n=5, J=0$) and $D=10$ (`-0.031482` at $n=3, J=0$; `-0.049454` at $n=5, J=0$). Non-SUSY extensions `Het + 2.0 S_{2,4}` and `Het - 2.0 S_{2,4}` also pass all $D=4$ channels up to $n \le 120$ while failing $D=6, 10$ at $n=3, 4$, whereas `Bos + 2.0 S_{2,4}` already fails $D=4$ $P_J$ at $n=3$.

### 4.2 Why 110 Digits Are Mandatory (Float64 Cancellation Breakdown)

Evaluating `-Res_{s=n} H_2^{(2)}` along $t = -0.23713 n$ in standard IEEE float64 suffers exponential $(27/16)^n$ alternating Pochhammer cancellation:
- $n=20$: $7.13$ digits lost (rel err $6.44\times 10^{-9}$)
- $n=40$: $12.72$ digits lost (rel err $8.93\times 10^{-3}$)
- **$n=50$: $15.36$ digits lost (rel err $3.024 = 302\%$ catastrophic failure)**
- $n=80$: $23.04$ digits lost (rel err $1.947 \times 10^7$)
- $n=120$: $33.00$ digits lost (overflow in float64; 110-digit preserves $\sim 77$ exact digits).

### 4.3 Concave-vs.-Convex $D=4$ Spinning Wigner-$d$ Obstruction

Even in $D=4$, scalar Legendre positivity does **not** guarantee graviton unitarity: any concave mass spectrum ($\mu''(n) < 0$, e.g. Coon $0 < q < 1$, curved $n^\gamma$ with $0<\gamma<1$, or accumulation-point $1+\delta(1-n^{-p})$) passes scalar $P_J$ (and for `q=0.85`, `n^0.85`, `Accum_d3_p1` even passes $D=6, 10$ scalar $G_J$), **yet develops ghosts in KLT spinning $d^J_{2,2}$ and graviton $d^J_{4,4}$** (while convex $q > 1$ and $\gamma > 1$ pass all 5 channels of Gate 1):
- `Coon q=0.70, d=0`: `D4_s` PASS; fails `D4_d22` & `D4_d44` at $n=2$.
- `Coon q=0.85, d=0`: `D4_s, D6_s, D10_s` PASS; fails `D4_d22` & `D4_d44` at $n=3$ (and at $n=2$ when $\delta=1.0$).
- `Curved n^0.85`: `D4_s, D6_s, D10_s` PASS; fails `D4_d22` at $n=12$ and `D4_d44` at $n=23$.
- `Accum 1+3(1-1/n)`: `D4_s, D6_s, D10_s` PASS; fails `D4_d22` & `D4_d44` at $n=4$.

---

## 5. Gate 2: Hard Scattering vs. Regge Boundedness, $B_2$ Arcs, & Zero-Sum Dispersion

1. **Fixed-Angle Hard Scattering ($|s^4 f(s, -s/2)|$ at $\theta = 15^\circ, 45^\circ$, $|s| = 10..80$):**
   - `Type II VS`: ultrasoft exponential decay, fitted log-log slope $-56.97$ ($15^\circ$) and $-41.44$ ($45^\circ$).
   - `CHR M_{lam=2, rho_star}`: plateaus to $s^0$ (slope $+0.039$ at $15^\circ$), `M_{2, rho=1}` grows as $+1.113$.
   - `H_gamma^(2)` genuinely realizes clean angle-independent power-law hard scattering: slope $-3.459$ ($\gamma=1$), $-1.917$ ($\gamma=2$), and $-0.406$ ($\gamma=3$) at $15^\circ$ (and $-3.464, -1.915, -0.405$ at $45^\circ$).
2. **$B_2$ Regge Arc Deficit & Shapiro Sign Kills $M_{\lambda, \rho}$ for All $\lambda \ne 1$:**
   The fixed-$t = -p^2$ $s^2$ Regge arc deficit is analytically $\Delta_{\mathrm{arc}}(\lambda,\rho; p^2) = \frac{1}{p^2} - \frac{(3\lambda-1)^2}{4\lambda\rho^2(\lambda - 1 + \lambda p^2)}$ (`families.py` Eq. 23). It vanishes identically **if and only if $\lambda = 1$**:
   - For $\lambda < 1$: leading Regge intercept $j_1(0) = 4 - 2\lambda > 2$ ($3.0$ at $\lambda=0.5$), `j(-0.37) = 2.6587 > 2$, and Shapiro sign flips across poles.
   - For $\lambda > 1$ (even at $\rho_*$): $\Delta_{\mathrm{arc}}(2, \rho_*; p^2=0.07) = +12.5313$, pinning Regge growth at $j \approx 2.0$ ($j(-0.15)=1.9969$, $j(-0.37)=1.9918$, $j(-0.80)=1.9813$) while reversing the Shapiro phase sign ($\operatorname{Im}(s^4 f/s^2) = -0.00349 < 0$ at $t=-0.37, R=80$).
3. **Hypergeometric $H_\gamma^{(2)}$ Passes Gate 2 Completely:** Subleading Regge $j(-0.37) = -0.5086$ ($\gamma=1$), $+0.1647$ ($\gamma=2$), $+1.0532$ ($\gamma=3$), all $< 2$; exact $\Delta_{\mathrm{arc}} \equiv 0$; and exact forward superconvergence zero-sum $\sum_{n \ge 2} n\,\delta R_n(0) \to 0$ (exact $0.0$ for $S_{2,4}$ at $N \ge 3$, decaying to $7.39\times 10^{-6}, 7.32\times 10^{-4}, 3.53\times 10^{-2}$ at $N=100$ for $\gamma=1,2,3$).
4. **Coon ($q>1$) & Bespoke Eq. 9 Failures:** Dual-resonant Coon ($q>1$) develops physical $t$-channel branch points at $t_{\mathrm{bp}} = -1/(q-1)$ ($-20.0, -4.0, -2.0$ for $q=1.05, 1.25, 1.50$). Bespoke Eq. 9 has complex Regge trajectories $\alpha(-0.5) = -\delta \pm i\sqrt{0.5}$.

---

## 6. Gate 3 & Gate 4: 5-Point KLT Gram Obstructions & Bootstrap Island Trajectories

1. **Sylvester Theorem Kills 3-Scale Sandwiches (`Sandwich_1_2_3/1_2_4/1_3_4`):** Despite passing Gates 1 ($D=4$), 2, and 4, evaluating the $(|hh\rangle, |hhh(K_3)\rangle)$ rank-1 Gram determinant at $(m^2=\lambda_2, J=0)$ yields exact negative determinants **`-210.495048`** (`lmin_rel = -53{,}637.2`) for `Sandwich_1_2_3`/`1_2_4` and **`-1162.316120`** (`lmin_rel = -4{,}818{,}883.0`) for `Sandwich_1_3_4`, matching the analytic formula $\frac{w_1 w_2}{a_1 a_2}|a_1 b_2 - a_2 b_1|^2 < 0$ for $w_2 < 0$ to machine precision.
2. **BCJ Crossing & $q$-KLT Obstructions:** `M_lambda` fails 4-point BCJ crossing (`bcj_rel_defect = 0.1964` at $\lambda=0.5$, `0.3544` at $\lambda=2.0$, vs `6.78e-75` at $\lambda=1$). Coon double copies fail 4-point KLT $t \leftrightarrow u$ zero-locus symmetry (`0.5029` at $q=0.85$, `0.6500` at $q=1.25$) and 5-point nonlinear Regge Mandelstam conservation (`0.2416` at $q=0.85$, `0.5376` at $q=1.25$, vs `4.22e-81` at $q=1$), plus $s_{34}$-dependent double-residue breaking (`0.5215` at $q=0.85$).
3. **KLT/$SL(2,\mathbb{C})$/$\delta M_5=0$ Obstruction of $F_{\mathrm{VS}} + c H_\gamma^{(2)}$ and $F_{\mathrm{VS}} + c S_{2,4}$:**
   - **Complex Root Splitting:** At $n=2$, adding $c S_{2,4}$ (or $c H_\gamma^{(2)}$) splits the double root $-1$ into complex conjugate roots $-1 \pm i\sqrt{c/30}$ ($-1 \pm 0.12910i$ at $c=0.5$; $-1 \pm 0.25820i$ at $c=2.0$); at $c=-0.5, n=3$, it splits into four complex roots $-2.10424 \pm 0.32032i$ and $-0.89576 \pm 0.32032i$, obstructing any real worldsheet KLT square.
   - **Algebraic Uniqueness:** Closed-string KLT factorization requires $2k+m=1 \Rightarrow (k=0, m=1)$ (Virasoro–Shapiro only), whereas every $S_{k,k+m}$ has $2k+m \ge 6$; $SL(2,\mathbb{C})$ gauge invariance requires $n_s+n_t+n_u = 3k = 1$, impossible for integer $k \ge 1$.
   - **Massless $s_{23} \to 0$ Mismatch:** If $\delta M_5 = 0$, the ratio of 4-point shift to massless $s_{23}\to 0$ limit creates relative defects $2.9632\times 10^{-4}/c$ (`S_{2,4}`), $3.4141\times 10^{-4}/c$ (`H_{1.0}`), and $4.9687\times 10^{-4}/c$ (`H_{3.0}`). (For $\delta M_5 = 0$, subleading $(|hh\rangle, |h\sigma_1\rangle)$ Gram blocks stay PSD up to $n=20$.)
4. **6-Point Rank-2 Graviton Defect Kills Positive Doublets:** Equal-weight positive `Doublet_Pos` ($w_1=w_2=0.5$) leaves exact rank-2 factorization defect $\Delta_{6\mathrm{pt}} = \frac{1}{4}(M_1 - M_2)^2 = 1.0140\times 10^{-5}$ ($\epsilon=0.01$), $2.6610\times 10^{-4}$ ($\epsilon=0.05$), and $3.7311\times 10^{-3}$ ($\epsilon=0.15$).
5. **Gate 4 (Commit `5706406` Islands):** Non-SUSY 4D islands permit `g0 in [0.6326, 141.58]` (`bh_matched_eta085`), `a3_sq <= 4.0373` (`bh_matched`), `a3_sq <= 5.3553` (`no_j0_R10`), and `g0 <= 963.06` (`std_R12`). All surviving Gate-1/2/3-constrained candidates near $F_{\mathrm{VS}}$ (`Type II VS: 2.4041`, `Heterotic: 3.4041`, `VS+H_3: 2.4945`, `VS+S_{2,4}: 2.4159`, `Sandwich_1_2_3: 3.2830`, `Bos+2 S_{2,4}: (4.4134, 1.0)`) sit well inside the non-SUSY islands, whereas CHR `M_{lam, rho_star}` runs monotonically from `g0 = 1.0789` ($\lambda=10$) to `207.9003` ($\lambda=0.36$), exiting both the BH-matched and SUSY bounds.

---

## 7. Publication Figures & Reproducibility

![Attack 3 Gate 1: D=4-exclusive windows and spinning obstruction](fig1_d4_exclusive_windows_and_spinning_obstruction.png "Figure 1: Gate 1 D=4-exclusive c_max windows up to n=120 (112,876x D4/D10 separation), float64 cancellation breakdown, and concave-vs-convex D=4 spinning Wigner-d^J obstruction.")

![Attack 3 Gate 2: Non-ultrasoft hard scattering vs Regge and B2 arcs](fig2_regge_hard_scattering_and_arc_obstruction.png "Figure 2: Gate 2 fixed-angle hard scattering power-law slopes vs ultrasoft Type II VS, and B_2 Regge arc deficit Delta_arc killing M_{lambda, rho} even at rho = rho_star.")

![Attack 3 Gates 3 & 4: 5-pt KLT Gram positive control, defects, and EFT island](fig3_5pt_klt_gram_n20_and_eft_island.png "Figure 3: Gate 3 Type II VS coupled 2x2 Gram positivity up to n=20 vs exact Gate 3 obstruction witnesses, and Gate 4 (g_0, a_3^2) overlay against Commit 5706406 non-SUSY 4D islands.")

![Attack 3 Four-Gate Obstruction Scorecard](fig4_attack3_four_gate_obstruction_scorecard.png "Figure 4: Master 110-digit four-gate scorecard across all 14 controls and candidate families in Groups (a), (b), and (c).")

### Local Reproduction & Verification Commands

All calculations run strictly on local CPU with zero GPU/cloud execution from `exploratory/nonstring_4d_graviton/attack3_powerlaw_5pt_klt/` on branch `explore/attack3-4d-powerlaw-5pt-klt`:

```bash
python3 exploratory/nonstring_4d_graviton/attack3_powerlaw_5pt_klt/run_attack3_audit.py --smoke
python3 exploratory/nonstring_4d_graviton/attack3_powerlaw_5pt_klt/run_attack3_audit.py
python3 exploratory/nonstring_4d_graviton/attack3_powerlaw_5pt_klt/make_attack3_figures.py
python3 exploratory/nonstring_4d_graviton/attack3_powerlaw_5pt_klt/verify_attack3.py
```

`verify_attack3.py` confirms all 36,053 JSON numerical entries finite, re-verifies Type II VS to `1.32e-119` (`dps=120`), confirms `dps=140` vs `dps=110` agreement at `n=100, 120` to `1.80e-17`/`6.69e-17`, checks live Gate 2/3/4 obstruction witnesses, verifies Arial-only PDF embedding via `pdffonts`, and asserts `git diff --stat main -- paper1/ paper2/` is empty.
