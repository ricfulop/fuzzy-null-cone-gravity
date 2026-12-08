# Wave 36 Track W36-C: IR-Finite 4D Gravity Positivity & AdS4/CFT3 Bootstrap for N6

- **Track:** `W36-C`
- **Branch:** `research/wave36-C-ir-finite-4d-gravity-ads4-boundary-bootstrap-n6-2026-12-07`
- **Baseline:** `origin/main` = `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`
- **Task-0 Freeze Commit:** `4a68337169699a5aaeedb9deeed6454d7abb3e75` (`0`-byte diff, exact `4/4` SHA-256 parity)
- **Frozen Verdict:** **`SCOPED_OBSTRUCTION_BOUNDARY_OR_ADS4_LIMIT`**
- **`L1-OPEN-03` Status:** `SCOPED_OBSTRUCTION_BOUNDARY_ASSUMPTIONS_L1_OPEN_03_REMAINS_OPEN`
- **`N6` Higher-Spin Status:** `CONDITIONAL_SUB_PLANCKIAN_ADS4_ONLY_FLAT_DS_AND_PLANCKIAN_N6_OBSTRUCTED`
- **Campaign Governance Floor:** `LINK1-CONDITIONAL` (`link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`), single-threaded local CPU only, `` `$0` `` remote cloud spend, `0` tracked cloud runs. Paper I and Paper II distinct nonlinear regulators remain strictly separated and are never equated. Any cross-reference to `2d7ad976` is tagged strictly `W26-1R_UNAUDITED_CANDIDATE`.

---

## Executive Summary

Track `W36-C` independently reproduces, stress-tests, and extends two major 2026 mechanisms proposed to bypass the two hardest open blockers of the campaign:
1. **`L1-OPEN-03` (4D graviton $1/t$ IR logarithm):** Ziyu Dong's Nov 30, 2026 `AdS_4`–flat Dirichlet-slab construction (`arXiv:2610.19149v2`), which claims an EFT-scale-independent replacement of $\ln(\Lambda/m_{\rm IR}) - \frac{11}{6}$ by the constant `4.53` in 4D scalar-gravity positivity bounds.
2. **`N6` (4D higher-spin universality beyond flat-space EEC phase-blindness):** Controlled large-$c_T$, large-$\Delta_{\rm gap}$ `AdS_4/CFT_3` dispersive sum rules (`arXiv:2106.10274`, `arXiv:2201.06602`, `arXiv:1708.05718`, `arXiv:2412.14094`, `arXiv:2602.13383`, `arXiv:2609.13370`), where 3D CFT OPE coefficients $c_{TT\mathcal{O}}^2 \ge 0$ are strictly positive and IR-finite, eliminating `W32-N6`'s flat-space EEC phase-blindness.

**Bottom line (`SCOPED_OBSTRUCTION_BOUNDARY_OR_ADS4_LIMIT`):** Both scalar/CFT mathematical constructions are **independently reproduced to `10^-12`–`10^-14` precision** and formally certified, yet **both routes hit concrete, quantitative structural obstructions** that prevent closing either `L1-OPEN-03` in asymptotically flat 4D quantum gravity or unconditional `N6` in 4D flat/$\Lambda > 0$ de Sitter + chiral Standard Model:

| Route | Reproduced Core Result | Proved Structural Obstruction | Status of Target Blocker |
| :--- | :--- | :--- | :--- |
| **Pillar 1 (`2610.19149v2` Scalar DD-Strip)** | Reproduces `4.530377` (paper `4.53`), $g_3/g_2 = 0.022992$, wall fractions `5.96e-8` / `8.58e-6`, Appendix D exact Bernstein min `233537/4718592`, PSD on both cuts, §6 Regge suppression. | (i) Israel junction wall tension $\sigma_{\rm wall} = -2M_P^2/R \to -\infty$ violates NEC/WEC with trans-Planckian exterior curvature; (ii) strictly stable $n=1$ mode (`Y0*Lambda = 375`) inflates `4.53` by **`10.36x` to `46.942`** and diverges linearly $O(Y_0\Lambda)$ as $Y_0\to\infty$; (iii) Eq. (5.37) pole-safe packet diverges $O(\sqrt{Y_0\Lambda}\ln)$ while fixed-width packets recover flat-space $\ln(Y_0/\sigma)$; (iv) even-mode radion pole + unproven non-perturbative $C_\infty=0$. | Does **not** close `L1-OPEN-03` in asymptotically flat 4D space. |
| **Pillar 2 (Spinning Photon/Graviton DD-Strip)** | Exact 4D Dirichlet helicity flip $+h \leftrightarrow -h$ (`< 1e-15` error) and wall-spin entanglement of $(F^2)^2/(F\tilde F)^2/WFF$ and $R^3/R^4$. | **Original Wigner-Crossing Obstruction:** Dirichlet $\epsilon_y = 0$ removes the flat-space normal polarization $n^\mu$ (`2610.19149v2` §5.2.2). In the crossing-invariant 2+1D tangent basis, opposite-helicity $(+J,-J)$ crosses to same-helicity $(+J,+J)$ with Wigner phase $\Phi_{\rm same} = -4J\alpha_1$, driving crossed $u_\parallel$-cut partial-wave kernels **strictly negative** for photons ($J=1$: `-7.665e-2` at $\ell=3$) and gravitons ($J=2$: `-8.094e-2` at $\ell=14$; even unpolarized average `-3.511e-2` at $\ell=14$). Real linear bases $(V,V),(W,W)$ also yield strictly negative residue (`-0.04114`) on unitary parity-odd $a F\tilde F$. | Spinning DD-strip positivity bound **obstructed**; `L1-OPEN-03` remains open. |
| **Pillar 3 (`AdS_4/CFT_3` Bootstrap & `N6`)** | Reproduces `2106.10274` §5.5 exact rational integrals (`9825/557 = 17.6391`, `2515200/557 = 4515.62`, $\alpha_0 = 0.123688$, $\omega_{\rm AdS}(\beta) > 0$), `2201.06602` $R^3/R^4$ scalings, and `1708.05718`/`2609.13370`/`2602.13383` conformal collider benchmarks. Eliminates `W32-N6` EEC phase-blindness and establishes **conditional sub-Planckian `N6` in `AdS_4`**. | Five quantitative `AdS_4` $\to$ 4D flat/dS+chiral-SM gaps: (1) IR log $\ln(0.124 M R_{\rm AdS})$ returns (`86.68` at $R_{\rm AdS} = H_0^{-1}, M = m_e$); (2) $\mathrm{dS}_4$ ($\Lambda > 0$) $S^2$ horizon zero-mode Green function flips negative past exact $\theta_* = 2\arcsin(e^{-1/2}) = 74.6781^\circ$, causing antipodal $\exp(+G_N y)$ UHP growth obstructing $C_\infty = 0$; (3) Planckian `N6` loophole remains open via exact double-trace eikonal saturation (`2410.21499`); (4) no scale separation (`2412.14094`, `2611.11028`, `2610.24496`); (5) parity-preserving 3D CFTs lack 4D chiral SM + massless contraction open (`2609.31055v2`). | Conditional sub-Planckian `AdS_4` `N6` **verified**; unconditional 4D flat/dS & Planckian `N6` **obstructed**. |
| **Pillar 4 (Wave 25 Floor, Cross-Check & Lean)** | Live SHA-256 + exact `Fraction` replay of all `5/5` audited Wave 25 files on `1dcaa9a6` (`A5 < A1c < A2d < A3g` across `1e-6`, `1e-10`, `H0/me`). | `crosscheck_independent.py` (AST-verified zero local imports, Numerov BVP + Gauss-Kronrod): **`22/22` passed**, `max_rel_err = 2.071e-12`. Pure-`Init` Lean 4.36.0 certificate: **`16` public theorems**, `0` warnings/axioms, **`10/10` live mutations rejected**. | Audited `LINK1-CONDITIONAL` floor preserved intact. |

---

## Pillar 1: Independent Reproduction & Stress-Test of `arXiv:2610.19149v2`

### 1.1 Exact First-Principles Reproduction (80-Digit `mpmath` + Closed-Form vs Spectral Cross-Check)

We implemented the two-wall Dirichlet-Dirichlet (DD) reflection strip (`y in [0, Y_0]`, mode functions $u_n(y) = \sqrt{2/Y_0}\sin(n\pi y/Y_0)$) and `ISO(1,2)` crossing-symmetric scalar functional $B_{2,\rm DD}$ of `arXiv:2610.19149v2` §§5.3–5.4 from first principles at `mp.dps = 80`. The gravitational $t$-channel exchange was evaluated by two algebraically distinct methods — (a) exact closed-form hyperbolic Dirichlet Green function $G_{\rm DD}(q; y, y') = \frac{\sinh(q y_<)\sinh(q(Y_0 - y_>))}{q\sinh(q Y_0)}$ and (b) eigenmode spectral sum — agreeing to `7.999e-14` relative error (and cross-checked independently by a 4th-order Numerov ODE solver in `crosscheck_independent.py` to `2.071e-12`).

| Observable (`2610.19149v2` §5.4 Benchmark, $Y_0\Lambda = 65$, $n \in \{1,3\}$, $k_{\max} = 0.2405\Lambda$, $a = 0.5$) | Paper Value | W36-C Exact (80-digit) | Relative / Exact Match |
| :--- | :---: | :---: | :---: |
| $\Lambda^2 B_{2,\rm DD}^{g_2}$ | `3.11e-2` | `0.0311036733` | Exact to printed digits |
| $\Lambda^2 B_{2,\rm DD}^{g_3}$ | `7.15e-4` | `7.15137963e-4` | Exact to printed digits |
| Cubic-to-quartic ratio $g_3 / g_2$ | `0.0230` | `0.0229920741` | `0.034%` |
| $\Lambda^2 B_{2,\rm DD}^{\rm grav} / G_N$ (spectral / closed-form `sinh`) | `35.4` | `35.4148862562` | `rel_err = 7.999e-14` |
| Normalized $G_N \Lambda^2$ coefficient ($B^{\rm grav} / B^{g_2}$) | `1138.6` | `1138.607838` | `0.0007%` |
| Effective IR-log replacement $C_{\rm eff} = B^{\rm grav}/(80\pi G_N B^{g_2})$ | **`4.53`** | **`4.53037664`** | **`0.0083%`** |
| Reduced Planck units ($M_P^{-2}\Lambda^2 = 8\pi G_N \Lambda^2$) | `45.3` | `45.3037664` | Exact (`10 * C_eff`) |
| Wall-layer fraction ($[0,\Lambda^{-1}] \cup [Y_0-\Lambda^{-1}, Y_0]$) for $g_2$ | `5.96e-8` | `5.95740392e-8` | Exact to printed digits |
| Wall-layer fraction for $g_3$ | `8.58e-6` | `8.58235929e-6` | Exact to printed digits |
| Appendix D Bernstein minimum of $Q(p)$ on $[0, 3/4]$ | `233537/4718592` | `233537/4718592` (`0.049493`) | **Exact rational + Lean proved** |
| Explicit $4\times 4$ mode Gram matrix PSD on BOTH $s_\parallel$ and $u_\parallel$ cuts | PSD | `all_cases_psd = true`, $\lambda_{\min} \ge 0$ | Verified across $s_\parallel/\Lambda^2 \in \{1,2,10,100\}$, $\ell \in \{0..50\}$ |

### 1.2 Stress-Tests: Stability Penalty, Large-$Y_0$ Divergence, Wall NEC Violation & §6 Regge Diffusion

1. **Strictly Stable Single-Mode Penalty (`n=1`, $Y_0\Lambda = 375$):** In the nominal `4.53` benchmark ($n \in \{1,3\}$), the $n=3$ state is kinematically unstable to gravitational decay $\Phi_3 \to \Phi_1 + h_1$ with width $\Gamma_3/k_3 = O(G_N/Y_0^2)$. Restricting to the strictly stable ground mode $n=1$ ($k_{\max} = 2\pi/Y_0$, $Y_0\Lambda = 375$) reproduces Dong's reported wall fractions (`1.401e-11`, `2.808e-9`) and $\Lambda^2 B_{2,\rm DD}^{\rm grav}/G_N = 47.047$ (paper `47.0`), **while exposing an omitted `7.80x` collapse of the $g_2$ normalization** ($\Lambda^2 B_{2,\rm DD}^{g_2} = 0.0039878$), which inflates the IR-log replacement **`10.36x` from `4.530` to `46.942`** (`469.42 M_P^{-2}\Lambda^2`, larger than flat-space Wave 25 schemes `1e-6` and `1e-10`!).
2. **Asymptotic Wall-Removal ($Y_0\Lambda \to \infty$) Divergence (`Figure 1a`):**
   - Strictly stable $n=1$ mode grows **linearly** $C_{\rm eff} \approx 0.125\, Y_0\Lambda$ (`6.25` at $65$, `46.94` at $375$, `625.9` at $5000$).
   - Saturating Dong's pole-avoidance condition Eq. (5.37) ($k_{\max} \lesssim \sqrt{\pi\Lambda/Y_0}$, $\sigma \propto \sqrt{Y_0/\Lambda}$) grows as **$O(\sqrt{Y_0\Lambda}\ln(Y_0\Lambda))$** (`3.63` at $65$ $\to$ `30.90` at $10^3$ $\to$ `545.10` at $10^5$).
   - Holding wavepacket width fixed ($\sigma = 5/\Lambda$, violating Eq. 5.37) **recovers the flat-space IR logarithm** $\ln(Y_0/\sigma)$ (`3.88` at $65$ $\to$ `22.07` at $10^5$). Thus the constant `4.53` is a finite-cavity number at $Y_0\Lambda = 65$, not a wall-independent asymptotically flat 4D invariant.
3. **Boundary Stress-Energy, NEC Violation, Radion Pole & $C_\infty$:** Joining flat space to exterior `AdS_4` ($ds^2 = e^{2A(y)}\eta_{\mu\nu}dx^\mu dx^\nu + dy^2$, jump $\Delta A' = +1/R$) yields exact Israel junction surface tension $\sigma_{\rm wall} = -\frac{1}{4\pi G_N R} = -\frac{2M_P^2}{R} < 0$, which diverges to $-\infty$ as $R \to 0$ (violating NEC/WEC) while exterior `AdS_4` curvature $12/R^2$ becomes trans-Planckian for $R < \ell_{\rm Pl}$. Furthermore, the Neumann-even graviton zero-mode (`2610.19149v2` Eq. 4.15) carries a massless 3D radion pole $1/(Y_0 |p_\parallel|^2)$ coupling to the nonzero normal pressure $T_{yy} \propto k_n^2 > 0$ of every $n \ge 1$ mode, and $C_\infty = 0$ is assumed via Phragmén–Lindelöf rather than proven non-perturbatively.
4. **Comparison to Audited Wave 25 Flat-Space IR Schemes:**

| IR Scheme ($m_{\rm IR}/M$) | Flat Eq. (5.45) Bracket $\ln(M/m_{\rm IR}) - \frac{11}{6}$ | Flat $M_P^{-2} M^2$ Coeff | Wave 25 `A1c` Pure-$g_2$ Floor (`3243/125 ln`) | Ratio Flat / Dong `4.530` | Ratio Flat / Stable $n=1$ (`46.942`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `1e-6` | `11.982` | `119.82` | `358.43` | `2.64x` | `0.255x` (DD looser!) |
| `1e-10` | `21.193` | `211.93` | `597.38` | `4.68x` | `0.451x` (DD looser!) |
| `H0 / me` (`2.812e-39`) | `86.934` | `869.34` | `2302.97` | `19.19x` | `1.852x` |

5. **Section 6 Regge Diffusion Verification (`Figure 1b`):** Confirmed quantitatively: at $y_0 = 10\sqrt{\alpha'}$, flat-space $\operatorname{Im} G_{\rm str} \sim 1/\ell_{\rm diff}^2$ gives a non-integrable $ds/(s\ln s)$ tail, whereas a single Dirichlet wall multiplies it by $1 - e^{-4y_0^2/\ell_{\rm diff}^2} \sim 4y_0^2/\ell_{\rm diff}^2$ (integrable $ds/(s\ln^2 s)$), and both the two-wall DD-strip and exact `AdS_4` shockwave achieve exponential suppression (`2.88e-26` suppression factor at $\ell_{\rm diff}/y_0 = 10$).

![Pillar 1 DD-strip scaling, Regge absorption, and Pillar 2 spinning crossing obstruction](figures/fig1_dirichlet_slab_and_spinning_crossing.png)

---

## Pillar 2: Spinning Photon / Graviton Extension & `L1-OPEN-03` Closure Test

### 2.1 Exact 4D Helicity Flip & EFT Channel Entanglement

Imposing Dirichlet boundary conditions ($\epsilon_y = 0$, $h_{\mu y}|_{\rm wall} = 0$) on bulk photons ($J=1$) and gravitons ($J=2$) preserves 2+1D wall-spin $\sigma = \pm J$ while reflecting normal momentum $k_y \mapsto -k_y$. Explicit complex field-strength ($F_{\mu\nu}, \tilde F_{\mu\nu}$) and linearized Weyl tensor ($W_{\mu\nu\rho\sigma}, \tilde W_{\mu\nu\rho\sigma}$) evaluation verifies to `< 1e-15` (and formally in Lean Theorem 7) that 4D bulk helicity reverses identically:
$$R_y: (k_y, \sigma) \longmapsto (-k_y, \sigma), \qquad h_{\rm 4D} = \sigma\,\operatorname{sgn}(k_y) \longmapsto -h_{\rm 4D}.$$
Consequently, every DD standing wave mixes $(+k_y, +h)$ and $(-k_y, -h)$ with equal weight, entangling helicity-conserving operators $(F^2)^2, (F\tilde F)^2, R^4$ with helicity-flipping 3-point vertices $W_{\mu\nu\rho\sigma}F^{\mu\nu}F^{\rho\sigma}$ and $R^3$ inside elastic wall-spin amplitudes (e.g. nonzero $F\tilde F / F^2$ mixing ratio `0.0213` in $(+- \to +-)$, `0.4454` in $(++ \to --)$, and `1.0000` in $(++ \to ++)$).

### 2.2 Original Geometric Spinning Crossing Obstruction (`Figure 1c`)

In flat 4D space (`2610.19149v2` §5.2.2), one constructs a crossing-symmetric spinning amplitude without Wigner phase rotation by choosing polarizations along the normal vector $n^\mu \propto \epsilon^{\mu\nu\rho\sigma}p_{1\nu}p_{2\rho}p_{3\sigma}$. Inside the 2+1D DD-strip, **Dirichlet $\epsilon_y = 0$ eliminates the normal polarization $n^\mu$**. Every surviving physical polarization lies strictly in the 2+1D wall tangent plane spanned by the crossing-invariant basis $(\hat V_i, \hat W_i)$ built from $P_t = p_{1\parallel} + p_{3\parallel}$.

Computing the exact Wigner rotation $\alpha_1(u_\parallel, q)$ between the crossing-invariant tangent frame and the $u_\parallel$-channel center-of-mass helicity frame establishes $\alpha_1 + \alpha_3 = -\pi$ identically (Lean Theorem 9), giving:
- On the $s_\parallel$-cut, opposite-helicity $(+J,-J \to +J,-J)$ has zero phase ($\Phi_{\rm opp} = 0$, identical to scalar $J=0$);
- Under $s_\parallel \leftrightarrow u_\parallel$ crossing, $(+J,-J)$ maps to same-helicity $(+J,+J \to +J,+J)$ carrying Wigner phase $\Phi_{\rm same} = -4J\alpha_1(u_\parallel, q)$, which sweeps $2\pi J$ across the IR crossover scale $q_{\rm flip} \sim 2m = 2\pi/Y_0 \ll q_{\max} = \Lambda/\sqrt{2}$!

Integrating against Dong's exact DD smearing weight at $Y_0\Lambda = 65$, $u_\parallel = \Lambda^2$ proves strict positivity breakdown for ALL spinning fields ($J \ge 1$):

| Spin Channel ($Y_0\Lambda = 65$, $u_\parallel = \Lambda^2$) | $K_0^{(+-)}$ ($s$-cut) | $\min_\ell K_\ell^{(++)}$ (crossed $u$-cut) | $\ell_{\min}$ | $\min_\ell \frac{1}{2}(K_\ell^{(+-)} + K_\ell^{(++)})$ (unpol. avg) | Crossing PSD? |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Scalar ($J=0$)** | `+0.379597` | `+5.918e-4` | `60` | `+5.918e-4` | **YES (PSD all $\ell$)** |
| **Photon ($J=1$)** | `+0.379597` | **`-7.6651e-2`** | `3` | `+8.065e-4` (fails at $Y_0\Lambda=375$: `-2.703e-5`) | **NO (OBSTRUCTED)** |
| **Graviton ($J=2$)** | `+0.379597` | **`-8.0944e-2`** | `14` | **`-3.5114e-2`** ($\ell = 14$) | **NO (OBSTRUCTED)** |

Moreover, switching to real linear crossing-invariant bases $(V,V)$ and $(W,W)$ does **not** evade the obstruction: under the exact reflection $(e_L, e_T) \mapsto (-e_L, +e_T)$ (Lean Theorem 8), a unitary parity-odd pseudoscalar resonance $a F\tilde F$ ($n_a = 2$) produces a **strictly negative $s$-channel residue** `-0.041138` at $q = 0.05\Lambda$ in BOTH $(V,V)$ and $(W,W)$ bases, while circular $(+,+)$ produces negative real residues on BOTH scalar $\phi F^2$ (`-0.003772`) and pseudoscalar $a F\tilde F$ (`-0.020938`).

### 2.3 Comparison Against `W35-C2` (`c_Weyl = 73/30`) & WGC Extremal Black-Hole Running

Using exact rational 1-loop anomaly coefficients (Lean Theorem 10) — pure Einstein–Maxwell $c_{\rm EM} = 137/60$ (`1906.07734`), 48-Weyl SM matter $c_{\rm Weyl}^{(48)} = 73/30$ (`W35-C2`), combined $c_{\rm EM+SM}^{(48)} = c_{\rm EM} + c_{\rm Weyl}^{(48)} - \frac{1}{10} = 277/60$, and Wave 25 `A1c` pure-$g_2$ slope `3243/125` (`W35-C2` Stelle breach $(M/M_2)^2 > 3243/250$, i.e. $M/M_2 > 3.6017$) — even hypothetically granting a finite DD-strip matching offset $-C_{\rm DD}/(\Lambda^2 M_P^2)$ (`45.30` nominal or `469.42` stable $n=1$) would require $\ln(\Lambda/\mu_{\rm WGC}) = \frac{2\pi^2 C_{\rm DD}}{c_{\rm EM}}(M_P/\Lambda)^2$:
- At $\Lambda = M_P$: $\ln(\Lambda/\mu_{\rm WGC}) = 391.6$ (pure EM) or `193.7` (EM+SM48), while `W35-C2` already triggers a complex spin-2 Stelle pole at $M_2/M_P = 0.6549$;
- At $\Lambda = 3.29\times 10^{15}\ \mathrm{GeV}$ (`W34-C` SMG scale): $\ln(\Lambda/\mu_{\rm WGC}) = 2.15\times 10^8$ (pure EM) or $1.06\times 10^8$ (EM+SM48) — trans-cosmological;
- At $\Lambda = 14\ \mathrm{TeV}$ or $m_e$: $10^{31}$–$10^{45}$ e-folds. Hence finite DD offsets do not rescue sub-Planckian WGC positivity from `L1-OPEN-03` or `W35-C2`'s Stelle pole.

---

## Pillar 3: `AdS_4/CFT_3` Dispersive Bootstrap & `N6` Higher-Spin Universality Test

### 3.1 Exact Reproduction of `2106.10274` §5.5, `2201.06602`, and 2024–2026 3D CFT Benchmarks

We independently implemented the `d = 3` (`AdS_4/CFT_3`) dispersive scalar functional $f_{d=3}(p) = p(1-p)^2(1310 + 1540p - 10318p^2 - 4697p^3 + 15680p^4)$ of `arXiv:2106.10274` §5.5, exact `AdS_4` Mehler/Legendre functional $\omega_{\rm AdS}(\beta)$, and the `2201.06602` gravitational $R^3/R^4$ uplift:
- Exact central-charge dictionary: $c_T^{\rm free}/(8\pi G_N c_T) = \mathbf{1/256}$ (at $R_{\rm AdS} = 1$).
- Exact rational integrals (formalized in Lean Theorem 11): $I_{g_2} = \mathbf{557/15}$, $I_{\rm rem} = \mathbf{-33101/15}$, yielding:
  - $8\pi G_N$ log slope: **`9825/557` = `17.639138`** (paper `17.64`);
  - $c_T$ prefactor: **`2515200/557` = `4515.62`** (paper `4516`);
  - Log argument constant: $\alpha_0 = \frac{2}{3}\exp(I_{\rm rem}/1310) = \mathbf{0.123688}$ (paper `0.124`).
- Positivity verified directly: flat-space $\hat f(b) > 0$ for all $b \in [0, 50]$ (matching asymptotic $1080/b^3$), AND full `AdS_4` Mellin/Legendre kernel $\omega_{\rm AdS}(\beta) > 0$ strictly positive across $\beta \in [0.05, 10]$ (e.g. `37.12` at $\beta = 0.05$, `0.1219` at $\beta = 1$, `0.001184` at $\beta = 10$).
- Exact `AdS_4/CFT_3` EFT coupling bounds vs $\Delta_{\rm gap} = M R_{\rm AdS}$ (`Figure 2a`):

| $\Delta_{\rm gap}$ | Scalar $|g_2^{\min}| R_{\rm AdS}^{-2}/(8\pi G_N)$ (`2106.10274`) | $WFF$ $|\gamma_{JJT}|$ ($\sim \Delta_{\rm gap}^{-2}$) | $R^3$ $|\hat g_3| R_{\rm AdS}^{-4}$ ($\sim \Delta_{\rm gap}^{-4}\sqrt{\ln}$) | $R^4$ $g_4 R_{\rm AdS}^{-6}/(8\pi G_N)$ ($\sim \Delta_{\rm gap}^{-6}\ln$) |
| :---: | :---: | :---: | :---: | :---: |
| `10` | `3.79e-2` | `1.00e-2` | `5.45e-4` | `1.48e-5` |
| `30` | `2.57e-2` | `1.11e-3` | `9.33e-6` | `3.89e-8` |
| `100` | `4.44e-3` | `1.00e-4` | `9.33e-8` | `4.31e-11` |
| `1000` | `8.50e-5` | `1.00e-6` | `1.20e-11` | `7.15e-17` |
| `10^4` | `1.26e-6` | `1.00e-8` | `1.42e-15` | `9.98e-23` |
| `10^6` | `2.07e-10` | `1.00e-12` | `1.78e-23` | `1.56e-34` |

Additionally, exact 3D conformal collider bounds $|\gamma_{TTT}|, |\gamma_{JJT}| \le 1/12$ with Einstein midpoint $x = y = 1/2$ (`1708.05718`, `2609.13370` $\Lambda=35$ $O(2)$ model $\gamma_{TTT} = -0.0790(29)$, `2602.13383` parity-even/odd scalar gaps $7.0 / 11.78$, `2412.14094` ABJM $D^6 R^4 \sim c_T^{-7/3}$ & $D^8 R^4 \sim c_T^{-23/9}$) and the IR-finite homogeneous bound $g_4/(8\pi G_N) \ge \frac{1}{4}|\hat g_3|^2 M^2$ (`2201.06602`) are verified.

### 3.2 Non-Phase-Blind `N6` Test: Sub-Planckian Closure vs Planckian Loophole

Unlike `W32-N6`'s flat-space EEC (which is blind to real elastic phase shifts and cannot upper-bound $D = I - S^\dagger S$), `AdS_4/CFT_3` dispersive sum rules weigh strictly positive OPE squared coefficients $c_{TT\mathcal{O}}^2 \ge 0$ and obey the non-perturbative unitary CFT Regge bound $J_{\rm Regge} \le 2$:
- **Conditional Sub-Planckian `N6` Proved in `AdS_4`:** Any finite single-trace spin truncation at $J_{\max} \ge 4$ produces tree-level Regge intercept $J_0 = J_{\max} > 2$ (violating $J_{\rm Regge} \le 2$ by $J_{\max} - 2 \ge 2$). Therefore, any sub-Planckian (`1 << Delta_gap << c_T^{1/2}`) gravitational modification ($R^3$, $R^4$, or $WFF$) in `AdS_4` **forces an infinite tower of single-trace higher-spin operators $J = 4, 6, 8, \dots$ at $\Delta \sim \Delta_{\rm gap}$**.
- **Planckian `N6` Loophole Remains Open in Single-CFT Crossing:** Evaluating Häring–Zhiboedov's (`2410.21499` §4) `AdS_4` double-trace eikonal sum rule across $\beta \in \{0.2, 0.5, 1.0, 2.0, 5.0\}$ confirms **`100.0000%` exact saturation** of the tree-level graviton pole purely from double-trace eikonal states at the Planck scale ($G_N s_{50} \sim 0.63$–$14038$) with **zero** single-trace $J \ge 4$ states below $M_{\rm Pl}$. Perlmutter's (`2610.24496`) family conjecture $\Delta_{\rm gap} \lesssim (\delta c_T)^{1/3}$ remains unproven from single-CFT crossing.

### 3.3 Five Quantitative Gaps Between `AdS_4/CFT_3` and 4D Flat / $\Lambda > 0$ dS + Chiral SM

1. **Gap 1 — IR Logarithm Returns as $R_{\rm AdS} \to \infty$:** At $R_{\rm AdS} = H_0^{-1}$ and $M = m_e$, $\Delta_{\rm gap} = 3.556\times 10^{38}$, so $\ln(0.124 \Delta_{\rm gap}) = \mathbf{86.679}$ and `2106.10274` Eq. (5.64) reproduces the exact flat-space `L1-OPEN-03` floor $g_2 \ge -1529.03\,(8\pi G_N / M^2)$.
2. **Gap 2 — $\Lambda < 0$ vs $\Lambda > 0$ $\mathrm{dS}_4$ Horizon Shapiro Sign-Flip (`Figure 2b`):** On the compact $S^2$ cosmological horizon of $\mathrm{dS}_4$ ($\Lambda > 0$), Gauss's law removes the $\ell = 0$ mode, giving the exact zero-mode-subtracted Green function $G_{\not 0}^{S^2}(\theta) = -\frac{1}{4\pi}[1 + 2\ln\sin(\theta/2)]$ (zero-mode integral verified to `3.54e-88`). It flips from positive Shapiro delay to **negative Shapiro advance** at the exact angle:
   $$\theta_* = 2\arcsin(e^{-1/2}) = \mathbf{74.678135^\circ}, \qquad G_{\not 0}^{S^2}(\pi) = -\frac{1}{4\pi} = -0.079577.$$
   For $\theta > 74.68^\circ$, antipodal scattering exhibits $\exp(+G_N y)$ upper-half-plane exponential growth, directly obstructing the $C_\infty = 0$ dispersion contour that underpins `AdS_4/CFT_3` positivity.
3. **Gap 3 — No Scale Separation / Decompactification:** Known UV-complete `CFT_3` duals such as ABJM (`2412.14094`) live on $\mathrm{AdS}_4 \times S^7/\mathbb{Z}_k$ with $R_{S^7} = 2 R_{\rm AdS}$; taking $R_{\rm AdS} \to \infty$ decompactifies to 11D M-theory (`2611.11028`), not 4D gravity.
4. **Gap 4 — Parity-Preserving 3D CFTs Lack 4D Chiral SM:** State-of-the-art 2026 numerical $\langle TTTT\rangle/\langle TTJJ\rangle$ bootstraps (`2609.13370`, `2602.13383`) enforce 3D parity symmetry and do not contain the 48-Weyl parity-violating chiral Standard Model bulk matter content.
5. **Gap 5 — Massless Hilbert-Space Contraction Open:** Unitary Inönü–Wigner contraction $\mathfrak{so}(2,3) \to \mathfrak{iso}(1,3)$ has been established for massive spinning representations (`2609.31055v2`), leaving massless gravitons, photons, and chiral fermions open.

![Pillar 3 AdS4/CFT3 EFT bounds, dS4 Shapiro sign-flip obstruction, and Pillar 4 Wave 25 Link-1 hierarchy](figures/fig2_ads4_cft3_n6_ds4_gap_and_wave25.png)

---

## Pillar 4: Audited Wave 25 Floor, Independent Cross-Check & Pure-`Init` Lean 4.36.0 Certificate

### 4.1 Live Replay of 5 Pinned Audited Wave 25 Files on `1dcaa9a6` (`Figure 2c`)

All 5 pinned Wave 25 files on `1dcaa9a6` matched their frozen SHA-256 digests (`5/5`) and exact rational parameters (`c1 = 2801/100`, $m_e = 10219979 / 2\times 10^{10}\ \mathrm{GeV}$, `A5 C4` `30/30` mutations killed with `L1-OPEN-03` present, `A1c` pure-$g_2$ slope `3243/125`, `A2d` slopes `12492480/330151` and `99/7`):

| Scheme ($m_{\rm IR}/M$) | `A5` Binding $b_{\rm phys}$ ($\mathrm{GeV}^{-1}$) | `A1c` WGC Floor ($\mathrm{GeV}^{-1}$) | `A2d` $hh$ $F_{g_4}$ Ratio / `A5` | `A3g` $h\psi$ Ratio / `A5` | Exact Hierarchy Verified |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `1e-6` | `9.4871e+05` (`b_tilde = 504`) | `7.7957e+06` (`8.22x`) | `6444/504 = 12.786x` | `16811/504 = 33.355x` | `A5 < A1c < A2d < A3g` |
| `1e-10` | `4.4201e+08` (`b_tilde = 234817`) | `3.6184e+09` (`8.19x`) | `2991706/234817 = 12.741x` | `7803746/234817 = 33.233x` | `A5 < A1c < A2d < A3g` |
| `H0 / me` | `4.7800e+27` (`b_tilde = 2.539e24`) | `3.9130e+28` (`8.19x`) | `12.741x` | `33.233x` | `A5 < A1c < A2d < A3g` |

### 4.2 Verification, Cross-Check & Formal Certificate Ledger

| Verification Gate | Implementation | Result |
| :--- | :--- | :--- |
| **Task-0 Immutability** | `design_gate.json`, `verdict.py`, `test_gate.py`, `conftest.py` vs `4a683371` | **`0`-byte diff**, exact `4/4` SHA-256 parity |
| **Quarantine Isolation** | `git merge-base --is-ancestor <sha> HEAD` for all 3 quarantined SHAs | **Exit code `1`** on all `3/3` at Task-0 and final `HEAD` |
| **Independent Cross-Checker** | `crosscheck_independent.py` (AST-verified `0` local imports; 4th-order Numerov BVP + Gauss-Kronrod + exact `Fraction`) | **`22/22` passed**, `max_rel_err = 2.071e-12` |
| **Pure-`Init` Lean 4.36.0** | `lean/Wave36CAudit.lean` + `lean_verify.py` (incl. universal constructive algebraic proof of Dong Appendix D Bernstein positivity on $[0, 3/4]$) | **`16` public theorems**, `0` warnings, `0` external imports, `0` `sorry`/`admit`/`axiom`/`Classical.choice`/`native_decide`, **`10/10` live mutations rejected** |
| **Deterministic Reproduction** | `reproduce.py --check` (`-W error`, single-threaded local CPU) | **`8/8` JSONs 100% byte-identical**, strict RFC-8259 JSON, `0` home-path leaks, `0` banned tokens |
| **Pytest Suite** | `pytest -W error` (`test_gate.py` + `test_w36c_full.py`) | **`27 passed`**, `0` warnings, `0` skips |
| **Publication Figures** | `figures.py` (`300` dpi PNG+PDF, Okabe–Ito palette, `pdffonts` audited, visually inspected) | **`2` multi-panel figures**, **100% Arial-only embedded TrueType fonts** |

---

## Primary Grounded Literature

- `arXiv:2610.19149v2` — Z. Dong (Nov 30, 2026), *Infrared-Finite Positivity Bounds in 4D Gravity* (§§1–7, Appendices A–D).
- `arXiv:2106.10274v1` — S. Caron-Huot, D. Mazáč, L. Rastelli, D. Simmons-Duffin, *AdS Bulk Locality from Sharp CFT Bounds* (§5.5).
- `arXiv:2201.06602v1` — S. Caron-Huot, Y.-Z. Li, J. Parra-Martinez, D. Simmons-Duffin, *Causality Constraints on Corrections to Einstein Gravity*.
- `arXiv:2609.13370v1` — V. Dommes et al. (Sep 2026), *Bootstrapping currents and stress tensors in 3d CFTs*.
- `arXiv:2602.13383v1` — R. S. Erramilli, B. Mitchell (Feb 2026), *Towards 3D CFT Cartography with the Stress Tensor Bootstrap*.
- `arXiv:2412.14094v1` — S. M. Chester, R. Dempsey, S. S. Pufu, *Bootstrapping M-theory on AdS4 x S^7 / Z_k* (ABJM).
- `arXiv:1708.05718v1` — A. Dymarsky, F. Kos, P. Kravchuk, D. Poland, D. Simmons-Duffin, *The 3d Stress-Tensor Bootstrap*.
- `arXiv:2410.21499v1` — K. Häring, A. Zhiboedov, *The Stringy S-Matrix Bootstrap: Maximal Spin and Mass Gaps*.
- `arXiv:2512.17828v1` — C. Eckner, F. Figueroa, M. Metayer, P. Tourkine, *Graviton Positivity and Causality Bounds*.
- `arXiv:2610.24496v1` — E. Perlmutter (Oct 2026), *Gap Conjectures and CFT Families*.
- `arXiv:2611.11028v1` — S. Narra (Nov 2026), *Flat-Space Limits and Scale Separation in AdS4*.
- `arXiv:2609.31055v2` — K. Nguyen (Sep 2026), *Unitary Inönü–Wigner Contraction for Massive Spins in AdS4*.
- `arXiv:2106.04606v2` — Y.-Z. Li, *Notes on Flat-Space Limit of AdS/CFT*.
- `arXiv:1906.07734v1` — A. M. Charles, *The Weak Gravity Conjecture, RG Flows, and Supersymmetry* ($c_{\rm EM} = 137/60$).
- `arXiv:2109.13937v2` — N. Arkani-Hamed, Y.-t. Huang, J.-Y. Liu, G. N. Remmen, *Causality, Unitarity, and the Weak Gravity Conjecture*.
- `arXiv:2203.08164v2` — J. Henriksson, B. McPeak, F. Russo, A. Vichi, *Bounding Violations of the Weak Gravity Conjecture*.
- Audited Wave 25 (`1dcaa9a6`) `A5`, `A1c`, `A2d`, `A3g`, plus campaign tracks `W32-N6` and `W35-C2`.
