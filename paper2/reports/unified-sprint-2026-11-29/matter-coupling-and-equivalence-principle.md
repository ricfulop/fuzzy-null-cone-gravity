# Matter Coupling, Dual Ward Identities, and Universal Equivalence Principle

**Verification script:** `paper2/verification/unified_20261129/matter_ep_lab.py`  
**Unit tests:** `paper2/verification/unified_20261129/test_matter_ep.py` (`17/17` passed locally on CPU)  
**Saved dataset:** `paper2/verification/unified_20261129/results_matter_ep.json`

## Epistemic Boundary: Derived EFT Theorems vs. Declared Regulator Assumptions

1. **Derived continuum Einstein--Maxwell--Scalar EFT results (zero regulator assumptions):** Proposition 1 Schur-complement elimination of both the Bondi--Sachs gravitational constraints and the Maxwell Gauss constraint, exact matching of all 25 tree-level 4-point channels across $F_0 \in \{0, 1\}$, exact matching of the 5-graviton MHV amplitude, both linearized diffeomorphism and $U(1)$ electromagnetic Ward identities, the universal Weinberg soft-graviton equivalence principle ($\kappa_{\mathrm{eff}}(\phi, m=0) = \kappa_{\mathrm{eff}}(\phi, m>0) = \kappa_{\mathrm{eff}}(\gamma) = \kappa_{\mathrm{eff}}(h)$), and the Cachazo--Strominger subleading soft factor $S^{(1)}$ follow directly from minimally coupling $\phi$ and $A_\mu$ with universal $\kappa$ to Chandrasekaran's affine Bondi--Sachs action on the flat scattering patch.
2. **Declared finite-$N$ regulator results (conditional on Route C):** Exact preservation of the equivalence principle and both Ward identities for all external modes $j < N/2$ relies on declaring Route C's $SU(2)$-equivariant band-limited commutative Gaunt product $P_N(f \cdot g)$ in place of Paper I's noncommutative fuzzy-sphere matrix product, shifting associativity and Ward breaking from the flat-patch Moyal scale to the Planck shell $j \ge N/2$. Loop-level amplitudes under $P_N$ and UV completion across $j \ge N/2$ remain open.

## Part 1: Coupled Affine Bondi--Sachs Action & Schur Reduction

In affine Bondi--Sachs coordinates $x^\mu = (u, v, x, y)$ with lapse fixed to $N = e^{2\beta} = 1$ on the flat patch, minimally coupling a real scalar $\phi$ ($m \in \{0, 0.65\}$) and a $U(1)$ Maxwell field $A_\mu$ in axial null gauge $A_v = 0$ partitions the 10 remaining fields into 5 physical fields $q = (\hat h_+, \hat h_\times, \phi, A_x, A_y)$ and 5 nondynamical constraints $c = (v_x, v_y, \delta\varrho^2, f, A_u)$:

| Verification check | Result | Tolerance |
|---|---|---|
| Nonlinear 2-jet identity $\|\sqrt{-g} - \varrho^2\|$ ($g^{\mu\nu}$ residual `2.22e-16`) | `0.00e+00` | `< 1e-14` |
| Nonlinear 2-jet identity $\|\sqrt{-g}R - (L_0 + \Delta L_0 + \partial_a L^a)\|$ | `1.11e-16` | `< 1e-13` |
| Nonlinear 2-jet scalar $\mathcal{L}_\phi$ / Maxwell $\mathcal{L}_{\mathrm{Max}}$ identities | `2.22e-16` / `0.00e+00` | `< 1e-14` |
| Exact monomial counts ($F_0=0$, orders 2/3/4/5) | grav `12/25/35/48`, $\phi_{\mathrm{kin}}$ `3/7/7/6`, $\phi_m$ `1/1/0/0`, Max `8/20/27/34` | exact |
| SymPy exact $\det K_c(k)$ & $M_{\mathrm{red}}(k)$ ($F_0 = 0, 1$) | `-16*kv**10`, `0` residual (`4.52e-15` numeric) | exact |
| Numeric Schur propagator identity $\|M^{-1} - (E_R M_{\mathrm{red}}^{-1} E_L + K_c^{-1})\|/\|M^{-1}\|$ | `5.56e-16` | `< 1e-11` |
| 4x4 Maxwell $(A_x, A_y, A_u, A_v)$ rank and $U(1)$ null vector / $\xi\to 0$ limit | rank `3`, null `4.75e-17`, exact `-k^2 I_2` | exact |

## Part 2: 25 Tree-Level 4-Point Channels, Factorization, Eikonal & Dual Wards

Across the 12-point nonexceptional kinematic grid $\mathcal K$ at both $F_0 = 0$ and $F_0 = 1$, all 25 tree-level 4-point channels ($\phi^4$, $\phi h^\pm$, $\phi\phi\to h^\pm h^\pm$, five $\gamma\gamma\to\gamma\gamma$, five $\gamma h\to\gamma h$, four $\gamma\gamma\to hh$, and $h^-h^-\to h^+h^+$) match both independent 4D covariant de Donder / Feynman--Lorenz evaluation and exact closed-form Holstein and KLT benchmarks to between `1.49e-30` and `6.52e-12`:

- **Compton factorization:** $|\mathcal M(\gamma^+ h^+)|/|\mathcal M(\phi h^+)| = |s/u|$ and $|\mathcal M(\gamma^+ h^-)|/|\mathcal M(\phi h^+)| = |u/s|$ to `1.35e-13`.
- **Forward eikonal deflection ($\theta = 10^{-3}$, $q_\perp = 1.600\times 10^{-3}$):** Ratios to $\frac{\kappa^2 s^2}{4 q_\perp^2}$ are `1.000000000000` ($\gamma^+ h^+$), `0.99999950` ($\gamma^+ h^-$), `0.99999975` ($\phi h^+$), and `1.00000025` ($h^+ h^+$).
- **Dual Ward identities & $SO(3)$ invariance:** Covariant graviton diffeo residuals are `1.48e-15` ($\phi h, m=0$), `1.15e-15` ($\phi h, m=0.65$), and `2.45e-15` ($\gamma h$); covariant Feynman--Lorenz $U(1)$ cancellation is `2.82e-16`; direct Bondi--Sachs longitudinal $A_\mu = k_\mu$ residuals are `7.93e-18` ($\gamma^4$) and `2.76e-15` ($\gamma\gamma hh$); $q_{\mathrm{ref}}$ shifts preserve amplitudes to `1.62e-14`; 8-frame $SO(3)$ foliation spreads stay within `2.94e-14..3.70e-13`.

## Part 3: Weinberg Soft EP & Cachazo--Strominger Subleading Factor

Using fifth-order compiled vertices (`V2..V5`) inside Berends--Giele recursion:
- **5-graviton MHV cross-check:** Matches 5-point KLT to `2.60e-12` (root-leg invariance spread `3.52e-12`).
- **Universal Weinberg soft limit across all 9 processes (4-point Richardson extrapolation):** Residuals `1.05e-12..2.63e-12`.
- **Species-independent effective couplings:** $\kappa_{\mathrm{eff}}(\phi,m=0) = 1.000000$ (`1.74e-12`), $\kappa_{\mathrm{eff}}(\phi,m=0.65) = 1.000000$ (`4.96e-13`), $\kappa_{\mathrm{eff}}(\gamma) = 1.000000$ (`8.74e-13`), $\kappa_{\mathrm{eff}}(h) = 1.000000$ (`8.52e-13`), with max inter-species EP mismatch **`1.60e-12`**.
- **Cachazo--Strominger $S^{(1)}$:** Richardson extraction matches exact analytical orbital angular momentum operator to `2.30e-09` ($m=0$) and `4.58e-09` ($m=0.65$), independent of off-shell extension (`3.11e-13`, `2.13e-12`).

## Part 4: Finite-$N$ Fuzzy Moyal Obstruction vs. Route C $P_N(f \cdot g)$

| Regulator regime | Key observable | Measured behavior | Verdict |
|---|---|---|---|
| Fuzzy $S^2_N$ saturated cap ($N=200, j=20$) | $R_{\mathrm{1s}}(w)$ ($w=0,1,2$) | `-0.253`, `+1.428`, `-1.912` (EP split `1.658`); parity-sym split `1.93e-2` | EP & sign spoiled in 1-sided; $O(2\%)$ split in sym |
| Flat tangent Moyal ($\theta=0.05$, 1-sided / sym) | $\gamma h$ err, EP shift, Wards | 1-sided: `59.7%` amp, `4.30%` EP, `1.24e-2` $\phi\phi\to h^+h^+$, `1.47e-2` $U(1)$; sym: $O(\theta^2)$ | Violates Ward & EP at finite $\theta$ |
| Route C $P_N(f\cdot g)$ ($N=24$, $j \le 11$) | Associativity & Ward/EP | Associativity $\le 3.55\times 10^{-13}$; 4pt/Ward $\le 5.09\times 10^{-15}$; 5pt mixed EP `2.63e-12` | Exact for all $j < N/2$ (tree level) |
| Route C $P_N(f\cdot g)$ ($j \ge N/2$: $j=12$ / $j_{\mathrm{ext}}/N=0.52$) | Threshold breakdown | Associativity jumps to `0.248..0.354`; 4pt err `1.13e+02`, Wards `1.00..1.02` | Sharp Planck breakdown at $j = N/2$ |

## Part 5: Five Adversarial Tampers Caught (`5 / 5`)

- `(a)` $\kappa_{\mathrm{scalar}} = 1.05\,\kappa_{\mathrm{grav}}$: `118.9%` $\phi h$ error, `1.13e-2` diffeo Ward residual, `76.7%` $SO(3)$ spread, `3.89%` 5pt EP failure.
- `(b)` $\kappa_{\mathrm{Maxwell}} = 0.95\,\kappa_{\mathrm{grav}}$: `85.8%` $\gamma h$ error, `6.77e-3` diffeo Ward residual, `182.6%` $SO(3)$ spread, `5.61%` 5pt EP failure.
- `(c)` Drop $V^A$ constraint exchange: $\phi^4$ `41.6%`, $\gamma^4$ `123.1%`, $\phi h$ `111.2%`, $\gamma h$ `91.6%`.
- `(d)` Drop Maxwell Gauss $A_u$: $\gamma^4$ `111.0%`, $\gamma h$ `2584%`, $q_{\mathrm{ref}}$ $U(1)$ shift `38.9%`.
- `(e)` Replace $P_N$ with one-sided Moyal ($\theta=0.05$, $S^2_{200}$): `30.0%` $\gamma h$ error, `3.32e-3` diffeo, `1.72e-2` $U(1)$ Ward break, `1.658` $S^2_{200}$ EP split.
