# Wave 5 Track 3 curated report: braid commutant, entangled corner dynamics, ADM-verified KLT decoupling, and 4D Cartan Palatini-Holst Chern-Simons analysis

Goal: resolve all findings from the independent adversarial Red-Team Audit (`0 CRITICAL`, `9 REAL_ISSUE`, `2 MINOR`, plus the `F2.2` full-superoperator $N_p = 10$ completion) on Wave 5 Track 3 with 100% local CPU execution, zero Modal launches, and zero edits to the git repository (`origin/main` pinned at `99f2ea6372c94074679ebbad6c190b5ede36b7d3`) or prior audit directories.

Deliverables in `track3-curated/`:
- [braid_corner_cs_curated_lab.py](../../verification/wave5_20261129/braid_corner_cs_curated_lab.py) (local CPU engine; optional $N_p = 12$ Modal sweep gated behind `--modal`)
- [test_braid_corner_cs_curated.py](../../verification/wave5_20261129/test_braid_corner_cs_curated.py) (`11/11` local CPU `pytest` suite with zero `modal` imports)
- [results_braid_corner_cs_curated.json](../../verification/wave5_20261129/results_braid_corner_cs_curated.json) (machine-readable ledger with top-level `"overall_pass": true`, `10/10` verdicts `True`, and `redteam_fixes` mapping all 12 IDs to `"FIXED"`)
- [report.md](track3-braid-corner-cs.md) (this document)

**Strict regulator non-equivalence guard.** The compact $SU(2)_k$ Chern-Simons and $U_q(\mathfrak{sl}_2)_k$ ($G_q > 0$) 2-sphere corner Hilbert space studied here is strictly distinct from Paper I's archived $S_{\mathrm{FSG}}$ fuzzy-sphere regulator, Paper I PR #22's $Q^7$-confined $S_{\mathrm{redTT}}$ reduced-TT lattice bridge, and Paper II's perturbative Pauli-Villars plus $P_R$ 4D bulk EFT regulator. This package never equates any pair of these regulators.

---

## Red-team remediation ledger

Every finding from `redteam-track3/report.md` (archived Wave 5 red-team audit) is fixed in code, recorded under `redteam_fixes` in [results_braid_corner_cs_curated.json](../../verification/wave5_20261129/results_braid_corner_cs_curated.json), and verified by [test_braid_corner_cs_curated.py](../../verification/wave5_20261129/test_braid_corner_cs_curated.py).

| Finding | Status | Surgical fix and measured proof |
| :--- | :--- | :--- |
| `F1.2` | `FIXED` | Moved `_verify_n12_spin_half_worker` to module scope, configured `serialized=True` in `build_modal_n12_app()`, and added an exact $N_p = 12$ joint-eigenspace plus incremental SVD commutant solver (`k=3, d=89 -> dim End = 1`, verified locally on CPU with zero `modal` import). Dry app registration under `modal 1.6.1` succeeds with zero `InvalidError` and zero network calls. |
| `F2.2` | `FIXED` | Replaced `stacked_svd_crosscheck_dim: null` at $N_p = 10$ with exact full $d^2 \times d^2$ commutator Gram `eigh` across all 16 $(k, N_p)$ pairs. True full-superoperator $\sigma_{\min > 0}$ at $N_p = 10$ is `0.8805`, `0.6818`, `0.6279`, `0.6533` for $k = 3, 4, 5, 6$, all with `dim End = 1`. |
| `F3.1` | `FIXED` | Separated fusion-sector gaps (`22.8147` for `Np4`; `0.7500` intra-sector and `110.3575` inter-sector for `Np6`) from auxiliary edge-cell gaps (`7.8532` and `14.6118`), documented abelian multiplicity-free fusion-only spectra, and added entangled non-commuting $B_6(S^2)$-invariant model `Np6_entangled_noncommuting_k4` (`max ||[T_a, T_b]|| = 3.6950`, `max ||[H, R_i x I_q]|| = 1.39e-15`, `max S_vN = 0.3512`, raw OS min eig `-2.08e-15`, raw unitarity err `2.19e-13`). |
| `F3.2` | `FIXED` | Coupled the 3-level toy harmonic oscillator cavity surrogate to nonzero $B_4(S^2)$-invariant fusion observables (mean puncture Casimir $\hat{\mathcal{F}}_{\mathrm{fus}}$ and nonzero area quantization mismatch $\Delta \hat A_{\mathrm{mis}}$), eliminating fusion dropout (`23.07%` shift change in pure `X_q` and `73.90%` in full `J_0^2 + X_q` upon removing the 17D fusion space). Separated pure dynamical `X_q` (`slope = -2.0000` extensive vs `-1.0002` fixed $\gamma_\eta = 4.0$, `778.9x` larger at $A_* = 6400$) from static bare-bulk $W_{\mathrm{bulk}}^2/R_*^2$ (`slope = -0.9954`), and verified raw $G_{\mathrm{bc}}$ OS positivity (`-1.06e-17`) and unitarity (`1.23e-13`). |
| `F3.3` | `FIXED` | Restored `_adm_tree_4pt_m4` from `origin/main:paper2/verification/wave4_20261129/bulk_corner_curated_lab.py` and verified exact 5-helicity tree-level Einstein ADM == KLT equivalence (`max abs err = 1.97e-14`, `max rel err = 2.57e-14`) before evaluating Wave 4's phenomenological KLT dispersion ansatz. Restored the `0.25` KLT factor (`|M_4(--++)| = 8.78514534`), aligned docstring and code to $\gamma_\eta = 8 A_*$, set $k_{\mathrm{lvl}}$ from Part 3B ($k_{\mathrm{ENP}} = 3{,}139{,}386$ at $A_* = 10^7$), and recorded both the ADM spinor-polarization sweep (`4.549e-10`) and Track 3 real-polarization cross-check (`1.3907e-8`, exact `4.0x` restoration). |
| `F4.2` | `FIXED` | Retracted the invalid real-$\gamma$ 4D Lorentzian bulk Kodama claim. Proved via full 4D torsion-free Cartan equations in SymPy that closed $S^3$ de Sitter gives $F^i / \Sigma^i_{\mathrm{area}} = -\frac{\Lambda}{3}[1 - (1+\gamma^2)\tanh^2(Ht)]$ (`62.36%` error at $Ht = 1, \gamma = \gamma_0$) and flat FLRW de Sitter gives $+\gamma^2\frac{\Lambda}{3}$ (`107.51%` sign-flip error). Global 4D bulk Kodama holds only at complex self-dual $\gamma = \pm i$, while real $\gamma > 0$ holds strictly on the static $c = 0$ cosmological bifurcation sphere or $t = 0$ throat. |
| `F4.3` | `FIXED` | Removed unconditional `positive=True` on `alpha_H_sym`, enforced $c^2(1+\gamma^2) < 1$ symbolically and numerically, and verified the Kerr-Schild ($c = 1/\sqrt{2}$) pole $\alpha_H(\gamma = 1) = 0$, negative $k_{\mathrm{ENP}}(\gamma = 1.5, A = 1000) = -42.4413$, and Painleve-Gullstrand ($c = 1$) negative $k_{\mathrm{PG}} = -A_S / (8\pi\gamma^3\ell_P^2)$ for all real $\gamma > 0$ (`-1932.82` at $\gamma_0, A = 1000$). |
| `F4.4` | `FIXED` | Proved boundary orientation $\partial M = -S$ from Gauss-constraint cancellation in $\Omega_S = -\frac{1}{8\pi G\gamma\alpha_H}\int_{+S}\delta_1 A \wedge \delta_2 A = +\frac{1}{8\pi G\gamma\alpha_H}\int_{\partial M}\delta_1 A \wedge \delta_2 A$, and aligned `G1_s2, G2_s2` with the exact 4D outward normal $e^3 = +\sqrt{h}\,dr$. |
| `F4.5` | `FIXED` | Replaced the tautological `(max-min)/2 + 1` check with the non-circular continuous Goldman conjugacy-class polytope $[\theta_{\min}, \theta_{\max}]$ across all 16 $\mathcal{M}_{0,4}$ cases (`16/16` Jeffrey-Weitsman match to Verlinde and fusion trees), and added an explicit ledger separating classical Palatini-Holst derivations from imported $SU(2)_k$ CS/WZW quantization theorems. |
| `F4.7` | `FIXED` | Disclosed both unconstrained 3-parameter free-fit and fixed-slope $\ln x$ exponents, continuum $\gamma_0$, and finite-resolution discretization binning shifts (`0.790%` at $k = 3, \mathrm{res} = 35$) across all DP models. |
| `F5.1` | `FIXED` | Tightened the Minimal Irreducible Postulates Theorem to add $c^2(1+\gamma^2) < 1$ to `P3`, scope real-$\gamma$ de Sitter strictly to static $c = 0$ horizons and the $t = 0$ throat, separate imported CS/WZW quantization theorems from classical Palatini-Holst, and state exact abelian vs entangled corner dynamics scope. |
| `F5.2` | `FIXED` | Fixed `T8` to isolate the pure dynamical `X_q` corner-exchange channel (`slope -2.0000 -> -1.0002`, `778.9x` larger shift at $A_* = 6400$, zero $W_{\mathrm{bulk}}^2$ masking) plus KLT $\Omega_c$ collapse, and integrated red-team tampers `RT1` through `RT4` so all 12 honest tampers fail loudly under local CPU `pytest`. |

---

## 1. Part 3A: spherical braid commutant, entangled corner dynamics, and bulk decoupling

### 1.1 MTC axioms, Wenzl-Kirillov $G_q > 0$, and full $d^2$ superoperator Schur-Braid No-Go (`F2.2`)

Across levels $k \in \{3, 4, 5, 6\}$, F-symbol orthogonality ($\le 2.35 \times 10^{-15}$), Pentagon ($\le 8.88 \times 10^{-16}$), both $+R$ and $R^{-1}$ Hexagon identities ($\le 2.41 \times 10^{-15}$), modular $S^2 = I$ and $(ST)^3 = S^2$, Verlinde fusion ($\le 2.33 \times 10^{-15}$), Wenzl-Kirillov positivity ($\lambda_{\min}(G_q^{(2)}) \in [0.5611, 0.6937]$), and the microscopic $16 \times 16$ $\check{\mathcal{R}}$ match to $6j$ braid generators ($\le 8.21 \times 10^{-16}$) hold to machine precision. Naive Euclidean inner products break $\check{\mathcal{R}}$ unitarity on $\operatorname{Inv}_4$ by `0.1742` to `0.4395`.

In `compute_commutant_exact`, every $(k, N_p)$ pair with $d \le 18$ runs direct stacked superoperator SVD on $\operatorname{vstack}_i(I \otimes R_i - R_i^T \otimes I)$, while $18 < d \le 45$ runs exact full $d^2 \times d^2$ commutator Gram eigensolving on
$$M = \sum_i L_i^\dagger L_i = \sum_i \left(I \otimes R_i^\dagger R_i + \bar R_i R_i^T \otimes I - R_i^T \otimes R_i^\dagger - \bar R_i \otimes R_i\right).$$
All 16 homogeneous spin-$1/2$ pairs $(k, N_p) \in \{3, 4, 5, 6\} \times \{4, 6, 8, 10\}$ return `commutant_dim = 1` and `full_superop_crosscheck_dim = 1` with zero null entries, confirming both framed ($\theta_{1/2}^{-2} I$) and unframed ($\hat R_i = \theta_{1/2}^{1/(N_p-1)} R_i \implies +I$) Dirac-belt relations to $\le 9.29 \times 10^{-15}$:

| $(k, N_p)$ | $\dim \mathcal{H}$ | Full superoperator method | $\dim \operatorname{End}$ | True $\sigma_{\min > 0}$ | Yang-Baxter err | Framed Dirac-belt err | Unframed Dirac-belt err |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| $(3, 4)$ | 2 | `full_stacked_svd` | 1 | `1.5340` | `7.09e-16` | `1.36e-15` | `1.61e-15` |
| $(3, 6)$ | 5 | `full_stacked_svd` | 1 | `0.9836` | `9.10e-16` | `2.09e-15` | `2.43e-15` |
| $(3, 8)$ | 13 | `full_stacked_svd` | 1 | `0.9116` | `9.10e-16` | `2.86e-15` | `3.98e-15` |
| $(3, 10)$ | 34 | `full_d2_superop_gram_eigh` | 1 | `0.8805` | `9.10e-16` | `3.77e-15` | `4.28e-15` |
| $(4, 4)$ | 2 | `full_stacked_svd` | 1 | `1.5616` | `7.12e-16` | `1.13e-15` | `1.17e-15` |
| $(4, 6)$ | 5 | `full_stacked_svd` | 1 | `1.0592` | `1.06e-15` | `3.78e-15` | `4.12e-15` |
| $(4, 8)$ | 14 | `full_stacked_svd` | 1 | `0.7629` | `1.27e-15` | `5.89e-15` | `5.83e-15` |
| $(4, 10)$ | 41 | `full_d2_superop_gram_eigh` | 1 | `0.6818` | `1.27e-15` | `8.02e-15` | `8.33e-15` |
| $(5, 4)$ | 2 | `full_stacked_svd` | 1 | `1.5727` | `4.27e-16` | `1.27e-15` | `1.24e-15` |
| $(5, 6)$ | 5 | `full_stacked_svd` | 1 | `1.0706` | `6.24e-16` | `2.31e-15` | `1.73e-15` |
| $(5, 8)$ | 14 | `full_stacked_svd` | 1 | `0.8083` | `7.83e-16` | `3.27e-15` | `2.85e-15` |
| $(5, 10)$ | 42 | `full_d2_superop_gram_eigh` | 1 | `0.6279` | `7.83e-16` | `4.21e-15` | `4.64e-15` |
| $(6, 4)$ | 2 | `full_stacked_svd` | 1 | `1.5786` | `1.10e-15` | `1.64e-15` | `1.39e-15` |
| $(6, 6)$ | 5 | `full_stacked_svd` | 1 | `1.0729` | `1.25e-15` | `4.17e-15` | `4.02e-15` |
| $(6, 8)$ | 14 | `full_stacked_svd` | 1 | `0.8128` | `1.25e-15` | `6.70e-15` | `7.54e-15` |
| $(6, 10)$ | 42 | `full_d2_superop_gram_eigh` | 1 | `0.6533` | `1.25e-15` | `9.29e-15` | `8.59e-15` |

Simple-current fixed-point reducibility escapes also verify under full $d^2$ superoperator spectra: $(k=4, j=1, N_p=6)$ splits `11 = 10 + 1` (`offdiag norm = 0.5000`), $(k=4, j=1, N_p=8)$ splits `43 = 35 + 8` via full $1849 \times 1849$ Gram `eigh`, and $(k=6, j=3/2, N_p=6)$ splits `24 = 20 + 4` via full $576 \times 576$ Gram `eigh`. Colored braid completeness (`same_swaps + PB`) matches the two-species subset across all tested heterogeneous sectors, and permutation-closed $(k=6, (1, 1, 3/2, 3/2))$ splits `18 = 12 + 6` with 2 distinct framed spherical eigenvalues (no global scalar unframing exists on heterogeneous $\mathcal{H}_{\mathrm{perm}}$).

### 1.2 Honest gap attribution and entangled non-commuting $B_6(S^2)$-invariant corner model (`F3.1`)

Multiplicity-free irreps inside $\operatorname{End}_{B_{N_p}(S^2)}(\mathcal{H}_{\mathrm{fus}})$ form a strictly abelian algebra (`max ||[A, B]|| < 1e-15`). Inside the fusion factor alone, any $B_{N_p}(S^2)$-invariant Hamiltonian produces stationary sector or irrep splittings with zero internal transitions. In `Np4_multisector_k3` through `Np4_multisector_k6`, the lowest total-spectrum gap `7.8532` equals `0.25 * A_0` from the unbraided edge-cell factor $I_{\mathrm{fus}} \otimes Q_q$, whereas the inter-sector fusion area gap sits at `22.8147`. In `Np6_inter_and_intra_sector_k4`, the lowest gap `0.7500` genuinely arises from the non-diagonal rank-1 $B_6(S^2)$-invariant projector $P_1$ inside the fixed $(0, 6)$ sector, below the edge-cell gap `14.6118` and inter-sector gap `110.3575`.

To obtain genuine non-commuting, fusion-cell entangled $B_6(S^2)$-invariant dynamics, `Np6_entangled_noncommuting_k4` couples $P_1^{(16)}$ and $\hat C_{\mathrm{fus}} = \hat A_6 / A_{0,6}$ to the non-commuting $G_q$-self-adjoint edge-cell operators $X_q$ and $Q_q$ (`[Q_q, X_q] != 0`):
$$H_{\mathrm{ent}} = \frac{1}{R_*^2}(\Delta \hat A_6^2 \otimes I_4) + 0.75\,(P_1^{(16)} \otimes I_4) + 2.0\,(I_{16} \otimes Q_q) + \big(1.25\,P_1^{(16)} + 0.35\,\hat C_{\mathrm{fus}}\big) \otimes X_q.$$
Starting from the factorized superposition $\frac{1}{\sqrt{2}}(|v_{10}\rangle + |v_1\rangle) \otimes |v_{\mathrm{sing}}\rangle$, unitary evolution generates von Neumann entanglement entropy `0.3512` between fusion and edge-cell spaces, and the expectation value $\langle (I_{16} \otimes P_0^{(q)})(t)\rangle$ oscillates with irrep-dependent span (`0.0996` on the 10D irrep vs `0.5893` on the 1D irrep, maximum difference `0.5509`).

| Corner model | Total dim | Fusion intra gap | Fusion inter gap | Edge-cell gap | $\max \|[T_a, T_b]\|_2$ | $\max \|[H, R_i \otimes I_q]\|_2$ | Raw $\|H - H^{\dagger_G}\|_2$ | Raw `expm` OS $\lambda_{\min}$ | Raw `expm` unitarity err |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Np4_multisector_k3` | 64 | `0.0000` | `22.8147` | `7.8532` | `0.0` | `0.0` | `1.58e-14` | `-3.65e-16` | `7.13e-14` |
| `Np4_multisector_k4` | 68 | `0.0000` | `22.8147` | `7.8532` | `0.0` | `0.0` | `8.34e-15` | `-6.09e-16` | `8.98e-14` |
| `Np4_multisector_k5` | 68 | `0.0000` | `22.8147` | `7.8532` | `0.0` | `0.0` | `1.35e-14` | `-1.68e-16` | `3.71e-14` |
| `Np4_multisector_k6` | 68 | `0.0000` | `22.8147` | `7.8532` | `0.0` | `0.0` | `1.16e-14` | `-1.40e-15` | `4.34e-14` |
| `Np6_inter_and_intra_sector_k4` | 64 | `0.7500` | `110.3575` | `14.6118` | `1.14e-16` | `1.13e-15` | `4.99e-14` | `-4.60e-16` | `2.14e-13` |
| `Np6_entangled_noncommuting_k4` | 64 | coupled (`gap1 = 0.0773`) | coupled | coupled | `3.6950` | `1.39e-15` | `4.40e-14` | `-2.08e-15` | `2.19e-13` |

### 1.3 Honest coupled 3-level toy oscillator cavity `H_bc` without fusion dropout (`F3.2`)

The coupled cavity model explicitly uses a 3-level toy harmonic oscillator cavity surrogate (`n_bulk = 3`, $\omega_b = \sqrt{11/2}$, not pure-GR $H_{\mathrm{BY}}$) coupled to the 17D $U_q(\mathfrak{sl}_2)_4$ fusion space via nonzero strictly $B_4(S^2)$-invariant operators: the mean puncture Casimir $\hat{\mathcal{F}}_{\mathrm{fus}} = \frac{1}{4}\sum_p \sqrt{j_p(j_p+1)}$ (`1.140120` on the `(2, 2)` ground sector) in the dynamical corner-exchange coupling $\frac{0.35}{R_*}(q_b \otimes \hat{\mathcal{F}}_{\mathrm{fus}} \otimes X_q)$, and a nonzero discrete area quantization mismatch $\Delta \hat A_{\mathrm{mis}} = \hat A_{\mathrm{fus}} - (A_{(2,2)} - 0.25(a_1 - a_{1/2})) I_{17}$ in $J_0^2$.

Six-way live ablation over $A_* / \ell_P^2 \in \{100, 400, 1600, 6400\}$ proves that the fusion space enters directly and isolates the dynamical corner-exchange channel from the static bare-bulk $W_{\mathrm{bulk}}^2 / R_*^2$ counterterm:

| Coupled toy cavity ablation variant | Shift at $A = 100$ | Shift at $A = 400$ | Shift at $A = 1600$ | Shift at $A = 6400$ | Log-log slope vs $A_*$ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Pure `X_q` (17D fusion $\hat{\mathcal{F}}_{\mathrm{fus}}$, extensive $\gamma_\eta = 0.5 A_*$) | `2.3084e-4` | `1.4428e-5` | `9.0176e-7` | `5.6360e-8` | `-1.99999` |
| Pure `X_q` (17D fusion $\hat{\mathcal{F}}_{\mathrm{fus}}$, fixed $\gamma_\eta = 4.0$) | `2.8113e-3` | `7.0247e-4` | `1.7559e-4` | `4.3897e-5` | `-1.00015` |
| Pure `X_q` ablation (1D scalar $\mathcal{F} = 1$, extensive $\gamma_\eta = 0.5 A_*$) | `1.7758e-4` | `1.1100e-5` | `6.9373e-7` | `4.3358e-8` | `-1.99998` |
| Full `J_0^2 + X_q` (17D fusion $\Delta \hat A_{\mathrm{mis}}$ + $\hat{\mathcal{F}}_{\mathrm{fus}}$, ext $\gamma_\eta$) | `9.1741e-2` | `2.1882e-2` | `5.4091e-3` | `1.3485e-3` | `-1.01403` |
| Full `J_0^2 + X_q` ablation (1D scalar `dA = 0, F = 1`, ext $\gamma_\eta$) | `2.3942e-2` | `6.1090e-3` | `1.5352e-3` | `3.8431e-4` | `-0.99379` |
| Static bare-bulk $W_{\mathrm{bulk}}^2 / R_*^2$ control (`X_q = 0`) | `2.4111e-2` | `6.1200e-3` | `1.5359e-3` | `3.8436e-4` | `-0.99539` |

Removing the 17D $U_q(\mathfrak{sl}_2)_4$ fusion space changes the correlator shift by `23.07%` in the pure `X_q` channel and `73.90%` in the full `J_0^2 + X_q` model at $A_* = 100$. In the isolated pure `X_q` channel, switching from extensive $\gamma_\eta = 0.5 A_*$ to fixed $O(1)$ $\gamma_\eta = 4.0$ flips the scaling slope from `-1.99999` ($O(1/A_*^2)$) to `-1.00015` ($O(1/A_*)$) and increases the shift at every $A_*$ (`778.87x` larger at $A_* = 6400$). Raw unsymmetrized audits at $A_* = 100$ confirm $G_{\mathrm{bc}}$-self-adjointness ($\le 2.52 \times 10^{-13}$), raw `expm` OS reflection positivity (`-1.06e-17` for pure `X_q`), thermal OS positivity, and Lorentzian $G_{\mathrm{bc}}$-unitarity (`1.23e-13` for full `J_0^2 + X_q`).

### 1.4 Exact 5-helicity Einstein ADM == KLT equivalence and phenomenological ansatz (`F3.3`)

Restoring `_adm_tree_4pt_m4` and `_klt_m4_mhv` (with the exact `0.25` factor in $\kappa = 1$ normalization) from `origin/main:paper2/verification/wave4_20261129/bulk_corner_curated_lab.py` verifies exact boosted tree-level 4-graviton Einstein ADM == KLT equivalence across all five helicity sectors before injecting any corner ansatz:

| Helicity channel | $|M_4^{\mathrm{ADM}}|$ | $|M_4^{\mathrm{KLT}}|$ ($\kappa = 1$, with `0.25`) | $|M_4^{\mathrm{ADM}} - M_4^{\mathrm{KLT}}|$ | Relative diff |
| :--- | ---: | ---: | ---: | ---: |
| `--++` | `8.78514534` | `8.78514534` | `1.97e-14` | `2.24e-15` |
| `-+-+` | `0.04010766` | `0.04010766` | `1.03e-15` | `2.57e-14` |
| `-++-` | `2.63524889` | `2.63524889` | `8.12e-15` | `3.08e-15` |
| `++++` | `1.86e-15` | `0.00000000` | `1.86e-15` | `2.12e-16` |
| `-+++` | `4.52e-16` | `0.00000000` | `4.52e-16` | `5.15e-17` |

We then evaluate Wave 4's phenomenological KLT dispersion ansatz (labeled transparently as a phenomenological ansatz, not a first-principles loop amplitude) with aligned docstring and code $\gamma_\eta = 8 A_* / \ell_P^2$ and Part 3B's macroscopic level $k_{\mathrm{lvl}} = \operatorname{round}(A_* / (4\pi\gamma_0(1-\gamma_0^2)))$ (`3,139,386` at $A_* = 10^7$).
- Using the ADM-consistent spinor-helicity polarization basis `_spatial_tt_pol_spinor`, the relative shift at $A_* = 10^7$ is `4.5489e-10` (`slope = -0.9978`), while fixed $\gamma_\eta = 4.0$ collapses $\Omega_c$ from `7.0898` to `0.001585` (`2.24e-4` collapse ratio) and degrades the prefactor by `770.7x`.
- Cross-checking on Track 3's real transverse TT basis with the restored `0.25` KLT factor returns `1.3907e-8` at $A_* = 10^7$ (exact `4.0x` times Track 3's deflated `3.4766e-9`, `1656.4x` prefactor degradation at fixed $\gamma_\eta = 4.0$). Track 3's real transverse basis omitted the incoming-leg chirality flip relative to Wave 4's spinor-helicity polarizations on outgoing legs 2 and 3, shifting the `-+-+` channel from `4.549e-10` to `1.391e-8`.
- As documented in `F3.3` and `F5.2`, the ansatz's $1/R_*^2$ form factor enforces an $O(1/A_*)$ envelope even at fixed $\gamma_\eta = 4.0$; genuine extensive-vs-fixed slope separation is therefore measured in the isolated dynamical `X_q` cavity channel (`T8`), while the KLT ansatz checks UV $\Omega_c$ stability and prefactor suppression.

---

## 2. Part 3B: exact 4D Cartan Palatini-Holst, slicing domain, de Sitter scope, Goldman polytope, and microcanonical DP

### 2.1 Exact 4D Cartan horizon geometry, slicing-boost positivity $c^2(1+\gamma^2) < 1$, and boundary orientation (`F4.3`, `F4.4`)

Solving the 4D torsion-free Cartan structure equations $de^I + \omega^I{}_J \wedge e^J = 0$ in SymPy on the general horizon-penetrating spherically symmetric metric
$$ds^2 = -\frac{1 - g(r)^2}{h(r)} dT^2 + 2 g(r)\, dT\, dr + h(r)\, dr^2 + r^2 (d\theta^2 + \sin^2\theta\, d\phi^2)$$
with outward radial coframe $e^3 = +\sqrt{h}\,dr + g h^{-1/2} dT$ yields exact outward-normal pullback $\Gamma^1 = (0, -c\sin\theta)$, $\Gamma^2 = (+c, 0)$, $\Gamma^3 = (0, \cos\theta)$ and $K^1 = (-c, 0)$, $K^2 = (0, -c\sin\theta)$, $K^3 = (0, 0)$ at $g(r_H) = +1$, $c = 1/\sqrt{h(r_H)}$. This fixes Track 3's inward-normal 2D sign (`F4.4`) and gives zero torsion, $F^1 = F^2 = 0$, and
$$\frac{F^3(A)}{\Sigma^3_{\mathrm{area}}}\Big|_S = \frac{4\pi\big(c^2(1 + \gamma^2) - 1\big)}{A_S} =: -\alpha_H(c, \gamma), \qquad k(c, \gamma) = \frac{A_S}{8\pi\gamma\big(1 - c^2(1 + \gamma^2)\big)\ell_P^2}.$$

Without declaring `alpha_H` unconditionally positive (`F4.3`), positivity of the compact $SU(2)_k$ level ($k > 0$ for $\gamma > 0$) holds if and only if $c^2(1 + \gamma^2) < 1$:

| Slice family | $c = 1/\sqrt{h_{rr}(r_H)}$ | $\gamma$ | $c^2(1+\gamma^2)$ | $k$ at $A_S = 1000\,\ell_P^2$ | Regime |
| :--- | ---: | ---: | ---: | ---: | :--- |
| Bifurcation sphere | `0.0000` | `0.2741` | `0.0000` | `+145.18` | `compact_positive_k` |
| Bifurcation sphere | `0.0000` | `1.5000` | `0.0000` | `+26.53` | `compact_positive_k` |
| Kerr-Schild / ENP | `0.7071` | `0.2741` | `0.5376` | `+313.94` | `compact_positive_k` |
| Kerr-Schild / ENP | `0.7071` | `0.9000` | `0.9050` | `+465.37` | `compact_positive_k` |
| Kerr-Schild pole | `0.7071` | `1.0000` | `1.0000` | pole ($\alpha_H = 0$) | `pole_alpha_H_zero` |
| Kerr-Schild ($\gamma > 1$) | `0.7071` | `1.5000` | `1.6250` | `-42.44` | `negative_k_violates_compact_CS` |
| Painleve-Gullstrand | `1.0000` | `0.2741` | `1.0751` | `-1932.82` | `negative_k_violates_compact_CS` |
| Painleve-Gullstrand | `1.0000` | `0.1000` | `1.0100` | `-39788.74` | `negative_k_violates_compact_CS` |

Exact 3D Stokes and Gauss-constraint cancellation on $\partial M = -S$ (with $+S$ oriented so $\int_{+S}\Sigma^3_{\mathrm{area}} = +A_S$) uniquely fixes the boundary symplectic orientation (`F4.4`):
$$\Omega_S(\delta_1, \delta_2) = -\frac{1}{8\pi G\gamma\alpha_H}\int_{+S} \delta_1 A_i \wedge \delta_2 A^i = +\frac{1}{8\pi G\gamma\alpha_H}\int_{\partial M} \delta_1 A_i \wedge \delta_2 A^i.$$
Holst bivector invertibility ($\star^2 = -I_6$, $\det P = (\gamma^2+1)^3/\gamma^6$), SdS Einstein-Hilbert and Bianchi vanishing, time-gauge $\Theta_{\mathrm{PH}}$ (both $-2/\gamma$ giving $\Gamma + \gamma K$ and $+2/\gamma$ giving $-\Gamma + \gamma K$), and all four standard $(\Sigma, a_0, F)$ convention matches (`ratio = 1`) verify to exact zero SymPy residual.

### 2.2 Retraction of the real-$\gamma$ 4D Lorentzian bulk Kodama claim (`F4.2`)

Full 4D torsion-free Cartan SymPy solutions on both global closed $S^3$ de Sitter ($a(t) = H^{-1}\cosh(Ht)$) and flat FLRW de Sitter ($a(t) = e^{Ht}$, $\Lambda = 3H^2$) prove across all three spatial components $i \in \{1, 2, 3\}$ (with zero off-diagonal $F^i_{ab}$):
- Closed $S^3$ de Sitter: $F^i(A) / \Sigma^i_{\mathrm{area}} = -\frac{\Lambda}{3}\big[1 - (1 + \gamma^2)\tanh^2(Ht)\big]$. At real $\gamma = \gamma_0^{\mathrm{ENP}}$ and $Ht = 1$, this deviates from $-\Lambda/3$ by `62.36%`.
- Flat FLRW de Sitter: $F^i(A) / \Sigma^i_{\mathrm{area}} = +\gamma^2\frac{\Lambda}{3}$. At real $\gamma = \gamma_0^{\mathrm{ENP}}$, this has the opposite sign with `107.51%` relative error against $-\Lambda/3$.
- Complex self-dual limit ($\gamma = \pm i$): $1 + \gamma^2 = 0$, so both closed and flat de Sitter yield $F^i / \Sigma^i_{\mathrm{area}} = -H^2 = -\Lambda/3$ identically for all $t$.

Track 3's earlier claim of an independent real-$\gamma$ 4D Lorentzian bulk Kodama wavefunction derivation is retracted. For real $\gamma > 0$, $F^i = -\frac{\Lambda}{3}\Sigma^i_{\mathrm{area}}$ holds strictly as a boundary condition on the static cosmological bifurcation 2-sphere ($c = 0$, giving $k_{\mathrm{static,dS}} = \frac{3}{2\gamma\ell_P^2\Lambda}$) or at the instantaneous time-symmetric $t = 0$ throat.

### 2.3 Non-circular continuous Goldman polytope and imported CS/WZW quantization (`F4.5`)

On $\mathcal{M}_{0,4}(\phi_1, \phi_2, \phi_3, \phi_4)$ with continuous conjugacy-class angles $\phi_a = 2\pi j_a / k \in [0, \pi]$, the continuous Goldman action interval
$$\theta_{\min} = \max\big(|\phi_1 - \phi_2|,\, |\phi_3 - \phi_4|\big), \qquad \theta_{\max} = \min\big(\phi_1 + \phi_2,\, 2\pi - \phi_1 - \phi_2,\, \phi_3 + \phi_4,\, 2\pi - \phi_3 - \phi_4\big)$$
yields the Jeffrey-Weitsman Bohr-Sommerfeld dimension $\frac{k}{2\pi}(\theta_{\max} - \theta_{\min}) + 1$ without referencing discrete admissible lists `j_mids`. Across all 16 tested configurations for $k \in \{3, 4, 5, 6\}$, the continuous Goldman count matches both the Verlinde formula and the $U_q(\mathfrak{sl}_2)_k$ fusion-tree count identically (`16/16`).

Classical 4D Palatini-Holst GR derives only the classical boundary symplectic 2-form $\Omega_S$, classical level $k(c, \gamma)$, and (given discrete flux P2) the non-wrapping angle bound $0 \le j_p \le k/2$. Four key quantum structures are explicitly recorded as imported external $SU(2)_k$ Chern-Simons and WZW quantization theorems: integer level quantization $k \in \mathbb{Z}_{>0}$, 1-loop Weyl shift $k \to k + 2$ ($q = e^{i\pi/(k+2)}$), truncated Verlinde fusion $j_1 + j_2 + j_3 \le k$, and positive-definite Wenzl-Kirillov metric $G_q > 0$.

### 2.4 Fifty-digit Immirzi roots and full free-fit plus fixed-slope microcanonical DP (`F4.7`)

Fifty-digit `mpmath` root finding (`two_j_max = 600`, zero truncation error vs `300`) confirms $\gamma_0^{\mathrm{ENP}} = 0.27406685823283$, $\gamma_0^{\mathrm{DLM}} = 0.23753295796592$, and $C_{\mathrm{Verlinde}} = 1.93495498561471$. Exact integer dynamic programming discloses continuum $\gamma_0$, discretized saddle $g_{\mathrm{disc}}$, finite-resolution binning shift, unconstrained 3-parameter free-fit $\ln x$ exponents, and fixed-slope $\ln x$ exponents side by side:

| Microcanonical DP model | $x_{\max}$ (res) | Continuum $\gamma_0$ | Discretized $g_{\mathrm{disc}}$ | Binning shift | Free-fit $\gamma_0$ | Free-fit $\ln x$ coeff | Fixed-slope $\ln x$ coeff (theory) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Verlinde $U_q(\mathfrak{sl}_2)_{k=3}$ | `32.0` (35) | `0.186277` | `0.187748` | `0.790%` | `0.187103` | `+0.1015` | `+0.0113` (`0.0`) |
| Verlinde $U_q(\mathfrak{sl}_2)_{k=4}$ | `32.0` (35) | `0.214585` | `0.215992` | `0.656%` | `0.215707` | `+0.0429` | `+0.0029` (`0.0`) |
| Verlinde $U_q(\mathfrak{sl}_2)_{k=5}$ | `32.0` (35) | `0.231191` | `0.232515` | `0.573%` | `0.232307` | `+0.0310` | `+0.0020` (`0.0`) |
| Verlinde $U_q(\mathfrak{sl}_2)_{k=6}$ | `32.0` (35) | `0.241733` | `0.243009` | `0.528%` | `0.242771` | `+0.0358` | `+0.0025` (`0.0`) |
| Classical $SU(2)$ ($J_{\mathrm{tot}} = 0$) | `28.0` (25) | `0.274067` | `0.274137` | `0.026%` | `0.274693` | `-1.5665` | `-1.4983` (`-1.5`) |
| $U(1)$ DLM ($M_{\mathrm{tot}} = 0$) | `32.0` (30) | `0.237533` | `0.238279` | `0.314%` | `0.237927` | `-0.4576` | `-0.5069` (`-0.5`) |

---

## 3. Tightened Minimal Irreducible Postulates Theorem (`F5.1`)

1. **Derived classically from 4D Palatini-Holst GR plus horizon boundary data:** time-gauge Ashtekar-Barbero variables and $\Theta_{\mathrm{PH}}$, exact 4D outward-normal curvature ratio $F^3/\Sigma^3_{\mathrm{area}}|_S = -\alpha_H(c,\gamma) = 4\pi(c^2(1+\gamma^2)-1)/A_S$, Gauss-constraint boundary orientation $\partial M = -S$ in $\Omega_S$, positive classical level $k(c,\gamma) > 0$ strictly under $c^2(1+\gamma^2) < 1$, and the 4D Cartan de Sitter scope theorem limiting real-$\gamma$ proportionality to static $c = 0$ horizons or the $t = 0$ throat.
2. **Imported $SU(2)_k$ CS/WZW quantization and verified dynamical scope:** integer $k \in \mathbb{Z}_{>0}$, 1-loop Weyl shift $k \to k + 2$, truncated Verlinde fusion, continuous Goldman Jeffrey-Weitsman volume match, Wenzl-Kirillov $G_q > 0$, abelian fusion-only splittings vs non-commuting entangled fusion-cell dynamics, toy oscillator cavity decoupling, and ADM-verified phenomenological KLT dispersion checks.
3. **Four strictly irreducible quantum-kinematic postulates remaining:**
   - **P1:** time-gauge compact $SU(2)$ selection and Barbero-Immirzi parameter $\gamma = \gamma_0 > 0$ (`0.274067` ENP or `0.237533` DLM).
   - **P2:** distributional discrete puncture support (Ashtekar-Lewandowski flux concentration) and puncture statistics on $S^2$.
   - **P3:** isolated or static-dS horizon boundary selection, explicit slicing-boost positivity $c^2(1+\gamma^2) < 1$ (excluding $\gamma \ge 1$ on Kerr-Schild and all real $\gamma > 0$ on Painleve-Gullstrand), and extensive boost stiffness $\gamma_\eta \propto A_*/\ell_P^2$ plus fusion-cell couplings.
   - **P4:** covariant nonperturbative 4D bulk UV completion above $M_{\mathrm{PV}}$, strictly separate from the 2D corner Chern-Simons Hilbert space.

---

## 4. Part 3C: twelve honest adversarial tampers (`F5.2`) and verification ledger

All 12 adversarial tampers fail loudly with their predicted quantitative defects:

| Tamper | Injected fault | Measured failure | Detected |
| :--- | :--- | :--- | :--- |
| `T1` | Flip $\gamma \to -\gamma_0$ in SymPy $k_{\mathrm{ENP}}$ | $k_{\mathrm{ENP}} = -313.94 < 0$; partial saddle sum `4200.45` | `True` |
| `T2` | Flip $\Lambda \to -\Lambda$ in SymPy $k_{\mathrm{static,dS}}$ | $k_{\mathrm{static,dS}} = -547.31 < 0$ | `True` |
| `T3` | Add localized TL term $0.25 e_1$ to `H_corner` | $\max_i \|[H, R_i]\|_2$ jumps from `0.0` to `0.3536` | `True` |
| `T4` | Phase-corrupted ($\delta = 0.35$) and sign-flipped $R$ | YB err `0.4722`, spherical err `1.9717`, Hexagon err `1.4142` | `True` |
| `T5` | Corrupted Verlinde saddle ($g = 1$ or $j = 1/2$ only) | $\gamma_0$ shifts by `41.04%` and `53.52%` | `True` |
| `T6` | Naive Euclidean inner product at $k = 3$ | $R_2$ defect `2.0546`, $\operatorname{Inv}_4$ defect `0.4395`, $\lambda_{\min}(\operatorname{Re} P_0) = -0.1180$ | `True` |
| `T7` | Uncompensated factor-of-2 $\Sigma_{\mathrm{ENP}}$/$a_0$ mix | Symplectic ratio $\Omega_S / \Omega_{\mathrm{CS}} = 0.5000$ | `True` |
| `T8` | Fixed $\gamma_\eta = 4.0$ in isolated pure `X_q` channel + KLT $\Omega_c$ | Pure `X_q` slope flips `-1.99999 -> -1.00015` (`+0.9998`), `778.87x` larger at $A = 6400$; KLT $\Omega_c$ collapses by `2.24e-4` | `True` |
| `RT1` | Positive $\gamma \ge 1$ on Kerr-Schild $c = 1/\sqrt{2}$ | Exact pole $\alpha_H(\gamma = 1) = 0$; $k_{\mathrm{ENP}}(\gamma = 1.5, A = 1000) = -42.44 < 0$ | `True` |
| `RT2` | Painleve-Gullstrand flat 3-slice $c = 1$ | $k_{\mathrm{PG}} = -1932.82 < 0$ at $\gamma_0$ and `-39788.74` at $\gamma = 0.1$ | `True` |
| `RT3` | Real-$\gamma_0$ 4D Lorentzian de Sitter bulk Kodama | `62.36%` error on closed $S^3$ ($Ht = 1$) and `107.51%` sign-flip error on flat FLRW | `True` |
| `RT4` | Strictly Krein-self-adjoint indefinite metric $G_{\mathrm{Krein}}$ | $\|G_{\mathrm{Krein}} H - H^\dagger G_{\mathrm{Krein}}\|_2 = 5.55 \times 10^{-17}$ while OS $\lambda_{\min} = -1.9430$ | `True` |

### Verification and isolation summary

- **Canonical local CPU execution:** `PYTHONDONTWRITEBYTECODE=1 python3 -B braid_corner_cs_curated_lab.py` completed in `52.98 s` with top-level `"overall_pass": true`, `10/10` verdicts `True`, `12/12` `redteam_fixes` mapped to `"FIXED"`, and `0` non-timing differences on an independent deterministic rerun.
- **Local CPU `pytest` suite:** `PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -v -p no:cacheprovider test_braid_corner_cs_curated.py` passed `11/11` in `7.10 s` with zero `modal` imports or launches.
- **Modal 1.6.1 dry registration check:** standalone call to `build_modal_n12_app()` under `modal 1.6.1` returned `(App, Function)` with zero `InvalidError` and zero network calls.
- **Read-only isolation:** `git rev-parse origin/main == 99f2ea6372c94074679ebbad6c190b5ede36b7d3`, `git status --short` is clean, and every SHA-256 hash in `track3-braid-corner-cs-derivation/` and `redteam-track3/` remained bit-for-bit unchanged.
