# Wave 48 Track 3 (`W48-COSMO-DM-INFLATION-CC`): Dark Matter, Axion Domain Walls, `2(Q+D)` BBN Decay, Multi-Field Inflation Inside `W26-1R2`, and the 19-Decade Vacuum-Energy Budget on `C1a-N1` and `C1a-N2`

**Frozen Verdict:** **`COSMO_DM_INFLATION_VIABLE_CC_OBSTRUCTED`** (both Wave 47 unified desert architectures, `C1a_N1_unbroken_Z3lep` and `C1a_N2_broken_Z3lep_flavon`, pass all four cosmology, dark-matter, BBN-decay, multi-field inflation, species-unitarity, and live `W26-1R2` EFT requirements, while both exhibit a certified quantitative radiative vacuum-energy obstruction of $95\text{ to }119$ orders of magnitude with strictly negative $\mathrm{Str}(M^0) \le -61$ across all 19 decades; all five global checks and all five live `W26-1R2` negative controls pass).

## Provenance and Custody

- **Baseline commit:** `e1a5371acde35916647287d1f7bb888ba358bde7` (`origin/main`), verified free of quarantined ancestors `c3c4dca468a3024c2850e16d0cb2809dc2bc34e9`, `a0a5f688fbb2e7f5059e872d5cf42876024236f8`, and `417c8bef2b3726c30a28f50eb7ae417347029945` (`git merge-base --is-ancestor` exits `1` for all three, and also exits `1` for `compute/spark-slim-base-2026-12-06`).
- **Branch:** `research/wave48-cosmo-dm-inflation-cc-2026-12-08` (local commits only; no push, no PR).
- **Task-0 freeze commit:** `75be76a02b3c238373fa60570850eae356fa1639`, freezing [`design_gate.json`](design_gate.json), [`verdict.py`](verdict.py), and [`tests/test_gate.py`](tests/test_gate.py) before any production sweep (byte-unchanged after freeze).
- **Authorized DGX Spark compute:** Production sweep executed on `spark-0808` (`Linux aarch64`, Python `3.12.3`, NumPy `1.26.4`, SciPy `1.11.4`), tracked experiment `e6a2b507-c1ef-4737-9888-cf21c75d5f71`, run `0c916f57-55fb-4787-a26e-51c770249cb3`, slim-base snapshot commit `6b731357e8961205d67a266eb05b39b11734582c` (`1.30 MB` gzip archive), wall time `129.006 s`, peak RSS `70.68 MB`, total metered cloud spend `$0.00` (full SHA-256 ledger in [`results/spark_ledger.json`](results/spark_ledger.json)). An initial baseline Spark run (`55b483f6-48fe-4c6c-b0fd-c29273514009` / `5b73a567-4c04-4071-b874-e5f592a2a155`, `119.481 s`, `69.97 MB`) exposed a backward e-fold sign error in the 1D inflation grid helper, fixed in child experiment `e6a2b507-c1ef-4737-9888-cf21c75d5f71` with doubled $\xi$ resolution (`7,632` inflation points plus `4,360` dark-matter points, `11,992` grid evaluations total).
- **Independent local replay and formal proof:** [`reproduce.py`](reproduce.py) verifies all four archived Spark SHA-256 digests and replays core numerical anchors locally (`OMP_NUM_THREADS=1`, zero remote launches) to `3.6e-13` (M3 desert total), `5.0e-12` (live `W26-1R2` coupled margin), `3.9e-11` (Mukhanov-Sasaki $n_s$), `6.1e-7` (axion DOP853 anchor), and `4.9e-7` (singlet $10^7\text{ GeV}$ Boltzmann anchor). Pure-`Init` Lean `4.36.0` ([`lean/CosmoDMInflationCC.lean`](lean/CosmoDMInflationCC.lean)) proves `20` theorems with `0` imports, `0` `sorry`, `0` warnings, and `20/20` live adversarial mutations rejected ([`results/lean_status.json`](results/lean_status.json)).
- **Byte-identical mirror:** `artifacts/wave48-cosmo-dm-inflation-cc-2026-12-08/` (`diff -rq` empty, [`hygiene.py`](hygiene.py) clean).

---

## 1. Executive Summary

Wave 47 (`W47-DESERT-COMPLETE`) identified two unified SM48 desert architectures that simultaneously achieve exact 2-loop gauge unification above the Super-K proton floor and below the tightened $\alpha_{\max} = 100.5$ species ceiling, global $+2\sigma\ m_t$ 2-loop Higgs stability, leptogenesis ($\eta_B = 6.12\times 10^{-10}$), and live `W26-1R2` EFT admissibility: `C1a-N1` (unbroken $\mathbb{Z}_3^{\rm lep}$, $W = 410$, $M_{\rm VL} = 3.402\times 10^9\text{ GeV}$, $M_U = 1.447\times 10^{16}\text{ GeV}$, tightened species ceiling $3.994\times 10^{16}\text{ GeV}$) and `C1a-N2` ($\Delta L = 2$ flavon $\sigma$, $W = 404$, $M_{\rm VL} = 8.984\times 10^8\text{ GeV}$, $M_U = 3.311\times 10^{16}\text{ GeV}$, tightened species ceiling $4.023\times 10^{16}\text{ GeV}$).

Wave 48 Track 3 stresses both architectures against early-universe cosmology, dark matter, inflationary unitarity, and the 19-decade vacuum-energy budget:

| Architecture | Pillar M1: DM, $N_{\rm DW}$, Isocurvature & `2(Q+D)` BBN | Pillar M2: Multi-Field Inflation, Unitarity & Live `W26-1R2` | Pillar M3: 19-Decade Vacuum-Energy Budget & Supertraces | Frozen Verdict Status |
|---|---|---|---|---|
| **`C1a-N1`** ($W=410$, $\Lambda_{\rm sp}=3.994\times 10^{16}\text{ GeV}$) | **PASS.** KSVZ `1D` or `Q1-D1` gives $N_{\rm DW}=1$ with no new colored fields; post-inflationary axion hits $\Omega_a h^2=0.1200$ at $f_a=2.22\times 10^{11}\text{ GeV}$ ($m_a=25.7\ \mu\text{eV}$, $\beta_{\rm iso}=0$); VEV-bearing $S(10^7)$ decays in $1.65\times 10^{-29}\text{ s}$; `2(Q+D)` BBN/FCNC/stability safe across `14.96` decades in $y_{\rm mix}$. | **PASS (singlet corridor only).** Higgs-only ($\xi_H=10{,}510$, $\Lambda_{\rm uni}=2.32\times 10^{14}$) and fixed $\lambda_S=0.04$ ($\xi_S=10{,}084$) break unitarity $172\times$ below $\Lambda_{\rm sp}$. Singlet corridor ($\lambda_S \lesssim 1.55\times 10^{-6}$, benchmark $\lambda_S=5\times 10^{-7}$, $\xi_S=33.81$) reaches $\Lambda_{\rm uni}=7.20\times 10^{16}\text{ GeV} = 1.80\,\Lambda_{\rm sp}$, Mukhanov-Sasaki $n_s=0.96490$, $r=0.00357$, live `W26-1R2` `ADMISSIBLE` (coupled margin `285.73`). | **OBSTRUCTED.** $\mathrm{Str}(M^0) = -68 \to -130$ (strictly $\le -67$ at all rungs), $\mathrm{Str}(M^2)=+4.10\times 10^{25}\text{ GeV}^2$, $\mathrm{Str}(M^4)=+3.29\times 10^{50}\text{ GeV}^4$. Overshoot `95.51` digits (modeled desert), `110.56` ($M_U$), `112.32` ($\Lambda_{\rm sp}$), `119.46` ($M_P$). | `COSMO_DM_INFLATION_VIABLE_CC_OBSTRUCTED` |
| **`C1a-N2`** ($W=404$, $\Lambda_{\rm sp}=4.023\times 10^{16}\text{ GeV}$) | **PASS.** Same $N_{\rm DW}=1$ KSVZ assignments and post-inflationary axion DM ($f_a=2.22\times 10^{11}\text{ GeV}$, $\beta_{\rm iso}=0$); VEV-bearing $S(10^7)$ decays in $1.65\times 10^{-29}\text{ s}$; `2(Q+D)` BBN/FCNC/stability safe across `14.67` decades in $y_{\rm mix}$. | **PASS (singlet corridor only).** Higgs-only ($\xi_H=10{,}877$, $\Lambda_{\rm uni}=2.24\times 10^{14}$) breaks unitarity $180\times$ below $\Lambda_{\rm sp}$. Singlet corridor benchmark ($\lambda_S=5\times 10^{-7}$, $\xi_S=33.81$) reaches $\Lambda_{\rm uni}=7.20\times 10^{16}\text{ GeV} = 1.79\,\Lambda_{\rm sp}$, Mukhanov-Sasaki $n_s=0.96490$, $r=0.00357$, live `W26-1R2` `ADMISSIBLE` (coupled margin `280.80`). | **OBSTRUCTED.** $\mathrm{Str}(M^0) = -62 \to -136$ (strictly $\le -61$ at all rungs), $\mathrm{Str}(M^2)=-1.82\times 10^{25}\text{ GeV}^2$ (proved $<0$ for all $M_{\rm VL}>0$ in Lean), $\mathrm{Str}(M^4)=-1.62\times 10^{50}\text{ GeV}^4$. Overshoot `95.24` digits (modeled desert), `112.01` ($M_U$), `112.35` ($\Lambda_{\rm sp}$), `119.48` ($M_P$). | `COSMO_DM_INFLATION_VIABLE_CC_OBSTRUCTED` |

Two sharp structural couplings emerged across pillars:
1. **High-scale inflation selects post-inflationary $N_{\rm DW} = 1$ PQ breaking.** Every viable Starobinsky-plateau inflation solution in Pillar M2 has $H_{\rm inf} \approx 1.50\times 10^{13}\text{ GeV}$, giving Gibbons-Hawking temperature $H_{\rm inf}/(2\pi) = 2.39\times 10^{12}\text{ GeV} > f_a \sim 10^{11}\text{ GeV}$. Pre-inflationary PQ breaking is ruled out by CMB isocurvature ($\beta_{\rm iso} < 0.038$ caps $H_{\rm inf} \le 2.15\times 10^7\text{ GeV}$ for pure axion DM). Post-inflationary PQ breaking sets $\beta_{\rm iso} = 0$ identically and immediately forbids every $N_{\rm DW} > 1$ assignment (which overcloses by $1.79\times 10^{14}$). Crucially, the existing vector-like `2(Q+D)` multiplets already admit two $N_{\rm DW} = 1$ KSVZ assignments with zero extra colored fields.
2. **Inflationary unitarity above the tightened species ceiling rules out Higgs-only and fixed $\lambda_S = 0.04$ inflation, selecting the $\Delta\lambda_H = 0.05$-preserving small-$\lambda_S$ singlet corridor.** Maintaining $+2\sigma\ m_t$ Higgs stability fixes $\lambda_H(\mu_{\rm inf}) \approx 0.051\text{ to }0.055$, forcing $\xi_H \approx 1.05\times 10^4$ in Higgs-only inflation and collapsing $\Lambda_{\rm uni} = M_P/\xi_H \approx 2.3\times 10^{14}\text{ GeV}$ ($172\times\text{ to }180\times$ below $\Lambda_{\rm sp}$). Lowering $\lambda_S \lesssim 1.55\times 10^{-6}$ while holding the Wave 47 threshold shift $\Delta\lambda_H = \lambda_{HS}^2/(4\lambda_S) = 0.05$ fixed preserves $+2\sigma$ Higgs stability, exact 2-loop unification, and instant $S$ decay ($\Gamma_S = \Delta\lambda_H M_S/(4\pi)$ is algebraically independent of $\lambda_S$) while raising $\Lambda_{\rm uni}$ cleanly above both $\Lambda_{\rm sp}$ and $M_U$.

---

## 2. Pillar M1: Dark Matter, Axion Domain Walls (`N_DW`), Isocurvature, and `2(Q+D)` BBN Decay

All Pillar M1 calculations live in [`pillar_m1.py`](pillar_m1.py) (`4,360` ODE grid evaluations on Spark: `2,160` lattice-QCD axion trajectories plus `2,200` singlet Boltzmann freeze-out ODEs).

### 2.1 Exact QCD Color Anomaly and Domain-Wall Number (`N_DW`) Catalog

Using the exact $SU(3)_c^2 \times U(1)_{\rm PQ}$ anomaly coefficient $2N = \sum_i 2 T(R_i) q_i$ and electromagnetic anomaly $E = \sum_i d(R_i) Q_{\rm em, i}^2 q_i$ ([`pillar_m1.py`](pillar_m1.py#L76-L240), certified in [`lean/CosmoDMInflationCC.lean`](lean/CosmoDMInflationCC.lean#L24-L70)), we catalog eight PQ charge assignments for `C1a-N1` and `C1a-N2`:

| Assignment ID | PQ-Charged Fields | $2N$ | $N_{\rm DW}$ | $E/N$ | $|E/N - 1.92|$ | Post-Inf DW Safe? | $\rho_{\rm DW}/\rho_{\rm crit}$ ($f_a=10^{11}$) | Dim-4 VL Decay PQ-Inv? | `C1a-N1` / `C1a-N2` |
|---|---|---:|---:|---:|---:|:---:|---:|:---:|:---:|
| **`PQ_A_KSVZ_1D_left`** | One $D_{1L}$ ($q=+1$) | `1` | **`1`** | `2/3` | `1.253` | **Yes** | `0` | Yes ($\bar q_L H D_{1R}$) | Yes / Yes |
| **`PQ_E_KSVZ_Q1_minus_D1`** | $Q_{1L}$ ($+1$), $D_{1L}$ ($-1$) | `1` | **`1`** | `8/3` | `0.747` | **Yes** | `0` | Yes (right-handed neutral) | Yes / Yes |
| `PQ_B_KSVZ_2D_sym` | Both $D_{1L}, D_{2L}$ ($+1$) | `2` | `2` | `2/3` | `1.253` | **No** | `1.79e+14` | Yes | Yes / Yes |
| `PQ_C_KSVZ_1Q` | One $Q_{1L}$ ($+1$) | `2` | `2` | `5/3` | `0.253` | **No** | `1.79e+14` | Yes | Yes / Yes |
| `PQ_D_KSVZ_all_2Q2D` | All `2(Q+D)` ($+1$) | `6` | `6` | `4/3` | `0.587` | **No** | `1.79e+14` | Yes | Yes / Yes |
| `PQ_F_DFSZ_I_SM` | SM + $\Phi_a^2 H_u H_d$ | `6` | `6` | `8/3` | `0.747` | **No** | `1.79e+14` | Yes | No / Yes |
| `PQ_G_DFSZ_II_SM` | SM (flipped $\ell$) | `6` | `6` | `2/3` | `1.253` | **No** | `1.79e+14` | Yes | No / Yes |
| `PQ_H_DFSZ_cubic_SM` | SM + $\Phi_a H_u H_d$ | `3` | `3` | `8/3` | `0.747` | **No** | `1.79e+14` | Yes | No / Yes |

For every $N_{\rm DW} > 1$ model, stable QCD domain walls form at $T_{\rm QCD}$ and dominate the universe at $T_{\rm DW} = 4.16\times 10^{-5}\text{ GeV}$ ($f_a = 10^{11}\text{ GeV}$), overclosing by $1.79\times 10^{14}$. In contrast, **`PQ_A_KSVZ_1D_left`** and **`PQ_E_KSVZ_Q1_minus_D1`** achieve $N_{\rm DW} = 1$ using the existing `2(Q+D)` unification multiplets without introducing any extra colored degrees of freedom, keep $y_{D_1} = \sqrt{2} M_{\rm VL}/f_a = 0.0481$ (`C1a-N1`) or $0.0127$ (`C1a-N2`) perturbative at $f_a = 10^{11}\text{ GeV}$, and leave the tree-level decay operator $\bar q_L H D_{1R}$ strictly PQ-invariant.

### 2.2 Lattice-QCD Axion Misalignment, CMB Isocurvature, and Singlet `S` Freeze-Out

- **Axion misalignment (`2,160` trajectories, $48\,f_a \times 45\,\theta_i$):** Integrating the full nonlinear cosine equation of motion $\ddot\theta + 3H\dot\theta + m_a^2(T)\sin\theta = 0$ using Borsanyi et al. lattice-QCD topological susceptibility $\chi(T)$ down to the WKB adiabatic threshold $m_a(T)/H(T) = 120$ matches `scipy.integrate.solve_ivp(..., method="DOP853", rtol=1e-10)` to a maximum relative error of `5.39e-6` across six validation anchors ([`pillar_m1.py`](pillar_m1.py#L244-L455)).
  - **Post-inflationary $N_{\rm DW} = 1$ ($\langle\theta_i^2\rangle$ averaged, $\beta_{\rm iso} = 0$):** Reproduces Planck $\Omega_{\rm DM} h^2 = 0.1200 \pm 0.0012$ at **$f_a = 2.22\times 10^{11}\text{ GeV}$** ($m_a = 25.7\ \mu\text{eV}$, pure misalignment $\xi_{\rm str} = 1$), shifting to $f_a = 1.23\times 10^{11}\text{ GeV}$ ($m_a = 46.6\ \mu\text{eV}$) for string/wall boost $\xi_{\rm str} = 2$ and $f_a = 8.68\times 10^{10}\text{ GeV}$ for $\xi_{\rm str} = 3$.
  - **Pre-inflationary PQ breaking ($f_a > H_{\rm inf}/(2\pi)$):** Scanning `25` values of $H_{\rm inf} \in [10^6, 10^{14}]\text{ GeV}$ against Planck $\beta_{\rm iso} < 0.038$ caps $H_{\rm inf} \le 2.15\times 10^7\text{ GeV}$ for pure axion DM (best point $f_a = 1.55\times 10^{12}\text{ GeV}$, $\theta_i = 0.716$, $\Omega_a h^2 = 0.1180$, $\beta_{\rm iso} = 0.0183$) and $H_{\rm inf} \le 4.64\times 10^8\text{ GeV}$ for a 10% axion sub-component. Because Pillar M2 yields $H_{\rm inf} = 1.50\times 10^{13}\text{ GeV}$, PQ symmetry is restored during inflation ($H_{\rm inf}/(2\pi) = 2.39\times 10^{12}\text{ GeV} > f_a$), placing both `C1a-N1` and `C1a-N2` cleanly in the post-inflationary $N_{\rm DW} = 1$ regime with zero axion isocurvature.
- **Real singlet $S$ relic abundance and VEV decay (`2,200` Boltzmann ODEs, $50\,m_S \times 44\,\lambda_{HS}$):**
  - High-mass cross-check against Goldstone equivalence gives relative error `9.79e-5` ([`pillar_m1.py`](pillar_m1.py#L460-L670)).
  - At Wave 47's stabilizing scale $M_S = 10^7\text{ GeV}$, an unbroken $\mathbb{Z}_2$-symmetric thermal singlet overcloses dramatically ($\Omega_S h^2 = 3.05\times 10^8$). However, Wave 47's tree-level Higgs threshold shift $\Delta\lambda_H = \lambda_{HS}^2/(4\lambda_S) = 0.05$ explicitly requires a VEV-bearing singlet ($\langle S\rangle = M_S/\sqrt{2\lambda_S}$). Its exact Goldstone-equivalence decay width into $hh, W^+W^-, ZZ$ obeys
    $$\Gamma(S \to hh, W^+W^-, ZZ) = \frac{\lambda_{HS}^2 \langle S\rangle^2}{8\pi M_S} = \frac{\Delta\lambda_H\, M_S}{4\pi} = 3.979\times 10^4\text{ GeV}, \qquad \tau_S = 1.654\times 10^{-29}\text{ s},$$
    which is algebraically independent of $\lambda_S$ (proved in [`lean/CosmoDMInflationCC.lean`](lean/CosmoDMInflationCC.lean#L86-L103)). Consequently, $S(10^7\text{ GeV})$ decays instantaneously in both the Wave 47 $\lambda_S = 0.04$ benchmark and the Pillar M2 $\lambda_S = 5\times 10^{-7}$ inflation corridor, leaving $100\%$ QCD axion dark matter.
  - For completeness, a light $\mathbb{Z}_2$-symmetric thermal singlet survives LZ 2024 spin-independent direct detection and LHC Higgs invisible decay ($\mathrm{BR}_{\rm inv} < 0.107$) only in the narrow Higgs-funnel resonance ($m_S = 62.0\text{ GeV}$, $\lambda_{HS} = 5.55\times 10^{-4}$, $\Omega_S h^2 = 0.1190$, $\sigma_{\rm SI} = 6.86\times 10^{-49}\text{ cm}^2 < \text{LZ } 2.79\times 10^{-48}\text{ cm}^2$, $\mathrm{BR}_{\rm inv} = 5.03\times 10^{-5}$), alongside `32` viable two-component $(a + S)$ sub-component cells in the funnel and multi-TeV regions.

### 2.3 Vector-Like `2(Q+D)` BBN Decay, FCNC Bounds, and `+2 sigma m_t` Stability

The renormalizable Yukawa couplings $y_D \bar q_L H D_R$ and $y_Q \bar Q_L H d_R$ preserve `INV-1` ($Q_B = +1/3, Q_L = 0$, proved in [`lean/CosmoDMInflationCC.lean`](lean/CosmoDMInflationCC.lean#L72-L76)) and yield Goldstone-equivalence decay widths $\Gamma_D = |y|^2 M_{\rm VL}/(16\pi)$ and $\Gamma_Q = |y|^2 M_{\rm VL}/(32\pi)$ with branching ratios $\mathrm{BR}(D \to Wu, Zd, hd) = \tfrac{1}{2} : \tfrac{1}{4} : \tfrac{1}{4}$ ([`pillar_m1.py`](pillar_m1.py#L675-L845)):

| Architecture | $M_{\rm VL}$ (GeV) | BBN Floor $y_{\min}$ ($\tau_Q < 0.1\text{ s}$) | FCNC $K^0/\bar K^0$ Ceiling | $+2\sigma\ m_t$ 2-Loop Stability Ceiling | Continuous Safe Window | Dim-5 PQ Fallback ($\tau_D$) |
|---|---:|---:|---:|---:|---:|---:|
| **`C1a-N1`** | `3.402e+09` | `4.41e-16` ($D$: `3.12e-16`) | `10.76` (non-binding) | **`0.40`** ($\lambda_H^{\min}=+0.0200$; unstable at `0.50`: `-0.0546`) | **`14.96` decades** | `5.77e-18 s` ($y_{\rm eff}=4.11\times 10^{-8}$) |
| **`C1a-N2`** | `8.984e+08` | `8.58e-16` ($D$: `6.07e-16`) | `2.84` (non-binding) | **`0.40`** ($\lambda_H^{\min}=+0.0206$; unstable at `0.50`: `-0.0592`) | **`14.67` decades** | `2.18e-17 s` ($y_{\rm eff}=4.11\times 10^{-8}$) |

Because $M_{\rm VL} \sim 10^9\text{ GeV}$, tree-level $Z$-mediated $\Delta S = 2$ kaon mixing and $Z \to b\bar b$ bounds are completely non-binding compared to 2-loop Higgs stability ($y_{\rm mix} \le 0.40$). Even if tree-level mixing were forbidden and induced only by a Planck-suppressed PQ operator $y_{\rm eff} = f_a/M_P = 4.1\times 10^{-8}$, both $Q$ and $D$ decay 16 orders of magnitude before BBN.

![Pillar M1 dark matter, axion isocurvature, singlet Boltzmann relic abundance, and 2(Q+D) BBN decay window](figures/fig1_m1_dm_isocurvature_bbn.png)
*Figure 1 ([PDF](figures/fig1_m1_dm_isocurvature_bbn.pdf), Arial-only). (a) Lattice-QCD axion dark-matter abundance $\Omega_a h^2$ and CMB isocurvature bound $\beta_{\rm iso} < 0.038$ across $(f_a, \theta_i)$ and $H_{\rm inf}$, showing why high-scale inflation ($H_{\rm inf} \approx 1.5\times 10^{13}\text{ GeV}$) selects post-inflationary $N_{\rm DW} = 1$ at $f_a = 2.22\times 10^{11}\text{ GeV}$ ($\beta_{\rm iso} = 0$). (b) Real singlet $S$ thermal freeze-out against LZ 2024 and Higgs invisible decay, contrasting $\mathbb{Z}_2$-symmetric overclosure at $10^7\text{ GeV}$ against instant VEV-bearing decay ($\tau_S = 1.65\times 10^{-29}\text{ s}$). (c) Continuous `14.96`-decade (`C1a-N1`) and `14.67`-decade (`C1a-N2`) `2(Q+D)` Yukawa mixing windows simultaneously clearing BBN ($\tau < 0.1\text{ s}$) and live $+2\sigma\ m_t$ 2-loop Higgs stability.*

---

## 3. Pillar M2: Multi-Field Higgs-Singlet Inflation in `W26-1R2` and the Tightened Species Ceiling

Pillar M2 ([`pillar_m2.py`](pillar_m2.py)) solves the exact Einstein-frame two-field $(h, s)$ non-minimal metric
$$G_{IJ} = \frac{\delta_{IJ}}{\Omega} + \frac{6\xi_I \xi_J \phi_I \phi_J}{M_P^2 \Omega^2}, \qquad \Omega = 1 + \frac{\xi_H h^2 + \xi_S s^2}{M_P^2},$$
with full 2-loop running quartics $(\lambda_H(\mu), \lambda_{HS}(\mu), \lambda_S(\mu))$ from [`cosmo_rge.py`](cosmo_rge.py), both slow-roll and exact two-field Mukhanov-Sasaki perturbation evolution (adiabatic curvature $\mathcal{R}$, isocurvature $\mathcal{S}$, and tensor $h_k$) across `7,632` Spark grid points plus eight full 2-field benchmark trajectories scored live on read-only `exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py`.

### 3.1 Sharp Dichotomy: Large-$\xi$ Unitarity Breakdown vs the Small-$\lambda_S$ Singlet Corridor

Across the `3,816` Spark grid points per architecture (`7,632` total), **`0` Higgs-only points** pass the tightened species unitarity bound $\Lambda_{\rm uni} = M_P / \max(\xi_H, \xi_S) \ge \Lambda_{\rm sp}$, whereas **`6` singlet-valley corridor points** per architecture ($\lambda_S \in [10^{-8}, 1.55\times 10^{-6}]$) clear both Planck/BICEP-Keck and $\Lambda_{\rm uni} \ge \max(\Lambda_{\rm sp}, M_U)$ simultaneously:

| Architecture & Trajectory | $(\lambda_S, \lambda_{HS})$ at $M_S$ | $(\xi_H, \xi_S)$ | $\Lambda_{\rm uni}$ (GeV) | $\Lambda_{\rm uni} / \Lambda_{\rm sp}$ | MS $N_*=55$: $(A_s, n_s, r)$ | MS $\alpha_s$ / $\beta_{\rm iso}^{\rm inf}$ | Live `W26-1R2` (`mech_b` / `mech_c` coupled margin) |
|---|---:|---:|---:|---:|---|---|---:|
| **`C1a-N1` singlet safe** | `(5.0e-7, 3.16e-4)` | `(1.0, 33.81)` | **`7.203e+16`** | **`1.80x` (PASS)** | `(2.156e-9, 0.96490, 0.00357)` | `-6.21e-4` / `3.51e-8` | **`ADMISSIBLE`** (`285.73` / `285.73`, diff `0.0`) |
| `C1a-N1` Higgs-only (W47) | `(4.0e-2, 8.94e-2)` | `(10510.2, 1.0)` | `2.317e+14` | `0.0058x` (**FAIL**) | `(2.155e-9, 0.96490, 0.00355)` | `-6.20e-4` / `3.34e-8` | `ADMISSIBLE` (`20557.4` / `20556.6`, diff `4.2e-15`) |
| `C1a-N1` singlet (W47 $\lambda_S$) | `(4.0e-2, 8.94e-2)` | `(1.0, 10083.9)` | `2.415e+14` | `0.0060x` (**FAIL**) | `(2.155e-9, 0.96490, 0.00355)` | `-6.21e-4` / `2.05e-8` | `ADMISSIBLE` (`18993.0` / `18992.2`, diff `3.3e-15`) |
| `C1a-N1` 2-field turn | `(4.0e-2, 8.94e-2)` | `(9602.8, 10082.9)` | `2.415e+14` | `0.0060x` (**FAIL**) | `(2.156e-9, 0.96490, 0.00355)` | `-6.20e-4` / `1.78e-8` | `ADMISSIBLE` (`18989.3` / `18988.6`, diff `1.6e-15`) |
| **`C1a-N2` singlet safe** | `(5.0e-7, 3.16e-4)` | `(1.0, 33.81)` | **`7.203e+16`** | **`1.79x` (PASS)** | `(2.156e-9, 0.96490, 0.00357)` | `-6.21e-4` / `1.08e-9` | **`ADMISSIBLE`** (`280.80` / `280.80`, diff `0.0`) |
| `C1a-N2` Higgs-only (W47) | `(4.0e-2, 8.94e-2)` | `(10877.4, 1.0)` | `2.239e+14` | `0.0056x` (**FAIL**) | `(2.155e-9, 0.96490, 0.00355)` | `-6.21e-4` / `2.52e-8` | `ADMISSIBLE` (`13996.4` / `13995.7`, diff `1.8e-15`) |
| `C1a-N2` singlet (W47 $\lambda_S$) | `(4.0e-2, 8.94e-2)` | `(1.0, 10083.4)` | `2.415e+14` | `0.0060x` (**FAIL**) | `(2.155e-9, 0.96490, 0.00355)` | `-6.21e-4` / `4.26e-10` | `ADMISSIBLE` (`12150.5` / `12149.7`, diff `2.5e-15`) |
| `C1a-N2` 2-field turn | `(4.0e-2, 8.94e-2)` | `(9602.3, 10082.4)` | `2.415e+14` | `0.0060x` (**FAIL**) | `(2.156e-9, 0.96490, 0.00355)` | `-6.21e-4` / `2.57e-8` | `ADMISSIBLE` (`12148.2` / `12147.4`, diff `2.5e-15`) |

Across $N_* \in [50, 60]$, the unitarity-safe singlet benchmark spans $n_s \in [0.96149, 0.96775]$ and $r \in [0.00428, 0.00302]$ (centered on Planck $n_s = 0.9649 \pm 0.0042$ and an order of magnitude below BICEP/Keck $r < 0.036$), with $H_{\rm inf} = 1.500\times 10^{13}\text{ GeV} = 2.08\times 10^{-4}\Lambda_{\rm uni}$ and $+2\sigma\ m_t$ Higgs quartic minimum $\lambda_H^{\min} = +0.02061$. Switching the renormalization scale prescription from Einstein-frame ($\mu = \phi/\sqrt{\Omega}$) to Jordan-frame ($\mu = \phi$) at $N_* = 55$ shifts observables by only $\Delta A_s/A_s = +1.46\%$, $\Delta n_s = +1.75\times 10^{-4}$, and $\Delta r = -3.5\times 10^{-5}$, well within Planck uncertainties. Note that while the safe benchmark requires $\lambda_S \lesssim 1.55\times 10^{-6}$ (giving $v_S = M_S/\sqrt{2\lambda_S} = 1.00\times 10^{10}\text{ GeV}$ at $\lambda_S = 5\times 10^{-7}$), this small quartic is radiatively stable because $\lambda_{HS} = 3.16\times 10^{-4}$ gives a 1-loop threshold $\beta_{\lambda_S} \propto \lambda_{HS}^2 \sim 10^{-7}$ and keeps $\lambda_S(\mu_{\rm inf}) = 5.34\times 10^{-7}$.

### 3.2 Live `W26-1R2` Positivity Scoring (`AMD-01`) and Negative Controls

Every inflation benchmark was scored live through read-only `exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py` (source SHA-256 `613321b8...`, bounds SHA-256 `eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`, `AMD-01` acceptance verified as `ACCEPTED / PATCH_VERIFIED`) enforcing strict $c_{hh} = c_{R^2} = 0$ (never reusing Wave 46's superseded $c_{hh} = g_0$ matching) in both `dimensionless_M` and `physical_GeV` unit conventions:
- **Dual-unit agreement:** Maximum relative margin discrepancy between dimensionless and physical GeV calls is `0.00` to `4.16e-15` (threshold `< 1e-11`).
- **All `5/5` live negative controls rejected:**
  1. `scale_only_missing_keys` $\to$ `FAIL_CLOSED_INVALID`
  2. `wrong_sign_g2_minus500` $\to$ `REJECT_SINGLE_CHANNEL`
  3. `coupled_5x5_chpsi_wall` $\to$ `REJECT_COUPLED_SDP` (excluded solely by the coupled $5\times 5$ RN/WGC SDP block)
  4. `weak_coupling_wall_half_MP` $\to$ `FAIL_CLOSED_INVALID`
  5. `negative_chh_wall` $\to$ `REJECT_COUPLED_SDP`

![Pillar M2 multi-field inflation unitarity vs species ceiling, Mukhanov-Sasaki observables, and live W26-1R2 margins](figures/fig2_m2_inflation_unitarity_w261r2.png)
*Figure 2 ([PDF](figures/fig2_m2_inflation_unitarity_w261r2.pdf), Arial-only). (a) Perturbative unitarity cutoff $\Lambda_{\rm uni} = M_P/\max(\xi_H,\xi_S)$ across the $\Delta\lambda_H = 0.05$ singlet corridor versus $\lambda_S$, showing Higgs-only and fixed $\lambda_S = 0.04$ failing $172\times\text{ to }180\times$ below the tightened SM48 species ceilings while $\lambda_S \lesssim 1.55\times 10^{-6}$ clears both $\Lambda_{\rm sp}$ and $M_U$. (b) Exact two-field Mukhanov-Sasaki $(n_s, r)$ predictions for $N_* \in [50, 60]$ inside the Planck + BICEP/Keck contours. (c) Live `W26-1R2` coupled and single-channel margins (strict $c_{hh} = c_{R^2} = 0$, dual-unit discrepancy $\le 4.2\times 10^{-15}$) with `5/5` negative controls rejected.*

---

## 4. Pillar M3: Exact 19-Decade Radiative Vacuum-Energy Budget (Certified Obstruction)

Pillar M3 ([`pillar_m3.py`](pillar_m3.py)) evaluates exact tree-level SSB jumps, 1-loop Coleman-Weinberg finite thresholds, 1-loop vacuum-energy RG evolution to $M_U$, exact 2-loop effective-potential shifts (QCD Ford-Jack-Jones/Martin $V_{\rm QCD}^{(2)}$ plus Yukawa and scalar sunset/figure-eight loops), and exact supertraces $\mathrm{Str}(M^0), \mathrm{Str}(M^2), \mathrm{Str}(M^4)$ at every threshold from QCD ($0.15\text{ GeV}$) to $M_P$ ($2.435\times 10^{18}\text{ GeV}$) against $\rho_\Lambda^{\rm obs} = 2.51\times 10^{-47}\text{ GeV}^4$.

The 2-loop QCD vacuum-energy formula $V_{\rm QCD}^{(2)} = \frac{g_3^2}{(16\pi^2)^2} \cdot 8 m^4 (3\ln^2 - 8\ln + 9)$ passes an explicit numerical RG-invariance check verifying exact $\ln(\mu^2/m^2)$ cancellation between $\mu\partial_\mu V^{(2)}$ and $\gamma_m^{(1)} m\partial_m V^{(1)}$ to `6.57e-10` relative error (and is proved algebraically in [`lean/CosmoDMInflationCC.lean`](lean/CosmoDMInflationCC.lean#L230-L243)).

### 4.1 Threshold-by-Threshold Budget Across All 19 Decades

| Desert Threshold / UV Cutoff | Scale $\mu$ (GeV) | `C1a-N1` $\mathrm{Str}(M^0)$ | `C1a-N1` $\log_{10}(|\Delta\rho|/\rho_\Lambda)$ | `C1a-N1` 2-Loop $\Delta\rho^{(2)}$ ($\text{GeV}^4$) | `C1a-N2` $\mathrm{Str}(M^0)$ | `C1a-N2` $\log_{10}(|\Delta\rho|/\rho_\Lambda)$ |
|---|---:|---:|---:|---:|---:|---:|
| QCD chiral transition | `1.50e-01` | `-68` | `43.85` | `0` (nonperturbative) | `-62` | `43.85` |
| Electroweak breaking (SM) | `1.73e+02` | `-68` | `54.76` | `+3.48e+06` | `-62` | `54.76` |
| Singlet portal $S$ ($\lambda_S=0.04$ / $5\times 10^{-7}$) | `1.00e+07` | `-67` | `74.79` / `79.70` | `+1.20e+22` / `+1.50e+17` | `-61` | `74.79` / `79.70` |
| Vector-like `2(Q+D)` | `3.40e+09` / `8.98e+08` | `-139` | `83.98` | `+1.03e+36` | `-133` | `81.67` |
| Majorana $N_1$ / Flavon $\sigma$ / $N_2$ (`C1a-N2`) | `2e11` / `3e11` / `8e11` | `n/a` | `n/a` | `n/a` | `-135 / -133 / -135` | `89.48 / 90.68 / 91.89` |
| Axion PQ (+ $\Phi_1$ in `C1a-N1`) | `1.00e+12` | `-134` | `92.94` | `+1.08e+43` | `-134` | `92.69` |
| Dirac $\Phi_2$ (`C1a-N1`) / Majorana $N_3$ (`C1a-N2`) | `3.00e+12` | `-130` | `94.49` | `+7.80e+44` | `-136` | `94.19` |
| **Modeled desert total (radiative + SSB)** | `<= 3.00e+12` | **`-130`** | **`95.51`** ($+8.06\times 10^{48}\text{ GeV}^4$) | `+7.90e+44` | **`-136`** | **`95.24`** ($-4.39\times 10^{48}\text{ GeV}^4$) |
| UV quartic at unification $M_U$ | `1.45e+16` / `3.31e+16` | `-130` | **`110.56`** | `n/a` | `-136` | **`112.01`** |
| UV quartic at tightened $\Lambda_{\rm sp}$ | `3.99e+16` / `4.02e+16` | `-130` | **`112.32`** | `n/a` | `-136` | **`112.35`** |
| UV quartic at reduced Planck $M_P$ | `2.435e+18` | `-130` | **`119.46`** | `n/a` | `-136` | **`119.48`** |

### 4.2 Why Neither Structural Nor Accidental Supertrace Cancellation Occurs

- **Quartic divergence $\mathrm{Str}(M^0) = n_B - n_F$:** Strictly negative at every scale in both architectures (`C1a-N1`: $-68 \to -67 \to -139 \to -134 \to -130$; `C1a-N2`: $-62 \to -61 \to -133 \to -135 \to -133 \to -135 \to -134 \to -136$; proved in [`lean/CosmoDMInflationCC.lean`](lean/CosmoDMInflationCC.lean#L173-L202)). Zeroing $\mathrm{Str}(M^0)$ requires adding `130` real bosonic degrees of freedom to `C1a-N1` or `136` to `C1a-N2`, driving the species weight to $W = 540$ in both cases and tightening the $\alpha_{\max} = 100.5$ species ceiling to $3.48\times 10^{16}\text{ GeV}$, which erases `C1a-N2`'s unification headroom (proved in [`lean/CosmoDMInflationCC.lean`](lean/CosmoDMInflationCC.lean#L204-L214)).
- **Quadratic and logarithmic supertraces $\mathrm{Str}(M^2), \mathrm{Str}(M^4)$:**
  - `C1a-N1`: $\mathrm{Str}(M^2) = +4.100\times 10^{25}\text{ GeV}^2$, $\mathrm{Str}(M^4) = +3.290\times 10^{50}\text{ GeV}^4$, $\beta_\rho^{(1)} = +1.042\times 10^{48}\text{ GeV}^4$. Accidental zeros of $\mathrm{Str}(M^2)$ and $\mathrm{Str}(M^4)$ would require incompatible vector-like masses ($M_{\rm VL} = 7.55\times 10^{11}\text{ GeV}$ vs $1.46\times 10^{12}\text{ GeV}$), both $220\times\text{ to }430\times$ above the unification root $M_{\rm VL} = 3.40\times 10^9\text{ GeV}$.
  - `C1a-N2`: $\mathrm{Str}(M^2) = -1.818\times 10^{25}\text{ GeV}^2$, $\mathrm{Str}(M^4) = -1.618\times 10^{50}\text{ GeV}^4$, $\beta_\rho^{(1)} = -5.123\times 10^{47}\text{ GeV}^4$. Even tuning $M_{\rm VL}$ freely cannot cancel $\mathrm{Str}(M^2)$: the Majorana fermions $N_{1,2,3}$ dominate the negative sign so strongly that $\mathrm{Str}(M^2) < 0$ for every $M_{\rm VL} > 0$ (proved unconditionally in [`lean/CosmoDMInflationCC.lean`](lean/CosmoDMInflationCC.lean#L216-L228)).
- **Honest certification:** Neither `C1a-N1` nor `C1a-N2` resolves the radiative cosmological-constant problem. Matching $\rho_\Lambda^{\rm obs}$ requires bare counterterm cancellation to `95.5` (`95.2`) digits across the modeled desert alone and `112.3` (`112.4`) digits at the tightened species scale, certified honestly via `cc_obstruction_certified = true` and `m3_cc_structural_cancellation_found = false`.

![Pillar M3 19-decade vacuum-energy overshoot budget and exact Str(M^0) staircase](figures/fig3_m3_vacuum_energy_19decades.png)
*Figure 3 ([PDF](figures/fig3_m3_vacuum_energy_19decades.pdf), Arial-only). (a) Vacuum-energy overshoot $\log_{10}(|\Delta\rho_{\rm vac}|/\rho_\Lambda)$ across all 19 decades from QCD (`43.8`) through EW (`54.8`), $S(10^7)$ (`74.8`), `2(Q+D)` (`84.0`/`81.7`), and $\Phi_2/N_3$ (`94.5`/`94.2`) to the UV quartic shifts at $M_U$ (`110.6`/`112.0`), $\Lambda_{\rm sp}$ (`112.3`/`112.4`), and $M_P$ (`119.5`), together with exact 2-loop shifts. (b) Exact integer supertrace $\mathrm{Str}(M^0) = n_B - n_F$ staircase across every threshold, remaining strictly $\le -61$ across all 19 decades.*

---

## 5. Formal Verification, GigaLean Cross-Check, and Honest Scope Limits

- **Pure-`Init` Lean `4.36.0` Certificate:** [`lean/CosmoDMInflationCC.lean`](lean/CosmoDMInflationCC.lean) (`0` external imports, `20` theorems, `0` `sorry`, `0` warnings under `set_option warningAsError true`, verified via [`verify_lean.py`](verify_lean.py) with `lean -j1` and `20/20` live semantic mutations rejected, logged in [`results/lean_status.json`](results/lean_status.json)). Formalizes both $N_{\rm DW} = 1$ KSVZ assignments and $E/N$ ratios, $N_{\rm DW} > 1$ domain-wall overclosure catalog, `INV-1` invariance of `2(Q+D)` Yukawa decays, Goldstone branching and singlet decay-width $\lambda_S$-independence, Einstein-frame metric positivity and plateau valley stability, preservation of $\Delta\lambda_H = 0.05$ along the small-$\lambda_S$ corridor, Starobinsky observable brackets, Higgs-only unitarity failure below $\Lambda_{\rm sp}$ versus singlet-valley clearance of both species ceilings, strict $c_{hh} = c_{R^2} = 0$ matching, strict negativity of $\mathrm{Str}(M^0)$ across all rungs and the $W = 540$ species penalty, unconditional negativity of `C1a-N2` $\mathrm{Str}(M^2)$ for all $M_{\rm VL} > 0$, and exact 2-loop QCD vacuum-energy RG cancellation.
- **Read-Only GigaLean Cross-Check:** Queried read-only (zero write or submit calls) `leanprover-community/physlib` (`Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean`, commit `a710980296f52359659be8abd30a2b1b3b254713`, `27` declarations, `0` `sorry`, `0` axioms) to cross-check SM anomaly-cancellation structure while keeping our Lean certificate strictly Pure-`Init`.
- **Honest Scope and Open Limits:**
  1. **No claim of full 4D quantum-gravity consistency:** Passing `W26-1R2` positivity bounds, 2-loop RGE stability, inflationary unitarity, and species ceilings verifies necessary low-energy EFT consistency checks only; no claim of full nonperturbative 4D quantum-gravity consistency is made.
  2. **Distinct nonlinear regulators:** Paper I and Paper II use distinct nonlinear regulators that are never equated with one another or identified with a running RG scale $k$.
  3. **Honest cosmological-constant obstruction:** No structural or accidental cancellation removes the $95\text{ to }119$-decade radiative vacuum-energy hierarchy in `C1a-N1` or `C1a-N2`; addressing $\rho_\Lambda$ requires UV gravitational dynamics beyond perturbative EFT thresholds.
  4. **Inflationary corridor constraint on $\lambda_S$:** Clearing the tightened SM48 species ceiling with $\Lambda_{\rm uni} > \Lambda_{\rm sp}$ rules out pure Higgs inflation and Wave 47's fixed $\lambda_S = 0.04$ choice, requiring the singlet-valley corridor $\lambda_S \lesssim 1.55\times 10^{-6}$ ($\lambda_{HS} = \sqrt{4\lambda_S \cdot 0.05}$). Post-inflationary reheating dynamics along this flat singlet valley (including parametric resonance into $H$ and thermal restoration of PQ symmetry) remain an explicit target for dedicated lattice reheating work.
  5. **No re-launch on local verification:** [`reproduce.py`](reproduce.py) verifies archived Spark SHA-256 digests and replays local anchors without launching remote SSH or GPU compute.

---

## 6. Reproducibility and Verification Commands

From the repository root, every numerical check, figure byte-check, Lean mutation check, unit test, and hygiene/mirror audit reproduces offline with zero network calls:

```sh
# 1. Verify archived Spark ledger/SHA-256, local replay, verdict.json, and all 3 figures byte-for-byte
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
uv run --python 3.12 --no-project --isolated \
  --with numpy==2.3.3 --with scipy==1.16.2 --with matplotlib==3.10.6 --with pyparsing==3.2.3 \
  python -B -W error exploratory/wave48_cosmo_dm_inflation_cc/reproduce.py --check

# 2. Run frozen Task-0 gate tests (15) + calculation/physics tests (6) under -W error
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
uv run --python 3.12 --no-project --isolated \
  --with numpy==2.3.3 --with scipy==1.16.2 --with matplotlib==3.10.6 --with pyparsing==3.2.3 --with pytest \
  pytest -W error -q -p no:cacheprovider exploratory/wave48_cosmo_dm_inflation_cc/tests

# 3. Verify Pure-Init Lean 4.36.0 certificate (20 theorems, 0 sorry, 0 warnings, 20/20 mutations killed)
python3 -B -W error exploratory/wave48_cosmo_dm_inflation_cc/verify_lean.py --check

# 4. Verify hygiene (decoded PDF streams, strict JSON, zero banned tokens/host paths) and mirror parity
python3 -B -W error exploratory/wave48_cosmo_dm_inflation_cc/hygiene.py --check
diff -rq exploratory/wave48_cosmo_dm_inflation_cc artifacts/wave48-cosmo-dm-inflation-cc-2026-12-08
```
