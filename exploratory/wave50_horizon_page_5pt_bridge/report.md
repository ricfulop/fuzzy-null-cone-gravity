# Wave 50 Track 3A (`W50-HORIZON-PAGE-5PT`): Horizon Page-Curve and 5-Point $C^\infty$ Factorization Bridge

**Frozen Verdict:** `HORIZON_PAGE_5PT_BRIDGE_VERIFIED` (10 / 10 frozen gate flags passed; 0 failed)  
**Baseline:** `origin/main` commit `731667c77a853149b5156509b66de45c74ccb138`  
**Task-0 Freeze Commit:** `57e4a6669d2df2b1ef025c0172f210ad09999857` (byte-unchanged `design_gate.json`, `verdict.py`, `tests/test_gate.py`)  
**Compute Custody:** Authorized DGX Spark `spark-0808` (`aarch64`, `$0` spend), slim snapshot `c5532334db90d954fab1f04971f6e693e559db93` off `1f63a926e7cb3d70c21635b74ee96f8847aefbf9` (`139,689` bytes gzipped), experiment `e5281cf7-da6e-41f4-bfee-9fca01e16083`, run `8bbc2cf3-4e8a-4020-b51b-8e500fe9f10b`, wall time `45.31 s`, summed RSS `246.07 MB` (`96.49 MB` self + `149.59 MB` children, `<= 2500 MB` guard), `max_workers=3`, `OMP_NUM_THREADS=2`, `OPENBLAS_NUM_THREADS=2`, lossless chunked `base64(zlib)` + SHA-256 verified.

---

## 1. Executive Summary

Wave 50 Track 3A executes two Finish-Line-A consistency bridges anchored on `origin/main` (`731667c7`) and links them through a unified physical scale ledger:

1. **Pillar H1 (`Principal3D` Horizon Cells Coupled to Type $\mathrm{II}_1$ Gamma-Clock Page Curve):**
   Horizon area cells from `Principal3D` ($A \ge A_{\min}(W)$ for both the SM48 benchmark $W = 292$ and the canonical `C1a-N1` completion $W = 411$) couple onto the Type $\mathrm{II}_1$ Brown-York ($0 \le H_{\mathrm{BY}} \le E_{\max} = 16\pi$), braided $U_q(\mathfrak{sl}_2)_k$ (Wenzl-Kirillov metric $G_q > 0$), and Gamma-clock crossed-product algebra of `unified_cavity_ii1`. Across both species ceilings, the bridge confirms exact Bekenstein-Hawking leading area-law convergence, $> 388\times$ species cell-area headroom, grand-canonical logarithmic entropy slope $c_{\log} = -3/2$, unitary Page-curve purification ($S_{\mathrm{rad}}(t_{\mathrm{evap}}) \le 1.04 \times 10^{-14}$), monotonic coarse-grained and continuous Type $\mathrm{II}_1$ generalized second law (GSL), tripartite strong subadditivity (SSA), and exact KMS modular flow, while rejecting both the non-unitary thermal Hawking bath and naive Euclidean-metric tampering.
2. **Pillar H2 (5-Point $C^\infty$ Spinor-Helicity Factorization, Soft Theorems, BMS Double-Soft, and Multi-Regge Boundedness):**
   Lifting `W49-CINF-EIKONAL-3PM`'s smooth Friedrichs-bump amplitude ($\rho_\infty(u)$ on $[1.0, 2.5]$) to 5-point 4D spinor-helicity scattering across all four sectors (`hhhhh`, `hhh_gg`, `hhh_psipsi`, `hh_g_psipsi`) in both MHV and split-helicity configurations on 68-digit exact momentum-conserving kinematics verifies: (a) leading Weinberg $S^{(0)}$, subleading Cachazo-Strominger $S^{(1)}$ (including pure-UV $R^4$-order $S^{(1)}$ in `hh_g_psipsi`), and Low/Weinberg soft-photon $S_\gamma^{(0)}$ factorization to $\le 5.93 \times 10^{-14}$; (b) Abelian same-helicity and non-Abelian opposite-helicity BMS double-soft commutators with zero spurious double or contact poles; (c) collinear ($s_{12} \to 0$) and massive $C^\infty$ Regge threshold ($s_{12} \to n M^2$, $n \in \{1, 2, 3\}$) factorization onto positive-norm Wigner-$d$ partial waves; and (d) multi-Regge high-energy growth strictly below $s^2$ ($\alpha_{\max} = 1.6568 < 1.95$), with wrong-sign soft and residue negative controls cleanly rejected.
3. **Pillar H3 (Unified Cross-Pillar Scale Ledger):**
   Links $W \in \{292, 411\} \to \Lambda_{\mathrm{sp}}(W) \to \ell_{\mathrm{UV}} \to a_{\mathrm{cell}} \to A_{\min} \to N_{\mathrm{cells}} \to S_{\mathrm{BH}}, t_{\mathrm{Page}}, \sqrt{s_{\mathrm{BH}}}$ in exact algebraic consistency with `W49-CINF` and `W50-UNIFIED`.

---

## 2. Pillar H1: `Principal3D` Horizon Cells Coupled to Type $\mathrm{II}_1$ Page Curve

### 2.1 Species Cell-Area Ceiling & `Principal3D` High-Area Convergence

| Quantity | SM48 ($W = 292$) | Canonical `C1a-N1` ($W = 411$) | Gate |
| :--- | ---: | ---: | :--- |
| Species decomposition $(N_s, N_f, N_v)$ | $(4, 48, 12)$ | $(15, 84, 12)$ | Exact (`4*1+48*3+12*12=292`, `15*1+84*3+12*12=411`) |
| $\Lambda_{\mathrm{sp}}(W)$ (GeV) | $4.76005 \times 10^{16}$ | $4.01219 \times 10^{16}$ | $\Lambda_{\mathrm{sp}}(292)\sqrt{292/W}$ |
| Cell area $a_{\mathrm{cell}} = \ell_{\mathrm{UV}}^2$ ($\ell_P^2$) | $65{,}787.5$ | $92{,}598.2$ | $\ge 200 \ln 2\,\ell_P^2 = 138.63\,\ell_P^2$ |
| Headroom vs $200 \ln 2\,\ell_P^2$ | $474.56\times$ | $667.95\times$ | $\ge 100\times$ |
| Headroom vs sector bound $4(N_f+2)\ln 2$ | $474.56\times$ | $388.35\times$ | $> 1\times$ |
| Minimum horizon area $A_{\min} = 4\pi a_{\mathrm{cell}}$ ($\ell_P^2$) | $826{,}710.2$ | $1{,}163{,}623.0$ | $< 2^{21} = 2{,}097{,}152$ |
| Top area-law relative residual $|S_{\mathrm{GC,II_1}}/S_{\mathrm{BH}} - 1|$ | $8.26 \times 10^{-4}$ | $6.01 \times 10^{-4}$ | $\le 10^{-3}$ |
| Grand-canonical Type $\mathrm{II}_1$ $c_{\log}$ | $-1.50211$ | $-1.50151$ | $-1.50 \pm 0.02$ |
| Microcanonical fixed-$N$ $c_{\log}$ | $-2.00211$ | $-2.00151$ | Reference ($-2$) |
| Sen 1-loop 4D bulk matter reference | $-0.7556$ | $+0.0667$ | Reported distinctly (not conflated with corner $-3/2$) |

On `spark-0808`, exact sparse-vs-dense `Principal3D` realizations across control rungs ($A = 128, 512, 4096\,\ell_P^2$) and high-area horizon rungs strictly above both $A_{\min}(292)$ and $A_{\min}(411)$ ($A = 2^{21} = 2{,}097{,}152$ and $A = 2^{22} = 4{,}194{,}304\,\ell_P^2$) achieve:

- **Sparse-vs-dense agreement:** $\le 5.55 \times 10^{-17}$ across all 5 rungs (`0.0` at $A = 2^{21}, 2^{22}$).
- **IR Hermiticity residual:** $\le 8.43 \times 10^{-16}$.
- **Subdominance ratios:** single-particle IR commutator defect drops from $0.8652$ ($A=128$) to $5.94 \times 10^{-5}$ ($A = 2^{21}$) and $2.97 \times 10^{-5}$ ($A = 2^{22}$); two-particle coproduct defect drops from $2.770$ ($A=128$) to $1.89 \times 10^{-4}$ ($A = 2^{21}$) and $9.43 \times 10^{-5}$ ($A = 2^{22}$), well below the $10^{-2}$ convergence gate.

### 2.2 Honest Reporting of Finite-Area Residuals & Theorem A UV-Shell Boundary

Two genuine finite-truncation limitations are explicitly preserved and reported rather than concealed:

1. **Finite-area `Principal3D` staircase residuals:** Along the dyadic ladder $A_n = 2^n A_{\min}(W)$ ($n = 0 \dots 8$), the discrete cell-count slope $\alpha_n$ oscillates with nonzero finite-area residual $|1 - \alpha_{\mathrm{top}}| = 0.01539$ for $W = 292$ and $0.02353$ for $W = 411$. This is an intrinsic finite-$N_{\mathrm{cells}}$ lattice-staircase effect that decreases slowly with area.
2. **Theorem A UV-shell boundary defect:** Any finite $L$-shell truncation of canonical commutators carries a mandatory UV-shell boundary defect of order $d / L \ge 1$. Measured across the finite truncations, the algebraic trace identity holds to $1.48 \times 10^{-15}$, $\min(d/L) = 2.121$, top-shell localization weight is $\ge 0.99787$, and the full commutator boundary norm grows monotonically from $28.98$ ($A=128$) to $193.41$ ($A = 2^{21}, 2^{22}$). The IR interior satisfies canonical commutators cleanly, whereas the UV edge remains an open truncation boundary.

### 2.3 Type $\mathrm{II}_1$ Gamma-Clock, Unitary Page Curve, GSL, SSA, KMS & Negative Controls

- **Gamma-clock digamma & $\beta$-invariance:** Max digamma residual $1.00 \times 10^{-3}$ ($\le 2 \times 10^{-3}$), max $\beta$-invariance residual $5.00 \times 10^{-4}$ ($\le 10^{-3}$), $k_{\mathrm{cl}} = 4$ clock offset $-2.8464$ nats.
- **Unitary Page curve ($D_{\mathrm{cav}} = D_{\mathrm{rad}} = 256$, $0 \le E_{\mathrm{cav}} < E_{\max,\mathrm{BY}} = 50.265$, Wenzl-Kirillov $\lambda_{\min}(G_q) = 0.61722 > 0.5$, $G_q$-unitarity error $\le 3.88 \times 10^{-13}$):**
  - $W = 292$: $S_{\mathrm{rad}}(0) = 0 \to S_{\mathrm{Page}} = 2.1606$ nats (step 4, strictly $\le S_{\mathrm{QES,min}} = 2.7726$) $\to S_{\mathrm{rad}}(8) = 1.04 \times 10^{-14}$ nats; Schmidt parity error $9.99 \times 10^{-16}$; KMS modular flow error $3.86 \times 10^{-15}$; min coarse GSL step $+0.2426$ nats.
  - $W = 411$: $S_{\mathrm{rad}}(0) = 0 \to S_{\mathrm{Page}} = 2.1037$ nats (step 4) $\to S_{\mathrm{rad}}(8) = 6.66 \times 10^{-16}$ nats; Schmidt parity error $1.78 \times 10^{-15}$; KMS modular flow error $4.50 \times 10^{-15}$; min coarse GSL step $+0.2426$ nats.
- **Continuous Type $\mathrm{II}_1$ cooled-horizon GSL:** With a cold initial bulk state relaxing to KMS ($\Delta\langle H_{\mathrm{BY}}\rangle > 0$), horizon area shrinks ($\Delta A/(4G\hbar) = -0.83683 < 0$) while bulk entropy increases by $+1.47026$, yielding $\Delta S_{\mathrm{gen}} = +0.63342$ matching direct continuous Type $\mathrm{II}_1$ von Neumann entropy $\Delta S_{\mathrm{II}_1} = +0.63342$ to $1.58 \times 10^{-14}$ (traciality error $7.52 \times 10^{-37}$, $\mathrm{Tr}(\Pi) - 1 = 2.89 \times 10^{-15}$).
- **Tripartite gluing & SSA ($d_{\mathrm{glued}} = 108$, $U_q(\mathfrak{sl}_2)_4$):** Decoupled additivity error $2.22 \times 10^{-16}$, $I(L:R) = 0.01453$, $I(LS:R) = 0.04070$, SSA margin $+0.02355$.
- **Negative controls:** Non-unitary Hawking thermal bath fails to purify ($S_{\mathrm{final}} = 5.5452$ nats $\ge 5.0$ for both $W = 292, 411$); replacing $G_q$ by the naive Euclidean inner product produces negative eigenvalue $-0.07735 \le -0.01$.

![Pillar H1: Unitary Page curve, c_log = -3/2 stability, and Principal3D high-area convergence](figures/fig1_horizon_page_h1.png)

---

## 3. Pillar H2: 5-Point $C^\infty$ Spinor-Helicity Factorization & BMS Double-Soft Bridge (`Gate E`)

Exact 68-digit pure-stdlib `Decimal` 4D spinor-helicity kinematics ($\max |\sum_i \lambda_i \tilde\lambda_i| = 9.65 \times 10^{-69}$) evaluate the Friedrichs-bump smeared Virasoro-Shapiro / KLT 5-point amplitude across all four sectors (`hhhhh`, `hhh_gg`, `hhh_psipsi`, and `hh_g_psipsi` via $(\mathrm{YM}+\psi)_L \otimes (\mathrm{YMS}\,\phi^3)_R$):

| Sector | Config | $S^{(0)}$ Grav Rel Err | $S^{(1)}$ Grav Rel Err | $S_\gamma^{(0)}$ Rel Err | Collinear Rel Err | Multi-Regge $\alpha_{C^\infty}$ (GR Tree) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `hhhhh` | MHV | $1.27 \times 10^{-15}$ | $2.41 \times 10^{-17}$ | — | $1.97 \times 10^{-15}$ | $1.6568$ ($2.0154$) |
| `hhhhh` | Split | $5.58 \times 10^{-14}$ | $2.41 \times 10^{-17}$ | — | $2.22 \times 10^{-16}$ | $1.6568$ ($2.0154$) |
| `hhh_gg` | MHV | $1.27 \times 10^{-15}$ | $2.41 \times 10^{-17}$ | — | $2.28 \times 10^{-15}$ | $1.6414$ ($2.0000$) |
| `hhh_gg` | Split | $5.58 \times 10^{-14}$ | $2.41 \times 10^{-17}$ | — | $6.28 \times 10^{-16}$ | $1.6414$ ($2.0000$) |
| `hhh_psipsi` | MHV | $1.27 \times 10^{-15}$ | $2.41 \times 10^{-17}$ | — | $2.43 \times 10^{-15}$ | $1.6440$ ($2.0026$) |
| `hhh_psipsi` | Split | $5.58 \times 10^{-14}$ | $2.41 \times 10^{-17}$ | — | $1.05 \times 10^{-15}$ | $1.6440$ ($2.0026$) |
| `hh_g_psipsi` | MHV | $2.79 \times 10^{-19}$ | $5.48 \times 10^{-14}$ | $2.17 \times 10^{-14}$ | $2.57 \times 10^{-15}$ | $1.1396$ ($1.4982$) |
| `hh_g_psipsi` | Split | $1.23 \times 10^{-17}$ | $5.48 \times 10^{-14}$ | $5.93 \times 10^{-14}$ | $4.63 \times 10^{-17}$ | $1.1396$ ($1.4982$) |

*(Note: in `hh_g_psipsi`, the tree-level GR 4-point amplitude $\mathcal{M}_4^{\mathrm{GR}}(h^-, \gamma^+, \bar\psi^-, \psi^+)$ is purely holomorphic in $\lambda_i$, so $S^{(1)}\mathcal{M}_4^{\mathrm{GR}} \equiv 0$; the $5.48 \times 10^{-14}$ match certifies the genuine non-zero $C^\infty$ UV $R^4$-order Cachazo-Strominger subleading soft graviton theorem!)*

- **Consecutive double-soft BMS commutators & zero spurious poles:**
  - Same-helicity Abelian supertranslation $[S_{5^+}^{(0)}, S_{4^+}^{(0)}] = 0$: relative error $1.65 \times 10^{-15}$.
  - Opposite-helicity non-Abelian BMS supertranslation-superrotation commutator $[S_{5^+}, S_{2^-}] = C_{\mathrm{BMS}}(5^+, 2^-) S_{2^-}^{(0)} \mathcal{M}_3$ (magnitude $0.20058$): relative error $2.15 \times 10^{-13}$; shift relative to tree GR is $3.65 \times 10^{-37}$.
  - Spurious double-pole residual: $2.42 \times 10^{-21}$; spurious contact-pole residual: $1.91 \times 10^{-32}$.
- **Massive $C^\infty$ Regge threshold factorization ($s_{12} \to n u$, $n = 1, 2, 3$):**
  - Exact contour-pole match: $1.08 \times 10^{-16}$ ($n=1$), $1.51 \times 10^{-16}$ ($n=2$), $1.79 \times 10^{-16}$ ($n=3$); spurious double-pole residuals $\le 5.25 \times 10^{-18}$.
  - Massive-leg Weinberg soft-graviton factorization $S^{(0)}_{\{P,2,3\}}(5^+) \operatorname{Res}_{s_{12}=nu}\mathcal{M}_4^{\mathrm{VS}}$: $1.44 \times 10^{-50}$ ($n=1$), $2.83 \times 10^{-34}$ ($n=2$), $2.45 \times 10^{-33}$ ($n=3$).
  - Positive-norm Wigner $d^J_{4,4}$ partial-wave projections at all active spins ($n=1$: $1.000$; $n=2$: $0.3364, 0.1333, 0.0303$; $n=3$: $0.1587, 0.1011, 0.0513, 0.0185, 0.0037$; inactive higher spins $\ge -5.89 \times 10^{-15} \ge -10^{-12}$); Friedrichs-bump edge probe $\rho_\infty(1.001) = 3.22 \times 10^{-163} \le 10^{-100}$.
- **Negative controls:** Flipping the KLT kernel sign produces a soft-factorization relative error of $2.64 \times 10^{13}$ ($\ge 0.1$); injecting a wrong-sign massive residue produces minimum partial-wave norm $-1.000$ ($\le -10^{-6}$).

![Pillar H2: 5-point soft/BMS/collinear residuals, massive Regge positive norms, and multi-Regge growth](figures/fig2_5pt_cinf_factorization_h2.png)

---

## 4. Pillar H3: Unified Cross-Pillar Scale Ledger

| Scale / Quantity | SM48 ($W = 292$) | Canonical `C1a-N1` ($W = 411$) | $M_{\mathrm{SMG}}$ Ref ($3.29 \times 10^{15}$ GeV) |
| :--- | ---: | ---: | ---: |
| $\Lambda_{\mathrm{sp}}$ (GeV) | $4.76005 \times 10^{16}$ | $4.01219 \times 10^{16}$ | $3.29000 \times 10^{15}$ |
| $\Lambda_{\mathrm{sp}} / M_P$ | $0.019546$ | $0.016475$ | $0.001351$ |
| $\ell_{\mathrm{UV}} = \Lambda_{\mathrm{sp}}^{-1}$ ($\ell_P$) | $256.491$ | $304.299$ | $3710.97$ |
| Cell area $a_{\mathrm{cell}} = \ell_{\mathrm{UV}}^2$ ($\ell_P^2$) | $65{,}787.5$ | $92{,}598.2$ | $1.3771 \times 10^{7}$ |
| $A_{\min} = 4\pi a_{\mathrm{cell}}$ ($\ell_P^2$) | $826{,}710.2$ | $1{,}163{,}623.0$ | $1.7306 \times 10^{8}$ |
| Discrete `Principal3D` cell count $N_{\mathrm{cells}}(A_{\min})$ | $16$ | $16$ | $16$ |
| $S_{\mathrm{BH}}(A_{\min}) = A_{\min}/4$ | $206{,}677.6$ | $290{,}905.7$ | $4.3264 \times 10^{7}$ |
| $M_{\mathrm{BH,min}}$ ($M_P$) | $642.93$ | $762.77$ | $9{,}302.02$ |
| Page time fraction $t_{\mathrm{Page}} / t_{\mathrm{evap}}$ (half-$S_{\mathrm{BH}}$) | $0.646447$ | $0.646447$ | $0.646447$ |
| $t_{\mathrm{evap}}$ ($t_P$ / s) | $1.0356 \times 10^{8}$ / $5.58 \times 10^{-36}$ s | $8.9766 \times 10^{7}$ / $4.84 \times 10^{-36}$ s | $1.6281 \times 10^{11}$ / $8.78 \times 10^{-33}$ s |
| $t_{\mathrm{Page}}$ ($t_P$ / s) | $6.6945 \times 10^{7}$ / $3.61 \times 10^{-36}$ s | $5.8029 \times 10^{7}$ / $3.13 \times 10^{-36}$ s | $1.0525 \times 10^{11}$ / $5.67 \times 10^{-33}$ s |
| Trans-Planckian onset $\sqrt{s_{\mathrm{BH}}}$ ($M_P$) | $29{,}829.0$ | $36{,}398.0$ | $623{,}638.2$ |

Cross-sector ratios match exact theoretical scaling to machine precision: $\Lambda_{\mathrm{sp}}(411)/\Lambda_{\mathrm{sp}}(292) = 0.8428892496$ ($\sqrt{292/411}$) and $A_{\min}(411)/A_{\min}(292) = 1.4075342466$ ($411/292$).

![Pillar H3: Unified scale ladder, horizon cell budget, and Page-time / GSL trajectory](figures/fig3_unified_scale_ledger_h3.png)

---

## 5. Formal Verification, Reproducibility, and Scope Boundaries

- **Pure-`Init` Lean `4.36.0` (`lean/Wave50Track3A.lean`, `lean_check.py`):** 15 theorems (`0` external imports, `0` `sorry`, `0` warnings, standard axioms only: `propext`, `Classical.choice`, `Quot.sound`), `15 / 15` (`100%`) live semantic mutations killed.
- **Test suite & replay:** `pytest -W error -p no:cacheprovider` passes all unit, gate, physics, Lean, and hygiene tests; `reproduce.py --check` verifies file SHA-256 manifest (`integrity.json`), pinned input hashes, Task-0 git blob immutability, absence of all four forbidden ancestors, Spark custody & SHA-256, frozen verdict replay, Lean `4.36.0` + mutations, Arial-only PDF / 300-dpi PNG figures, hygiene cleanliness, byte-identical mirror sync, and live local anchor replays.
- **Strict scope & `AGENTS.md` compliance:**
  - Paper I and Paper II nonlinear regulators remain strictly distinct from each other and from the running scale $k$.
  - Refuted `W26-1` is not cited.
  - No manuscript folder (`paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/`) was modified.
  - Pillar H1 models finite-truncation horizon-cell and finite-dimensional Brown-York + braided $U_q(\mathfrak{sl}_2)_k$ + Type $\mathrm{II}_1$ Gamma-clock algebras (with explicit finite-area staircase residuals and Theorem A UV-shell boundary defects); Pillar H2 verifies tree-level 5-point $C^\infty$ KLT amplitudes across four sectors. Neither is claimed as a proof of full nonperturbative or all-loop 4D quantum-gravity consistency.
