# Methods and Formal Verification Architecture (Wave 29 Track W29-G)

## 1. Frozen Task-0 Design Gate and Governance

Before running any Pillar 1-4 calculation, four governance files were committed at commit `092f8f41600a4dd7e0ecbf9fbb260a5d7445f66c` and frozen for the entire track:

- `design_gate.json` (SHA-256 `3644500699bd8d4d138c545bfd6d8525a165518347fba6271003d195f66b8d81`): pins primary literature sources, 120-digit threshold constants, 8 audited Wave 25 Link-1 SHA-256 hashes on `1dcaa9a6`, allowed task grades, and the 3-way verdict space.
- `verdict.py` (SHA-256 `f7dcc5d249683fbeffe6b8b2b5615e0c961c1137fd74c6bfcb460b0b87ae9737`): deterministic fail-closed 3-way reducer enforcing `fabricated_proxy_spectrum_used = false`, `w26_1_dependency_used = false`, and strict RFC-8259 JSON parsing (rejecting `NaN`, `Infinity`, `-Infinity`, and duplicate keys).
- `test_gate.py` (SHA-256 `650ef30bdf5319d34a963b602f9b1924f68f7fb16755c09743d615c95206c4de`) and `conftest.py` (SHA-256 `af8a1482653f0a85602c7a36fb66db3a5832391b199289322db892dbe7e2ecd5`).

`reproduce.py --check` asserts both exact SHA-256 match and `0`-byte `git diff` against `092f8f41600a4dd7e0ecbf9fbb260a5d7445f66c`.

## 2. Numerical Precision and Exact Analytic Formulas

All pillar scripts set `mp.mp.dps = 120` in `mpmath` and export 14-significant-digit strict finite floats into `results/*.json`.

1. **Pillar 1 (`pillar1_global_tadpole_sm.py`, `catalog_geometries.py`).**
   - Covering-space vs quotient-space tadpole dictionary follows `CQSV22` (`2204.13115` fn. 2, Eqs. 3.31 and 5.8-5.12): $Q_O^{\rm cov} = 2 Q_O^{\rm quot} = \chi(Y_4)/12$.
   - Geometric Whitney D7-brane D3-charge on divisor $D$ is evaluated exactly from $c_2 \cdot D = \chi(D) - D^3$, $\chi(4D) = 64 D^3 + 4 c_2 \cdot D$, and $Q_{\rm WD7}^{\rm cov} = \tfrac{1}{12}(\chi(4D) - 36 D^3) = \tfrac{1}{12}(28 D^3 + 4 c_2 \cdot D)$ (`CQV20` Eq. 5.10, `CQSV22` Eq. 5.9).
   - ED3 string-frame divisor volume control uses $\tau_{s,\min}^{\rm ED3} = g_s \tau_{E,\min}^{\rm ED3} = g_s S_{\min}^{\rm ED3}/(2\pi)$ with $S_{\min}^{\rm ED3} = -\ln|W_0|$.
   - Maximal BDGL-compatible $g_s M^2$ follows `DKMMR21` (`2107.09064` App. A) and `CMMNS26` (`2612.06295` Eq. 4.30) matching $V_{\rm up} = |V_{\rm AdS}|$, inverted analytically for $Q_{\rm throat}^{\rm quot} = n_{\rm cf} \cdot \tfrac{3}{16\pi} (g_s M^2) \ln(e^{-4 A_0})$ (`1809.06861` floor $g_s M^2 \ge 46.1$).

2. **Pillar 2 (`pillar2_kklt_vise_theorem.py`).**
   - Universal CMP floor solves $2 m_{3/2} \ln(M_P / m_{3/2}) = 30\,\text{TeV}$ to 120 digits, yielding $m_{3/2,\min} = 413.07524714698\,\text{GeV}$ and $\log_{10}(|V_{\rm AdS}|_{\min}/\Lambda_{\rm obs}) = 88.936053260245$.
   - Denef-Douglas (`hep-th/0404116` Eq. 1.3): $\mathcal{N}_{\rm DD}(L, h^{2,1}) = (2\pi L)^{2(h^{2,1}+1)} / (2(h^{2,1}+1))!$ via `mp.loggamma`.
   - Mazo-Odlyzko discrete lattice saddle point (`TW15` `1511.03209` Sec. 3.1): $\ln \mathcal{N}_{\rm MO}(L, b) = \min_{u > 0}[b \ln \vartheta_3(0, e^{-u/2}) + u L]$, computed at 120-digit precision with exact Jacobi modular Poisson resummation $\vartheta_3(0, e^{-u/2}) = \sqrt{2\pi/u}\,\vartheta_3(0, e^{-2\pi^2/u})$ for $u < 2\pi$ and exact derivative bisection.
   - Bousso-Polchinski (`hep-th/0004134` Sec. 2.4-2.5): $\mathcal{N}_{\rm BP} = 2^J \frac{\pi^{J/2}}{\Gamma(J/2+1)} \frac{|\Lambda_{\rm bare}|^{J/2}}{q^{J/2}}$ at canonical $|\Lambda_{\rm bare}| = 1 M_P^4$, $q^{1/2} = 1/6$, $J = 2(h^{2,1}+1)$.
   - Plauschinn LCS stretched-cone narrowing (`2109.00029` Eq. 4.20): $Q_{\rm flux}^{\rm quot} \ge \tfrac{1}{2} c (h^{2,1})^{1/3} (h^{2,1} / (2.6\,\gamma))^{2.5}$.

3. **Pillar 3 (`pillar3_non_antid3_uplift.py`).**
   - Exact rational LVS/T-brane identities from `Junghans 2609.35985` Sec. 2-4: $x = 8/3$, metastability $1 < \alpha < 9/8$, optimal $\alpha = 20/19$, equal Eq. (4.4) warping coefficient $190/9$, AdS ratio $|V_{\rm AdS}|/(m_{2,\rm AdS}^2 M_P^2) = 2/27$, dS mass-squared suppression $11/171$, dS ratio $|V_{\rm AdS}|/(m_{2,\rm dS}^2 M_P^2) = 38/33$, string-frame volume bound $\mathcal{V}_s \le \frac{3\hat{\xi}}{4}\left(\frac{N_c}{2\pi}\right)^3\frac{e^{3/2}}{N_{D7}^4}$ (using $\chi = -200$ typical benchmark), and warping parameter $\lambda_W = \frac{190}{9}\frac{3}{4\hat{\xi}} \frac{|Q_3^{\rm cov}|}{\mathcal{V}_s}$ scaled directly against $|Q_3^{\rm cov}|$.
   - Non-ISD F-term KKLT/LVS warping (`HLSS 2512.17995` Eq. 5.67): $|W_0|\mathcal{V}_E^{2/3} \ge C_{\rm ctrl} \in \{1, 10\}$ mapped to $|V_{\rm AdS}|_{\min}/\Lambda_{\rm obs}$.

4. **Pillar 4 (`pillar4_wave25_link1_audit.py`).**
   - Verifies SHA-256 digests of 8 audited Wave 25 JSON files (`A5`, `A1c`, `A2d`, `A3g`) against `design_gate.json`.
   - Re-evaluates the 6 `A1c` exact rational WGC/IR bounds (`18909/1000`, `19191/250`, etc.) live on the SM 1-loop photon/graviton EFT at $(m_e, H_0)$, a reverse-sign negative control, and an off-diagonal $2\times 2$ determinant witness mutation.
   - Scores 4 weakly-coupled Type IIB PFV diagnostic benchmarks strictly on scale separation + SM IR positivity (no fabricated UV Wilson coefficients) and keeps all 5 F-theory CY4s `OPEN`.

## 3. Independent Cross-Check (`V1A`) and Pure-`Init` Lean `4.36.0` Certificate (`V1B`)

- **`crosscheck_independent.py`:** AST-verified to import `0` local modules from the track directory. Independently re-derives 16 headline quantities across Pillars 1-4 using SymPy exact rational arithmetic, Lambert $W$ (`mp.lambertw`), `mp.jtheta(3, 0, ...)`, and bracketed Ridder root-finding. Passes all `16/16` checks with `max_rel_err = 3.04e-14 <= 1e-9`.
- **`lean/Wave29TrackG.lean` & `lean_verify.py`:** Compiles under Lean `4.36.0` with `0` imports beyond core `Init`, `0` warnings, `0` `sorry`, `0` `Classical.choice`, and `0` `native_decide`. Certifies 18 theorems (15 zero-axiom, 3 universally quantified using only `{propext, Quot.sound}`), including the KS Lefschetz ceiling `504`, odd-cycle penalty `-2 h^{1,1}_-`, `CQSV22` `6664` and `CQV20` `292` Whitney charges, CY4 Euler identity and `BBGL20` Eq. (5.2) erratum, the exact CY4 Master Inequality, Whitney backfire deficits, `WANG20` Open Corner R1 margin, `LT22` $E_6$ Sec. 6 budget, small-$h^{2,1}$ shortfall, Plauschinn vs MO/BP closure, T-brane rational identities (`20/19`, `190/9`, `11/171`, `38/33`), and zero-unified-survivor closure. `lean_verify.py` applies 12 live kernel mutations to temporary copies and confirms all `12/12` fail compilation with exit code `1`.

## 4. Figure and Hygiene Guarantees (`V2`)

- `make_figures.py` reads strictly from `results/*.json`, applies the colorblind-safe Okabe-Ito palette, sets `pdf.fonttype = 42` with `Arial`-only TrueType font configuration, strips PDF `CreationDate` metadata for determinism, saves 300-dpi PNG and PDF outputs, and verifies every PDF via `pdffonts` (`GOFYPY+Arial-BoldMT`, `GOFYPY+ArialMT` only).
- `reproduce.py --check` enforces PNG `pHYs` DPI $\ge 300$, Arial-only `pdffonts`, strict RFC-8259 JSON, Task-0 immutability, zero banned 3-letter CLI token, zero hardcoded user-home paths, zero secrets, and exact SHA-256 match across all pinned artifacts.
