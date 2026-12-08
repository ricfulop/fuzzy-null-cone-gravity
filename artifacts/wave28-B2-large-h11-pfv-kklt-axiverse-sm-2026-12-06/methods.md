# Wave 28 Track W28-B2 Methods & Verification Protocol

## 1. Governance, Quarantine, & Frozen Task-0 Gate
- **Git Baseline & Quarantine:** Branched directly from `origin/main` (`86058231da7fe02bdb454ce7ff76a36a8bbbe6a9`) onto `research/wave28-B2-large-h11-pfv-kklt-axiverse-sm-2026-12-06`. Verified `git merge-base --is-ancestor {c3c4dca, a0a5f68, 417c8be} HEAD` all exit `1`. Zero files touched in `paper1/`, `paper2/`, `paper3/`, or `paper4_4d_graviton_bootstrap/`.
- **Frozen Task-0 Commit (`63bbace1`):** Committed before running any physics scripts and verified byte-identical via SHA-256 in `reproduce.py --check`:
  - `design_gate.json`: `8ef92124d25cfc1ae8642f6e2efb82791c39670936511d78195c26446b4f6f37`
  - `verdict.py`: `38b3fc81b74e2c14128f2c11f9cfb18d41b68ccdddef9c512fb8af35172634d1`
  - `test_gate.py`: `9a83e1bd37c82f79110c4b003a8a344ace89908da83c3581f9954bc165eeb5d4`
- **No Fabricated Spectra:** `published_vacua_catalog.py` stores only verbatim decimal/rational invariants transcribed from primary arXiv PDFs (`1912.10047v2`, `2107.09064v3`, `2406.13751v2`, `2612.06295v1`). `fabricated_proxy_spectrum_used = false` is enforced structurally by `verdict.py`.

## 2. Numerical Methods (120-Digit `mpmath`)
All Pillar 1, 2, and 4 calculations execute at `mp.mp.dps = 120` with exact rational/decimal parsing:
- **Charge Conventions (`pillar1_vacuum_reaudit.py`):** Covering-space D3 tadpole $Q_O^{\rm cov} = 2 + h^{1,1} + h^{2,1}$ (where one $\overline{\mathrm{D3}}$ carries $-2$ units and $Q_{\rm flux}^{\rm cov} = -\vec{M}\cdot\vec{K}$), with Gauss's law $Q_{\rm flux}^{\rm cov} + Q_{\rm bundle}^{\rm cov} + 2 N_{\rm D3} - 2 p_{\overline{\rm D3}} = Q_O^{\rm cov}$ and $Q_{\rm rem}^{\rm cov} = Q_O^{\rm cov} + 2 p_{\overline{\rm D3}} - Q_{\rm flux}^{\rm cov} - Q_{\rm bundle}^{\rm cov}$. Quotient-space charges ($Q_O^{\rm quot} = Q_O^{\rm cov}/2$) are stored explicitly alongside covering-space charges for `DKMMR21`/`DKMM19`.
- **Throat Warping & Singular-Bulk (`pillar1_vacuum_reaudit.py`):**
  - Conifold modulus prediction (`MMNS24` Eq. 3.11): $\langle |z_{\rm cf}| \rangle = (2\pi)^{-1} \exp(-2\pi K' / (g_s M n_{\rm cf}))$ with $n_{\rm cf} = 2$, $Q_{\rm throat}^{\rm cov} = M K'$.
  - Warping control: $\mathcal{V}_E^{2/3} / Q_O^{\rm cov} = 1 / g^X_{N=1}$, $\mathcal{V}_E^{2/3} / Q_{\rm throat}^{\rm cov}$, and `GHJ20` (`2009.03914v3`) Eq. (4.2) $g_s M^2 \tau_{E,{\rm retain}} / \mathcal{V}_E^{2/3}$ evaluated for both $c_D = 1$ (ED3) and $c_D = 6$ ($SO(8)$ gaugino condensation).
  - Conifold stability: `KPV` ($M > 12$), `KS SUGRA` ($g_s M \ge 1$), and `BDGL` (`1809.06861v4`, Eq. 3.3) $g_s M^2 \ge 46.1$ (and $6.8^2 = 46.24$).
- **Cosmology & Axiverse (`pillar2_axiverse_cosmology.py`):**
  - Physical scales use $M_P = 2.43536 \times 10^{18}\,\text{GeV}$ and $\hbar c = 1.973269804 \times 10^{-10}\,\text{GeV}\cdot\mu\text{m}$.
  - For dS vacua: $H_{\rm dS} = \sqrt{V_0 / 3}\,M_P$, $m_{\min} = (m_{\min}/H_{\rm dS})\,H_{\rm dS}$, exact $m_{3/2} = H_{\rm dS}/\sqrt{\Xi - 1}$ where $\Xi = V_{\rm up}/|V_F|$ is published (`CMMNS26` Ex. 2: $\Xi = 1.027$) and conservative bracket $\Xi \in [1.01, 3]$ otherwise.
  - For SUSY AdS vacua (`DKMMR21`, `MMNS24` App. C): exact $m_{3/2} = \sqrt{|V_F|/3}\,M_P$ and KKLT modulus scale $m_{\rm mod} = 2 \ln(|W_0|^{-1})\,m_{3/2}$.
  - Decay constant envelopes use both `CG25` (`2507.12516v1`, Eq. 3.16) $f_{a,I}^{\rm CG25} = M_P / (2\pi \sqrt{\mathcal{V}_E}\,\tau_I^{1/4})$ and diagonal bound $f_{a,I}^{\rm diag} = M_P / (2\pi \sqrt{2}\,\tau_I)$ over published $S_{\min}^{\rm ED3}$ and $S_{\rm retain}$, checked against `MMLMS21` (`2103.06812v2`, Table 1) stellar ($10^{-13}\text{–}10^{-11}\,\text{eV}$, $f_a \ge 10^{12}\,\text{GeV}$) and SMBH ($10^{-21}\text{–}10^{-16}\,\text{eV}$, $f_a \ge 10^{15}\,\text{GeV}$) BHSR windows with bosenova self-interaction cutoffs, Lee-2020 short-range gravity ($\lambda_\Phi \in (38.6, 100]\,\mu\text{m}$ and macroscopic $>100\,\mu\text{m}$), $30\,\text{TeV}$ CMP floor, and $\Delta N_{\rm eff} < 0.17$.
- **Chiral SM Audit (`pillar3_chiral_sm_audit.py`):** Combinatorial audit of all `5` integer partitions of `4` orientifold D7 pairs on smooth $O7^-$ planes (`Jain` `2610.28730v2`), exact $Q_{\rm rem}^{\rm cov}$ vs minimum fractional D3 quiver charge `6`, rigid-divisor surplus (`n_rigid_active - h11`) and $PSO(8)$ compensator rigidity ($H^0(D_0, \mathrm{ad}\,P) = 0$), and $h^{1,1}_-$ vs `BMP07` (`0711.3389v2`).
- **Pinned `W26-1` Link-1 EFT Gate (`pillar4_link1_scoring.py`):** Verifies SHA-256 digests of all `7` read-only vendored files under `inputs/pinned_w26_1/`, loads `uv_eft_gate.py` in isolation without colliding with track `verdict.py`, verifies live 3-outcome calibration (`ADMISSIBLE`, `REJECT_COUPLED_SDP`, `REJECT_SINGLE_CHANNEL`), and scores weakly-coupled Type IIB closed-string EFTs at $M_s = g_s^{1/4} M_P / \sqrt{4\pi \mathcal{V}_E}$, $M_{\rm KK}^{\rm bulk} = M_P / (\sqrt{4\pi} \mathcal{V}_E^{2/3})$, and warped $m_{\rm wKK}$.

## 3. Independent Verification & Artifact Inventory
- **`crosscheck_independent.py` (Task V1A):** AST-enforced zero local imports (stdlib + `sympy` + 120-digit `mpmath` only); recomputes `16` invariants across Pillars 1–4 directly from raw published numbers (`16/16` pass, `max_rel_err = 0.00e+00 <= 1e-9`).
- **`lean/Wave28TrackB2.lean` & `lean_verify.py` (Task V1B):** Pure-`Init` Lean 4.36.0 (`0` imports beyond `Init`, `0` warnings, `0` axioms on all `16` theorems via `#print axioms`), with `10/10` live failing kernel mutations rejected in temporary workspaces.
- **`make_figures.py` & `reproduce.py` (Task V2):** Generates 300-dpi Arial-only PNG + PDF figures (`pdf.fonttype = 42`, `pdffonts`-verified `Arial-BoldMT` + `ArialMT` CID TrueType only), validates strict RFC-8259 JSON across all `13` JSON files, verifies byte-identical deterministic replay across all `6` result JSONs (`results/p1..p4.json`, `v1a`, `v1b`), and scans all text files for forbidden tokens, user-home paths, and secrets.

## 4. Exact Reproduction Commands
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
export PATH="$HOME/.elan/bin:$PATH"

# Full rebuild (optional; already committed)
nice -n 19 python3 reproduce.py --build

# Deterministic byte-identical verification + Task-0/W26-1 SHA-256 + Lean + Arial + hygiene
nice -n 19 python3 reproduce.py --check

# Full pytest verification suite (zero warnings tolerated)
nice -n 19 pytest -p no:cacheprovider -W error
```
