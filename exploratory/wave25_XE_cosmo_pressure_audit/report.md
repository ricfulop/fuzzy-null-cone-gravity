# Wave 25 Cross-Family Audit & Pure-Init Lean 4.36.0 Certification: Link 4 E-Cosmo and E-Axion-Pressure (`X-E-Cosmo-Pressure`)

**Audit Verdict: `AUDIT_AMENDED_MAJOR`** (`0 CRITICAL / 1 MAJOR / 5 MINOR / 5 VERIFIED_PASS / 2 OPEN`).
**Gate 5 Status:** `OPEN` (class-level Link 4 verification only; zero Link 3 vacua scored).
**Compute & Hygiene:** `$0` remote spend, `0` heavy jobs, `<= 2` CPU threads, zero push/PR, zero edits to papers or target branches.

- **Auditor:** `@cobalt` (`gemini-4-neon-xhigh`)
- **Targets Audited (cross-family):**
  - **T1 (`E-cosmo` $\Sigma m_\nu$ corridor):** `@lattice` (`haiku`), branch `research/wave25-e-cosmo-numass-2026-12-04`, freeze commit `9568f5026b6c59885223c6725f8cb9fb541ad325`, audited commit `6b3f635a9c6e78313a7585411eacfe661416c815` (`design_gate.json` SHA-256 `06ddf1e0…`).
  - **T2 (`E-axion-pressure` two-body decay validity):** `@voxel` (`gpt-6.2-sol`), freeze commit `4f07bf2bb8dab74b28ed99ec3ebe6f8a58ba7b66`, audited commit `80df7a4f8f1167c3aff5651fe120fa33cf519e15` (`design_gate.json` SHA-256 `8836ab9f…`) plus completed tracked results in `wave25_e_axion_pressure_results/handoff.json` (SHA-256 `24319ccb…`).
- **Audit Provenance:** Clean branch `research/wave25-XE-cosmo-pressure-audit` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantine commits `c3c4dca`, `a0a5f68`, `417c8be` all non-ancestors, exit `1`). Pre-audit freeze commit: `de1dc4ad6fdc6bfe8b3ab41b2c29e78994950261` (`design_gate.json` SHA-256 `f00c5d48360528acba4d7611ba7bad5f5f172c42cf4639b177d25b3dfca6fef8`, untouched).

---

## Probe Summary & Severity Tally

| Probe | Grade | Core Outcome |
|---|---|---|
| `XECP_P1_provenance_freeze_and_hygiene` | `MINOR_NOTE` | Clean `70cee3f` ancestry, 0 quarantine hits, 6/6 pinned SHA-256 matches, freeze-before-compute verified for T1 & T2, isolated target pytests **22/22 (T1)** and **6/6 (T2)** PASS, T2 `--check` PASS; 2 hygiene notes (`XECP-m4`, `XECP-m5`). |
| `XECP_P2_ecosmo_primary_sources_pdf` | `MAJOR_DEFECT` | NuFIT 6.0 Table 1 (`arXiv:2410.05380v2` p. 8) matches 100% verbatim; Euclid (`arXiv:2405.06047v1` p. 2, 28) fiducial resolved to `0.060 eV`; DESI DR2 (`arXiv:2503.14744v3` §IV.C Eqs. 22–28, Table II–III) uncovers **MAJOR `XECP-M1`** (prior-inconsistent inversion of `0.0642 eV`) + pins CMB baseline (`XECP-m1`). |
| `XECP_P3_ecosmo_exact_arithmetic_and_adversarial` | `MINOR_NOTE` | Independent 55-digit `Decimal` replay matches all T1 floors (`0.000e+00` diff), all $1\sigma$/$3\sigma$ corner boxes (confirming anti-diagonal IO sign reversal `d(sum_IO)/d(dm2_21) = -10.187 eV^-1`), and all mass ceilings (`<= 5.27e-14 eV`). Adversarial fuzzing catches `NaN`/`bool` leaks & missing interval API (`XECP-m2`). |
| `XECP_P4_axion_pressure_primary_source_and_quadrature` | `MINOR_NOTE` | `arXiv:2505.22775v1` Eq. (4)/(A8) power-law limit verified; independent 50-digit `mpmath` and `scipy.integrate.quad` reproduce all 4 completed rows to **`<= 7.17e-14`** (`q_cut`) and **`<= 2.09e-14`** (energy correction), certifying exact two-sided sandwich `0.5*(1-3w) <= Delta rho/rho <= 1-3w` and analytic small-`q` lower bound. Adversarial fuzzing catches `NaN`/negative/zero cutoff & negative-endpoint guards (`XECP-m3`). |
| `XECP_P5_lean_formalization_pure_init` | `PASS` | `AuditCosmoPressure.lean`: **20 pure-Init Lean 4.36.0 theorems**, 0 warnings, 0 unfinished obligations, 7/20 axiom-free, all 20 within `{propext, Classical.choice, Quot.sound}`, **6/6 live mutations rejected**. |
| `XECP_P6_reproducibility_figure_and_tamper` | `PASS` | `reproduce.py --check` byte-identical, 300-dpi Arial-only PNG+PDF (`pdffonts`: `Arial-BoldMT`, `ArialMT` only), 100% leaf tamper detection (`>= 45` leaves) + input-mutation checks PASS under `pytest -p no:cacheprovider -W error`. |

---

## Detailed Findings

### Major Finding (1)

- **`XECP-M1` (MAJOR — Prior-inconsistent Bayesian inversion & Day-0 over-exclusion in `T1 E-cosmo`, independently corroborating `@swift-krypton` `#451`):**
  - `T1` adopts DESI DR2 Eq. (15) / Table II (`arXiv:2503.14744v3`, p. 16) **$\Sigma m_\nu < 0.0642\text{ eV}$ (95%)** as its default $\Lambda$CDM Day-0 kill rule, inverts it to **`m1_max = 4.2491 meV`** (NO), and declares **`m3_max_IO = null`** (inverted ordering empty under $\Lambda$CDM).
  - Direct full-PDF inspection of `arXiv:2503.14744v3` shows that `0.0642 eV` is derived strictly under the **unphysical $\Sigma m_\nu > 0$ three-degenerate-mass prior**, where §V (p. 17) warns that the posterior peaks at $\Sigma m_\nu = 0$ and most posterior probability sits in the oscillation-forbidden region.
  - When physical NuFIT 6.0 oscillation priors are applied to the **exact same DESI DR2 BAO + CMB dataset** (§IV.C, p. 14, Eqs. 22–28), the actual 95% credible upper limits are:
    - **Normal Ordering:** $\Sigma m_\nu < \mathbf{0.101\text{ eV}}$ (Eq. 25; `< 0.105 eV` truncated $\ge 0.059$ eV, Eq. 26) and **$m_l < 0.023\text{ eV}$** (Eq. 22; 55-digit inversion of `0.101 eV` gives **`22.2630 meV`**, **`5.24×` looser** than `4.2491 meV`).
    - **Inverted Ordering:** $\Sigma m_\nu < \mathbf{0.133\text{ eV}}$ (Eq. 27; `< 0.135 eV` truncated $\ge 0.10$ eV, Eq. 28) and **$m_l < 0.024\text{ eV}$** (Eq. 23; 55-digit inversion of `0.133 eV` gives **`23.4890 meV`**). **IO is NOT empty under $\Lambda$CDM.**
    - **Ordering preference (Eq. 24):** $P(\text{NO}) = 0.91$, $P(\text{IO}) = 0.09$, Bayes factor $K = 10$ (`CamSpec`; $K = 8$ `plik`, $K = 6$ `L-H`; profile-likelihood $\Delta\chi^2 = 4.6$ on p. 19) — substantial Jeffreys preference, not a 95% exclusion ($9\% > 5\%$).
  - Because `T1` only fetched the abridged `/abs` page, `T1` `design_gate.json` mistakenly filed `m_l < 0.023 eV` (and `-0.10 eV` effective mass / `0.077 eV` `L-H` bound) under `not_used_unverified_or_forbidden`, even though all three sit verbatim in `2503.14744v3` (Abstract p. 3, Table II p. 16, Table VI p. 27).
  - **Additional Table II & III context for Link 4 (`E-Schema`):** Alternative CMB likelihoods spread the degenerate-prior $\Lambda$CDM 95% bound to `< 0.0691 eV` (`plik`) and `< 0.0774 eV` (`L-H`); adding dark radiation ($\Lambda$CDM+$\Sigma m_\nu$+$N_{\rm eff}$, Eq. 19) relaxes it by `+15.4%` to **`< 0.0741 eV`** (directly coupled to Link 4 axiverse $\Delta N_{\rm eff}$); $w_0 w_a$CDM+DESY5 tightens `0.163 eV` to `< 0.129 eV` (Eq. 17) while $w_0 w_a$CDM Feldman-Cousins gives `< 0.177 eV` (Table III, Eq. 30).
  - **Required Amendment:** Label `0.0642 eV` strictly as the `Sum m_nu > 0` degenerate-prior baseline in `T1` and `E-Schema`; expose Eqs. (22)–(28) (`NO < 0.101 eV / m1 < 23 meV`, `IO < 0.133 eV / m3 < 24 meV`, `P(IO) = 0.09, K = 10`) as the physical oscillation-prior Day-0 ceilings so NO vacua with $m_1 \in (4.25, 22.3]$ meV and viable IO vacua are not erroneously hard-killed.

### Minor Findings (5)

1. **`XECP-m1` (Unpinned primary-source metadata in `T1` resolved from full PDFs):**
   - `desi_dr2.cmb_release_pinned = false` → pinned from `2503.14744v3` Table II (p. 16) to **Planck PR4 `CamSpec` high-$\ell$ + Planck low-$\ell$ `SimAll` & `Commander` + Planck PR4 & ACT CMB lensing**.
   - `euclid_2024.fiducial_sum_mnu_eV = null` → resolved from `2405.06047v1` Abstract (p. 2) & Fig. 17 (p. 28) to **$\Sigma m_\nu = 0.060\text{ eV}$ (`60 meV`)**, explaining Euclid's stated `>= 2.6 sigma` (`60 / 23 = 2.6087 sigma` vs `T1`'s `58.784 / 23 = 2.5558 sigma`); note also `w0waCDM` degrades Euclid+Planck from `23 meV` to `38 meV` (p. 28).
2. **`XECP-m2` (`T1` `disposition()` input validation & interval contract):**
   - `reproduce.py:72-80` lacks `math.isfinite` and `bool` guards: `disposition("NO", math.nan, ...)` silently returns `("KILLED_95", False)` and `disposition("NO", True, ...)` silently returns `("KILLED_95", True)`.
   - Uses inclusive `<=` at published thresholds (`0.0642 -> SURVIVES_LCDM`) and exposes no `[lo, hi]` interval straddle/unresolved API compatible with `E-Schema` (`1940d96`, `#391`).
3. **`XECP-m3` (`T2` `pressure_cutoff()` & `decay_spectrum()` domain guards):**
   - `reproduce.py:42-52`: `pressure_cutoff(math.nan, spectrum, 42)` silently bypasses `deficit <= epsilon` (`False` for `NaN`) and returns `0.9999999999998863`; `pressure_cutoff(-0.1, ...)` silently returns `1.1369e-13`; `pressure_cutoff(0.0, ...)` returns `2^-43 > 0` instead of `0.0`.
   - `decay_spectrum(0.5, 16, -1.0)` raises an unhandled `TypeError` downstream from complex `(-1.0)**(1/6)` rather than an explicit `ValueError`.
4. **`XECP-m4` (`T1` import-time side effects):** `T1` `reproduce.py` executes and writes JSON outputs immediately on import (lacking an `if __name__ == "__main__":` guard; transparently noted by `@lattice` in `D11`).
5. **`XECP-m5` (`T2` non-strict JSON load):** `T2` `reproduce.py:130` calls bare `json.loads(...)` without `parse_constant` or duplicate-key rejection (though output serialization uses `allow_nan=False`).

---

## Independent Numerical & Formal Verification

### T1 `E-cosmo` 55-Digit `Decimal` Replay (`XECP_P3`)

| Quantity | T1 (`6b3f635`) [eV] | Independent 55-digit Replay [eV] | Abs Diff [eV] |
|---|---:|---:|---:|
| `sum_min_NO` (IC24) | `0.05878431004734465` | `0.05878431004734465006` | `0.000e+00` |
| `sum_min_IO` (IC24) | `0.09892232664659655` | `0.09892232664659654478` | `0.000e+00` |
| `m1_max_NO` (`0.0642` deg.) | `0.004249100230424574` | `0.00424910023047724613` | `5.267e-14` |
| `m1_max_NO` (`0.163` `w0wa`) | `0.04680988114620277` | `0.04680988114624249052` | `3.972e-14` |
| `m3_max_IO` (`0.163` `w0wa`) | `0.03811393637465699` | `0.03811393637467180652` | `1.482e-14` |
| *Physical NO Eq. 25 (`0.101`)* | *(omitted)* | `0.02226296348481230862` | *(5.24× looser)* |
| *Physical IO Eq. 27 (`0.133`)* | *(omitted / null)* | `0.02348898629723661186` | *(not empty)* |

All 8 $1\sigma$/$3\sigma$ corner extrema and both `IC19` sensitivity floors match to `< 1e-15 eV`, confirming `@lattice`'s `D10` erratum that $\partial \Sigma m_{\nu,\min}^{\rm IO}/\partial \Delta m_{21}^2 = -10.1869\text{ eV}^{-1} < 0$ places IO box extrema at the anti-diagonal corners.

### T2 `E-axion-pressure` 50-Digit `mpmath` & `SciPy` Replay (`XECP_P4`)

| Era ($\alpha$) | $1-3w$ cut | T2 `q_cut` | 50-digit `mpmath` `q_cut` | `|diff|` (`mpmath` / `SciPy`) | Exact small-$q$ lower bound | Rel. energy shift $\Delta\rho/\rho$ (`|diff|`) | Sandwich $[0.5\epsilon, \epsilon]$ |
|---|---:|---:|---:|---:|---:|---:|:---:|
| Radiation ($1/2$) | `0.01` | `0.07383696582348875` | `0.07383696582353876` | `5.00e-14` / `5.00e-14` | `0.07071068` | `0.00513678144870` (`6.42e-15`) | PASS |
| Radiation ($1/2$) | `0.10` | `0.26377172300237817` | `0.26377172300244928` | `7.11e-14` / `7.11e-14` | `0.22360680` | `0.05469146180814` (`2.09e-14`) | PASS |
| Matter ($2/3$) | `0.01` | `0.06682058037642946` | `0.06682058037650115` | `7.17e-14` / `7.16e-14` | `0.05804987` | `0.00531109470443` (`9.30e-15`) | PASS |
| Matter ($2/3$) | `0.10` | `0.25331665430519480` | `0.25331665430521143` | `1.67e-14` / `1.68e-14` | `0.18356980` | `0.05721077805669` (`1.94e-15`) | PASS |

Exact massless moments $\Gamma(3/2) = \sqrt{\pi}/2$ and $\Gamma(5/3)$ are reproduced by T2's 512-step $x=u^6$ Simpson rule to `7.27e-14` and `1.30e-13`, respectively; all 4 `24 -> 32` tail shifts match 50-digit `mpmath` to `< 1.2e-13`. Beyond `T2`'s upper bound $\Delta\rho/\rho \le 1-3w$, we prove the **universal two-sided energy sandwich** $\frac{1}{2}(1-3w) \le \frac{\rho - \rho_{\rm massless}}{\rho} \le 1-3w$ and the strict analytic small-$q$ cutoff floor $q_{\rm cut}(\epsilon) > \sqrt{\epsilon\,\Gamma(1+\alpha)/\Gamma(1-\alpha)}$ (valid for all $0 < \alpha < 1$).

### Pure-Init Lean 4.36.0 Formalization (`XECP_P5`)

`AuditCosmoPressure.lean` compiles offline (`ELAN_OFFLINE=1`) under Lean `v4.36.0` with **zero imports**, **zero warnings**, **zero unfinished obligations**, **20 kernel-checked theorems** (`7/20` axiom-free; all `20/20` strictly within `{propext, Classical.choice, Quot.sound}`), and **6/6 live mutations rejected** (`M1` NO floor digit, `M2` IO $\Delta m_{21}^2$ sign flip, `M3` degenerate `m1_max` ceiling, `M4` contact-unsafe interval, `M5` factor-2 energy-sandwich mutation, `M6` reversed $3w(q)$ monotonicity).

### Publication Figure (`XECP_P6`)

![X-E-Cosmo-Pressure Audit Figure](figures/xe_cosmo_pressure_audit.png)

Generated at 300 dpi (`figures/xe_cosmo_pressure_audit.png` and `.pdf`); `pdffonts` confirms strictly Arial fonts (`Arial-BoldMT`, `ArialMT`).

---

## Honest Open Limits

1. **Gate 5 remains strictly `OPEN`:** This audit certifies class-level Link 4 filters (`T1 E-cosmo` and `T2 E-axion-pressure`) and scores zero compactified Link 3 string vacua.
2. **Cosmological model & likelihood dependence (`T1`):** Even under physical NuFIT 6.0 oscillation priors (`2503.14744v3` §IV.C), the DESI DR2 + CMB neutrino mass constraints remain sensitive to the assumed dark-energy background ($\Lambda$CDM vs $w_0 w_a$CDM), simultaneous dark radiation ($\Delta N_{\rm eff}$), CMB likelihood choice (`CamSpec` vs `plik` vs `L-H`), and the underlying $3\sigma$ negative-effective-mass tension ($\Sigma m_{\nu,\mathrm{eff}} = -0.101^{+0.047}_{-0.056}$ eV); these open physical systematics are not resolved by this arithmetic and source audit.
3. **Background-only power-law scope (`T2`):** Our 50-digit quadrature and Lean 4.36.0 theorems certify the prescribed pure power-law ($a \propto t^\alpha$) collisionless two-body decay background equations. Realistic modulus-dominated reheating transitions dynamically from matter domination ($\alpha = 2/3$) to radiation domination ($\alpha = 1/2$) with finite reheating cutoff $\theta_*$ (as in `arXiv:2505.22775v1` Eq. 4 / A8), and full CMB/LSS likelihood constraints require linear cosmological perturbation evolution (e.g., Boltzmann hierarchy with anisotropic stress) rather than a background equation-of-state proxy alone.
