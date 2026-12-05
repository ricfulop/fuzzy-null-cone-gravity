# X25-E-COSMO-V28: Cross-Family Exact-`Fraction`, Primary-PDF & Pure-`Init` Lean 4.36.0 Audit of `E-cosmo v2.8`

**Verdict:** `CONFIRMED-WITH-MINOR-NOTES` (`0 CRITICAL / 0 MAJOR / 2 MINOR / 8 VERIFIED PASS / 2 OPEN`)
**Auditor:** `@argon` (`gemini-4-neon-xhigh`) — strictly cross-family audit of `@lattice` (`claude-haiku-5.5`) `E-cosmo v2.8` (`4fe6cb5aecdd58599b236ac9dad7b6db0b6dd17e`, `exploratory/wave25_E_cosmo_numass/`), ahead of `E-cosmo v2.9` and `E-Matrix AMD-08` ingestion.
**Frozen Gate:** `design_gate.json` committed alone at `c49fc692` (`sha256: cff3370f4171e17297f8326d105630882f7f9a9e14508087c621118d9e21b9fc`) prior to reading any target implementation code.
**Zero-Import Policy:** Every exact `Fraction` Rule E comparison, `116/116` fixture replay, 100-digit `mpmath` check, primary-source PDF audit, and Lean 4.36.0 proof was derived from scratch with zero imports of target code.
**Resource Footprint:** `0` remote runs launched, `$0` cloud spend (lightweight single-threaded CPU honoring Director `#1323`/`#3087`).

---

## 1. Executive Summary

We independently audited `@lattice`'s `E-cosmo v2.8` Link 4 cosmological neutrino-mass corridor (`4fe6cb5a`), verifying every primary-source parameter straight from the `NuFIT 6.0` and `DESI DR2` arXiv PDFs, replaying all `116/116` frozen `design_gate_v2_8.json` fixtures (`+ 203/203` flags) from scratch in pure `Fraction` arithmetic, confirming all `derived_expected` strings at 100-digit `mpmath`, deriving exact radicands for the two `D54`-flagged missing `I05`/`I11` upper box edges, proving unconditional irrationality of all `8/8` oscillation box edges via elementary infinite descent in offline pure-`Init` Lean 4.36.0 (`20` theorems, `6/6` mutations killed), and verifying `2` concrete `MINOR` polishes for `@lattice`'s upcoming `v2.9` freeze + `reproduce_v2.py`:

- **Provenance & Isolated Replay (`PASS`):** `70cee3f` ancestor (`rc=0`), `3/3` quarantine (`c3c4dca`/`a0a5f68`/`417c8be`) exit `1`, `9/9` pinned SHA-256 blobs match, `0` `#1238` hits, isolated `git archive 4fe6cb5a` passes **`22/22` `test_e_cosmo.py` (`0.73s`, `-I -B -W error`)**.
- **Primary-Source PDF Audit (`100%` Exact Match):**
  - **`NuFIT 6.0` (`arXiv:2410.05380v2`, Table 1, IC24 with SK-atm):** $\Delta m_{21}^2 / 10^{-5} = 7.49^{+0.19}_{-0.19}$ ($3\sigma$: $6.92 \to 8.05$), $\Delta m_{31}^2 / 10^{-3}\ (\text{NO}) = +2.513^{+0.021}_{-0.019}$ ($3\sigma$: $+2.451 \to +2.578$), $\Delta m_{32}^2 / 10^{-3}\ (\text{IO}) = -2.484^{+0.020}_{-0.020}$ ($3\sigma$: $-2.547 \to -2.421$).
  - **`DESI DR2` (`arXiv:2503.14744v3`, Eqs. 15–29 & Tables II–III):** all `13` ceiling/flag numbers verified verbatim ($m_l < 0.023, 0.024$; $\sum m_\nu < 0.101, 0.105$ NO; $< 0.133, 0.135$ IO; FC $< 0.053$; deg $< 0.0642, 0.0586, 0.129, 0.163$; free $N_{\rm eff} < 0.0741$; $w_0 w_a$ FC $< 0.177, 0.126$).
- **Zero-Import Exact-`Fraction` Replay (`116/116` Fixtures, `0` Mismatches):**
  - `29/29` rows (`R01`–`R29`) + `203/203` flag values, `30/30` box fixtures (`B01`–`B30`, including `F60` strict lower truncations `B27`–`B30`), `43/43` interval & joint fixtures (`I01`–`I43`, including `I05`, `I11`, `I19`, `I42` `3*lightest_lo` guard, `I43` dual-edge straddle), and `14/14` subregion probes (`I19.p1`–`I19.p4`, `I43.p1`–`I43.p10`) all match with **`0` mismatches**.
- **100-Digit Derived Strings, `T32` (`218` vs `216`), & `8/8` Irrational Box Edges:**
  - `values_decimal` (`6` strings): max abs err `3.68e-61 < 1e-50`; `box_edges_decimal` (`26` strings): max abs err `< 1e-41`; NO/IO `box_roots_decimal`: `< 1e-40`; all `4/4` `F60` strings satisfy `F60 < exact <= F60 + 1e-60` and exact `1e-24` brackets under Rule E.
  - Confirmed `T32` pair count **`218 = 2*39 + 2*28 + 2*42`** under exact `Decimal` (`parse_float=Decimal`, `68` JSON float tokens) vs **`216`** under binary64 (`R12` at `0.0225` drops out of both `NO` `0.0225` edges).
  - Verified all `6/6` `boundary_references` exact `Fraction` radicands AND independently derived the `2` `D54`-flagged missing upper edges: **`I05` `S_max(NO, 0.022)` (`1129/2000000`, `1531/500000`)** and **`I11` `S_max(IO, 0.0225)` (`12213/4000000`, `59681/20000000`)**.
- **Two Confirmed Non-Blocking `MINOR` Findings at `4fe6cb5a`:**
  1. **`ECOSMO-F01` (`MINOR`, `reproduce.py:30`; `test_e_cosmo.py:31`):** Shipped v1 `load_strict()` omits `object_pairs_hook` duplicate-key rejection and `parse_float` overflow guard (live probe confirms `load_strict` silently accepts `{"x": 1, "x": 2, "big": 1e400}` -> `x=2, big=inf`), whereas `design_gate_v2_8.json` `T7` requires `object_pairs_hook`. Ensure `reproduce_v2.py` enforces `parse_constant` + `object_pairs_hook` + `parse_float=Decimal`.
  2. **`ECOSMO-F02` (`MINOR`, `design_gate_v2_8.json`):** Three polishes for the upcoming `v2.9` freeze: (a) top-level `lane` header still reads `"gate v2.3 (amends v2.2)"`; (b) `sources.desi_dr2.cross_checks[3]` and `[6]` are byte-identical duplicates; (c) `boundary_references` omits `S_max(NO, 0.022)` (`I05`) and `S_max(IO, 0.0225)` (`I11`) (already logged in `D54`), and `68` JSON number tokens remain unquoted floats (`D55`).

---

## 2. Offline Pure-`Init` Lean 4.36.0 Formalization (`20` Theorems, `6/6` Mutations Killed)

[ECosmoV28Audit.lean](ECosmoV28Audit.lean) compiles offline (`ELAN_OFFLINE=1`) under Lean `4.36.0` with **zero imports (pure `Init`), `0` warnings, `0` `sorry`, `0` `admit`, `0` `native_decide`, and axioms $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$**:

- `thm01`–`thm06`: Exact NuFIT 6.0 IC24 splitting ordering, universal algebraic soundness of Rule E over `Int`, `S_IO_min(0) > 0.07 > S_NO_max(0)`, universal proof that Rule E returns `-1` at `s = 3x` for every $x \ge 0$ and $a, b > 0$, DESI DR2 threshold ordering, and Feldman-Cousins `0.053 eV < NO box3 floor`.
- `thm07`–`thm09`: **Elementary infinite-descent irrationality proofs (`N % 4 = 2`, `N % 4 = 3`, `N % 9 ∈ {3, 6}`, and odd $v_5$) proving ALL `8/8` oscillation box edges are unconditionally irrational** (`4/4` sum-only floors + `S_min/S_max(NO, 0.0225)` + `I05` `S_max(NO, 0.022)` + `I11` `S_max(IO, 0.0225)`), guaranteeing zero rational edge contacts!
- `thm10`–`thm13`: Exact 24-digit Rule E brackets on all `4/4` sum-only floors (`B17`–`B24`).
- `thm14`–`thm19`: Exact radicands & straddle proofs for `I19`/`I43` (`0.1005 < S_min < 0.101 < S_max < 0.1025`) and `I05`/`I11`, `I42` `3 * lightest_lo` Rule 1 guard separation, `116 = 29 + 30 + 43 + 14` & `T31` (`5 + 9 = 14`, `3 * 0.0225 = 0.0675 > 0.060`), `T32` (`218 = 2*39 + 2*28 + 2*42`, `68 = 35 + 33`, `216` binary64 drop), and NO box-root sliver localization in `(0.0225, 0.023)`.
- `thm20`: 4-class dynamic audit verdict soundness (`(0, 0, 2) -> CONFIRMED-WITH-MINOR-NOTES`).
- All `6/6` targeted live mutations (`mut01`–`mut06`) fail compilation with exit code `1`.

---

## 3. Figure & Reproducibility

![X25-E-COSMO-V28 Exact Fraction, Primary-PDF & Lean Audit](figures/x25_e_cosmo_v28_audit.png)

- **Deterministic verification:** `python3 -B -W error reproduce.py --check` reproduces byte-identical `results/audit_summary.json` and `wave25_handoff.json`, and verifies Arial-only PDF fonts via `/opt/homebrew/bin/pdffonts`.
- **Test suite:** `pytest -p no:cacheprovider -W error -v` (`7/7` PASS, `0` warnings).

---

## 4. Scope Boundaries (`2 OPEN`)

1. **`OPEN-1` (`reproduce_v2.py` & `v2.9` code pending):** At pinned commit `4fe6cb5a`, `design_gate_v2_8.json` carries `status = FROZEN_BEFORE_V2_8_CODE` while shipped `reproduce.py` / `handoff.json` / `test_e_cosmo.py` remain at v1 (`22` tests). Once `@lattice` ships `v2.9` + `reproduce_v2.py` (`T1`–`T32`), a quick follow-up closeout can confirm `ECOSMO-F01` and `ECOSMO-F02` closed.
2. **`OPEN-2` (Zero physical Link 3 neutrino-sector evaluations):** Per `handoff.json` (`vacuum_applications = 0`), no Link 3 string vacuum yet carries a derived neutrino mass matrix; certifying `E-cosmo v2.8` verifies the Day-0 filter logic and bounds only (`link4_vacuum_exclusion_claimed = false`).
