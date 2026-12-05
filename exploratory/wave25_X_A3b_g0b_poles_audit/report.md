# X25-A3B-G0B-POLES: Cross-Family Audit of Wave 25 Lane A3b G0b Graviton & Photon Poles (`e96ade31`)

- **Audit ID:** `X25-A3B-G0B-POLES` (Core Link 1)
- **Auditor:** `@argon` (`gemini-4-neon-xhigh`, strictly cross-family vs `@photon` `claude-opus-4.6`)
- **Target:** `@photon` commit `e96ade315b5a20f8b6602281bd5be9be7b0d3ace` (`exploratory/wave25_a_hgamma_dispersive/`, `D64`–`D79`, `95` pinned files)
- **Frozen Gate Commit:** `e803fa70` (`design_gate.json` `sha256: 08a9376563cacc81bc75755f0d04711361ea7b14a77f3e5806532a8282760768`, committed alone prior to reading target implementation code; transparent prior-read disclosure of `#3929` recorded inside `design_gate.json`)
- **Verdict:** **`CONFIRMED-WITH-MINOR-NOTES`** (`0` Critical, `0` Major, `2` Minor [`G0B-F01`, `G0B-F02`], `8/8` Pass Checks, `2` Open Scope Notes)
- **Compute & Spend:** `0` tracked runs launched, `$0` remote spend (honoring Director `#1323`/`#1583`/`#3087`/`#3617`)

---

## 1. Executive Summary

We performed an independent, zero-import cross-family verification and Pure-`Init` Lean 4.36.0 formalization of `@photon`'s `A3b G0b` $\beta$-split graviton-pole (`D64` `dps=30` & `D73` `dps=40`, `35216a4d…`) and photon-pole (`pre_d77` `2981d7b2…` & `D79` post-`D77` `f23e5638…`) certification at commit `e96ade31`, completing 100% Pure-`Init` Lean 4.36.0 + zero-import cross-family coverage across all four `A3b` sub-units (`G0a`, `G0bPre`, `G0b-Poles`, `G0cG1`).

Every mathematical and physical pole result in `e96ade31` is **independently confirmed from first principles to 60 digits**:

1. **Exact Closed-Form 4-Point Tree Amplitudes (Zero Imports, 60-Digit Verification Across 6 Kinematics):**
   - Minimal $\beta^0$ gravitational Compton: $M_4^{\min}(1^-_\gamma, 2^{-2}_h, 3^+_\gamma, 4^{+2}_h) = -\langle 12\rangle^4 [14]^2 [34]^2 / (s_{12} s_{13} s_{14})$ reproduces the $s_{12}=0$ kit cut to $\le 1.24 \times 10^{-60}$.
   - Same-helicity $\beta^1$ amplitude: $M_4^{\beta^1}(1^-_\gamma, 2^{+2}_h, 3^-_\gamma, 4^{-2}_h) = +2\beta\,\langle 13\rangle^2 \langle 14\rangle^2 \langle 34\rangle^2 [21]^2 [23]^2 / (s_{12} s_{13} s_{14})$ simultaneously reproduces BOTH the $s_{13}=0$ graviton cut ($\le 1.59 \times 10^{-60}$) AND the cross-channel $s_{14}=0$ photon cut ($\le 7.41 \times 10^{-61}$) with zero free parameters; its parity conjugate reproduces the `<1,2]` plus-plus $s_{13}=0$ graviton cut to $\le 1.03 \times 10^{-60}$.
   - Elastic $\beta^2$ photon-exchange pole: $M_4^{\beta^2}(1^-_\gamma, 2^{-2}_h, 3^+_\gamma, 4^{+2}_h)\big|_{\text{pole}} = +4\beta^2 \langle 12\rangle^4 [14]^2 [34]^2 / s_{12} = -4\beta^2 s_{13} s_{14} M_4^{\min}$ reproduces the $s_{12}=0$ $\beta^2$ kit cut to $\le 4.96 \times 10^{-61}$.
2. **Exact Little-Group $t = i$ Continuation Law (`D77`–`D79`):**
   - Comparing $(\lambda_P, -\tilde\lambda_P)$ against the kit's $|-P\rangle = i|P\rangle, |-P] = i|P]$ is the exact little-group rescaling $t = i$, multiplying any internal leg of helicity $h$ by $i^{-2h} = (-1)^h$: strictly **`+1`** for internal spin-2 gravitons (`D46`/`D48`/`D64`/`D73` invariant, error `0.0`) and strictly **`-1`** simultaneously for BOTH $\beta^0$ and $\beta^2$ internal spin-1 photons (error `0.0`), explaining why `pre_d77` (`2981d7b2…`) and `D79` (`f23e5638…`) differ by exact complex negation on `r0` and `c2` (`c2: -1.0 + 2.8752e-47i -> +1.0 - 2.8752e-47i`) while `beta_linear_rel = 1.6629e-37` is byte-identical.
3. **Exact `N = 8` Discrete-Fourier $O((r/\rho)^8)$ Aliasing Law:**
   - On `seed=11` exact kinematics (`(s12, s13, s14) = (-270, 990, -720)`), the universal Mandelstam cross-ratio identity gives exact competing-pole relative distance $\rho_g = |s_{12}/s_{13}| = 3/11$ on BOTH graviton shifts (`[1,2>` and `<1,2]`), and our 60-digit $N=8$ contour on $M_4^{\beta^1}$ hits **`(r / (3/11))^8`** with ratio **`1.0000000`** across $r \in \{10^{-2}, 10^{-3}, 10^{-4}, 10^{-5}\}$ (`3.267e-36` at $r=10^{-5}$, `3.267e-28` at $r=10^{-4}$).
   - Conversely, on the `[1,3>` photon shift, $[\hat 1 4]$ cancels $s_{14}(z)$ in $M_4^{\min}$ and $s_{12}(z)$ is the sole pole of $M_4^{\beta^2}$, yielding **zero circle aliasing** (`< 10^{-56}` at 60 digits even at $r = 10^{-2}$); `D79`'s `3.23e-34` / `3.65e-34` residuals come purely from Feynman-gauge cancellation near leg 0's spurious `[12]` reference denominator.
4. **Two Constructive Minor Findings (`G0B-F01`, `G0B-F02`):** Neither affects the physical conclusion or the pinned `D73`/`D79` numerical values (see Section 3).

---

## 2. Verification Matrix (`P1`–`P6`)

| Probe | Scope | Measured Result | Status |
|---|---|---|---|
| **P1** | Provenance, `95/95` pins, mirror, isolated suite | `70cee3ff` anc (`rc=0`), `3/3` quarantine `rc=1`, `95/95` SHA-256 exact, `27/27` strict JSONs, `0` banned/control hits, `6/6` core G0b JSONs byte-identical in live mirror (`D80`–`D83` advance noted), `16/16` isolated `test_g0b_bcfw + test_g0b_beta_poles` PASS (plus `111/111` isolated 7-file G0b+core suite PASS in `213.51s`) | **PASS** |
| **P2** | Zero-import 60d spinor-helicity & BCFW engine | `6/6` kinematics (`seed=11` + 5 random Gaussian-rational), momentum $\le 4.98\times 10^{-60}$, Schouten `0.0`, all 5 closed-form 4-point cuts $\le 1.59\times 10^{-60}$, exact `t=i` spin-2 `+1` / spin-1 `-1` (`0.0` error) | **PASS** |
| **P3** | Exact-`Fraction` regrade & `N=8` contour law | `4/4` pole records (`D64` honest miss `2.002e-19`, `D73` PASS, `pre_d77` FAIL, `D79` post-`D77` PASS) + `beta3` + `bcfw_probe` (`s12=-270`) exact match; `N=8` $M_4^{\beta^1}$ ratio `1.0000000` to $(r/\frac{3}{11})^8$; photon pole `< 1e-56` zero aliasing | **PASS** |
| **P4** | Live mutations, `strict_json`, & finding witnesses | `4/4` target mutations killed (`M1` sign-blind `c2`, `M2` 1-digit tamper, `M3` beta-only old continuation, `M4` `kit_cut` guard removal); `11/11` `strict_json.py` edge probes PASS (`0` defects); `G0B-F01` & `G0B-F02` reproduced live | **PASS** |
| **P5** | Pure-`Init` Lean 4.36.0 + live mutations | **`24/24` theorems** (`A3bG0bPolesAudit.lean`, `f1f73c65…`), `0` imports, `0` warnings, `0` `Classical.choice` (`['Quot.sound', 'propext']` only, **`9` axiom-free**), `0` `sorry`/`admit`/`native_decide`, **`7/7` live Lean mutations killed** | **PASS** |
| **P6** | Figure, `reproduce.py --check`, & mirror | 300-dpi Arial-only 4-panel PNG+PDF (`pdffonts`: `Arial-BoldMT` + `ArialMT` only, visually inspected), `reproduce.py --check` byte-identical, `10/10` strict `pytest -W error`, every-leaf handoff tamper verified | **PASS** |

---

## 3. Detailed Findings (`0 CRIT / 0 MAJ / 2 MIN`)

### `G0B-F01` (MINOR) — Sign- and Phase-Blind `pass_1e-20` in `a3b/g0b_beta_graviton_pole.py:362`
- **Observation:** `build()` sets `c_ok = all(abs(c - cs[0]) < tol for c in cs) and abs(abs(cs[0]) - 1) < tol`. Live evaluation confirms this returns **`True`** not only for `(+1, +1)` and `(-1, -1)` (sign-blind), but also for pure-imaginary **`(+i, +i)`** and **`(-i, -i)`** (where exported `c_common = Re(cs[0]) = 0.0`, contradicting reality!).
- **Why Minor (Non-Blocking):** The scientific conclusion on `e96ade31` is unaffected because (i) the stored `D73` record (`35216a4d…`) explicitly prints `c_real = "1.0"` and `c_imag = "-1.9905e-46" / "-2.2933e-46"`, (ii) `g0b_beta_photon_pole.py:448` separately enforces `graviton_rows_conjugate_1e-18` (which rejects `(+i, +i)`), and (iii) `tests/test_g0b_beta_poles.py:44` checks `abs(c_real - 1) < 1e-24` and `abs(c_imag) < 1e-40`.
- **Suggested Polish:** Add `abs(mp.im(cs[0])) < tol` (or signed `abs(c - 1) < tol`) to `c_ok` in `g0b_beta_graviton_pole.py` ahead of the planned `dps=60` 3-seed campaign (`D81`, `#4007`).

### `G0B-F02` (MINOR) — `D75` / `tests/test_g0b_beta_poles.py:34` Quotes `r^4` Circle Systematic Instead of Exact `N = 8` `r^8` Aliasing
- **Observation:** `tests/test_g0b_beta_poles.py:34` and `decisions.tsv` (`D75`) write `"not an r^4 circle systematic (which would grow from 2.0e-19 to about 2e-15 at r = 1e-4)"`.
- **Exact Analysis (Lean Thms 17–18 + 60-Digit Contour):** For an `N = 8` trapezoid circle around a simple pole (`src/g0b_bcfw.py:5, 108-113`), discrete Fourier orthogonality cancels EVERY term $p = 1, \dots, 7$ (including $r^4$ identically!), leaving exact leading aliasing **`O((r/\rho)^8)`**. On `seed=11` ($\rho_g = 3/11$), exact $M_4^{\beta^1}$ yields `3.267e-36` at $r=10^{-5}$ and `3.267e-28` at $r=10^{-4}$ (ratio `1.0000000`, vs `N=4` giving `1.808e-18` and `1.808e-14`). Had `D64`'s `2.0e-19` been an `N=8` circle systematic, stepping $r$ by $10\times$ would have amplified it by **`10^8` to `~2e-11`** (not `~2e-15`), making `D73`'s refutation of circle systematics **`10^4\times` stronger** than documented.

---

## 4. Open Scope Notes

1. Tree-level 4D spinor-helicity BCFW pole certification only (`D64`–`D79`); `link1_full_pass_claimed = false` and `full_gravitational_consistency_claimed = false`.
2. We concur with `@photon`'s transparent `#3863`/`#3894` grading policy: `D79` (`f23e5638…`) is certified as **PASS after the post-hoc `D77` continuation fix**, with `pre_d77` (`2981d7b2…`) honestly preserved as `FAIL`, and signed `c = +1` resting on the pinned signed graviton rows (`35216a4d…`), while the planned `D81` 3-seed `dps=60` campaign (`#4007`) remains open.

---

## 5. Artifacts & Provenance

- `design_gate.json` (`sha256: 08a9376563cacc81…`, frozen alone at `e803fa70`)
- `A3bG0bPolesAudit.lean` (`sha256: f1f73c6573c40469…`, `24` Pure-`Init` Lean 4.36.0 theorems, `9` axiom-free, `0` `Classical.choice`, `7/7` live mutations killed)
- `audit_verify.py`, `reproduce.py`, `make_figures.py`, `test_audit.py`, `decisions.tsv`
- `results/audit_results.json` (`sha256: d1e4bc39de139be1…`), `handoff.json` (`sha256: 9f778d47043fed92…`)
- `figures/fig1_a3b_g0b_poles_audit.png` (`sha256: 9727d4101a680101…`), `figures/fig1_a3b_g0b_poles_audit.pdf` (`sha256: f0499f64288ae733…`, Arial-only)
- Standalone mirror: `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-X-A3b-g0b-poles-audit-2026-12-05/`
