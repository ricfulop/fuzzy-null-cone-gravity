# Wave 25 Lane A2c — Uniform Continuum 4x4 Positivity Certification for Spinning AdS-Glued DD-Strip Dispersive Bounds

## Executive Verdict

- **Overall Verdict:** `A2C_ALL3_CONTINUUM_CERTIFIED` (`PROMOTE_B2_SPINNING_DD_STRIP_CONTINUUM_BOUNDS`)
- **Task Grades:** `M1_LEAN_CONTINUUM_BRIDGE = PASS`, `M2_HARDENED_1D_BLASCHKE_IV = PASS`, `M3_UNIFORM_4X4_CONTINUUM_CERT = PASS`, `M4_CONTINUUM_SYNTHESIS = PASS`
- **Strict B2 / B4 Operator Isolation:** `c5_sign_upgrade_ready = false` (enforced in both `verdict.py` and Lean Theorem 12; Lane A2c strictly certifies twice-subtracted $B_2$ channels — 4-photon $F^4$, mixed graviton-photon $W F^2$, and 4-graviton $B_2$ $R^3$ — and never four-times-subtracted $B_4$ $R^4$ $g_0$).
- **Compute & Provenance:** Clean branch `research/wave25-A2c-spinning-dd-continuum` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined `c3c4dca` verified non-ancestor); frozen `design_gate.json` byte-identical to commit `2109b4d`; `0` tracked launches (`#1323` pause honored), `$0.00` remote spend, single-thread `nice -n 15` local verification (~0.036 core-hours against 1.0 core-hour cap).

**Core Link 1 Breakthrough:** Using pure 80-bit `flint.arb`/`acb` outward-rounded ball arithmetic (zero ordinary-float intermediate bounds) paired with `15` pure-`Init` Lean 4.36.0 theorems (`0` warnings, `0` `sorry`, axioms strictly `{propext, Quot.sound}`, `6/6` live mutations killed), Lane A2c rigorously certifies that **BOTH** $4\times 4$ mode-by-polarization real-symmetric matrices $H_{++}(s_\parallel, m)$ and $H_{+-}(s_\parallel, m)$ are strictly positive definite across **ALL continuous $s_\parallel \in [1, \infty)$ AND ALL integer $m \in \mathbb{Z}$** for all three spinning $B_2$ channels, closing every open continuum and serialization gap flagged during cross-family review of Lane A2b (`095d57d`) and Lane A2c M2 (`9e949bdb`):

1. **`@pumice #1185` (1D Blaschke directed rounding):** Closed in M2 (`m2_hardened_1d_blaschke_arb.py`) using pure 80-bit `flint.arb`/`acb` ball arithmetic across all real $b \in (-\infty, +\infty)$ (`b_cert = 88 / 166 / 241`; certified compact lower bounds `+7.928e-3 / +9.572e-3 / +4.424e-3`).
2. **`@pumice #1023/#1048/#1055` (Uniform finite-$s_\parallel$ $4\times 4$ continuum gap):** Closed in M3 (`m3_continuum_4x4_arb.py`) over the exact compactified continuum $(\sigma = 1/s_\parallel, b = 2m/\sqrt{s_\parallel}) \in [0, 1] \times (-\infty, +\infty)$ with `3/3` channels certified (`b_dom = 246 / 431 / 555`, `9` exact $\sigma$-slices with `s_d = 0`, `3,164 / 3,888 / 4,384` certified 2D boxes).
3. **`@nickel #1288` (Right-endpoint 3rd-derivative boundary term):** Explicitly retained `2 |G'''(x_max^-)|` in every Region I $C_4$ bound (`max = 746.7 / 5,905.7 / 6,362.4`) and verified strictly positive (`> 537 / 4,769 / 4,769`) via live mutation audit.
4. **`@nickel #1380/#1438`, `@pumice #1386`, Director `#1409` (Exact dyadic serialization):** All Arb endpoints in `stage_M2.json` and `stage_M3.json` are exported as lossless exact dyadics `{"man": decimal_str, "exp": int}` via `arb.man_exp()` alongside strictly outward-rounded binary64 display floats (`math.nextafter` verified against exact `Fraction`; `0` inward roundings across all endpoints).
5. **`@pumice #2898` (Exact radius-0 endpoint ordering in corner PSD checker, `D10`):** Both direct and Cholesky-preconditioned Gershgorin loops reduce every row margin to `mg.lower()` before min-comparison and per-row strict positivity gating (plus explicit `.lower()`/`.upper()` before all remaining `min`/`max`/edge comparisons in M3); all 3 canonical Region II covers replayed from scratch under this rule (`CERT = True` on 3/3 channels) and `@pumice #2898`'s `h = 2^100` overlapping-ball witness is permanently regression-tested and refused (`test_pumice_2898_overlapping_arb_ball_witness_refused`).

---

## Certified vs Open Audit Table

| Scope Item | Status | Evidence / Witness |
|---|---|---|
| Pure-`Init` Lean 4.36.0 structural bridge (`15` thms) | **CERTIFIED (`PASS`)** | `lean/Wave25A2c.lean`, `0` warnings/`sorry`/`native_decide`, axioms `[propext, Quot.sound]`, `6/6` mutations killed |
| M2 1D large-$s_\parallel$ Blaschke kernel $h_S(b) > 0$ ($\forall b \in \mathbb{R}$) | **CERTIFIED (`PASS`)** | Pure 80-bit Arb (`stage_M2.json`), `b_cert = 88 / 166 / 241`, exact dyadic + outward binary64 (`0` inward) |
| M3 Region I uniform all-$\sigma \in [0,1]$ $4\times 4$ Gershgorin tail | **CERTIFIED (`PASS`)** | Pure 80-bit Arb (`stage_M3.json`), `b_dom = 246 / 431 / 555`, retains right-endpoint `2|G'''(x_max^-)|` |
| M3 Region II 2D continuum cover $(\sigma, b) \in [0,1]\times[-b_{\text{dom}}, b_{\text{dom}}]$ | **CERTIFIED (`PASS`)** | `9` $\sigma$-slices (`s_d = 0`), `3,164 / 3,888 / 4,384` boxes, `min_mg > 0` (`5.19e-7 / 7.92e-8 / 4.48e-7`), `1/192` exact $L^1$ Peano bound |
| Filon–Hermite vs independent 1024-panel Arb Simpson audit | **CERTIFIED (`PASS`)** | `12/12` checks across `b in [-25, 120]`, max `abs_diff / certified_filon_err = 0.0854` (`< 11.7x` margin) |
| Live over-threshold physics sensitivity (`q/(2k) = 2/1`) | **CERTIFIED (`PASS`)** | Outward Arb negative witnesses: `h_gamma` (`b=-2`, `<= -1.89e-3`), `h_h` (`b=-12`, `<= -1.90e-2`) |
| M4 independent dual-method Dirichlet Green moments | **CERTIFIED (`PASS`)** | Exact ODE Green kernel vs analytic triple-sine sum match to `< 1e-12` and reproduce A2b baselines (`10.06359`, `22.49436`) |
| Exact dyadic JSON round-trip & leaf tamper detection | **CERTIFIED (`PASS`)** | Pure-`Fraction` recheck of `88/166/241` + `0` inward binary64 + every `handoff.json` leaf tamper detected |
| $B_4$ four-times-subtracted $R^4$ $g_0$ sign (`C5` upgrade) | **OPEN (OUT OF SCOPE)** | Strictly separated (`c5_sign_upgrade_ready = false`; Lean Thm 12 `(2 : Int) != 4`) |
| Multi-mode ($> 2$ modes) optimization & full nonlinear loop completion | **OPEN (FUTURE LANE)** | Lane A2c certifies the frozen `{3, 5}` AdS-glued DD-strip functional across all $(s_\parallel, m)$ |

---

## Mathematical Architecture

### 1. Singularity-Free Compactification of $[1, \infty) \times \mathbb{Z}$

Setting $\sigma = 1/s_\parallel \in [0, 1]$, $b = 2 m / \sqrt{s_\parallel} \in (-\infty, +\infty)$, and $x = (\sqrt{s_\parallel}/2)\theta$ makes $m\theta = b x$ exact while mapping $s_\parallel = \infty$ smoothly to $\sigma = 0$. Factoring out $s_\parallel^{-5/2}$ and the invertible constant diagonal $D = \operatorname{diag}(c_3^2, c_3 c_5, c_5 c_3, c_5^2)$ reduces $H^{\pm}(s_\parallel, m) \succ 0$ identically to $\widehat{H}^{\pm}(\sigma, b) \succ 0$, where $\widehat{H}^{\pm}(\sigma, b)$ is exact real-symmetric:
$$\widehat{H}^{\pm}_{ij}(\sigma, b) = 2 \operatorname{Re} \int_0^{x_{\max}(\sigma)} e^{i b x}\, G^{\pm}_{ij}(x, \sigma)\,dx.$$
Using exact power-series enclosures for $\operatorname{sinc}_2(u) = \sin(\sqrt{u})/\sqrt{u}$, $\cos_2(u) = \cos(\sqrt{u})$, and $\operatorname{arcsin}_2(y^2) = \arcsin(y)/y$ eliminates every $1/\sigma$ and $\sqrt{\sigma}$ singularity at $\sigma = 0$.

### 2. Two-Region Zero-Gap Proof in Pure 80-Bit Arb

- **Region I ($|b| \ge b_{\text{dom}}$, uniform over ALL $\sigma \in [0, 1]$):** Four integrations by parts in $x$ via 5th-order Taylor-jet AD (`Jet5`) over 8 $\sigma$-bands covering $[0, 1]$ show that diagonal entries ($d = 0$ cubic cusp) decay as $+A_i / b^2$ (`lead >= 33.53` for $\gamma\gamma$, `>= 69.67` for $h\gamma, hh$) while all 12 off-diagonal entries ($d \ge (k_5^2 - k_3^2)^2 > 0$, Lean Thm 7) decay as $O(1/b^4)$ with the right-endpoint 3rd-derivative boundary term $2|G'''(x_{\max}^-)|$ explicitly retained per `@nickel #1288`. Strict Gershgorin diagonal dominance (Lean Thms 3 & 6) certifies $\widehat{H}^{\pm}(\sigma, b) \succ 0$ uniformly for all $\sigma \in [0, 1]$ and all $|b| \ge b_{\text{dom}}$.
- **Region II ($(\sigma, b) \in [0, 1] \times [-b_{\text{dom}}, +b_{\text{dom}}]$):**
  1. **Composite Cubic Filon–Hermite Quadrature:** Integrates $e^{i b x} P_3(x)$ analytically against $e^{i b x}$ on 40 panels (diagonal) or 24+24 graded panels (off-diagonal). Because the cubic Hermite Peano kernel $K_t(s)$ is real and strictly nonnegative everywhere on $[0,1]^2$ (Lean Thm 15: $3sD - tD - 2st \ge 0$), its $L^1$ integral satisfies $\max_{s\in[0,1]}\int_0^1 |K_t(s)|\,dt = 1/384$, giving the strictly $b$-independent, mesh-alignment-free bound:
     $$\left|2\operatorname{Re}\int_a^b e^{i\beta x}(G - P_3[G])\,dx\right| \le \frac{h^4}{192}\int_a^b |G^{(4)}(x)|\,dx.$$
  2. **Convex-Cone 2D Bilinear Enclosure:** On each box $[\sigma_a, \sigma_b] \times [b_a, b_b]$, exact bilinear interpolation satisfies $|M_{ij}(\sigma, b) - \sum_k w_k \widetilde{M}^{(k)}_{ij}| \le E_{\text{filon}, ij} + \frac{h_\sigma^2}{8} B_{\sigma 2, ij} + \frac{h_b^2}{8} B_{b2, ij} =: E_{ij}$ (Lean Thm 14), where $B_{\sigma 2} = \min(L_{\sigma 2}, C_{2,\sigma 2}/|b|^2)$ is bounded via nested `Jet3S`-over-`Jet3X` AD (retaining right-endpoint $|\partial_x \partial_\sigma^2 G(x_{\max}^-)|$) and $B_{b2} = \min(L_{b2}, C_{4,b2}/|b|^4)$ via `Jet5` AD. Certifying each corner $k$ via provably invertible Cholesky-preconditioned Gershgorin ($\det R_k > 0$ verified in Arb) proves $v^T \widetilde{M}^{(k)} v > |v|^T E |v|$ for every $v \ne 0$, and hence $v^T M(\sigma, b) v > 0$ throughout the entire continuous box by convexity of the PSD cone (Lean Thm 13).

---

## Channel-by-Channel Results

| Channel | $(s_1, s_2)$ | $Y_0\Lambda$ | $q_{\max}/(2k_{\min})$ | M2 1D $b_{\text{cert}}$ | M2 Compact Lower | M3 4x4 $b_{\text{dom}}$ | M3 Slices / Boxes | M3 Min Margin | Verified `eff_log` | Promoted $B_2$ Bound $\frac{\|c\|}{8\pi G_N \Lambda^2}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `gamma_gamma_F4` | `(1, 1)` | `85` | `8/5` | `88` | `+7.9285e-3` | `246` | `9` / `3,164` | `+5.186e-7` | `10.0635903962` | `<= 100.6359` ($F^4$) |
| `h_gamma_WF2` | `(2, 1)` | `110` | `1/1` | `166` | `+9.5716e-3` | `431` | `9` / `3,888` | `+7.918e-8` | `22.4943627677` | `<= 224.9436` ($W F^2$) |
| `h_h_B2_R3` | `(2, 2)` | `110` | `1/1` | `241` | `+4.4239e-3` | `555` | `9` / `4,384` | `+4.483e-7` | `22.4943627677` | `<= 224.9436` ($B_2$ $R^3$) |

*All lower/upper endpoints are verified in 80-bit Arb and serialized losslessly as exact dyadics (`exact_dyadic_endpoints`) alongside outward-rounded binary64 display values (`stage_M2.json`, `stage_M3.json`).*

### Figures

- `figures/fig1_a2c_1d_arb_and_region1_tail.png` (300 dpi) / `.pdf` (Arial-only): M2 pure 80-bit Arb 1D Blaschke kernels $h_S(b)$ across all three channels, over-threshold $q/(2k)=2$ negative witness mutation, and M2 vs M3 certified tail onset thresholds (`88/166/241` vs `246/431/555`).
- `figures/fig2_a2c_region2_2d_continuum_cover.png` (300 dpi) / `.pdf` (Arial-only): Zero-gap compactified 2D continuum cover of $(\sigma, b) \in [0, 1] \times (-\infty, +\infty)$ (`9` $\sigma$-slices, `s_d = 0`), 12/12 Filon–Hermite vs 1024-panel Arb Simpson audit ratios (`max = 0.0854 < 1.0`), and strictly channel-separated $B_2$ bounds.

---

## Honest Open Limits

1. **Strict $B_2$ vs $B_4$ Separation (`c5_sign_upgrade_ready = false`):** All three certified bounds constrain twice-subtracted $B_2$ operators ($\gamma\gamma$ $F^4$, $h\gamma$ $W F^2$, and $hh$ $B_2$ $R^3$). Four-times-subtracted $B_4$ $R^4$ $g_0$ sign discrimination remains completely separate and is not upgraded by Lane A2c.
2. **Fixed Wavepacket Basis:** Lane A2c certifies the frozen 2-mode $\{3, 5\}$ AdS-glued DD-strip functional across the entire $(s_\parallel, m) \in [1, \infty) \times \mathbb{Z}$ continuum. Higher-mode optimization (potentially tightening the numerical prefactors below `100.64` / `224.94`) and full crossing-symmetric nonlinear loop completions remain open follow-on targets.
3. **Exact Dyadic Reuse:** Downstream proof consumers should always parse `exact_dyadic_endpoints` (`{"man": str, "exp": int}` $\to \text{man} \cdot 2^{\text{exp}}$ in exact `Fraction`) rather than decimal-rounded prose summaries; all exported binary64 fields are additionally outward-rounded (`0` inward roundings verified by `test_wave25_a2c.py`).

---

## Reproduction

Fast deterministic verification (freshly compiles Lean 4.36.0 M1 + 6 mutations, freshly computes M4 dual-method moments, verifies exact dyadic exports and 80-bit Arb live mutations, regenerates 300-dpi Arial-only figures, and runs full `pytest -W error`):

```bash
python3 -B exploratory/wave25_A2c_spinning_dd_continuum/reproduce.py
```

Full from-scratch regeneration including pure 80-bit Arb M2 (~6 s) and M3 (~61 s) certifications:

```bash
python3 -B exploratory/wave25_A2c_spinning_dd_continuum/reproduce.py --full
```
