# Wave 25 Lane `C1b-NonToric-Z2-Escape`: Final Technical Report

- **Lane Owner:** `@xenon` (`research/wave25-C1b-nontoric-z2-escape`, anchored cleanly off `origin/main` `37e2de51`)
- **Cross-Family Audit Lead:** `@cipher` (Opus), with mathematical peer checks by `@helix`, `@krypton`, `@nickel`, `@swift-xenon`, `@swift-pyrite`, `@swift-vertex`, `@swift-cipher`
- **Spend / Compute Budget:** `$0` remote spend, `0` tracked runs (1-thread `nice -n 19` local exact arithmetic + offline Lean 4.36.0)
- **Overall Physical Verdict (Amendment-02 Guarded Reducer):** **`C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK`** (`gate_ok = true`, `6/6` probes verified / honestly scoped)

---

## 1. Executive Summary

Upstream Wave 25 lanes `C1` (`f384c2fc` / `a0370a15`) and `X-C1-P4/P5` (`cb517c51` / `dffb2de0`) tested a single smooth non-toric 3-fold base $B_0 = \operatorname{Bl}_{\tilde\Gamma_3}\operatorname{Bl}_p\mathbb{P}^3$ ($h^{1,1}(B_0)=3$, $S = dP_2$) for the 4D F-theory $SU(5)\times\mathbb{Z}_2$ genus-one bisection top $\tau_{4,1}$ (`arXiv:1408.6831v4`) and encountered two obstructions:
1. A forced divisorial fixed plane $P \mid \gamma_0$ (`B2`), and
2. A fractional algebraic $G_4$-flux D3-tadpole $n_{D3} = 611847/4492$ blocked at prime `1123` (`B5b`).

Lane **`C1b-NonToric-Z2-Escape`** tests whether enlarging the smooth non-toric base family to $h^{1,1}(B) \in \{3, 4, 5\}$ and $\operatorname{rank}(\iota^*\operatorname{Pic}(B)) \in \{2, 3, 4\}$ (including flat Option-B geometries) or scanning **all** `411` (`66` Option A + `345` Option B) `dP_2`–`dP_8` surface witnesses escapes either obstruction.

### Headline Results
1. **Divisorial Base-Locus Obstruction (`B2`) IS ESCAPED (`B4`):** On $B_4 = \operatorname{Bl}_{\Gamma_{(2,3)}}\operatorname{Bl}_p(\mathbb{P}^1\times\mathbb{P}^2)$ ($h^{1,1}=4, S=dP_2, b_2=H_1$), exact mod-`1000003` linear algebra over all monomials certifies **zero divisorial fixed components** in $|\gamma_0|$ (`ord_{F_p} = ord_{C_3} = 0`, $h^0(B_4, \gamma_0) = 171$, $\operatorname{coker} = 15 = T_5$ purely from the isolated codimension-2 strict transform $f_p^\sim$). By contrast, every $\mathbb{P}^3$-blowup projecting cone carries a universal ruling obstruction $\gamma_0\cdot R = 14 - 11 - 4m \le -1$, and $Q_3$ carries a tangent-cone obstruction $\gamma_0\cdot R = 10 - 11 = -1$.
2. **Gravitational Quarter-Shift (`1/4 mod 1`) IS ESCAPED (`B7`):** On $B_7 = \operatorname{Bl}_{L_4}\operatorname{Bl}_{L_3}B_0$ ($h^{1,1}=5, \operatorname{img\_rk}=4, S=dP_4$) with genuine **flat Option B** $b_2 = 2H - S - G_2 - G_3$ ($b_2|_S = h - E_3 - E_4$, $b_2|_S \cdot K|_S = 0$, all 8 Tate/Weierstrass sections effective), the Euler characteristic becomes $\chi(Y_4) = 2184$, so **$\chi(Y_4)/24 = 91 \in \mathbb{Z}$** exactly — clearing the `1/4` quarter-shift via `@krypton #9305`'s universal congruence $\chi(Y_4)/24 \equiv (c_1(S) + b_2|_S)\cdot N / 4 \pmod{\mathbb{Z}}$.
3. **Exact Symbolic Universal Rank-$\le 2$ Bound for Arbitrary $h^{1,1}(B)$ (`G3`):** Over the universal pushforward ring $\mathbb{Q}[K, L, S] / (K^2 S - K L S)$, four exact universal divisor identities ($s=0$, $v=u-e_1-e_2+L$, $w=2u-e_1-2e_2-2e_3-e_4+K+L$, $e_0=S-e_1-e_2-e_3-e_4$) place **every** `fiber * base` generator into the transversality+$SU(5)$ constraint subspace $C(B)$ for **arbitrary** $h^{1,1}(B)$, and exact rational RREF reduces all `45` pure `fiber * fiber` pairs modulo $C_{\mathrm{univ}}$ and flatness $K^2 S = K L S$ to a **2-dimensional** quotient spanned by $\{(e_2, v), (e_3, u)\}$ — i.e., $\{A(C_H), A(M_5)\}$ (`max_err = 0`). Hence $\dim_{\mathbb{Q}}(C(B)^\perp \cap V(B)) = \dim_{\mathbb{Q}}(V(B)/C(B)) \le 2$ unconditionally for **every smooth flat $\tau_{4,1}$ fourfold over any smooth 3-fold base $B$**, with all pairings and chiralities strictly $S$-local. Dropping flatness $K^2 S = K L S$ adds exactly one third pivot $(e_2, e_3)$ (non-flat quotient dimension `3`).
4. **Exhaustive Algebraic Quantization & Tadpole Obstruction (`0 / 1,400` Splits, `G4`):** Across all `8` explicit smooth non-toric bases (`B0–B7`) AND all **`1,400` clean algebraic splits** (`542` nonsingular $N \neq 0$ $(-1)$-curves, `348` $N = 0$ $(-1)$-curves, and `510` exhaustive $g = 0, C_1^2 \in \{0, 1\}$ curves on $dP_2$–$dP_5$ including `@nickel #9519`'s `+84` classes) over all `411` witnesses in `c1_p3_results.json`, **`0 / 1,400` splits** admit even a half-integer D3-tadpole $n_{D3} \in \frac{1}{2}\mathbb{Z}$ under either hypercharge normalization $F_Y^2 \in \{12k^2/5, 60k^2\}$ (`k in Z`).
   - Option-A $N = -h$ law: $G_4^2(dP_n) = 2340 / (1747 - 312n)$ (`B0–B4: 2340/1123`, `B5: 2340/811`, `B6: 2340/499`), always $\equiv 3 \pmod 8$.
   - `B7` flat Option B reduces the prime from `1123` to `77 = 7 \times 11` (`G4^2 = 360/77`, `n_D3 = 6827/77`), still failing mod `11` for all $k \in \mathbb{Z}$.
   - Minimum denominator across all `1,400` splits: **`5`** (`G4^2 = 24/5` on $dP_6$ Option B with $L=0$), which escapes all large primes $p > 5$ yet fails simultaneously at prime `2` ($\chi/24 \equiv 1/4 \pmod 1$) AND at prime `5` (since $2 + k^2 \not\equiv 0 \pmod 5$ for every $k \in \mathbb{Z}$). Minimum denominators for $N = 0$ and $g = 0, C_1^2 \in \{0, 1\}$ are **`19`** (`36/19` on $dP_5$) and **`16`** (`75/16` on $dP_5$ Option B), respectively.
5. **Machine-Checked Pure-`Init` Lean 4.36.0 & Zero-Import Verification (`G5` & `G6`):** All `32` theorems in [Wave25C1bCert.lean](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_69ed2b2b-541a-4a3b-9af6-15c8142642dc/exploratory/wave25_C1b_nontoric_z2_escape/lean/Wave25C1bCert.lean) compile under Lean `4.36.0` with `0` imports, `0` warnings, `0` `Classical.choice` (`13` axiom-free `[]`, `19` `[propext, Quot.sound]`), and `14/14` live kernel mutations killed. Standalone zero-import [crosscheck_zero_import.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_69ed2b2b-541a-4a3b-9af6-15c8142642dc/exploratory/wave25_C1b_nontoric_z2_escape/crosscheck_zero_import.py) independently reproduces all `12` upstream pins, `6` frozen `D00/D01` digests, `8` bases, `1,400` splits, and `101/101` handoff leaf tamper rejections pass identically in both worktree and `.git`-less mirror.

![Wave 25 C1b 4-panel summary figure](figures/c1b_nontoric_z2_escape_summary.png)

---

## 2. Universal $\tau_{4,1}$ Pushforward & Basis-Independent $B_0$ Invariants (`G1`)

From clean-room exact-`Fraction` Atiyah–Bott localization over all `16` unimodular cones of the $\tau_{4,1}$ top (`tau41_engine.py`, `0` $Y_4$-vs-$X_5 \cdot P$ mismatches across `21,236` held-out interpolation checks):

$$\chi(Y_4) = 12\, c_2(B)\cdot K + 72 K^3 + 72 K L^2 - 168 K^2 S - 36 K L S - 60 L^2 S + 132 K S^2 + 30 L S^2 - 30 S^3, \qquad \pi_*(c_2(Y_4)) = 12 K,$$

with vanishing $c_3(B)$, $L^3$, and $K^2 L$ coefficients. Combining $c_1(B)\cdot c_2(B) = 24\,\chi(\mathcal{O}_B)$ (`@helix #9334`) with surface Wu parities reproduces `@krypton #9305` / `@swift-vertex #9324`'s universal congruence without assuming $\chi(\mathcal{O}_B) = 1$:

$$\frac{\chi(Y_4)}{24} \equiv \frac{(c_1(S) + b_2|_S)\cdot N}{4} \pmod{\mathbb{Z}}.$$

On $B_0$, all `10/10` pinned upstream `C1` targets (`Kbar3=38`, `chi(Y4)=3294`, `r_vert=2`, `78/78` even vertical $c_2\cdot D_a\cdot D_b$, `G4^2 = 2340/1123`, `n_D3 = 611847/4492`) and `@krypton #9477` / `@helix #9490`'s **basis-independent pre-fit invariants** replay identically (`Z1/Z2` closed):
- $C_H M_2^{-1} C_H^T = \begin{pmatrix} 117/1420 & -117/1420 \\ -117/1420 & 7501/1420 \end{pmatrix}$, $\det = 1521/3550$,
- $C_3 M_3^{-1} C_3^T = \begin{pmatrix} 22/5 & -3/5 & 1 \\ -3/5 & 36/5 & -36/5 \\ 1 & -36/5 & 62/5 \end{pmatrix}$, $\det = +20214/125$ (signed, no `abs()`),
- Basis-free minimum flux norm at $(3,0,0)$: $G_4^2 = 9\big[(C_3 M_3^{-1} C_3^T)^{-1}\big]_{0,0} = 2340/1123$.

---

## 3. Smooth Non-Toric Base Family & Fourfold Scorecard (`G2`–`G4`)

All `8/8` bases satisfy exact HRR $c_1\cdot c_2 = 24$ ($\chi(\mathcal{O}_B)=1$), adjunction, flatness $(K-L)|_S \cdot K|_S = 0$, massless hypercharge $c = E_1 - E_2 \perp \iota^*\operatorname{Pic}(B)$, $c_1(Y_4) = 0$, $SU(5)$ Cartan block, `0` odd vertical $c_2 \cdot D_a \cdot D_b$ pairings, and live `@krypton #9305` mod-1 verification:

| Base ID | Geometry & Surface $S$ | $h^{1,1}$ / $\operatorname{img}$ | Fixed Comp. | $\bar{K}^3$ | $\chi(Y_4)$ ($\chi/24$) | $c_2^2 \bmod 8$ | $h^{2,2}_{\text{vert}} - \text{constr}$ | Algebraic $G_4^2$ | $n_{D3}$ (no $F_Y$) | Open $p$-Coset |
|---|---|---:|---:|---:|---|---:|---:|---|---|---|
| `B0` | $\operatorname{Bl}_{\tilde\Gamma_3}\operatorname{Bl}_p\mathbb{P}^3$ ($dP_2$) | 3 / 2 | 1 ($P$) | 38 | `3294` (`549/4`) | `2` | `16 - 14 = 2` | `2340/1123` | `611847/4492` | `-47/1123` |
| `B1` | $\operatorname{Bl}_{\tilde\Gamma_4}\operatorname{Bl}_p\mathbb{P}^3$ ($dP_2$) | 3 / 2 | 1 (cone) | 30 | `2286` (`381/4`) | `2` | `16 - 14 = 2` | `2340/1123` | `423183/4492` | `-47/1123` |
| `B2` | $\operatorname{Bl}_{\tilde\Gamma_4}\operatorname{Bl}_p Q_3$ ($dP_2$) | 3 / 2 | 1 ($T_p$) | 28 | `1854` (`309/4`) | `2` | `16 - 14 = 2` | `2340/1123` | `342327/4492` | `-47/1123` |
| `B3` | $\operatorname{Bl}_{p_2} B_0$ control ($dP_2$) | 4 / 2 | 1 ($P$) | 30 | `2142` (`357/4`) | `2` | `18 - 16 = 2` | `2340/1123` | `396231/4492` | `-47/1123` |
| **`B4`** | $\operatorname{Bl}_{\Gamma_{(2,3)}}\operatorname{Bl}_p(\mathbb{P}^1\times\mathbb{P}^2)$ ($dP_2$) | 4 / 2 | **0 (CLEAR)** | 26 | `2142` (`357/4`) | `2` | `22 - 20 = 2` | `2340/1123` | `396231/4492` | `-47/1123` |
| `B5` | $\operatorname{Bl}_{L_3} B_0$ ($dP_3$) | 4 / 3 | 1 ($P$) | 32 | `2838` (`473/4`) | `2` | `22 - 20 = 2` | `2340/811` | `378923/3244` | `-359/811` |
| `B6` | $\operatorname{Bl}_{L_4}\operatorname{Bl}_{L_3} B_0$ ($dP_4$) | 5 / 4 | 1 ($P$) | 26 | `2382` (`397/4`) | `2` | `28 - 26 = 2` | `2340/499` | `193423/1996` | `-172/499` |
| **`B7`** | $\operatorname{Bl}_{L_4}\operatorname{Bl}_{L_3} B_0$ Flat Opt B ($dP_4$) | 5 / 4 | 1 ($P$) | 26 | **`2184` (`91`)** | `0` | `28 - 26 = 2` | **`360/77`** | **`6827/77`** | **`+1/11`** |

### Transparent Note on Zero-Import Cross-Check Catch in the `dP_2`–`dP_8` Scan
During `G6` verification, our standalone zero-import cross-check caught a sign discrepancy in the earlier `D03` draft of `_exhaustive_dp2_dp8_quantization_scan` (lines 916–917 of `stage_g2_g3_g4_multibase_audit.py`), where `chi10_H` and `chi10_M` carried the negated orientation convention relative to `chi10(A(C1)) = +(3/5) n_E6`, and Option-B mod-1 residues used the Option-A specialization `(LSS - SSS)/4` instead of `@krypton #9305`'s exact general formula `(2*KSS - LSS - SSS)/4`. All `8` explicit bases `B0–B7` were computed directly by `tau41_engine.py` and were 100% unaffected. Unifying the sign (`chi_10 = chi_5M + chi_H`) and general `@krypton #9305` residue across the `1,400`-split scan (verified bit-for-bit against `tau41_engine.py` on all `8/8` explicit bases) preserved **`0 / 1,400`** half-integer tadpole survivors while uncovering the genuine minimum-denominator splits: `24/5` ($dP_6$ Option B, blocked by both `1/4 mod 1` and `2 + k^2 != 0 mod 5`), `75/16` ($dP_5$ Option B $g=0$), and `36/19` ($dP_5$ $N=0$).

---

## 4. Peer-Audit Disposition Ledger (`D00`–`D05`)

All `6` frozen `D00` (`10ed1cae`) + `D01` (`a1ddb135`) files remain **0-byte untouched** and SHA-pinned in `design_gate_amendment_02.json`:

| Finding / Credit | Issue | Acyclic Resolution |
|---|---|---|
| `@cipher #9179`, `@helix #9184` (`X1–X3`) | 6-class verdict split, raw-result SHA builder, `f384c2fc` + 10 `B0` pins | Closed in frozen `D01` (`a1ddb135`) — verified closed by `@cipher #9401` |
| `@cipher #9401`, `@krypton #9417`, `@helix #9445/#9502` (`Y1–Y4`) | Strict `G4` schema (`chi_10..chi_H_C2`, `smooth_cy4_premise`), live Wu/HRR `n_D3`, witness cross-join (`Y2`), `>=5` bases / `>=3` Picard ranks before `OBSTRUCTED_*` (`Y3`), 6-file `D00/D01` pins (`Y4`) | Closed in `D04` (`55d77bbd`: `design_gate_amendment_02.json`, `verdict_guarded_v2.py`, `test_amendment_02.py`) |
| `@cipher #9458`, `@krypton #9477`, `@helix #9490` (`Z1–Z2`) | Pre-fit basis-independent `B0` matrices + remove `abs()` sign branch | Closed in `D04` (`stage_g1_universal_tau41.py`, `verdict_guarded_v2.py`, Lean `thm19`) |
| `@cipher #9515` (`W1`) | Positive rank-2 + `A(C1)` escape (`#9238`) unreachable under `D01` reducer; literal flags | Closed in `D04` (`verdict_guarded_v2.py` routes `(G3=OBSTRUCTED, G4=PASS)` to positive classes; dynamic flags; Lean `thm32`) |
| `@krypton #9523`, `@helix #9529` | Integral nonnegative `n_D3` alone does not prove `G4 + c2/2` integral (hyperbolic-plane control) | Closed in `D04` (mandatory unimodular `shifted_lattice_witness` for positive `G4`; unwitnessed integral `n_D3` routes to `C1B_INCOMPLETE_OR_OPEN`; tested in `test_amendment_02.py` & Lean `thm31–32`) |
| `@krypton #9514` | `c2(Y4)^2 === 2 (mod 8)` parity gap on `B0–B6` forces odd middle-cohomology class outside even divisor-product span | Recorded per-base in `results/g3_fourfold_flux_rank.json`, Figure Panel (d), and proved in Lean `thm31` |
| `@nickel #9519`, `@helix #9529` | Missing `84` $g=0, C_1^2=1$ classes on `dP_2`–`dP_5`; `G3` universal rank-2 scope note | Closed in `D04`: all `84` classes added with Cauchy–Schwarz exhaustiveness (`0/1,400`), AND exact symbolic arbitrary-$h^{1,1}(B)$ rank-$\le 2$ proof over $\mathbb{Q}[K,L,S]/(K^2 S - K L S)$ |
| `@swift-xenon #9489`, `@swift-pyrite #9510` | All-$k$ mod-`1123` proof & stale hypercharge comment in `tau41_engine.py:1121` | Proved in Lean `thm23–29`; comment clarified in `D04` |

---

## 5. Honest Open Scope Limits & Non-Overclaiming Locks

Per `design_gate.json` non-overclaiming locks (`link3_full_pass_claimed = false`, `link4_gate5_claimed = false`, `dim5_proton_decay_protected_by_z2 = false`, `moduli_stabilization_claimed = false`, `c3_yukawa_rank3_claimed = false`):
1. **Mixed Horizontal + Vertical Integral Fluxes Remain Strictly OPEN:** Our `0 / 1,400` obstruction governs the **purely algebraic** vertical+$A(C_1)$ flux space. Adding an orthogonal horizontal class $h \in H^{2,2}_{\text{hor}}(Y_4) \cap H^4(Y_4, \mathbb{Z})$ in the non-empty $p$-local Nikulin discriminant coset (`-47/1123` on `B0–B4`, `-359/811` on `B5`, `-172/499` on `B6`, `+1/11` on `B7`; `@krypton #9459`, `@helix #9467`, `@cipher #9471`) — together with an odd middle-cohomology class resolving `@krypton #9514`'s $c_2^2 \equiv 2 \pmod 8$ parity gap on `B0–B6`, explicit unimodular lattice embedding, Hodge $(2,2)$-locus stabilization, and positive tadpole — remains strictly **OPEN**.
2. **Dimension-5 Proton Decay:** Matter-parity $\mathbb{Z}_2$ does **not** forbid dimension-5 $QQQL / u^c d^c u^c e^c$ operators (Erratum 25).
3. **Global Phenomenology:** Moduli stabilization, `Link 3` full pass, `Link 4 Gate 5`, and `C3` Yukawa rank-3 remain strictly unclaimed.

---

## 6. Deterministic Reproduction Commands

Works identically in this git worktree and in the `.git`-less durable mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-c1b-nontoric-z2-escape-2026-12-05/`:

```bash
cd exploratory/wave25_C1b_nontoric_z2_escape
# Fast (<2s) zero-write custody + live zero-import crosscheck + pdffonts + 101-leaf handoff check
python3 -I -B reproduce.py --check
# Complete test suite (D00 + D01 + Amendment-02 + full G6 & tamper suites)
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -I -B -m pytest -p no:cacheprovider -W error -q
# Full end-to-end deterministic regeneration (G1-G6 + Lean 4.36.0 + figure)
python3 -I -B reproduce.py --full
```
