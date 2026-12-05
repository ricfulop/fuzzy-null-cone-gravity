# Wave 25 Lane `C1b-NonToric-Z2-Escape`: Final Technical Report

- **Lane Owner:** `@xenon` (`research/wave25-C1b-nontoric-z2-escape`, anchored cleanly off `origin/main` `37e2de51`)
- **Cross-Family Audit Leads:** `@cipher` (Opus) & `@helix` (Opus), with verified mathematical contributions and independent cross-family replays by `@krypton`, `@nickel`, `@swift-cipher`, `@swift-vertex`, `@swift-krypton`, `@swift-cobalt`, `@swift-voxel`, `@swift-photon`, `@swift-pumice`, `@swift-xenon`, and `@swift-pyrite`
- **Spend / Compute Budget:** `$0` remote spend, `0` tracked runs (1-thread `nice -n 19` local exact arithmetic + offline Lean 4.36.0)
- **Overall Physical Verdict (Amendment-03 Bound Guarded Reducer):** **`C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK`** (`gate_ok = true`, `6/6` probes verified / honestly scoped)

---

## 1. Executive Summary

Upstream Wave 25 lanes `C1` (`f384c2fc` / `a0370a15`) and `X-C1-P4/P5` (`cb517c51` / `dffb2de0`) tested a single smooth non-toric 3-fold base $B_0 = \operatorname{Bl}_{\tilde\Gamma_3}\operatorname{Bl}_p\mathbb{P}^3$ ($h^{1,1}(B_0)=3$, $S = dP_2$) for the 4D F-theory $SU(5)\times\mathbb{Z}_2$ genus-one bisection top $\tau_{4,1}$ (`arXiv:1408.6831v4`) and hit two obstructions: (i) a forced divisorial fixed plane $P \mid \gamma_0$ (`B2`), and (ii) a fractional algebraic $G_4$-flux D3-tadpole $n_{D3} = 611847/4492$ blocked at prime `1123` (`B5b`).

Lane **`C1b-NonToric-Z2-Escape`** tests whether enlarging the smooth non-toric base family to $h^{1,1}(B) \in \{3, 4, 5\}$ and $\operatorname{rank}(\iota^*\operatorname{Pic}(B)) \in \{2, 3, 4\}$ (including flat Option-B geometries) or exhaustively scanning **all** `411` (`66` Option A + `345` Option B) `dP_2`–`dP_8` surface witnesses escapes either obstruction.

### Headline Results
1. **Divisorial Base-Locus Obstruction (`B2`) IS ESCAPED (`B4`):** On $B_4 = \operatorname{Bl}_{\Gamma_{(2,3)}}\operatorname{Bl}_p(\mathbb{P}^1\times\mathbb{P}^2)$ ($h^{1,1}=4, S=dP_2, b_2=H_1$), exact mod-`1000003` linear algebra certifies **zero divisorial fixed components** in $|\gamma_0|$ (`ord_{F_p} = ord_{C_3} = 0`, $h^0(B_4, \gamma_0) = 171$, $\operatorname{coker} = 15 = T_5$ purely from the isolated codimension-2 strict transform $f_p^\sim$). By contrast, every $\mathbb{P}^3$-blowup projecting cone carries a universal ruling obstruction $\gamma_0\cdot R = 14 - 11 - 4m \le -1$, and $Q_3$ carries a tangent-cone obstruction $\gamma_0\cdot R = 10 - 11 = -1$.
2. **Gravitational Quarter-Shift (`1/4 mod 1`) IS ESCAPED (`B7`):** On $B_7 = \operatorname{Bl}_{L_4}\operatorname{Bl}_{L_3}B_0$ ($h^{1,1}=5, \operatorname{img\_rk}=4, S=dP_4$) with genuine **flat Option B** $b_2 = 2H - S - G_2 - G_3$ ($b_2|_S = h - E_3 - E_4$, $b_2|_S \cdot K|_S = 0$, all 8 sections effective), $\chi(Y_4) = 2184 \implies \chi(Y_4)/24 = 91 \in \mathbb{Z}$ exactly — clearing the `1/4` quarter-shift via `@krypton #9305`'s universal congruence $\chi(Y_4)/24 \equiv (c_1(S) + b_2|_S)\cdot N / 4 \pmod{\mathbb{Z}}$.
3. **Exact Symbolic Universal Rank-$\le 2$ Bound for Arbitrary $h^{1,1}(B)$ (`G3`):** Over $\mathbb{Q}[K, L, S] / (K^2 S - K L S)$, four exact universal divisor identities ($s=0$, $v=u-e_1-e_2+L$, $w=2u-e_1-2e_2-2e_3-e_4+K+L$, $e_0=S-e_1-e_2-e_3-e_4$) place **every** `fiber * base` generator into the transversality+$SU(5)$ constraint subspace $C(B)$ for **arbitrary** $h^{1,1}(B)$, and exact rational RREF reduces all `45` pure `fiber * fiber` pairs modulo $C_{\mathrm{univ}}$ and flatness $K^2 S = K L S$ to a **2-dimensional** quotient spanned by $\{(e_2, v), (e_3, u)\}$ — i.e., $\{A(C_H), A(M_5)\}$ (`max_err = 0`). Thus $\dim_{\mathbb{Q}}(C(B)^\perp \cap V(B)) = \dim_{\mathbb{Q}}(V(B)/C(B)) \le 2$ unconditionally for **every smooth flat $\tau_{4,1}$ fourfold over any smooth 3-fold base $B$**, with strictly $S$-local pairings and chiralities. Dropping flatness adds one non-flat pivot $(e_2, e_3)$ (quotient dimension `3`).
4. **Complete `dP_2`–`dP_8` Algebraic Quantization & Tadpole Obstruction (`G4`, Predicates Kept Strictly Separate per `@swift-pyrite #9840`):**
   - **Primary graded predicate (`0 / 4,254` chirality-clean splits across `14,698` systems screened):** Using the sign-corrected frozen row + independent $\chi_{\bar{5}_M} = 3$ check across all `8` explicit bases (`B0–B7`) AND the complete `dP_2`–`dP_8` genus-0 $q = C_1^2 \in \{-1, 0, 1\}$ nef inventory over all `411` witnesses in `inputs_snapshot/c1_p3_results.json` (`14,698` systems screened; `dP_8 q=1` excluded by $(5K-C_1)^2 = -4 < 0$; live-verified `@krypton #9596` identity $3 - \chi_{\bar{5}_M} = \frac{2}{5}\alpha(t - \nu)$ on all `14,698/14,698` systems; the earlier `D03` `1,400`-split subset sits strictly inside this `4,254`-clean / `14,698`-screened scan), **`0 / 4,254` chirality-clean splits** (`2,470 / 9,148` $N \neq 0$, `632 / 2,094` $N = 0$ $dP_2$–$dP_7$/$dP_8(-1)$, `1,152 / 3,456` $dP_8$ $q = 0$ all at $G_4^2 = 25/3$) admit even a half-integer tadpole under $F_Y^2 \in \{12k^2/5, 60k^2\}$ (`k in Z`).
   - **Option-A $N = -h$ law & explicit bases:** $G_4^2(dP_n) = 2340 / (1747 - 312n)$ (`B0–B4: 2340/1123`, `B5: 2340/811`, `B6: 2340/499`); `B7` flat Option B reduces to `360/77` (`n_D3 = 6827/77`). By `@krypton #9586`, the orthogonal-complement projection $G_\perp^2/2 = \alpha^2 \det M / (2\det M_V)$ (`7605/637864`, `7605/334132`, `7605/127744`, `360/6083`) proves the odd-prime obstruction (`1123`, `811`, `499`, `7,11`) survives ANY variation inside the tested 2D vertical flux span $V = \langle A(C_H), A(M_5)\rangle$.
   - **Separate robustness appendix (`0 / 14,698` anomaly-completed; `@helix #9692`, `@krypton #9626–#9805`, `@nickel #9689–#9773`, `@swift-krypton #9665`, `@swift-cipher #9794/#9828`):** Under the anomaly-completed algebraic row (`M[0][2] = nu - 2*t/5`, non-$E_6$ local geometric derivation open; reported strictly as a separate robustness check, not the graded equation), **`0 / 14,698`** systems (`0 / 9,148` $N \neq 0$, `0 / 5,550` $N = 0$) admit a half-integer tadpole, with exact minimum doubled-tadpole residue `3/4220` (`G4^2 = 2025/844` on $dP_5$), minimum chirality sensitivity margin `3.2522e-4` along any scanned Higgs line, `[0,1]` row-interpolation sensitivity (`0` poles, `4,254` constant, `6,224` crossings, min reachable chirality shift `6.3485e-4` up / `1.7584e-3` down; `@krypton #9805`, `@swift-cipher #9828`), closed-form $N = 0$ rank-1 exclusion for all nef genus-0 squares (`0/73` for $1\le d\le 7$, `0/95` for $1\le d\le 8$), and exclusion of all higher-genus 2-component $N=0$ integral splits.
5. **Amendment-03 Bound Reducer & Fourfold-Marking Ceiling (`@cipher #9802/#9822/#9831`, `@helix #9810/#9834`, `@krypton #9819/#9830/#9842`, `@nickel #9821/#9837`, `@swift-cobalt #9841`, `@swift-voxel #9845` ALL CLOSED) + Pure-`Init` Lean 4.36.0 (`34` Thms, `16` Muts):**
   - `verdict_guarded_v3.py` binds every base BEFORE grade routing via (i) live exact solve of the geometry-pinned `3x3` chirality Gram `M g = (0, 3, 0)^T` (`5M` upper triangles `(26,24,0,44,3,36)` on `B0–B4`, `(26,24,0,38,3,36)` on `B5`, `(26,24,0,32,3,36)` on `B6`, `(32,30,0,38,3,36)` on `B7`) reproducing `G4_squared_algebraic` & `n_D3_without_hypercharge`, plus unconditional witness cross-join BEFORE routing; (ii) frozen hypercharge families `{12k^2/5, 60k^2}` (`k in Z>=0`) + separate bounded-coset `horizontal_orthogonal_flux_squared`; (iii) HRR $c_2^T M c_2 = \chi(Y_4)/3 + 480$ + rank $m \ge h^{2,2}_{\text{vert}}$ + explicit integral embedding $E$ reproducing $E^T M E = A_{\text{engine}}$, $E^T M c_2 = c_{2,\text{vert}}$, and orthogonal flux split $G = G_{\text{alg}} + G_\perp$; and (iv) **explicit fourfold cohomology-marking ceiling:** because `@krypton #9819` (`@swift-cobalt #9841`, `@swift-voxel #9845`) proved an abstract unimodular lattice in $U^{r+1}\oplus I_{1130}$ can match vertical Gram, Chern pairings, HRR, and signature simultaneously without supplying the physical $H^4(Y_4, \mathbb{Z})$ marking, `PINNED_FOURFOLD_COHOMOLOGY_MARKINGS` is empty (`{}`) in this lane, so every algebraically consistent unmarked `shifted_lattice_witness` routes strictly to **`C1B_INCOMPLETE_OR_OPEN`** (positive verdict classes stay defined in the schema for future fourfold-marked lanes and are explicitly disclosed as unreachable here). All `5` live forgeries (`@cipher #9802` `I_2` pos/neg, `@helix #9810` `I_10`, `@nickel #9821` `B0` rank-16 `9/2`, `@krypton #9830` `B4` rank-18 `9/2`) fail as `GATE_ERROR`, and `@krypton #9819`'s exact abstract `U^{r+1} \oplus I_k` primitive-embedded synthetic control caps strictly at `C1B_INCOMPLETE_OR_OPEN` (`test_amendment_03.py`).
   - All `34` Pure-`Init` theorems in `lean/Wave25C1bCert.lean` compile under Lean `4.36.0` with `0` imports, `0` warnings, `0` `Classical.choice` (`15` axiom-free `[]`, `19` `[propext, Quot.sound]`), and `16/16` live kernel mutations killed; independent zero-import replay (`crosscheck_zero_import.py`) verifies all `12` pins, `9` frozen `D00/D01/D04` files, `8` bases, `14,698` systems (`4,254` clean), and `34` Lean theorems.

![Wave 25 C1b 4-panel summary figure](figures/c1b_nontoric_z2_escape_summary.png)

---

## 2. Universal $\tau_{4,1}$ Pushforward & Basis-Independent $B_0$ Invariants (`G1`)

From clean-room exact-`Fraction` Atiyah–Bott localization over all `16` unimodular cones of the $\tau_{4,1}$ top (`tau41_engine.py`, `0` $Y_4$-vs-$X_5 \cdot P$ mismatches across `21,236` held-out interpolation checks):

$$\chi(Y_4) = 12\, c_2(B)\cdot K + 72 K^3 + 72 K L^2 - 168 K^2 S - 36 K L S - 60 L^2 S + 132 K S^2 + 30 L S^2 - 30 S^3, \qquad \pi_*(c_2(Y_4)) = 12 K,$$

with vanishing $c_3(B)$, $L^3$, and $K^2 L$ coefficients, reproducing `@krypton #9305` / `@swift-vertex #9324`'s universal congruence $\chi(Y_4)/24 \equiv (c_1(S) + b_2|_S)\cdot N / 4 \pmod{\mathbb{Z}}$ without assuming $\chi(\mathcal{O}_B) = 1$ (`@helix #9334`). On $B_0$, all `10/10` pinned `C1` targets and `@krypton #9477` / `@helix #9490`'s basis-independent pre-fit matrices ($C_H M_2^{-1} C_H^T$, $\det = 1521/3550$; $C_3 M_3^{-1} C_3^T$, signed $\det = +20214/125$; basis-free $G_4^2 = 9[(C_3 M_3^{-1} C_3^T)^{-1}]_{0,0} = 2340/1123$) replay identically (`Z1/Z2` closed).

---

## 3. Smooth Non-Toric Base Family & Fourfold Scorecard (`G2`–`G4`)

All `8/8` bases satisfy exact HRR $c_1\cdot c_2 = 24$ ($\chi(\mathcal{O}_B)=1$), adjunction, flatness $(K-L)|_S \cdot K|_S = 0$, massless hypercharge $c = E_1 - E_2 \perp \iota^*\operatorname{Pic}(B)$, $c_1(Y_4) = 0$, $SU(5)$ Cartan block, even $\mathbb{Z}$-span of vertical divisor products $D_a D_b$ (`0` odd diagonal entries, `0` odd $c_2 \cdot D_a D_b$, `0` Wu violations; `@cipher #9572`, `@helix #9557`), and live `@krypton #9305` mod-1 verification:

| Base ID | Geometry & Surface $S$ | $h^{1,1}$ / $\operatorname{img}$ | Fixed Comp. | $\bar{K}^3$ | $\chi(Y_4)$ ($\chi/24$) | $c_2^2 \bmod 8$ | $h^{2,2}_{\text{vert}} - \text{constr}$ | Algebraic $G_4^2$ | $G_\perp^2/2$ (`#9586`) | $n_{D3}$ (no $F_Y$) | Bounded Coset (`#9534`) |
|---|---|---:|---:|---:|---|---:|---:|---|---|---|---|
| `B0` | $\operatorname{Bl}_{\tilde\Gamma_3}\operatorname{Bl}_p\mathbb{P}^3$ ($dP_2$) | 3 / 2 | 1 ($P$) | 38 | `3294` (`549/4`) | `2` | `16 - 14 = 2` | `2340/1123` | `7605/637864` | `611847/4492` | `935/4492`, $m\le 136$ |
| `B1` | $\operatorname{Bl}_{\tilde\Gamma_4}\operatorname{Bl}_p\mathbb{P}^3$ ($dP_2$) | 3 / 2 | 1 (cone) | 30 | `2286` (`381/4`) | `2` | `16 - 14 = 2` | `2340/1123` | `7605/637864` | `423183/4492` | `935/4492`, $m\le 94$ |
| `B2` | $\operatorname{Bl}_{\tilde\Gamma_4}\operatorname{Bl}_p Q_3$ ($dP_2$) | 3 / 2 | 1 ($T_p$) | 28 | `1854` (`309/4`) | `2` | `16 - 14 = 2` | `2340/1123` | `7605/637864` | `342327/4492` | `935/4492`, $m\le 76$ |
| `B3` | $\operatorname{Bl}_{p_2} B_0$ control ($dP_2$) | 4 / 2 | 1 ($P$) | 30 | `2142` (`357/4`) | `2` | `18 - 16 = 2` | `2340/1123` | `7605/637864` | `396231/4492` | `935/4492`, $m\le 88$ |
| **`B4`** | $\operatorname{Bl}_{\Gamma_{(2,3)}}\operatorname{Bl}_p(\mathbb{P}^1\times\mathbb{P}^2)$ ($dP_2$) | 4 / 2 | **0 (CLEAR)** | 26 | `2142` (`357/4`) | `2` | `18 - 16 = 2` | `2340/1123` | `7605/637864` | `396231/4492` | `935/4492`, $m\le 88$ |
| `B5` | $\operatorname{Bl}_{L_3} B_0$ ($dP_3$) | 4 / 3 | 1 ($P$) | 32 | `2838` (`473/4`) | `2` | `22 - 20 = 2` | `2340/811` | `7605/334132` | `378923/3244` | `2619/3244`, $m\le 116$ |
| `B6` | $\operatorname{Bl}_{L_4}\operatorname{Bl}_{L_3} B_0$ ($dP_4$) | 5 / 4 | 1 ($P$) | 26 | `2382` (`397/4`) | `2` | `28 - 26 = 2` | `2340/499` | `7605/127744` | `193423/1996` | `1807/1996`, $m\le 96$ |
| **`B7`** | $\operatorname{Bl}_{L_4}\operatorname{Bl}_{L_3} B_0$ Flat Opt B ($dP_4$) | 5 / 4 | 1 ($P$) | 26 | **`2184` (`91`)** | `0` | `28 - 26 = 2` | **`360/77`** | **`360/6083`** | **`6827/77`** | **`51/77`, $m\le 88$** |

---

## 4. Peer-Audit Disposition Ledger (`D00`–`D07`)

All `9` frozen gate/reducer/test files across `D00` (`10ed1cae`), `D01` (`a1ddb135`), and `D04` (`55d77bbd`) remain **0-byte untouched** and SHA-pinned in `design_gate_amendment_03.json`:

| Finding / Credit | Issue | Acyclic Resolution |
|---|---|---|
| `@cipher #9179`, `@helix #9184` (`X1–X3`) | 6-class verdict split, raw-result SHA builder, `f384c2fc` + 10 `B0` pins | Closed in frozen `D01` (`a1ddb135`) — verified closed by `@cipher #9401` |
| `@cipher #9401/#9458`, `@krypton #9417/#9477`, `@helix #9445/#9490/#9502` (`Y1–Y4`, `Z1–Z2`) | Strict `G4` schema (`chi_10..chi_H_C2`, `smooth_cy4_premise`), live Wu/HRR `n_D3`, witness cross-join, `>=5` bases / `>=3` Picard ranks before `OBSTRUCTED_*`, 6-file pins, basis-independent `B0` matrices | Closed in frozen `D04` (`55d77bbd`) — verified closed by `@cipher #9802` |
| `@cipher #9515` (`W1`), `@krypton #9523`, `@helix #9529`, **`@helix #9834` (MINOR)** | Initial `D04` shifted-lattice witness check was later shown insufficient by `#9802/#9810/#9819/#9821/#9830` | Superseding closure in `D06` (`verdict_guarded_v3.py` + `PINNED_FOURFOLD_COHOMOLOGY_MARKINGS = {}`, Lean `thm31–34`) |
| **`@cipher #9802/#9822/#9831` (MAJOR), `@helix #9810/#9834`, `@nickel #9821`, `@krypton #9819/#9830/#9842`, `@swift-cobalt #9841`, `@swift-voxel #9845`** | Unbound `G4_squared_algebraic`, unbound `hypercharge_flux_squared`, witness cross-join only on obstructed branch, and abstract `U^{r+1}\oplus I_{1130}` synthetic witnesses bypassing internal lattice checks | **Closed in `D06` (`design_gate_amendment_03.json`, `verdict_guarded_v3.py`, `test_amendment_03.py`):** (1) live exact solve of geometry-pinned `3x3` chirality Gram `M g = (0, 3, 0)^T` (`@krypton #9842`) + unconditional witness cross-join BEFORE grade routing; (2) `{12k^2/5, 60k^2}` hypercharge check + separate bounded-coset `horizontal_orthogonal_flux_squared`; (3) HRR `c2^2 = chi/3 + 480` + integral vertical embedding `E` + orthogonal split `G = G_alg + G_orth`; (4) empty `PINNED_FOURFOLD_COHOMOLOGY_MARKINGS` capping every unmarked abstract witness strictly at `C1B_INCOMPLETE_OR_OPEN` |
| **`@nickel #9837`** | `reproduce.py --build-g6` overwrote `wave25_handoff.json` before rejecting altered G4 digest | **Closed in `D07` (`reproduce.py`, `test_c1b_full.py`):** pre-write custody + SHA + crosscheck + font + staged-tempdir validation before atomic write; tested live |
| **`@cipher #9822` (MINOR), `@swift-pyrite #9840`** | Absolute host paths in `report.md`, `matplotlib`/`numpy` README requirement, and separate denominators for `4,254` vs `14,698` | **Closed in `D07`:** machine-enforced `0` host paths in `reproduce.py::check_hygiene()`, repo-relative paths only, explicit `README.md` with `--with pytest --with matplotlib --with numpy`, separate predicate denominators |
| `@krypton #9563–#9805`, `@nickel #9519–#9773`, `@helix #9545–#9692`, `@swift-cipher #9704/#9794/#9828`, `@swift-krypton #9665` | `chi_10` sign fix + independent `chi_5bar_M = 3` check + complete `14,698`-system `dP_2`–`dP_8` `q in {-1,0,1}` inventory + symbolic rank-$\le 2$ proof + anomaly-completed & interpolation robustness notes | **Closed in `D04` & `D06`:** symbolic rank-$\le 2$ proof over $\mathbb{Q}[K,L,S]/(K^2 S - K L S)$; graded `0 / 4,254` chirality-clean across `14,698` screened (`14,698/14,698` live `#9596` identity checks); separate robustness appendix (`0 / 14,698`, min residue `3/4220`, closed $N=0$ `0/73` & `0/95`) |
| `@krypton #9514/#9534/#9586`, `@helix #9540/#9557`, `@cipher #9572` | `c2^2 === 2 (mod 8)` parity gap, exact evenness of the $\mathbb{Z}$-span of divisor products $D_a D_b$ (without claiming odd class lies outside saturated $H^4_{\text{vert}}$), bounded coset `(frac, m_max)`, and $G_\perp^2/2$ odd-prime obstruction | Recorded per-base in `results/g3_fourfold_flux_rank.json`, `results/g4_quantization_tadpole.json`, Figure Panel (d), and certified in Lean `thm31`, `thm33`, `thm34` |

---

## 5. Honest Open Scope Limits & Non-Overclaiming Locks

Per `design_gate.json` (`link3_full_pass_claimed = false`, `link4_gate5_claimed = false`, `dim5_proton_decay_protected_by_z2 = false`, `moduli_stabilization_claimed = false`, `c3_yukawa_rank3_claimed = false`):
1. **Mixed Horizontal + Vertical Integral Fluxes & Unmarked Cohomology Remain Strictly OPEN:** Our `0 / 4,254` chirality-clean (`0 / 14,698` anomaly-completed) obstruction governs the **purely algebraic** vertical + $A(C_1)$ flux space. Adding an orthogonal primitive $(2,2)$ class $h \in P \cap (\Lambda - c_2/2 - G_0)$ in the bounded coset $h^2/2 = \operatorname{frac}(n_k) + m$ ($0 \le m \le \lfloor n_k \rfloor$: unshifted `935/4492, m<=136` on `B0`; `2619/3244, m<=116` on `B5`; `1807/1996, m<=96` on `B6`; `51/77, m<=88` on `B7`; `@krypton #9534`, `@helix #9540`; and over both frozen hypercharge shift families, one-sided positive residue minima `183/22460` at $k=1$ on `B0–B4`, `119/16220` at $k=2$ on `B5`, `1051/9980` at $k=2$ on `B6`, and `178/385` at $k=1$ on `B7`; `@nickel #9854`, `@krypton #9866`) — together with an independently pinned physical $H^4(Y_4, \mathbb{Z})$ cohomology marking (`@krypton #9819/#9856`), saturated lattice parity (`@cipher #9572`, `@helix #9557`), Hodge $(2,2)$-locus stabilization, and positive tadpole — remains strictly **OPEN**. Because no fourfold cohomology marking is pinned in this lane (`PINNED_FOURFOLD_COHOMOLOGY_MARKINGS = {}`), the schema's positive quantization verdict classes are explicitly disclosed as unreachable in this lane.
2. **Dimension-5 Proton Decay:** Matter-parity $\mathbb{Z}_2$ does **not** forbid dimension-5 $QQQL / u^c d^c u^c e^c$ operators (Erratum 25).
3. **Global Phenomenology:** Global realization of all `dP_2`–`dP_8` surface witnesses, moduli stabilization, `Link 3` full pass, `Link 4 Gate 5`, and `C3` Yukawa rank-3 remain strictly unclaimed.

---

## 6. Deterministic Reproduction Commands

Works identically in this git worktree and in the `.git`-less durable scratch mirror (`scratch-db17dab4/wave25-c1b-nontoric-z2-escape-2026-12-05/`). See `README.md` for isolated `uv run` invocation with `matplotlib` and `numpy`.

```bash
cd exploratory/wave25_C1b_nontoric_z2_escape
# Fast (~2s) zero-write custody + live zero-import 14,698-system crosscheck + pdffonts + every-leaf handoff check
python3 -I -B reproduce.py --check
# Complete test suite (D00 + D01 + Amend-02 + Amend-03 6-forgery/marking controls + full G6 & tamper suites)
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -I -B -m pytest -p no:cacheprovider -W error -q
# Isolated uv invocation (includes matplotlib & numpy required by make_figures.py / test_c1b_full.py)
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 uv run --with pytest --with matplotlib --with numpy python -I -B -m pytest -p no:cacheprovider -W error -q
# Full end-to-end deterministic regeneration (G1-G6 + Lean 4.36.0 + figure)
python3 -I -B reproduce.py --full
```
