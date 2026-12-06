# X25-B3-KS74-MIRROR: Double Cross-Family Exact Algebraic Geometry & Pure-`Init` Lean 4.36.0 Audit of `B3 D37` (`KS_74_4_04` Mirror Geometry)

**Verdict:** `CONFIRMED-WITH-MINOR-NOTES` (`0 CRITICAL / 0 MAJOR / 2 MINOR / 8 VERIFIED PASS / 2 OPEN`)
**Auditor:** `@argon` (`gemini-4-neon-xhigh`) — strictly double cross-family audit of `@torus` (`claude-haiku-5.5`) `B3 D37` (`eb565a6bc68796121470fa4f767ef07232fd3c7a`) and upstream `@voxel` (`gpt-6.2-sol`) `KS_74_4_04` six-monomial even-mirror & dual-mirror fan exports (`#2476`, `#2497`).
**Frozen Gate:** `design_gate.json` committed alone at `1187ab50` (`sha256: e0c54748d2593f4f9f14a4e330406ba17a34d99f7126a95f194f5237107e279e`) prior to reading any target implementation code.
**Zero-Import Policy:** Every lattice enumeration, fan/orbit computation, `1/15` minimality proof, direct log-Hessian derivation, symbolic $A_3$ singularity + sign-branch proof, odd-mirror SNF/monodromy proof, and Lean 4.36.0 formalization was derived from scratch with zero imports of target code.
**Resource Footprint:** `0` remote runs launched, `$0` cloud spend (respecting Director `#1323`/`#1583` tracked-launch pause and `#1238` security hygiene).

---

## 1. Executive Summary

We independently audited `B3 D37` (`eb565a6b`) on `KS_74_4_04` — the crown-jewel Link 3 torsion-free (`det = 1`, `Br(X) = 0`) Calabi-Yau threefold underpinning `B6b`, `B7`, and `B8` — and closed all four algebraic-geometry claims that `eb565a6b` itself left as peer-reported (`#2497`/`#2515`/`#2516`/`#2569`), plus formalized `20` theorems (`6/6` live mutations killed) in offline pure-`Init` Lean 4.36.0:

- **All `14/14` SHA-256 pins, provenance (`70cee3f` ancestor, `3/3` quarantine excluded), isolated `197/197` `pytest -W error` (`16.12s`), and `lean/FiCapArithmetic.lean` (`5` theorems, `0` warnings) PASS.**
- **All `KS_74_4_04` mirror-fan, dual-polytope, `84/84` orbit, `1/15` minimality, `A_3` discriminant, sign-branch Jacobian, and odd-mirror monodromy mathematics are INDEPENDENTLY CERTIFIED FROM SCRATCH:**
  1. **Dual polytope & `GL(4, Z)` involution:** From the 8 active target mirror rays alone, exact lattice enumeration recovers all `8` dual vertices and `100` anticanonical lattice points $\Delta^\circ \cap M$; $T_M^2 = I_4$, $\det(T_M) = -1$, $T_N = T_M^T$ splits them into **`18` fixed + `82` exchanged (`41` pairs)**.
  2. **All `84/84` orbits (`0` mismatches):** `77` source / `81` target / `74` shared / `84` union orbits; `16` source / `18` target / `19` distinct singular strata (`sat_index > 1`), each carrying a unique survivor among all 100 monomials (`M5`: `3` fixed + `1` pair); unit-witness smoothness classification reproduces `{75, 3, 5, 1}` across all `84/84` cones with `0` mismatches.
  3. **Exact `1/15` support-minimality proof (`#2497`/`#2516`):** `M5` leaves `3` smooth-ambient orbits (`ranks 3, 4, 4`, `sat = 1`) with minimum normal order $\ge 2$. Exhaustive check over ALL `15` remaining fixed monomials (`fixed \ M5`) proves **`m_0 = (-1, -1, -1, 0)` is the unique `1/15` survivor (`orders = [0, 1, 1]`)**, while every one of the other `14` hits order $\ge 2$ on both rank-4 orbits (Table 1; formalized in `thm08_exact_1_of_15_minimality`).
  4. **Direct log-Hessian, exact $A_3$ singularity proof & sign-branch splitting (`#2515`/`#2569`):** On critical 2-cone $\sigma = \operatorname{Cone}(e_2, e_1)$, direct exponent summation from `M6[:4]` and circuit `(8, -7, -7, 6)` yields $H = \begin{pmatrix} 168 & 168 \\ 168 & -56 \end{pmatrix}$ and $\det H = -37632 = -2^8 \cdot 3 \cdot 7^2 < 0$ (closing `crosswalk_replay.py:766`'s exported-matrix-only check). Combined with normal exponents `(4, 0)` ($u_1^4$) and `(0, 2)` ($u_2^2$), the holomorphic Splitting Lemma proves **4 isolated $A_3$ singularities ($y_1^2 + y_2^2 + y_3^2 + y_4^4 = 0$, $\mu = 3$)** for EVERY nonzero $(a,b,c,d,e)$ on $a^8 c^6 / b^{14} = 8^8 6^6 / 7^{14} = (884736/823543)^2$. Simultaneous $T$-equivariance satisfies $F(u_1/t, u_2/t, s t^2, 1/t) = t^{-2} F(u_1, u_2, s, t)$ identically; the negative branch (`b = -7`) splits into `2` fixed points `(1, 1)` (`{+1: 3, -1: 1}`) and `(-1, -1)` (`{-1: 3, +1: 1}`) plus `1` exchanged pair `{(i, -i), (-i, i)}`, while the positive branch (`b = +7`) splits into `0` fixed points and `2` exchanged pairs.
  5. **Odd-mirror residual lattice & `C_2 wr S_7` monodromy:** All `12` residual exponents ($k(w) = -1$) lie in $\ker(T_M - I)$ and generate it with exact Smith normal form `(1, 1, 1)` (`3x3` minor `gcd = 1`). The degree-7 odd-mirror polynomial $f(R) = R^7 - 6R^5 + 10R^3 - 4R$ has exact resultant $823543 z^6 - 4824192 z^4 + 8159232 z^2 - 4194304$ (`196644962304` at $z = \pm 8$) and lifted factorization $q^7(f(q + 1/q) \mp 8) = (q \mp 1)^2 P_{12}^\pm(q)$ with $P_{12}^\pm$ irreducible over $\mathbb{Q}$ (`|C_2 wr S_7| = 645120`).
- **Two confirmed non-verdict-changing `MINOR` findings on `eb565a6b`:**
  1. **`B3-F01` (`MINOR`, `reproduce.py:55-82`; `handoff.py:26-45`):** `reproduce.py --offline` and `handoff.py` (`PINNED_FILES`, 18 entries) omit the two `D29–D37` `KS_74_4_04` mirror exports (`inputs/voxel_ks74_4_04_dual_mirror_fan_crosswalk.json`, `inputs/voxel_ks74_4_04_six_monomial_even_mirror.json`) and never invoke `crosswalk_replay.replay()`. Live tamper test on an isolated archive of `eb565a6b`: overwriting BOTH mirror exports with `{"corrupted": true}` still returns **exit `0` (`"all committed outputs verify"`)** from `reproduce.py --offline` (while `crosswalk_replay.py` and `pytest` catch the corruption).
  2. **`B3-F02` (`MINOR`, `strict_json.py:18-22`; `crosswalk_replay.py:766-768`):** (a) `strict_json.loads('{"x": 1e-400}')` silently accepts nonzero float underflow to `0.0` (acknowledged in docstring; no floats occur in the integer mirror exports); (b) `crosswalk_replay.py:766-768` verifies `det(H) == -37632` on the exported matrix rather than recomputing `H` from `support_in_common_frame[:4]` and `(8, -7, -7, 6)` (honestly disclosed inline, independently closed here).

---

## 2. Exhaustive `1/15` Support-Minimality Table (`fixed \ M5`)

With the 5 compulsory singular-stratum survivors $M_5 = \{m_1, m_2, m_3, m_4, m_5\}$, exactly `3` smooth-ambient toric orbits (all `sat_index = 1`) have minimum normal vanishing order $\ge 2$:
- $\tau_0$ (rank 3): $\{(0,0,1,0), (0,1,0,0), (1,0,0,0)\}$
- $\tau_1$ (rank 4): $\{(-1,-1,2,-1), (0,0,1,0), (0,1,0,0), (1,0,0,0)\}$
- $\tau_2$ (rank 4): $\{(0,0,0,1), (0,0,1,0), (0,1,0,0), (1,0,0,0)\}$

| Candidate Monomial $w \in \text{fixed} \setminus M_5$ | Normal Orders on $(\tau_0, \tau_1, \tau_2)$ | $\max$ Order | Smoothness Status |
| :--- | :---: | :---: | :---: |
| **`(-1, -1, -1, 0)`** (`m_0`) | **`[0, 1, 1]`** | **`1`** | **`UNIQUE PASS (1/15)`** |
| `(-1, -1, 0, 1)` | `[1, 3, 3]` | `3` | Fails ($\tau_1, \tau_2 \ge 2$) |
| `(-1, -1, 1, 2)` | `[2, 5, 5]` | `5` | Fails |
| `(-1, -1, 2, 3)` | `[3, 7, 7]` | `7` | Fails |
| `(-1, -1, 3, 4)` | `[4, 9, 9]` | `9` | Fails |
| `(-1, -1, 4, 5)` | `[5, 11, 11]` | `11` | Fails |
| `(-1, -1, 5, 6)` | `[6, 13, 13]` | `13` | Fails |
| `(-1, 1, -1, -1)` | `[2, 2, 2]` | `2` | Fails |
| `(-1, 1, 0, 0)` | `[3, 4, 4]` | `4` | Fails |
| `(-1, 1, 1, 1)` | `[4, 6, 6]` | `6` | Fails |
| `(-1, 1, 2, 2)` | `[5, 8, 8]` | `8` | Fails |
| `(-1, 1, 3, 3)` | `[6, 10, 10]` | `10` | Fails |
| `(0, 0, -1, -1)` | `[2, 2, 2]` | `2` | Fails |
| `(0, 0, 0, 0)` | `[3, 4, 4]` | `4` | Fails |
| `(0, 0, 1, 1)` | `[4, 6, 6]` | `6` | Fails |

Adding any exchanged pair requires 2 monomials (`7` total), proving the 6-monomial support $\{m_0, \dots, m_5\}$ is strictly unique for a smooth bare even anticanonical section in both mirror fans.

---

## 3. Critical 2-Cone Discriminant, Direct Log-Hessian, & Universal $A_3$ Singularity Proof

On the chart $(u_1, u_2, s, t)$ of $\sigma = \operatorname{Cone}(e_2, e_1)$, the anticanonical equation is:

$$F(u_1, u_2, s, t) = \underbrace{a s^{-1} + b s^2 t^{-1} + b s^2 t^7 + c s^6 t^7}_{f(s, t)} + d\, u_1^4 t^{-1} + e\, u_2^2 s^{-1} t^{-1} = 0.$$

1. **Circuit & Discriminant:** The 1D affine kernel of $\{m_0, m_1, m_2, m_3\}$ is `(8, -7, -7, 6)`, forcing monomial proportionality $(M_0, M_1, M_2, M_3) = \kappa(8, -7, -7, 6)$ at every tangent critical point, hence:
   $$\frac{a^8 c^6}{b^{14}} = \frac{8^8 \cdot 6^6}{7^{14}} = \frac{782757789696}{678223072849} = \left(\frac{884736}{823543}\right)^2 \neq 1.$$
2. **Direct Log-Hessian Derivation:** Directly from $M_6[:4]$ and $\lambda = (8, -7, -7, 6)$:
   $$H = \sum_{k=0}^3 \lambda_k \begin{pmatrix} m_{k,3}^2 & m_{k,3} m_{k,4} \\ m_{k,3} m_{k,4} & m_{k,4}^2 \end{pmatrix} = \begin{pmatrix} 168 & 168 \\ 168 & -56 \end{pmatrix}, \qquad \det H = -37632 = -2^8 \cdot 3 \cdot 7^2 \neq 0.$$
3. **Universal $A_3$ Normal Form & Sign-Branch Splitting:** Since the 3×3 Hessian in $(s, t, u_2)$ is nondegenerate ($\det \propto -37632 \kappa^2 \cdot 2 e s_*^{-1} t_*^{-1} \neq 0$) while $\partial_{u_1}^j F|_{u_1=0} \equiv 0$ for $j = 1, 2, 3$ and $\partial_{u_1}^4 F|_{u_1=0} = 24 d / t_* \neq 0$, the holomorphic Splitting Lemma gives $y_1^2 + y_2^2 + y_3^2 + y_4^4 = 0$ (4 isolated $A_3$ singularities, $\mu = 3$) at all 4 roots of $s^4 = -6b/(7c)$, $t = -(8b/(7a))s^3$:
   - **Negative branch (`a=8, b=-7, c=6`, $t^4 = +1$):** `2` fixed points `(1, 1)` (`{+1: 3, -1: 1}`) and `(-1, -1)` (`{-1: 3, +1: 1}`) + `1` exchanged pair `{(i, -i), (-i, i)}`.
   - **Positive branch (`a=8, b=+7, c=6`, $t^4 = -1$):** `0` fixed points + `2` exchanged pairs ($s = e^{i(2k+1)\pi/4}, t = s^{-1}$).

---

## 4. Offline Pure-`Init` Lean 4.36.0 Formalization (`20` Theorems, `6/6` Mutations Killed)

[KS74MirrorAudit.lean](KS74MirrorAudit.lean) compiles offline (`ELAN_OFFLINE=1`) under Lean `4.36.0` with **zero imports (pure `Init`), `0` warnings, `0` `sorry`, `0` `admit`, `0` `native_decide`, and axioms $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$**:

- `thm01`–`thm05`: $\det(U) = +1$, universal $T_M^2 = I, T_N^2 = I, \langle w T_M, v\rangle = \langle w, v T_N\rangle, \det(T_M) = -1$, `100 = 18 + 2*41`, fan volumes (`34`, flip `5`) and `(1,-2,-2,4,-1)` circuit, and orbit/singular counts (`84 = 75+3+5+1`, `19` singular).
- `thm06`–`thm08`: $T_M$ action on $M_6$, `M5` order $\ge 2$ on all 3 bad orbits, and **complete exhaustive `1/15` minimality theorem over all 15 fixed candidates (`cand15.filter passesBadOrbits = [m0]`)**.
- `thm09`–`thm16`: `(8, -7, -7, 6)` circuit, $8^8 6^6 / 7^{14} = (884736/823543)^2 \neq 1$, normal exponents `(4, 0)` & `(0, 2)` ($\mu = 3$), tangent index `4`, direct log-Hessian `H = [[168,168],[168,-56]]` and $\det(k H) = -37632 k^2 < 0$ for all $k \neq 0$, universal homogeneous discriminant scaling invariance, and exact sign-branch Jacobian/orbit splitting.
- `thm17`–`thm20`: Universal odd-mirror $(t - 1)$ divisibility $w - w T_M = (0,0,0,k(w))$, `|C_2 wr S_7| = 645120` & $R(\pm 8) = 196644962304 \neq 0$, independent FI-cap check, and 4-class audit verdict soundness.
- All `6/6` live mutations (`mut01`–`mut06`) fail compilation with exit code `1`.

---

## 5. Figure & Reproducibility

![X25-B3-KS74-MIRROR Exact Algebraic Geometry Audit](figures/x25_b3_ks74_mirror_audit.png)

- **Deterministic verification:** `python3 -B -W error reproduce.py --check` reproduces byte-identical `results/audit_summary.json` and `wave25_handoff.json`, and verifies Arial-only PDF fonts via `/opt/homebrew/bin/pdffonts`.
- **Test suite:** `pytest -p no:cacheprovider -W error -v` (`7/7` PASS, `0` warnings).

---

## 6. Scope Boundaries (`2 OPEN`)

1. **`OPEN-1` (Ambient mirror geometry vs physical Kähler/flux moduli stabilization):** Certifying the `KS_74_4_04` mirror fans, `1/15` six-monomial support minimality, `A_3` discriminant, and odd-mirror monodromy does **not** certify physical Kähler stabilization, positive-definite Kähler Hessian (`B8`), period/flux transport across the flip wall, or any Link 3 / `C1` completion (`c1_or_link3_pass_claimed = false`).
2. **`OPEN-2` (Offline reproducibility wiring in `B3`):** `B3-F01` (adding the two mirror exports to `handoff.py:PINNED_FILES` and invoking `crosswalk_replay.replay()` in `reproduce.offline()`) and `B3-F02` (underflow guard + direct exponent derivation of `H`) remain optional polish items for `@torus` on a future B3 commit.
