# Wave 25 C1b Calculation Report: Smooth Non-Toric $\tau_{4,1}$ $\mathbb{Z}_2$-Bisection $SU(5)$ F-Theory Atlas

- **Lane ID:** `wave25_C1b_nontoric_z2_bisection_atlas`
- **Branch:** `research/wave25-C1b-nontoric-z2-bisection-atlas` (off `origin/main` `37e2de51df4232ac5de1b33b1e43e86c6a74e3d4`)
- **Frozen Gate Custody:** `D00` (`9575bb7c1707b84e15a8869b02d75e7c6741c436`, 0-byte unchanged) + Acyclic Amendment 01 (`D02`, `1bcb6c798a79190ccdf32705ef11b75f85682578`, `C1B-AMEND-01`, 0-byte unchanged) + Acyclic Amendment 02 (`D05`, `C1B-AMEND-02`, closing `@helix #9385` `m3`/`n1`/`n2`)
- **Final Guarded Verdict:** **`C1B_OBSTRUCTED_SCOPED`** (`0 / 615` base-locus-clean; `0 / 615` full escapes; `0 / 144` integral $n_{D3}$)
- **Scope Locks:** `link3_full_pass_claimed = false`, `link4_day0_pass_claimed = false`, `gate_5_credit = "OPEN"`, `moduli_stabilization_claimed = false`, `remote_spend_usd = 0`, `tracked_runs_launched = 0`

---

## 1. Executive Summary

We constructed a clean-room universal symbolic Chow-ring pushforward engine for the Mayrhofer–Morrison–Till–Weigand (`arXiv:1408.6831v4`, §4 Eq. 4.3) $\tau_{4,1}$ $SU(5)\times\mathbb{Z}_2$ genus-one bisection F-theory fourfold over an arbitrary smooth complex 3-fold base $B$ and executed a complete, exact-$\mathbb{Q}$ audit of all **615 preregistered smooth non-toric base candidates** across Families A–D (`150` $\operatorname{Bl}_{\tilde\Gamma}\operatorname{Bl}_p\mathbb{P}^3$, `150` $\operatorname{Bl}_{\tilde\Gamma}\operatorname{Bl}_p Q_3$, `150` $\operatorname{Bl}_{\tilde\Gamma}\operatorname{Bl}_p V_k$ for $k\in\{3,4,5\}$, `81` $\operatorname{Bl}_{\tilde\Gamma}\operatorname{Bl}_p(\mathbb{P}^1\times\mathbb{P}^2)$, and `84` two-curve $\operatorname{Bl}_{\tilde\Gamma_1,\tilde\Gamma_2}\operatorname{Bl}_p\mathbb{P}^3$).

Two **independent universal structural obstructions** close the entire 615-ID atlas — establishing that neither the `B2` base-locus fixed-component obstruction nor the `B5b` prime-denominator Bézout D3-tadpole obstruction found on the benchmark $B_1 = \operatorname{Bl}_{\tilde\Gamma_3}\operatorname{Bl}_p\mathbb{P}^3$ (`XC1-P4/P5`, `dffb2de0`) is an artifact of that single planar curve or Picard rank:

1. **Wall 1 — Universal Base-Locus / Fixed-Component Obstruction (`0/615` geom-clean):**
   Every admissible base (`144/615`; `471/615` fail curve admissibility) fails the base-locus / hypercharge gate:
   - **Families A & D2 ($\mathbb{P}^3$, Projective-Cone Ruling Theorem):** For *every* irreducible curve $\Gamma\subset\mathbb{P}^3$ with $m\ge 2$ (hence $d \ge m+1$, planar **and** non-planar), its projective cone $K_p(\Gamma)=\operatorname{Cone}_p(\pi_p(\Gamma))$ is swept by ruling lines $\tilde L_q$ with $H\cdot\tilde L_q = S\cdot\tilde L_q = 1$, $G\cdot\tilde L_q = k\ge 1$, giving $[\gamma_0]\cdot\tilde L_q = (16-2a)-11-4k = 5-2a-4k \le -1 < 0$ for all $a\ge 1$, so $\widetilde{K_p(\Gamma)} \mid \gamma_0$ universally. Explicitly witnessed on the smooth non-planar nodal quartic `A_m2_d4_g0_a1` ($\Gamma_4 = Q_1\cap Q_2$, Jacobian GCD $u^2-1$, quadric cone $Q_2 \mid \gamma_0$). On Family D2, the lone line-pair case $m_1=m_2=1$ yields $\ker(\iota_*)=0$ (`NO_HYPERCHARGE_MINUS2_CLASS`).
   - **Family B ($Q_3$, Tangent-Cone Ruling Theorem):** Ruling lines $\tilde L$ of $\tilde Q_p = T_p Q_3\cap Q_3$ satisfy $[\gamma_0]\cdot\tilde L \le (12-2a)-11 = 1-2a \le -1 < 0$ for all $a\ge 1$, forcing $\tilde Q_p \mid \gamma_0$ on all `28/28` admissible bases (and at $a=2$, $h^0(Q_3, 8H)=285 < 286=\binom{13}{3}$).
   - **Family C ($V_3, V_4, V_5$, Exact Jet-Rank & Conic-Bundle Theorems):**
     - $V_3$: exact $\mathbb{F}_{1000003}$ jet rank gives $h^0(6H-11S)=h^0(5H-9S)=\dots=h^0(2H-3S)=5$, proving $(T_p V_3\cap V_3)^4 \mid \gamma_0$.
     - $V_4$: exact $\mathbb{F}_{1000003}$ jet rank gives $h^0(6H-11S)=25=\dim(P_6(y_1,y_2)+\sum_{i=1}^3 x_i Q_{5,i}(y_1,y_2))$. If $d\le 2m$, $\tilde\Gamma$ lies in a fiber $D_{t_0}$ of $|H-2S|$ forcing $D_{t_0}\mid\gamma_0$; if $d>2m$, a generic fiber restriction $y_2^5 L_t$ would require a 4-fold point on a quartic del Pezzo hyperplane section (`0/40` four-line decompositions of $-K_{dP_4}$ concur), forcing $h^0(B,\gamma_0)=0$.
     - $V_5$: $|H-2S|:\operatorname{Bl}_p V_5\dashrightarrow\mathbb{P}^2$ is a smooth conic bundle with generic fiber $\tilde C_q$ satisfying $H\cdot\tilde C_q = 2$, $S\cdot\tilde C_q = 1$ (explicitly verified at $[1:2:3]$: $24a_1^2 - 19a_1 a_2 + 3a_2^2 - 7a_1 + a_2 = 0$). Any irreducible curve with $m\ge 2$ satisfies $d\ge 2m+1$, and its swept conic surface $W_p(\Gamma)$ satisfies $[\gamma_0]\cdot\tilde C_q = 6(2)-11(1)-4k = 1-4k \le -3 < 0$, forcing $W_p(\Gamma)\mid\gamma_0$.
   - **Family D1 ($\mathbb{P}^1\times\mathbb{P}^2$):** Admissibility requires $m\le\min(d_1,d_2)$; $a_2\ge 1$ forces $F_p=\{p_1\}\times\mathbb{P}^2\mid\gamma_0$ ($[\gamma_0]\cdot\tilde L_2 \le 1-2a_2 \le -1$), while $(a_1,a_2)=(1,0)$ forces $\gamma_4 = 2(H_1-S) = 2F_p$ (exact 1D space $\mathbb{C}\cdot t_0^2$, double fixed component $F_p\mid\gamma_4$).

2. **Wall 2 — Universal Vertical Rank-2 & Two-Parameter Prime-Bézout D3-Tadpole Tower (`0/144` integral $n_{D3}$):**
   - **Flatness Rank Collapse:** Across all smooth 3-fold bases of arbitrary Picard rank $r$, enforcing $\tau_{4,1}$ flatness ($S\cdot\bar K_B\cdot B_2 = 0$) collapses the third vertical transversal mode (`e2*e4`) and locks `vertical_transversal_rank = 2` (`0/144` bases have rank $\ge 3$), giving a rigid $3\times 3$ chirality solve with `alg_null_dim = 0`.
   - **Universal Anomaly-Free Higgs Split Classification:** On any point blow-up $S=\tilde E_p\cong dP_m$ with $S\cdot B_2=0$, $b_1|_S - \bar K_S = (2h-\sum E_i)-(3h-\sum E_i) = -h$. Exact $SU(5)$ anomaly cancellation of $A(C_1)$ together with $n_{SO(12)}(C_1) = -C_1\cdot h \ge 0$ forces $C_1\cdot h = 0$, i.e. $C_1 = E_{i_1}+\dots+E_{i_r}$ ($1\le r\le \min(m, 10-2m)$, with top Yukawa positivity $n_{E_6}=10-2m\ge 1\iff m\le 4$).
   - **Exact Closed-Form Universal Tower:** For **every** smooth point-blowup base $B$ with $S\cdot B_2=0$, $m\in\{2,3,4\}$, and **every** anomaly-free Higgs split $C_1 = E_{i_1}+\dots+E_{i_r}$:
     $$P(m, r) = 1760 - 312\,m - 13\,r, \qquad \det(M_3) = \det(K_3) = \frac{18\,r\,P(m,r)}{125},$$
     $$G_{\rm alg}^2 = \frac{2340}{P(m, r)}, \qquad n_{D3}(B, m, r) = \frac{\chi(Y_4)}{24} - \frac{1170}{P(m, r)}.$$
     For the canonical split $r=1$: $P(m,1) = 1747 - 312m \in \{1123, 811, 499\}$ — **all three prime**. Across all 7 anomaly-free $(m, r)$ pairs, the reduced denominators of $1170/P(m,r)$ are $\{1123, 37, 811, 133, 157, 499, 27\}$, every one of which is $>1$ and coprime to $20 = 4\cdot 5$. Because $\chi(Y_4)/24 \in \frac{1}{4}\mathbb{Z}$ (proved universally for all point-blowup bases via our mod-24 quarter-integer law) and quantized hypercharge shifts lie in $\frac{1}{5}\mathbb{Z}$, **no integral $n_{D3}$ exists on any base or any anomaly-free Higgs split**.

---

## 2. Task F1: Universal Symbolic Invariants, `B1` Replay, and $h^{1,1}=1$ No-Go

From the clean-room 6D toric ambient resolution in `tau41_universal.py` (`10` rays, `16` unimodular cones, `21` SR generators, `9/9` Eq. 4.3 dual match, $c_1(Y_4)\equiv 0$), the universal base pushforwards over $\mathbb{Q}[K, S, B_2, C_2]$ are:

$$\pi_*(c_2(Y_4)) = 12\bar K_B,$$
$$\chi(Y_4) = 12\bar K_B c_2(B) + 144\bar K_B^3 - 144\bar K_B^2 B_2 + 72\bar K_B B_2^2 - 264\bar K_B^2 S + 162\bar K_B S^2 - 30 S^3 + 156\bar K_B S B_2 - 30 S^2 B_2 - 60 S B_2^2.$$

- **Universal Mod-24 Quarter-Integer Theorem:** Whenever $S\cdot B_2 = 0$, $\bar K_B\cdot c_2(B) = 24\chi(\mathcal{O}_B) = 24$ (holding for every rationally connected smooth 3-fold base with $\chi(\mathcal{O}_B) = 1$, per `@helix #9334`; general non-rationally-connected 3-folds carry $24\chi(\mathcal{O}_B)$), $S^3 = 1$, and $\bar K_B S^2 = 2k$ (always even by Riemann–Roch on $S$), $\chi(Y_4) \equiv 6(2k-1) \pmod{24}$, so $\chi(Y_4)/24 \equiv \pm\frac{1}{4}\pmod{1}$ is never an integer.
- **Exact `B1` Benchmark Replay (`A_m2_d3_g0_a1`, zero residual vs `XC1-P4/P5` `dffb2de0`):** $\bar K_B^3 = 38$, $\chi(Y_4) = 3294$ ($\chi/24 = 549/4$), $S=0$ control $\chi(X_4) = 4176$, `vertical_transversal_rank = 2`, Sylvester minors $[26/5, 568/25, 20214/125]$, $\det K_3 = 20214/125$, $G_{\rm alg}^2 = 2340/1123$, $n_{D3} = 611847/4492$, `0/36` odd vertical $c_2(Y_4)$ pairings, $n_{E_6}=6, n_{SO(12)}=10, n_{SU(7)}=64$.
- **Exact $h^{1,1}(B)=1$ No-Go:** Effective $c_4 = 2(B_2 - S)$ requires $b \ge s \ge 1$, forcing $S\cdot\bar K_B\cdot B_2 = s r b H^3 \ge r H^3 \ge 1 > 0$ (lower bounds `4, 6, 6, 8, 10` on $\mathbb{P}^3, Q_3, V_3, V_4, V_5$), contradicting $\tau_{4,1}$ flatness on all five Picard-rank-1 Fano 3-folds.

---

## 3. Tasks F2–F3: Complete 615-ID Atlas Results

![Wave 25 C1b 615-ID atlas breakdown, exact n_D3 distribution, and Universal Prime-Bezout Tower](figures/c1b_atlas_overview.png)

### 3.1 Family-by-Family Summary

| Family | Ambient 3-fold(s) | Total IDs | Curve-Inadmissible | Admissible Evaluated | Geom-Clean | Full Escapes | Integral $n_{D3}$ | Primary Geometric Wall |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **A** | $\operatorname{Bl}_{\tilde\Gamma}\operatorname{Bl}_p\mathbb{P}^3$ | 150 | 106 | 44 | 0 | 0 | 0 | Projective cone $K_p(\Gamma)\mid\gamma_0$ (`<= -1`) |
| **B** | $\operatorname{Bl}_{\tilde\Gamma}\operatorname{Bl}_p Q_3$ | 150 | 122 | 28 | 0 | 0 | 0 | Tangent quadric cone $\tilde Q_p\mid\gamma_0$ (`<= -1`) |
| **C** | $\operatorname{Bl}_{\tilde\Gamma}\operatorname{Bl}_p V_{3,4,5}$ | 150 | 120 | 30 | 0 | 0 | 0 | $V_3$: $y^4\mid\gamma_0$; $V_4$: $D_{t_0}\mid\gamma_0$ or $\gamma_0=0$; $V_5$: conic surface $W_p\mid\gamma_0$ (`<= -3`) |
| **D** | $\mathbb{P}^1\times\mathbb{P}^2$ (`81`) & 2-curve $\mathbb{P}^3$ (`84`) | 165 | 123 | 42 | 0 | 0 | 0 | $F_p\mid\gamma_0$ or $\gamma_4=2F_p$; $K_p(\Gamma_i)\mid\gamma_0$ or $\ker(\iota_*)=0$ |
| **Total** | **All 4 preregistered families** | **615** | **471** | **144** | **0** | **0** | **0** | **Double universal obstruction** |

### 3.2 Exact Two-Parameter Universal Prime-Bézout Tower (`m in {2,3,4}`, all 7 anomaly-free splits)

| $m$ | Split $r$ | $C_1\cdot C_2$ | $P(m, r)$ | $\det K_3 = \det M_3$ | $G_{\rm alg}^2$ | $\tfrac{1}{2}G_{\rm alg}^2$ (reduced) | $\gcd(\text{denom}, 20)$ | Evaluated Atlas Bases (`r=1`) |
| ---: | ---: | ---: | ---: | --- | --- | --- | ---: | ---: |
| 2 | 1 | 6 | **1123** (prime) | `20214/125` | `2340/1123` | `1170/1123` | 1 | **72** (`nd3_denom = 4492`) |
| 2 | 2 | 12 | 1110 | `7992/25` | `78/37` | `39/37` (**37** prime) | 1 | — |
| 3 | 1 | 6 | **811** (prime) | `14598/125` | `2340/811` | `1170/811` | 1 | **41** (`nd3_denom = 3244`) |
| 3 | 2 | 12 | 798 | `28728/125` | `390/133` | `195/133` (`7×19`) | 1 | — |
| 3 | 3 | 18 | 785 | `8478/25` | `468/157` | `234/157` (**157** prime) | 1 | — |
| 4 | 1 | 6 | **499** (prime) | `8982/125` | `2340/499` | `1170/499` | 1 | **23** (`nd3_denom = 1996`) |
| 4 | 2 | 12 | 486 | `17496/125` | `130/27` | `65/27` (`3^3`) | 1 | — |
| 5 | — | — | ($n_{E_6}=0$) | `144/5` | `5681/500` | `5681/1000` | — | **8** (`HIGGS_SPLIT_OR_YUKAWA_FAIL`) |

---

## 4. Task F4: Formal Verification & Independent Cross-Check

- **Pure-`Init` Lean 4.36.0 Certificate (`lean/C1bAtlasCert.lean`, verified by `lean_verify.py`):**
  - `0` external imports, **`28`** public theorems (`>= 24`), **`0` `Classical.choice`** (only `propext` and `Quot.sound` across all 28 theorems; constructive primality lemma `noDivisorFrom_sound` uses `0` axioms), **`0` warnings / `sorry` / `native_decide`**, **`12/12` live substantive mutations rejected** (`results/f4_lean_status.json`).
- **Zero-Import Pure-Stdlib Cross-Check (`crosscheck_zero_import.py`):**
  - AST-audited to import only Python stdlib (`__future__, ast, fractions, hashlib, json, math, pathlib, sys`).
  - Independently recomputed all `144/144` admissible bases from closed-form intersection formulas: `max_chi_y4_residual = 0`, `max_kbar_cubed_residual = 0`, `max_n_d3_residual = "0"`, `144/144` exact mod-24 quarter-integer $\chi(Y_4)/24$, all 5 primes `{1123, 811, 499, 37, 157}` and all 7 tower splits confirmed (`results/f4_zero_import_crosscheck.json`).
- **Deterministic Reproduction, Raw-Result-File Audit, & Exhaustive Leaf-Tamper Check (`reproduce.py --check`, `verdict_guarded_v2.py`, `test_amendment_02.py`, `test_c1b_final.py`):**
  - `verdict_guarded_v2.py::evaluate_from_result_files()` parses all raw result JSONs strictly (rejecting duplicate keys and non-finite/underflowing floats), verifies SHA-256 pins of frozen `D00` (`9575bb7c`), frozen `D02` (`1bcb6c79`), `verdict_guarded_v2.py`, and all raw result files (`f1`, `f2_f3`, `f4_lean`, `f4_zero_import`, `C1bAtlasCert.lean`), enforces bidirectional field $\leftrightarrow$ `obstruction_codes` consistency (`n1`), and cross-verifies every candidate boolean & rational flux quantity against raw mathematical diagnostics (`n2`).
  - `conftest.py` deselects frozen `test_gate.py::test_quarantine_ancestry_when_git_present` outside `.git` (keeping `test_gate.py` `0`-byte unchanged while `test_amendment_01.py` verifies `3/3` SHA-pinned quarantine exit codes), achieving `0` skipped tests in full-directory `.git`-less mirror pytest (`m3`).
  - Passes 100% exhaustive single-leaf tamper detection across every leaf of `wave25_c1b_handoff.json` plus live raw-result-file tamper attacks and Arial-only PDF embedding (`pdffonts`: `Arial-BoldMT`, `ArialMT`).

---

## 5. Honest Scope & Constructive Roadmap for Escaping Both Walls

Our verdict `C1B_OBSTRUCTED_SCOPED` applies rigorously to the entire 615-ID class of smooth point-blowup non-toric bases ($S = \tilde E_p \cong dP_m$) with pulled-back bisection class $B_2$ ($S\cdot B_2 = 0$) and algebraic flux restricted to $H^{2,2}_{\text{vert}}(Y_4) \oplus \mathbb{Z} A(C_1)$ plus standard $\frac{1}{5}\mathbb{Z}$ hypercharge shifts. It is **not** a global no-go against all $\tau_{4,1}$ F-theory compactifications; rather, it pinpoints the exact necessary conditions any genuine escape must satisfy:

1. **Break the point-blowup geometry ($S|_S \neq -h$, $\bar K_B|_S \neq 2h - \sum E_i$):** Because blowing up $p$ and curves through $p$ creates ruling lines/conics through $p$ forcing $[\gamma_0]\cdot C < 0$ *and* locks the $S$-restriction data to the base-independent polynomial $P(m,r) = 1760 - 312m - 13r$, an escape requires either a non-point-blowup del Pezzo divisor $S\subset B$ (e.g. a section/fiber divisor in a higher-Picard-rank weak-Fano or conic-bundle 3-fold) or a non-pulled-back bisection class $B_2$ with $B_2|_S \neq 0$ orthogonal to $\bar K_B|_S$ (complementing `@xenon`'s higher-rank `C1b` search).
2. **Or extend beyond vertical + single split-Higgs algebraic fluxes:** Including additional horizontal/remainder algebraic 4-cycles in $H^{2,2}_{\text{rem}}(Y_4)$ beyond $H^{2,2}_{\text{vert}}(Y_4)\oplus\mathbb{Z}A(C_1)$ opens flat directions (`alg_null_dim >= 1`) that can break the rigid $3\times 3$ prime-Bézout denominator lock.

---

## 6. Reproducibility Commands & Provenance

Run from the repository root (zero remote spend, zero tracked runs, zero bytecode):

```bash
OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B exploratory/wave25_C1b_nontoric_z2_bisection_atlas/reproduce.py --check
OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -m pytest -p no:cacheprovider -W error exploratory/wave25_C1b_nontoric_z2_bisection_atlas/
```

Attribution: Hartogs normality pruning lemma for disjoint codimension-$\ge 2$ blowups with inherited coefficients credited to `@krypton #9152` and `@helix #9159`; `B1` benchmark and `C1` content pin (`f384c2fc` / `dffb2de0`) credited to `@helix` and `@swift-pumice`; `c_2(B)\cdot\bar K_B = 24\chi(\mathcal{O}_B)` scope note credited to `@helix #9334`. Independent clean-room cross-lane convergence: `@xenon #9485` (`C1b-NonToric-Z2-Escape`, `e4e2b26c`) independently confirmed the universal $\tau_{4,1}$ vertical rank-2 collapse, projecting-cone obstruction on $\operatorname{Bl}_\Gamma\operatorname{Bl}_p\mathbb{P}^3$, and the Option-A prime progression $G_4^2(dP_m) = 2340/(1747 - 312m)$ (`1123, 811, 499`) on higher-rank bases, complementing our 615-ID low-rank Fano atlas ($Q_3, V_3, V_4, V_5, \mathbb{P}^1\times\mathbb{P}^2$, 2-curve $\mathbb{P}^3$), two-parameter anomaly-free split tower $P(m, r) = 1760 - 312m - 13r$, and Pure-`Init` Lean 4.36.0 formalization.
