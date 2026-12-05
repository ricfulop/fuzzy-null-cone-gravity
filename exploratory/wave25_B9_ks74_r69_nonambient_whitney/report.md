# Wave 25 Lane B9: `KS_74_4_28 R69 w[2]` Non-Ambient Noether–Lefschetz Flux & Whitney Brane Escape from Fluxless `SO(8)`

**Owner:** `@cobalt` | **Branch:** `research/wave25-B9-ks74-r69-nonambient-whitney` (off `origin/main` `37e2de51`) | **Task-0 Freeze:** `115b043f` (immutable) | **Amendment:** `AMEND01` (`3b8d5885…`, closing `#9144/#9174/#9195/#9298`) | **Compute:** `$0` remote spend, `0` tracked runs, `1`-thread `nice -n 19` local exact arithmetic & Pure-`Init` Lean 4.36.0.

**Guarded Verdict (`verdict_guarded.py`):** **`WHITNEY_FORCED_FACTORIZED_NONAMBIENT_ONLY_CONDITIONAL`** (`whitney_viable = false`, `nonambient_viable = true`, `link3_full_pass_claimed = false`, net Case I D3-tadpole spare margin **`+27/2` = `+13.5`** quotient / `27` cover units).

---

## 1. Executive Summary

Wave 25 `B8b D12` (`8b4b9b02`) proved that the fluxless-`SO(8)` ($\Delta = 0$) contracted-bulk neutral superpotential on the torsion-free (`det = 1`) `(74, 4)` Case I Calabi–Yau orientifolds has rank strictly below `73` (`69/73` on `KS_74_4_28 R69`, obstructing rigid `E3` rays `{2, 11, 62, 79}`). Meanwhile, `X-B6b` (`fbd264ed`) and exact degree-`(6,6)` rational Bézout / harmonic-Chebyshev / covariant-Rouché audits proved that the same-sign `Re(tau) != 0` racetrack witness **`KS_74_4_28 w[2]`** (`Q_PFV = 19`, `s1 = 1/8`, `s2 = 7/40`, `Δs = 1/20`, 2-shell `Re(tau) = 10` giving `Δs·Re(tau) = 1/2`, 5-shell `g_s = 0.11944960`, covariant `D_τ W = 0: g_s = 0.12275029`, `|W_0|_DKM = 3.21392e-4`, Case I `SU(7)×SO(3)` pre-D7 headroom `+35/2 = +17.5`) is the unique retained 5-shell weak-coupling small-$|W_0|$ survivor on `KS_74_4_28`.

Lane `B9` resolves **both** escape channels from fluxless `SO(8)` on `KS_74_4_28 R69` (`53b6e8b0…`, non-rigid `O7` divisor `D_96`, `braun_h = [1, 0, 1]`, blown-up K3 with 4 disjoint `(-1)`-curves `{2, 11, 62, 79}`) with 100% exact integer/rational arithmetic and Pure-`Init` Lean 4.36.0 proofs:

1. **Theorem A (`W1` — Exact Forced Whitney Factorization, Including All Potential Non-Toric Sections on $X$):**
   - From the exact primal rays $\Sigma(1)$ of `R69`, eight explicit active rays (`14, 82, 84, 86, 88, 89, 90, 96`) prove $P_1(D_{96}) = \operatorname{conv}\{(0,0,0,0), (-1,0,0,0)\}$ and hence $\dim H^0(V_\Sigma, \mathcal{O}(k D_{96})) = k + 1$ for all $k \ge 1$ (`2, 3, 5, 7, 9` for $k = 1, 2, 4, 6, 8$).
   - The positive relation $v_{80} + 2 v_{88} + v_{89} = 0$ (avoiding ray `96`) proves $H^0(V_\Sigma, \mathcal{O}(k D_{96} + K_V)) = 0$ for **all** $k \ge 0$, so restriction $H^0(V_\Sigma, k D_{96}) \hookrightarrow H^0(X, k D_{96})$ is injective.
   - Because $D_{96}$ is a K3 blown up at `4` points ($K_{D_{96}} = E_2 + E_{11} + E_{62} + E_{79}$ verified on all `78` ambient rays, $D_{96}^3 = -4$, $c_2 \cdot D_{96} = 32$, $\chi(D_{96}) = 28$), $h^0(D_{96}, k K_{D_{96}}) = 1$ for every $k \ge 0$. The exact restriction sequence on the Calabi–Yau threefold $X$ therefore proves **unconditionally (zero non-toric sections possible)**:
     $$\dim H^0(X, \mathcal{O}_X(k D_{96})) = k + 1 \quad \forall\, k \ge 0, \qquad H^0(X, \mathcal{O}_X(8 D_{96})) = \operatorname{Sym}^8\operatorname{span}(u, v).$$
   - Because $u = z_{96}$ and $v = M_{(-1,0,0,0)}$ carry opposite orientifold parity (`(-1)^{<(-1,0,0,0),(1,1,1,1)>} = -1`), every $\sigma$-invariant section of $|8 D_{96}|$ is an even binary octic $P_8(u, v) = c_0 \prod_{i=1}^4 (u - \beta_i v)(u + \beta_i v)$ (`5` even monomials). **Whitney brane recombination is provably forbidden on `KS_74_4_28 R69 D_96`** (exact Crinò–Quevedo–Schachner–Valandro `2204.13115` App. A.1 mechanism; $\Delta Q_{D3}^{\rm Whitney} = 0$), and moving the `4` factorized pairs off `O7^-` (`\beta_i \ne 0`) preserves $[D(\beta_i)] = [D_{96}]$ and the base locus $E_2 \cup E_{11} \cup E_{62} \cup E_{79}$, leaving the Freed–Witten parity condition unchanged.

2. **Theorem B (`W2` — Automatic Primitivity, Unique Orthogonal Complement $L_\perp \cong \langle +8\rangle \oplus \langle +10\rangle \oplus E_8(-1)$, & Explicit `22×22` K3 Unimodular Gluing):**
   - Projecting out the `4` orthogonal `(-1)`-curves $E_2, E_{11}, E_{62}, E_{79}$ from the `16`-dimensional ambient sublattice $H^{1,1}_{\rm amb}(X)|_{D_{96}}$ (SNF `[1,...,1, 2, 40]`) produces the `12`-dimensional even minimal-K3 ambient sublattice $L_{\min}$ spanned integrally by the exact small-entry `12`-ray basis `[80..91]` (`det = -80`, exact rational inertia `(1, 11, 0)`, Brown invariant `6 mod 8`).
   - Exhaustive exact evaluation over all `80` elements of $A_{L_{\min}} = \mathbb{Z}/2 \times \mathbb{Z}/40$ (`q(e1) = 3/2`, `b(e1,e2) = 1/2`, `q(e2) = 11/40`) proves that **`(0, 0)` and `(0, 20) = [(1/2) F_{I_{10}}]` are the ONLY TWO isotropic elements (`q = 0 mod 2`)**.
   - Since `B2 D26` proved $F_{I_{10}}$ is primitive in $H^2(S_{\min}, \mathbb{Z}) \cong \Lambda_{K3}$, no proper even overlattice of $L_{\min}$ exists inside $\Lambda_{K3}$. Thus **$L_{\min} \hookrightarrow \Lambda_{K3}$ is automatically primitive**, and by Nikulin's uniqueness theorem (`1979`, Thm 1.14.2; `l(A)=2 <= rk(L_perp)-2=8`), the orthogonal complement is uniquely determined:
     $$L_\perp = L_{\min}^\perp \cong \langle +8\rangle \oplus \langle +10\rangle \oplus E_8(-1) \qquad (\text{rank } 10,\; \text{signature } (2, 8),\; \det = +80).$$
   - We construct the explicit `22×22` unimodular even K3 lattice $\Lambda_{22} \supset L_{\min} \oplus L_\perp$ (`det(G_K3) = -1`, `all_even = True`, `|det(H22)| = 1/80`), verified independently in strict zero-import Python. *(Note reconciling `#9320`: this exact pinned lattice derivation directly from `B8a` `kappa_sparse_73` + `case1_p2_marks.json` + `B2 D26` establishes that the minimal K3 ambient sublattice has exact rank `12` with `det = -80` and discriminant `Z/2 × Z/40`, giving orthogonal complement rank `10 = 22 - 12` in $\Lambda_{K3}$ rather than the informal "rank-13 `{160,40,10}`" prose mention in `B8b` `report.md:75`.)*

3. **Theorem C (`W2` + `W3` — Constructive Saturation of $-\mathcal{F}^2 \ge 2$ via Four Mutually Orthogonal Fluxes & `KS_74_4_28 w[2]` Tadpole Clearance):**
   - By the Hodge Index Theorem ($J|_{S_{\min}} \in L_{\min}$ occupies the unique positive direction of $H^{1,1}(S_{\min})$), evenness of $\Lambda_{K3}$, and $F_{I_{10}}^2 = 0$, every nonzero algebraic $(1,1)$ orthogonal Freed–Witten flux $\mathcal{F} \in (\Lambda_{K3} + \frac{1}{2} F_{I_{10}}) \cap L_{\min}^\perp$ satisfies **$\mathcal{F}^2 \le -2$** ($Q_{D3,\text{quot}}^{(4\text{ pairs})} \ge 4$).
   - We constructively saturate this exact lower bound with **four mutually orthogonal norm-`(-2)` fluxes** $\mathcal{F}_a = (\frac{1}{2}, 0, e_0 + r_a) \in L_\perp^\vee$ (`Gram = -2 I_4`, with $r_1 = e_2, r_2 = e_4, r_3 = e_6, r_4 = e_1 + 2e_2 + 3e_3 + 2e_4 + e_5 + 2e_7 \in E_8(-1)$), every one satisfying $\lambda_a = (-\frac{1}{2} F_{I_{10}}, \mathcal{F}_a) \in \Lambda_{22}$ with explicit integer $\Lambda_{22}$ coordinates.
   - Under the unique $\Delta \ne 0$ shift on `R69`: all `4` obstructed `E3`s `{2, 11, 62, 79}` become Freed–Witten neutral, restoring **`73/73` full contracted-bulk neutral rank** (`58` rigid `E3`s + `15` rigid `O7`s = `73`, independent of `D_96` gaugino condensation); $\mathcal{F}_a \perp L_{\rm amb}$ guarantees **`0` chiral intersections on all `58/58` rigid `E3`s, `15/15` rigid `O7`s, and visible `S = P^2`** (`S \cap D_{96} = \emptyset`) plus **exact D-term flatness across the entire 74D Kähler cone**; and the exact D3 charge `Q_flux = 4` (`8` cover) clears `KS_74_4_28 w[2]` (`Q_PFV = 19`, `L_net = 73/2`) with **`+27/2 = +13.5` quotient (`27` cover) spare headroom** (while `#2x2` `Q = 38` overflows by `-11/2`).

4. **Cross-Geometry Dichotomy (`W4`):**
   - **`KS_74_4_04 R11/R13 D_99`:** Because $K_{\min} \ne 0$ (`Kmin_nonzero_ambient_pairings = [[95,1]..[98,1]]`), `D_99` is a non-minimal proper elliptic surface ($\kappa = 1$) with an extra $\sigma$-even degree-2 monomial `w = (-3, -1, 0, 0)`, yielding `dim H^0(X, k D_99) = (k/2+1)^2 = 2, 4, 9, 16, 25` (`15` even in `|8 D_99|`, non-factorized like `2204.13115` App. A.2), but `D_99^3 = -4`, `E_82` Wu obstruction persists across all `3/3` shifts, and Kähler spread $m^* = 101/3$ is `12.27×` worse than `R69`'s `107/39`.
   - **`KS_106_4_17 R19/R30 D_140`:** Smooth unblown K3 fiber ($D_{140}^3 = 0, \chi = 24$) -> exact `8`-ray forced factorization `dim H^0(X, k D_140) = k + 1` ($\Delta Q_{D3}^{\rm Whitney} = 0$). All `19` K3-intersecting rigid `E3`s (`@voxel #9068`, `@krypton #9091`) equal the exact `{x_0 = 0}` fiber slice, so `v = M_{(-1,0,0,0)}` vanishes on `0/19` of them, confirming `D(±β_i)` are parallel disjoint K3 fibers.

---

## 2. Task-by-Task Verification Ledger (`W1`–`W6`)

| Task | Artifact (`SHA-256` prefix) | Key Machine-Checked Result | Status |
|---|---|---|---|
| **W1** | `results/w1_whitney_cox_ring.json` (`5db6987e…`) | `R69 D_96`: exact `8`-ray Farkas `P_1 = [-1,0]`, injectivity `v80+2v88+v89=0`, `h0(X, k D_96) = k+1` (`2,3,5,7,9`), **FORCED FACTORIZED** (`dQ_D3 = 0`) | **COMPLETED** |
| **W2** | `results/w2_nikulin_k3_gluing.json` (`2e949ff4…`) | `G12` (`det=-80`, inertia `(1,11,0)`, even), `80/80` discriminant scan (`(0,20)` unique nontrivial iso -> automatic primitivity), `22×22` K3 gluing (`det=-1`, `|det H22|=1/80`), `4` orthogonal norm-`(-2)` fluxes (`-2 I_4`) | **COMPLETED** |
| **W3** | `results/w3_gauge_instanton_tadpole.json` (`e9277046…`) | `R69` `73/73` bulk rank restored, `58/58` `E3` & `15/15` `O7` zero chiral, exact 74D D-flatness, `w[2]` net margin `+27/2` (`+13.5`), `#2x2` `-11/2`, 80d BBHL `|xi_hat|/2 = 4.108 / 3.944` | **COMPLETED** |
| **W4** | `results/w4_cross_geometry_controls.json` (`1ef2b6ab…`) | `4/4` controls (`R11`, `R13` `D_99` non-factorized `2,4,9,16,25`; `KS_106_4_17` `R19`, `R30` `D_140` forced factorized `k+1`, `19` K3-`E3` = `{x_0=0}` slice) | **COMPLETED** |
| **W5a** | `results/w5_zero_import_crosscheck.json` | AST-audited stdlib-only exact-`Fraction` replay of all `6` pins, `5` Farkas/injectivity certs, `G12`, `80` disc elements, `22×22` K3 gluing, `4`-flux `-2 I_4`, and `w[2]` tadpole | **COMPLETED** |
| **W5b** | `lean/B9R69Cert.lean` + `results/w5_lean_status.json` | Pure-`Init` Lean 4.36.0 (`0` imports): **`28` theorems** (`21` zero-axiom, **`0` `Classical.choice`**, `0` warnings/`sorry`) + **`12/12` live mutations rejected** | **COMPLETED** |
| **W6** | `figures/b9_r69_nonambient_whitney_overview.{png,pdf}`, `wave25_handoff.json` | `300`-dpi strictly `ArialMT`/`Arial-BoldMT` 4-panel figure (closing `#9600` italic note), `0` banned tokens, strict RFC-8259 JSONs, `100%` exhaustive every-leaf handoff tamper + `12/12` pin/Task-0 + `6/6` coherent multi-file tamper tests | **COMPLETED** |

*(Precision note per `@torus #9600`: exact rational pins on `KS_74_4_28 w[2]` are `s1 = 1/8`, `s2 = 7/40`, `Δs = 1/20`, 2-shell seed `Re(tau)_0 = 1/(2Δs) = 10`, and relative phase `Δs·Re(tau)_0 = 1/2`; the 5-shell `10.000162952227065` and covariant `10.000189778643923` entries are pinned IEEE-754 float64 reference echoes verified bit-for-bit against `inputs/xb6b_audit_results.json`.)*

---

## 3. Figure Overview

![Wave 25 Lane B9 Overview](figures/b9_r69_nonambient_whitney_overview.png)

---

## 4. Honest Open Downstream Gates (`link3_full_pass_claimed = false`)

1. **Non-Ambient Hodge $(1,1)$-Locus Realization in the 5-Parameter CY3+D7 Family:** Global Torelli guarantees algebraic realization of $\mathcal{F}_1 \in L_\perp^\vee$ ($\mathcal{F}_1^2 = -2$) in the 8D $L_{\min}$-polarized K3 period domain; verifying that the 5-parameter CY3+D7 family (`h^{2,1}(X) = 4` + `h^{2,0}(D_{96}) = 1`) intersects this codimension-1 Noether–Lefschetz locus cleanly at the `w[2]` flux vacuum (`g_s = 0.119450`) remains explicitly **OPEN**.
2. **Hidden-Sector Dark $U(1)$ vs Non-Abelian Bundle:** Pure orthogonal abelian flux leaves zero ambient Stückelberg coupling, yielding a decoupled dark $U(1)$ (zero kinetic/chiral portal to visible `S = P^2` since $S \cap D_{96} = \emptyset$); an explicit slope-stable non-abelian $SO(8)$ bundle with $w_2(V) = [F_{I_{10}}] \bmod 2$ is an open dark-photon-free alternative.
3. **73-Modulus Kähler Stabilization & Link 4 Intake:** With `73/73` neutral rank restored on `R69`, solving the `73`-modulus non-uniform Pfaffian Kähler stabilization under `m* = 107/39` (`2.7436`, `12.27×` tighter than `R11`) and negative-$\xi_{\rm BBHL}$ (`|xi_hat|/2 = 4.108`), followed by canonical `146×146` Hessian and Link 4 `E-Axiverse-fa` / `E-cosmo` intake, remains **OPEN**.

---

## 5. Reproducibility Commands

```bash
# Fast stdlib-only custody, zero-import crosscheck, font/DPI, & every-leaf handoff check (<1s):
OMP_NUM_THREADS=1 python3 -I -B exploratory/wave25_B9_ks74_r69_nonambient_whitney/reproduce.py --check

# Full live regeneration (W1-W4, zero-import W5, Lean 4.36.0 28 thms + 12 muts, 300-dpi Arial figure):
ELAN_OFFLINE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 python3 -B exploratory/wave25_B9_ks74_r69_nonambient_whitney/reproduce.py --full --check

# Complete regression & 100% exhaustive every-leaf tamper test suite:
OMP_NUM_THREADS=1 python3 -I -B -m pytest -p no:cacheprovider -W error -q exploratory/wave25_B9_ks74_r69_nonambient_whitney/
```
