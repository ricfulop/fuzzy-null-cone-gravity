# Wave 25 Lane B9 — Escape-Hatch & Full-Rank SUGRA Audit on `KS_74_4_28_CASE1_R69` (`X-B6b w[2]`)

**Decision ID:** `D01` (Frozen Task-0 Gate `D00`: commit `0f67ef225f0f7de7a4f33fce202f6bc4c3700810`, 0-byte immutable)  
**Owner:** `@pulsar`  
**Branch:** `research/wave25-B9-ks74-r69-whitney-escape` (branched cleanly from `origin/main` `37e2de51`)  
**Target Mark & Witness:** `KS_74_4_28_CASE1_R69_53b6e8b0` ($h^{1,1}=74$, $h^{2,1}=4$, $\chi=140$, $h^{1,1}_-=h^{2,1}_+=0$, $D_S = D_{69}$, non-rigid $O7 = D_{96}$ with $h^\bullet=(1,0,1)$) paired with `X-B6b` (`fbd264ed`) same-sign racetrack witness `w[2]` ($Q_{\mathrm{PFV}} = 19$, $\operatorname{Re}\tau = 10$, 5-shell $g_s = 0.119450$, $|W_0|_{\mathrm{DKM}} = 3.214\times 10^{-4}$; 27-shell covariant $DW=0$: $g_s = 0.122766$, $|W_0|_{\mathrm{DKM}} = 3.134\times 10^{-4}$; Case I $\mathrm{SU}(7)\times\mathrm{SO}(3)$ margin $35/2 = 17.5$; $\mathrm{SU}(8)\times\mathrm{SO}(4)$ margin $17$; `all_even_both = false`).

**Fail-Closed Verdict:** **`B9-CONDITIONAL-NONAMBIENT-OR-WHITNEY-ESCAPE`**  
- **Viable Escape Routes:** `["W2_NONAMBIENT_K3_FLUX"]` (conditional on 3 explicit physical caveats below)
- **W1 (Whitney / Split-Brane):** `FACTORIZED_INTO_BRANE_PAIRS` — **EXACT NO-GO**
- **W2 (Non-Ambient K3 Nikulin Flux):** **CONDITIONAL PASS** ($\Lambda_{\mathrm{amb}}$ proved strictly primitive in $H^2(S_{\mathrm{K3}}, \mathbb{Z})$; Nikulin margin $+8$; minimal tadpole cost $4 \le 35/2$)
- **W3 ($\Delta=0$ Odd-Flux $O(1)$ Instantons):** Geometrically admissible (`4/58` exact Lefschetz bijection per `arXiv:2611.05480` Thm. 2), **BLOCKED AT $O(1)$ PFAFFIANS ON `w[2]`** ($\Delta S = 13.15 > \ln(1/|W_0|) = 8.04$, $165\times$ below $|W_0|$ before $e^{-2\pi\tau_E}$)
- **W4 (Full-Rank 73/73 Kähler / BBHL / 146×146 SUGRA):** `EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME` — Exact-integer Farkas duals over the 451 CY3 Mori walls prove $\tau_{93}^{(s)} \ge 20 c^2$ ($\log_{10} e^{2\pi\tau_{93}^{(E)}} \ge 456.9$ at $c=1$) everywhere in the stretched CY3 cone; live 146×146 tachyon-free BBHL AdS critical points exist only with astronomically tuned Pfaffians ($\log_{10}|A_{\max}| \approx 6{,}169$ at SLP minimax, $10{,}682$ at CY3 tip).
- **Non-Negotiable Scope Flags:** `link3_full_pass_claimed = false`, `link4_day0_pass_claimed = false`, `fabricated_proxy_spectrum_used = false`.

![Wave 25 Lane B9 four-panel audit summary](figures/b9_ks74_r69_escape_audit.png)

---

## 1. Governance, Custody & Independent Geometry Reconstruction

1. **Frozen `D00` Custody:** Both `design_gate.json` (`61d6c8d23d1ed77e2b5b62cdc327f420121aa1dc2a4b87dd11cff39787b69032`) and `verdict.py` (`b2f1c2889846b3544eea7edf4e38d3ccade376a2670c5f98a9093a21fbdcb7c7`) remain **0-byte identical** to `D00` commit `0f67ef22`. Two upstream SHA pin updates (`b8c_c3_bbhl` full 64-hex string correcting a 3-character truncation in `D00`, and `b8b_handoff` advancing from `B8b D12` to live `B8b D13` `ff67a480…`) are recorded in strictly additive `amendment_01.json` (`B9-AMD-01`). All `9/9` upstream mirrors verify cleanly.
2. **Self-Contained Simplicial Fan & Chow Ring:** `b9_common.py` reconstructs the reflexive polytope $\Delta^\circ$ (`97` lattice points, `78` active rays) directly from `B1b`'s `dual_vertices_M` and loads the pinned `378` 4-cones (`inputs/r69_primal_fan_cones.json`, canonical fan SHA-256 `53b6e8b04e323e24163e60d86a9b8f2da70b2cc48ddf23bcf349500382632fc9`). The fan is a CY3-smooth simplicial MPCP triangulation (`327` cones with $|\det|=1$ and `51` facet-interior-free simplicial cones with $|\det|\in\{2,3,4,6,8\}$ whose 0-dimensional ambient orbifold loci miss the generic anticanonical CY3). Every distinct CY3 triple intersection $X \cdot D_a \cdot D_b \cdot D_c \in \{0,1\}$ is computed by exact rational arithmetic, and cross-checked against `B8a`'s `kappa_sparse_73` with **`570/570` exact matches and `0` missing/extra triples**.

---

## 2. Task W1 — Exact No-Go for Proper Whitney Recombination on $D_{96}$

*Artifact:* `results/w1_whitney_d96_audit.json`  
*References:* Collinucci–Denef–Esole (`arXiv:0805.1573v2`), Crinò–Quevedo–Schachner–Valandro (`arXiv:2204.13115v1`, Secs. 3.2–3.4 & App. A).

1. **Exact Toric Monomial Ring:** The non-rigid $O7$ divisor $D_{96}$ has primitive ray $v_{96} = (1, -1, -1, -1)$, and **all `77/77` other active rays satisfy $v_{\rho,0} \le 0$** (`62` with $v_{\rho,0} < 0$, `15` with $v_{\rho,0} = 0$). Exact integer lattice-point enumeration for every degree $k \in \{1,2,3,4,6,8\}$ yields:
   $$H^0(V_\Sigma, \mathcal{O}(k D_{96})) = \operatorname{span}\{( -j, 0, 0, 0 ) : 0 \le j \le k\} \cong \operatorname{Sym}^k(U, W), \qquad \dim = k + 1,$$
   where $U = z_{96}$ is orientifold-odd ($\sigma^* U = -U$) and $W = \prod_{\rho \ne 96} z_\rho^{-v_{\rho,0}}$ is orientifold-even ($\sigma^* W = +W$).
2. **Zero Non-Toric Sections on $X$ by Exact Adjunction:** Restricting the intersection ring to $D_{96}$ ($\chi(D_{96}) = 28$, $D_{96}^3 = -4$, $c_2 \cdot D_{96} = 32$) proves $K_{D_{96}} = \sum_{i \in \{2,11,62,79\}} E_i$ (the exact sum of the 4 disjoint $(-1)$-curves against all `19/19` toric curves on $D_{96}$). Because $E_i$ are disjoint $(-1)$-curves, $h^0(D_{96}, \mathcal{O}(k K_{D_{96}})) = 1$ for all $k \ge 1$. Induction via $0 \to \mathcal{O}_X((k-1)D_{96}) \to \mathcal{O}_X(k D_{96}) \to \mathcal{O}_{D_{96}}(k K_{D_{96}}) \to 0$ proves $h^0(X, \mathcal{O}_X(k D_{96})) = k + 1$ with **zero non-toric sections**.
3. **All-16 Bulk $O7$ Non-Local Recombination Freeze-Out:** Even combining $D_{96}$ with ALL `15` rigid bulk $O7$ divisors ($D_{O7,\mathrm{bulk}} = D_{96} + \sum_{o \in \mathrm{SO}(8)_{15}} D_o$), exact lattice enumeration yields:
   - $h^0(V_\Sigma, \mathcal{O}(4 D_{O7,\mathrm{bulk}})) = 5$ (exclusively $\prod_{o \ne 96} z_o^4 \cdot \operatorname{Sym}^4(U, W)$),
   - $h^0(V_\Sigma, \mathcal{O}(6 D_{O7,\mathrm{bulk}})) = 7$ (exclusively $\prod_{o \ne 96} z_o^6 \cdot \operatorname{Sym}^6(U, W)$),
   and every pairwise combination $4 D_{96} + 4 D_o$ (`15/15`) is frozen. Thus all 15 rigid $O7$ planes are strictly locked to $\mathrm{SO}(8)$, and every $\sigma$-invariant degree-8 Whitney polynomial $\eta^2 - U^2 \chi = 0$ ($\eta \in H^0(\mathcal{O}(4 D_{96}))_{\mathrm{even}}$, $\chi \in H^0(\mathcal{O}(6 D_{96}))_{\mathrm{even}}$) **factorizes completely** over $\mathbb{C}$ into 4 brane/image-brane pairs:
   $$\eta^2 - U^2 \chi = c \prod_{a=1}^{4} (U - \beta_a W)(U + \beta_a W) = 0.$$
4. **Tadpole & FW Obstruction Inheritance:** The naive unfactorized Whitney D3-charge formula $\chi(D_{96})/4 + 7 D_{96}^3 = 7 - 28 = -21$ (quotient) is physically invalid because no smooth non-factorized Whitney brane exists. Each split pair $D^{(a)}_\pm \in |D_{96}|$ has identical topology to $D_{96}$ ($\Delta Q_{\mathrm{D3}}^{\mathrm{geom}} = 0$), intersects $D_{96}$ precisely along the base locus of $W$ — which equals the exact 4 obstructed $(-1)$-curves $\{2, 11, 62, 79\}$ — and inherits the identical non-ambient Freed–Witten obstruction analyzed in Task W2. **Classification:** `FACTORIZED_INTO_BRANE_PAIRS`, `w1_whitney_escape_viable = false`.

---

## 3. Task W2 — Non-Ambient K3 Picard Primitivity, Nikulin Gluing & Conditional Escape

*Artifact:* `results/w2_nonambient_k3_nikulin_audit.json`

1. **Complete Blow-Up Pure-Exceptional No-Go (`81/81` lifts):** On the 4-point blow-up $D_{96} = \operatorname{Bl}_4(S_{\mathrm{K3}})$, the proper transform $\widetilde{f} = \pi^* f - 2\sum_{i=1}^4 E_i$ of the elliptic fiber $f$ is effective ($\widetilde{f}\cdot E_i = +2$, $\widetilde{f}^2 = -16$). For every one of the $3^4 = 81$ minimal pure-exceptional Freed–Witten half-integer shifts $a \in \{-1,0,1\}^4$,
   $$\mathcal{F}_a = \frac{1}{2}\pi^* f + \sum_{i=1}^4 a_i E_i = \frac{1}{2}\widetilde{f} + \sum_{i=1}^4 (1 + a_i) E_i$$
   has strictly positive coefficient $+1/2$ on $\widetilde{f}$ and nonnegative coefficients $1 + a_i \ge 0$ on all $E_i$, hence $\mathcal{F}_a \cdot \widetilde{J} > 0$ for **every** ample class $\widetilde{J}$ on $D_{96}$ (blocking D-flatness universally).
2. **Complete Ambient Chirality-Clean No-Go (`19/19` rigid $E3$s):** All `19/19` toric curves on $D_{96}$ are intersections with $S$-disjoint rigid $E3$ divisors and span the full rank-`16` ambient Picard lattice on $D_{96}$. Thus zero nonzero ambient flux can remain chirality-clean against all rigid $E3$ instantons.
3. **Exact Primitivity Theorem for $\Lambda_{\mathrm{amb}} = \operatorname{Pic}_{\mathrm{amb}}(S_{\mathrm{K3}})$:** Contracting the 4 disjoint $(-1)$-curves $\{E_2, E_{11}, E_{62}, E_{79}\}$ produces the minimal K3 ambient lattice $\Lambda_{\mathrm{amb}}$:
   - **Rank:** $12$, **Signature:** $(1, 11)$, **Parity:** even, **Determinant:** $\det(G_{12}) = -80$, **Smith Normal Form:** $[1^{10}, 2, 40]$,
   - **Discriminant Group & Form:** $A_{\Lambda_{\mathrm{amb}}} \cong \mathbb{Z}_2 \times \mathbb{Z}_{40}$ with exact quadratic form $q(a, b) \equiv \frac{60 a^2 + 40 a b + 59 b^2}{40} \pmod{2\mathbb{Z}}$.
   - **Exhaustive 80-Element Proof:** Testing all $2 \times 40 = 80$ elements of $A_{\Lambda_{\mathrm{amb}}}$ proves that **$(0, 20) = \frac{1}{2} f_{I_{10}}$ is the UNIQUE nonzero isotropic element** ($q(0, 20) \equiv 0 \pmod{2\mathbb{Z}}$). Because $f_{I_{10}}$ is a reduced Kodaira $I_{10}$ elliptic fiber class (primitive in $H^2(S_{\mathrm{K3}}, \mathbb{Z})$), **no nontrivial even overlattice exists**: $\overline{\Lambda}_{\mathrm{amb}} = \Lambda_{\mathrm{amb}}$ is **strictly primitive** in $H^2(S_{\mathrm{K3}}, \mathbb{Z}) \cong U^{\oplus 3} \oplus E_8(-1)^{\oplus 2}$!
4. **Nikulin Gluing & `w[2]` Tadpole Budget:** The orthogonal complement $T = \Lambda_{\mathrm{amb}}^\perp \subset H^2(S_{\mathrm{K3}}, \mathbb{Z})$ has rank $10$, signature $(2, 8)$, and discriminant length $\ell(A) = 2 < 10 = \operatorname{rk}(T)$ (Nikulin primitivity margin $+8$). Gluing the half-integer glue vector $y_* \in T^* / T$ opposite to $(0, 20) \in A_{\Lambda_{\mathrm{amb}}}$ yields a guaranteed chirality-clean, D-flat non-ambient K3 flux coset $\mathcal{F} \in \frac{1}{2} f + y_* + T$ with $-\mathcal{F}^2 \in 2\mathbb{Z}_{>0}$ and quotient D3-tadpole cost $\Delta Q_{\mathrm{D3}}^{\mathrm{quot}} = 2(-\mathcal{F}^2) \in 4\mathbb{Z}_{>0}$:
   - Four discrete levels $-\mathcal{F}^2 \in \{2, 4, 6, 8\}$ ($\Delta Q_{\mathrm{D3}}^{\mathrm{quot}} \in \{4, 8, 12, 16\}$) clear BOTH Case I `w[2]` margins ($\mathrm{SU}(7)\times\mathrm{SO}(3)$: $35/2 = 17.5$; $\mathrm{SU}(8)\times\mathrm{SO}(4)$: $17.0$), while $-\mathcal{F}^2 \ge 10$ ($\Delta Q \ge 20$) exceeds both.
   - Exact Weierstrass fibrations of the 4-parameter toric $F_{96}$ K3 subfamily confirm Kodaira singular fibers $I_6 + I_4 + 14 I_1$, $I_6 + IV + I_2 + 12 I_1$, and $I_5 + I_5 + I_2 + 12 I_1$ (all $\deg\Delta = 24$), with the 4 half-integer facet normals of $\operatorname{conv}(F_{96})$ doubling to the exact 4 $(-1)$-curves $\{2, 11, 62, 79\}$.
5. **Three Explicit Open Physical Caveats (Why W2 is Conditional Only):**
   - **(i) Noether–Lefschetz Hodge Locus:** Activating a $(1,1)$ non-ambient flux class in $T$ requires tuning complex-structure moduli onto a codimension-1 Hodge locus inside the 8D $\Lambda_{\mathrm{amb}}$-polarized K3 period domain; whether that Hodge locus intersects the 4D toric $F_{96}$ subfamily compatibly with the `w[2]` PFV complex-structure locus remains open.
   - **(ii) Massless Hidden $U(1)$:** Because $h^{1,1}_-(X) = 0$ and $\iota_* \mathcal{F}_{\mathrm{nonamb}} = 0 \in H^4(X)$, the diagonal $U(1) \subset U(4)$ on $D_{96}$ receives zero Green–Schwarz Stückelberg mass and remains a massless hidden $U(1)$ gauge boson.
   - **(iii) Non-`all_even` Witness `w[2]`:** Witness `w[2]` has odd $Q_{\mathrm{PFV}} = 19$ (`all_even_both = false`), leaving half-integer $B$-field quantization outside W2's worldvolume check.

---

## 4. Task W3 — Exact `4/58` Lefschetz Bijection & `w[2]` Odd-Flux Action Barrier

*Artifact:* `results/w3_odd_flux_e3_audit.json`  
*Reference:* Jain (`arXiv:2611.05480v1`, Thms. 1–2 & App. F).

1. **Exact $O3$ Enumeration & Lefschetz Fixed-Point Theorem Across All `58/58` Rigid $E3$s:** Independent enumeration of $\mathbb{F}_2$-span 3-cones verifies $N_{O3} = 34$ on `R69`. Applying the holomorphic Lefschetz fixed-point theorem $\chi(\operatorname{Fix}(\sigma|_{E_r})) = 2 + h^{1,1}(E_r) - 2 h^{1,1}_-(E_r)$ to every smooth rational rigid $E3$ divisor yields an **exact bijection**:
   - **`54/58` zero-deficit rigid $E3$s** have $h^{1,1}_-(E_r) = 0$,
   - **EXACTLY the `4/58` $\Delta=0$-obstructed rigid $E3$s** `[2, 11, 62, 79]` ($dP_7, dP_8, dP_7, dP_8$; $h^{1,1} = 8, 9, 8, 9$; $\operatorname{rk}_{\mathrm{amb}} = 7, 8, 7, 8$; $\chi(\operatorname{Fix}) = 8, 9, 8, 9$) have **$h^{1,1}_-(E_r) = 1$**.
2. **Geometric Realization of `arXiv:2611.05480` Theorem 2:** On each of `[2, 11, 62, 79]`, $\det(\operatorname{Pic}_{\mathrm{amb}}(E_r)) = 2$ with corank 1 in unimodular $H^2(E_r, \mathbb{Z})$, producing a unique orthogonal $\sigma$-odd $(-2)$-class $\alpha_r \perp \operatorname{Pic}_{\mathrm{amb}}(E_r)$. The minimal $O(1)$ worldvolume flux $\mathcal{F}_r = \pm \frac{1}{2}\alpha_r$ satisfies $L_r^\pm = (w_r \pm \alpha_r)/2 \in H^2(E_r, \mathbb{Z})$, $(L_r^\pm)^2 = -5/2 - 1/2 = -3$, $\operatorname{Wu}(L_r^\pm) = -7/2 - 1/2 = -4 \equiv 0 \pmod 2$, $-\mathcal{F}_r^2 = 1/2$, chirality-clean against all $O7$s, D-flat against all ambient $J$, zero D3-tadpole cost, keeping fluxless $\mathrm{SO}(8)$ on $D_{96}$.
3. **Quantitative Action-vs-$|W_0|$ Barrier Across All 4 `X-B6b` `w[2]` Saddles:**

| `X-B6b` `w[2]` Saddle | $g_s$ | $|W_0|_{\mathrm{DKM}}$ | $\Delta S = \frac{\pi}{2 g_s}$ | $\ln(1/|W_0|)$ | Excess $\Delta S - \ln(1/|W_0|)$ | $|W_0| / e^{-\Delta S}$ | $\min|A_r|$ at $\tau_E = 1$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5-shell $\mathrm{Li}_2$ (primary) | `0.119450` | `3.2139e-4` | **`13.1503`** | `8.0428` | **`+5.1075`** | `165.3×` | `8.85 × 10^4` |
| 27-shell $\mathrm{Li}_2$ | `0.119462` | `3.2149e-4` | **`13.1489`** | `8.0425` | **`+5.1064`** | `165.1×` | `8.84 × 10^4` |
| 5-shell covariant $DW=0$ | `0.122750` | `3.1331e-4` | **`12.7967`** | `8.0683` | **`+4.7284`** | `113.1×` | `6.06 × 10^4` |
| 27-shell covariant $DW=0$ | `0.122766` | `3.1341e-4` | **`12.7950`** | `8.0680` | **`+4.7270`** | `113.0×` | `6.05 × 10^4` |

Even before the divisor-volume suppression $e^{-2\pi \tau_{E,r}}$, the flux action penalty $\Delta S = \pi/(2 g_s)$ alone suppresses these 4 instantons by $113\times$–$165\times$ below $|W_0|$ (plus an open relative-sign cancellation question between $\mathcal{F}_r = +\frac{1}{2}\alpha_r$ and $-\frac{1}{2}\alpha_r$, and $\theta$-phase $C_0(-\mathcal{F}_r^2) = 10/2 = 5$ odd). Thus `w3_odd_flux_escape_viable = false`.

---

## 5. Task W4 — Full-Rank 73/73 Kähler Cone, Exact `E_93`/`E_85` Farkas Walls & 146×146 BBHL SUGRA

*Artifact:* `results/w4_full_rank_r69_w2_kahler_hessian.json`

1. **Exact-`Fraction` $R^* = 107/39$ Primal–Dual Replay:** Independently solving the linear-equivalence KKLT spread LP over the `78` active rays ($\tau_{69}=0$, complementary 4-tuple `[64, 70, 73, 96]` with $|\det|=6$) certifies strong duality primal = dual = **`107/39` (`2.7436`)**, reproducing `B8a K2a` exactly.
2. **Exact-Integer Farkas Stretched-CY3-Cone Pfaffian Walls:** On Hirzebruch $\mathbb{F}_2$ rigid $E3$ divisors $E_{93}$ ($D_{93}^3 = 8$, support `{62, 71, 79, 93}`) and $E_{85}$ ($D_{85}^3 = 8$, support `{2, 27, 62, 85}`), our rebuilt Chow ring certifies the exact quadratic identities across all $2{,}701$ divisor pairs:
   $$\tau_{93}(t) \equiv (C_{62}\cdot t)(C_{71}\cdot t + C_{62}\cdot t), \qquad \tau_{85}(t) \equiv (C_{2}\cdot t)(C_{27}\cdot t + C_{2}\cdot t).$$
   Exact positive-integer Farkas dual vectors over the `451` CY3 Mori walls $W_{\mathrm{CY3}} t_s \ge c\,\mathbf{1}$ prove:
   - **$E_{93}$:** $C_{71} = \sum_{k=1}^{12} y_k w_k$ with integer weights `[1,1,1,4,1,1,2,1,2,2,1,2]` ($\sum y_k = 19$) and $C_{62} = 1 \cdot w_{\mathrm{single}}$ ($\sum = 1$) $\implies$ **$\tau_{93}^{(s)}(t_s) \ge 20 c^2$** EVERYWHERE in the stretched CY3 cone! At $c = 1$ and `w[2]` 5-shell ($g_s = 0.119450$), $\tau_{93}^{(E)} \ge 167.435 \implies \log_{10} e^{2\pi\tau_{93}^{(E)}} \ge \mathbf{456.90}$ (and $\ge 444.55$ even at 27-shell covariant $DW=0$).
   - **$E_{85}$:** $C_{27} = \sum_{k=1}^{14} y_k w_k$ with integer weights `[1,1,1,1,1,1,1,2,1,1,1,1,2,1]` ($\sum y_k = 16$) and $C_{2} = 1 \cdot w_{\mathrm{single}}$ ($\sum = 1$) $\implies$ **$\tau_{85}^{(s)}(t_s) \ge 17 c^2$**, $\log_{10} e^{2\pi\tau_{85}^{(E)}} \ge \mathbf{388.36}$.
3. **Live Full-Rank 73/73 BBHL SUGRA Critical Points & 50-Digit `mpmath` FD Certification:**

| Metric | CY3 Stretched Tip (exact $4t_s \in \mathbb{Z}^{73}$) | SLP Minimax Stretched Point |
|---|---:|---:|
| $\min(W_{\mathrm{CY3}} t_s)$ | `1.000000` (exact `1`) | `1.000000` |
| $\mathcal{V}_s$ / $\mathcal{V}_E$ | `4.861e4` / `1.177e6` | `1.370e5` / `3.319e6` |
| BBHL $\epsilon_{\alpha'} = |\hat\xi|/(2\mathcal{V}_E)$ ($\hat\xi = -8.217$) | `3.49 × 10^-6` (`<< 0.05`) | `1.24 × 10^-6` (`<< 0.05`) |
| $\max_j (\tau_j^{(s)} / N_j)$ | `468.00` | `270.50` |
| $\log_{10}|A_{\max}|$ (tuned $DW=0$) | `10,682.4` | `6,169.2` |
| Kähler metric $\lambda_{\min}(K_{i\bar{j}})$ | `6.41 × 10^-10` (SPD) | `2.30 × 10^-10` (SPD) |
| No-scale $K^{ij}K_i K_j$ vs $\frac{3\mathcal{V}_E}{\mathcal{V}_E - \hat\xi/4}$ rel. diff | `1.36 × 10^-14` | `1.51 × 10^-14` |
| Canonical $\min(M^2 / H_{\mathrm{AdS}}^2)$ across 146 modes | **`16,791.5`** (`0/146` tachyons) | **`25,785.6`** (`0/146` tachyons) |
| 50-digit `mpmath` $|DW|/|KW|$ max residual | `2.52 × 10^-51` | `2.63 × 10^-51` |
| 50-digit `mpmath` central FD max rel. err ($H_{\tau\tau}, H_{cc}, H_{\tau c}$) | **`2.91 × 10^-21`** | **`1.18 × 10^-21`** |

While tachyon-free 146×146 BBHL AdS vacua exist mathematically with astronomically tuned Pfaffians, the exact Farkas wall $\log_{10} e^{2\pi\tau_{93}^{(E)}} \ge 456.9$ rules out $O(1)$-Pfaffian stabilization anywhere in the stretched CY3 cone ($c \ge 1$). **Classification:** `EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME`; Link 4 is **NOT** passed.

---

## 6. Independent Verification (Tasks W5a, W5b & Replay)

1. **`W5a` AST-Audited Strict Zero-Import Cross-Check (`results/w5a_zero_import_crosscheck.json`):** Executed via `python3 -I -B`, AST-verified to import zero local/peer modules (stdlib + `numpy`/`scipy`/`sympy`/`mpmath` only). Independently certifies `W1` (all 6 degrees + all-16 bulk $O7$s), `W2` (`det=-80`, SNF `[1^10,2,40]`, BFS enumeration of all `80` discriminant cosets yielding `1` nonzero isotropic element, `81/81` blow-up lifts), `W3` (`34` $O3$s, exact `4/58` Lefschetz bijection, `w[2]` action barrier), and `W4` (`R*=107/39`, exact `E_93`/`E_85` Farkas walls, and raw non-Sherman–Morrison 50-digit `mpmath` FD on $E_{93}$ to float64 `0.00e+00` relative error).
2. **`W5b` Pure-`Init` Lean 4.36.0 Certificate (`lean/B9Cert.lean`, `results/w5b_lean_status.json`):** **`32` theorems**, `0` imports, `0` warnings, `0` `Classical.choice` (`31/32` zero axioms, `1/32` constructive `propext` only), **`12/12` live mutants killed** across W1–W4 (including exhaustive `decide` over all `81` blow-up lifts and all `80` elements of $\mathbb{Z}_2 \times \mathbb{Z}_{40}$, exact integer Farkas sums, rational action-barrier & Pfaffian-wall brackets, and universal $\mathbb{F}_2$ and $\mathrm{AdS}_4$ BF bounds).
3. **Full Replay & Tamper Check:**
   ```bash
   PYTHONPATH=exploratory/wave25_B9_ks74_r69_whitney_escape python3 -I -B exploratory/wave25_B9_ks74_r69_whitney_escape/reproduce.py --check
   PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONPATH=exploratory/wave25_B9_ks74_r69_whitney_escape python3 -I -B -m pytest -p no:cacheprovider -W error -q exploratory/wave25_B9_ks74_r69_whitney_escape/test_gate.py exploratory/wave25_B9_ks74_r69_whitney_escape/test_b9_full.py
   ```
   Full end-to-end regeneration from upstream mirrors: `python3 -B reproduce.py --full`.
