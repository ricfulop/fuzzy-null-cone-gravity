# Wave 26 Track W26-3E — Explicit Geometric $(2,2)$ Hodge Class Realization for Smooth Non-Toric $\mathbb{Z}_2$ F-Theory Fourfolds

- **Track**: `W26-3E` (Wave 25 `C1b` follow-on)
- **Date (UTC)**: `2026-12-06`
- **Branch**: `research/wave26-3E-c1b-nontoric-hodge-flux-2026-12-06` (disjoint from `origin/main` `37e2de51df4232ac5de1b33b1e43e86c6a74e3d4`; quarantined non-ancestors `c3c4dca`, `a0a5f68`, `417c8be` verified excluded)
- **Read-Only Upstream Reference**: Wave 25 `C1b` commit `4c4cf0f32ce33651155a0585ecb9c1aa395eab90`
- **Immutable Task 0 Gate Seal Commit**: `145dc37801f46a2e22539881286e55a52f8269b2` (`design_gate.json`, `verdict.py`, `test_gate.py` unmodified)
- **Certified Verdict**: **`SCOPED_OBSTRUCTION`** (0 hypercharge-broken SM survivors across `B0, B5, B6, B7`; explicit unbroken-$SU(5)$ $k = 0$ 3-generation realization achieved on `B7` with $G_4^2 = 148$, $N_{D3} = 17$)
- **Link 4 Status**: **`OPEN`** (hard-frozen per operator ruling; `E-Matrix`, `E-Schema`, `E-BAO`, `E-cosmo` untouched)
- **Compute Budget**: `$0` remote spend, `0` tracked compute runs

---

## 1. Executive Summary

Wave 25 `C1b` (`4c4cf0f3`) pinned four smooth non-toric genus-one F-theory bases $B \in \{B_0, B_5, B_6, B_7\}$ carrying the $\tau_{4,1}$ $SU(5)\times \mathbb{Z}_2$ bisection top (`arXiv:1408.6831v4`, eq. 4.3) with massless hypercharge curve $c = E_1 - E_2 \perp \iota^*\operatorname{Pic}(B)$ ($c^2 = -2$, $c \cdot T_{10} = c \cdot M_5 = 0$, $|c \cdot C_1| = 1$) and continuous rational algebraic fluxes $G_{4,\text{alg}}^2 \in \{2340/1123, 2340/811, 2340/499, 360/77\}$. The surviving wall left open by `C1b` was **explicit geometric $(2,2)$ Hodge class realization** in $H^{2,2}(Y_4, \mathbb{Z} + c_2(TY_4)/2)$ satisfying Freed-Witten shifted integrality, transversality, the D3 tadpole bound $N_{D3} = \chi(Y_4)/24 - \frac{1}{2}G_4^2 \in \mathbb{Z}_{\ge 0}$, 3-generation SM chirality, and massless $U(1)_Y$ breaking.

After sealing the immutable Task 0 falsification gate (`145dc378`), exact-`Fraction` Atiyah-Bott localization (`0` $Y_4$-vs-$X_5$ mismatches over `19,824` held-out interpolation checks), exact Smith Normal Form (SNF), mod-`1000003` linear-system irreducibility verification, Hodge-Riemann positive-definiteness auditing, LLL reduction, and exact-`isqrt` Fincke-Pohst CVP enumeration establish four main results:

1. **Universal All-of-$H^4(Y_4, \mathbb{Z})$ Mod-5 Poincaré-Duality Theorem**: On all four bases `B0, B5, B6, B7`, pairing any Freed-Witten quantized flux $G_4 \in H^4(Y_4, \mathbb{Z}) + \frac{1}{2}c_2(TY_4)$ (with zero restriction on its cycle span) against the explicit smooth integral algebraic 4-cycle
   $$\Theta := S_{H, C_1} - (E_1 + 3 E_2 + 4 E_3 + 5 E_4)|_{E_1} \in H^{2,2}(Y_4, \mathbb{Z}) \qquad \Big(\frac{1}{2} c_2(TY_4) \cdot \Theta = -18 \in \mathbb{Z}\Big)$$
   forces the model-independent congruence
   $$5\big(G_4 \cdot A(C_1)\big) + 2 k \equiv 0 \pmod 5,$$
   where $G_4 \cdot (E_j|_c) = (0, 0, 2k, 0)$ parameterizes massless remainder hypercharge ($G_{4,Y}^2 = 12k^2/5$).
   - Under the strict $SU(5)$-averaged $C_1$ constraint $G_4 \cdot A(C_1) = 0$ (the Wave 25 `C1b` and Task 0 Gate target), this **unconditionally forces $5 \mid k$ over all of $H^4(Y_4, \mathbb{Z})$**, ruling out $k \in \{1, 2, 3, 4\}$ independent of any cycle-family scope. Moreover, for $k = 5m$ ($m \ne 0$), the hypercharge norm jumps to $60m^2 \ge 60$ and splits the $\mathbf{\bar 5}_H$ spectrum into $\chi_{\text{triplet}}(C_1) = +2m \ne 0$ and $\chi_{\text{doublet}}(C_1) = -3m$, introducing chiral color-triplet exotics.
   - Under physical Beasley-Heckman-Vafa (BHV) doublet-triplet splitting $5(G_4 \cdot A(C_1)) = -2k$, color triplets vanish identically ($\chi_{\text{triplet}}(C_1) = \chi_{\text{triplet}}(C_2) = 0$) and Higgs doublets yield one chiral MSSM pair ($\chi_{\text{doublet}}(C_1) = -k$, $\chi_{\text{doublet}}(C_2) = +k$), resolving the mod-5 congruence for all $k \in \mathbb{Z}$ but forcing $z(S_{H, C_1}) \equiv k \pmod 5$.

2. **Explicit Unbroken-$SU(5)$ ($k = 0$) Geometric $(2,2)$ Realization on `B7` ($G_4^2 = 148$, $N_{D3} = 17$)**: Enriching $\Lambda_{\text{prod}}$ by $\pi^*(H_2(B, \mathbb{Z}))$ produces an exact index-`3` integral even lattice $\Lambda_{\text{vert}}^{\text{ext}}$ containing $c_2(TY_4)$ and $\pi^{-1}(E_1)$. Coupled to smooth irreducible Braun-Collinucci-Valandro (BCV) complete-intersection surfaces `H1` ($\{u=w=\rho=0\}$) and `H2` ($\{v=w=\rho=0\}$) over the reduced $c_4$ factorization `P + G1 + (H-S-G2) + (H-S-G3) + (H-S-G2-G3)`, exact Fincke-Pohst CVP finds **7** explicit geometric $(2,2)$ fluxes within the `B7` tadpole cap ($G_4^2 \le 182$) at $k = 0$, achieving **`G_4^2 = 148`** and **`N_D3 = 17`** (`\chi_{10} = 3`, `\chi_{\bar 5_M} = 3`, `\chi_H(C_1) = \chi_H(C_2) = 0`). Thus explicit non-vertical BCV cycles genuinely overcome the pure-vertical quantization wall (`UNSOLV` in pure $\Lambda_{\text{vert}}^{\text{ext}}$ + remainder) for unbroken $SU(5)$.

3. **Exact Scoped CVP Obstruction of All Hypercharge-Broken ($k \ne 0$) Realizations on `B0, B5, B6, B7`**:
   - **Mod-`1000003` Irreducibility Control**: Exact polynomial linear algebra on $\text{Bl}_{L_3,L_4}\text{Bl}_{\tilde\Gamma}\text{Bl}_p \mathbb{P}^3$ proved that `2H - 2S - G1` ($h^0 = h^0(D-P) = 3$) and `L = 2H - S - G1` ($h^0 = h^0(D-P) = 4$) carry $P$ as a fixed component (preventing a false-positive `k = 5` solution from reducible cycles), whereas the smooth cubics `3H - 2S - G1` ($h^0 = 10$), `3H - 2S - G1 - G2` ($h^0 = 8$), and `K - H = 3H - 2S - G1 - G2 - G3` ($h^0 = 6$) are genuinely irreducible (`P_fixed = False`) and can carry the unique $\delta = 1$ point of $(W \cdot V) \cdot S_{H, C_1} = 1$.
   - **`B7` ($k = 5$, $G_4 \cdot A(C_1) = 0$)**: Exact Fincke-Pohst CVP across all 4 reduced $c_4$ factorizations plus irreducible `H2` (with $\delta = 1$ cubic `K - H`), `H3a`, and `H5` proves `0` solutions $\le 182$; the exact minimum is $G_4^2 = 148 + 60 = 208 > 182$ ($N_{D3} = -13 < 0$), and carries $\pm 2$ chiral color-triplet exotics.
   - **`B7` ($k = 1, 2$, BHV Doublet-Triplet Splitting)**: Exact Fincke-Pohst CVP proves `0` solutions $\le 182$ across all 6 Hodge-Riemann-positive configurations (best Babai upper bound `532` in Fac1; `462` with extra `H2` copies), driven by the need to cancel $+k \cdot A(C_1)_\perp^2 = +k \cdot \frac{2772}{395} \approx 7.02 k$ injected by $S_{H, C_1}$.
   - **`B0, B5, B6` (Option A)**: The universal bisection parity formula $\frac{1}{2} c_2(TY_4) \cdot U \cdot D_a = (c_2(B) + K^2 - 3KL + L^2)\cdot D_a$ is odd on $H, G_1$ (and $G_2, G_3$), obstructing pure vertical + `H1/H2` mod 2. Adding 100%-effective `H3a(w, L+G1+u)` and `H3a(w, L+P+u)` resolves the mod-2 parity wall (`SOLVABLE_Z = True`), yet exact Fincke-Pohst CVP proves `0` solutions $\le \chi(Y_4)/12$ on all three bases (`B0`: $1313/2 > 549/2$; `B5`: $1769/2 > 473/2$; `B6`: $1233/2 > 397/2$).

4. **Machine-Checked Pure-`Init` Lean `4.36.0` Certificate & Arial-Only Figure**:
   - `lean/Wave26W3ECert.lean` proves **20** theorems with `0` imports, `0` `sorry`/forbidden tokens, axioms strictly $\subseteq \{\text{propext}, \text{Quot.sound}\}$, and **12/12** live kernel mutations killed.
   - `figures/w26_3E_hodge_flux_summary.pdf` and `.png` (300 dpi) are verified Arial-only TrueType via `pdffonts` (zero DejaVu, Helvetica, Type 3, or Computer Modern fonts).

---

## 2. Quantitative Master Table Across `B0, B5, B6, B7`

| Base | $\chi(Y_4)$ | $\chi/24$ | Cap $\chi/12$ | $c_2^2$ (mod 8) | $h^{2,2}_{\text{vert}}$ | $|\det M_{\text{ext}}|$ (idx) | $G_{4,\text{alg}}^2$ | Best Geom. $k=0$ $G_4^2$ ($N_{D3}$) | Best Geom. $k=5$ $G_4^2$ ($N_{D3}$) | Best BHV $k=1$ Babai (CVP $\le$ cap) | Status |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `B0` ($dP_2$) | `3294` | `549/4` | `274.5` | `1578` (`2`) | `16` | `145408` (`3`) | `2340/1123` (`2.08`) | `1313/2` (`-191`) | `1433/2` (`-221`) | `14113/2` (`0` sols) | `OBSTRUCTED` |
| `B5` ($dP_3$) | `2838` | `473/4` | `236.5` | `1426` (`2`) | `22` | `2109440` (`3`) | `2340/811` (`2.89`) | `1769/2` (`-324`) | `1889/2` (`-354`) | `4249/2` (`0` sols) | `OBSTRUCTED` |
| `B6` ($dP_4$) | `2382` | `397/4` | `198.5` | `1274` (`2`) | `28` | `26214400` (`3`) | `2340/499` (`4.69`) | `1233/2` (`-209`) | `1353/2` (`-239`) | `3897/2` (`0` sols) | `OBSTRUCTED` |
| `B7` ($dP_4$ Opt.B) | `2184` | `91` | `182.0` | `1208` (`0`) | `28` | `32358400` (`3`) | `360/77` (`4.68`) | **`148` (`+17`)** | `208` (`-13`, exotics) | `532` (`0` sols) | `OBSTRUCTED` |

> **Note on `N_D3` integrality on `B0, B5, B6`**: Even though $\chi(Y_4)/24 \in \mathbb{Z} + \frac{1}{4}$ on `B0, B5, B6`, Wu's formula $Z^2 \equiv Z \cdot c_2 \pmod 2$ combined with HRR $c_2^2/8 = \chi/24 + 60$ guarantees $N_{D3} = -60 - (Z^2 - Z \cdot c_2)/2 \in \mathbb{Z}$ identically for every Freed-Witten quantized class $Z \in H^4(Y_4, \mathbb{Z})$ (formalized in Lean theorem `wu_hrr_automatic_nd3_integrality`).

---

## 3. Exact `B7` Configuration Breakdown & `k = 0` Geometric Witness

On `B7` (`chi(Y4)/24 = 91`, tadpole cap $G_4^2 \le 182$), all seven audited Hodge-Riemann-positive configurations yield `0` solutions for $k \ne 0$:

| `B7` Configuration | HR Dim (`neg=0`) | $k=0$ Sols $\le 182$ | $k=0$ Min/Babai $G_4^2$ | $k=5$ Sols $\le 182$ | $k=5$ Min/Babai $G_4^2$ | BHV $k=1$ Sols $\le 182$ | BHV $k=1$ Babai $G_4^2$ |
|---|---|---|---|---|---|---|---|
| `B7_VertExt_plus_Remainder` | `7` | `0` | `UNSOLV` | `0` | `UNSOLV` | `0` | `UNSOLV` |
| `B7_Fac1_H1_plus_IrreducibleH2_d1` | `17` | **`7`** | **`148` (`N_D3=+17`)** | `0` | `208` (`N_D3=-13`) | `0` | `532` |
| `B7_Fac2_H1_plus_IrreducibleH2_d1` | `16` | `0` | `1576` | `0` | `1636` | `0` | `1068` |
| `B7_Fac3_H1_plus_IrreducibleH2_d1` | `17` | `0` | `204` (`N_D3=-11`) | `0` | `264` (`N_D3=-41`) | `0` | `540` |
| `B7_Fac4_H1_plus_IrreducibleH2_d1` | `16` | `0` | `212` (`N_D3=-15`) | `0` | `272` (`N_D3=-45`) | `0` | `572` |
| `B7_Fac1_H1_plus_H3a` | `15` | `0` | `320` (`N_D3=-69`) | `0` | `380` (`N_D3=-99`) | `0` | `8428` |
| `B7_Fac1_H1_plus_H5` | `15` | `0` | `244` (`N_D3=-31`) | `0` | `304` (`N_D3=-61`) | `0` | `7136` |

In `B7_Fac1_H1_plus_IrreducibleH2_d1`, the minimal unbroken-$SU(5)$ ($k = 0$) geometric $(2,2)$ flux $G_4 = Z - \frac{1}{2} c_2(TY_4)$ has exact integer non-vertical support on 9 smooth irreducible BCV surfaces:
- `H1`: `4*H1_P + 6*H1_G1 + 4*H1_HSG2 + 4*H1_HSG3` (over `[c4] = P + G1 + (H-S-G2) + (H-S-G3) + (H-S-G2-G3)`),
- `H2`: `4*H2_P + 1*H2_HS - 1*H2_HSG23 + 1*H2_G2 + 1*H2_G3` (over `[c0] = P + (H-S) + (H-S-G2-G3) + G2 + G3 + tau0`, with smooth big irreducible remainder `[tau0] = 9H - 7S - 3G1 - 2G2 - 2G3`),
- coupled to exact integer vertical coordinates in $\Lambda_{\text{vert}}^{\text{ext}}$ (recorded verbatim in `results.json`), satisfying every transversality, Cartan, Wu, and 3-generation chirality constraint with `G_4^2 = 148`, `N_D3 = 17`, and `hypercharge_k = 0`.

---

## 4. Figure

![Wave 26 Track W26-3E Geometric (2,2) Hodge Realization Summary](figures/w26_3E_hodge_flux_summary.png)

*Figure 1 (`figures/w26_3E_hodge_flux_summary.pdf` / `.png`, 300 dpi, Arial-only TrueType verified via `pdffonts`): (a) Log-scale comparison of D3 tadpole caps $\chi(Y_4)/12$ against `C1b` algebraic norms and exact geometric $(2,2)$ CVP minima/bounds across `B0, B5, B6, B7`; (b) Anatomy of the `B7` realization wall across all smooth irreducible BCV families, highlighting the unbroken-$SU(5)$ $k = 0$ pass ($G_4^2 = 148$, $N_{D3} = 17$) versus the universal mod-5 obstruction ($k = 1..4$), $k = 5$ orthogonal jump ($G_4^2 = 208$, $\pm 2$ triplet exotics), and BHV $k = 1$ remainder-injection wall.*

---

## 5. Verification, Formalization & Honest Open Scope Limits

- **Immutable Task 0 Custody**: `design_gate.json`, `verdict.py`, and `test_gate.py` match Task 0 seal commit `145dc37801f46a2e22539881286e55a52f8269b2` SHA-256 digests verbatim.
- **Lean `4.36.0` Pure-`Init` Certificate**: `lean/Wave26W3ECert.lean` passes `lean_verify.py` with `20` theorems, `0` imports, `0` `sorry`/forbidden tokens, axioms `['Quot.sound', 'propext']`, and `12/12` live kernel mutations killed.
- **Test & Replay Hygiene**: `reproduce.py --check` (zero-write) and `pytest -p no:cacheprovider -W error` (14 immutable gate tests + 9 full audit/Lean/figure tests = 23 tests) pass cleanly.
- **Honest Open Scope Limits**:
  1. `Link 4` is **HARD-FROZEN** and recorded as `OPEN`.
  2. Per binding **Erratum 25**, $\mathbb{Z}_2$ matter parity forbids dimension-4 proton decay operators but does **not** protect dimension-5 proton decay (`QQQL`/`UUDE`).
  3. The $k \in \{1, 2, 3, 4\}$ obstruction under $G_4 \cdot A(C_1) = 0$ is **unconditional over all of $H^4(Y_4, \mathbb{Z})$**; the $k = 5$ and physical BHV doublet-triplet splitting ($G_4 \cdot (5 A(C_1)) = -2k$) tadpole obstructions are proved **within the scoped smooth irreducible BCV complete-intersection families** (`H1, H2, H3a, H5`) coupled to $\Lambda_{\text{vert}}^{\text{ext}}$ and remainder surfaces ($E_i|_{E_1}, S_{H, C_1}$).
  4. Non-complete-intersection horizontal algebraic cycles on higher-codimension Noether-Lefschetz Hodge loci, alternative split Higgs curves $C_1' \ne E_1$ (such as $h - E_1 - E_3$ with $n_{I_6} = 4$), complex-structure moduli stabilization, and `C3` Yukawa rank-3 remain open.
