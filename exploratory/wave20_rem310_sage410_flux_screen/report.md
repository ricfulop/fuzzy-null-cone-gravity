# Wave 20 Screen: Global 4D Flux Integrality & Erratum 26 Point-Fibre Test for `rem = (3, 10)` ($F_8$, $U(1)_{B-L}$) on `Sage 410 T2`

- **Branch:** `research/wave20-rem310-sage410-flux-screen-2026-12-03` (branched from `main` at `35f67a9beda43ede9f3e26620517ffbb4a975e1b`)
- **Inputs & provenance:** Wave 17B hit bases (`KS410_T2`, `KS356_T0`, `KS420_T2`) extracted from commit `47eea863d50ee55289a53c71a212776c29d65aab` ([PROVENANCE.tsv](inputs/PROVENANCE.tsv))
- **Quarantine check:** `c3c4dca`, `a0a5f68`, `417c8be` verified NOT ancestors of `HEAD`; all changes strictly inside `exploratory/wave20_rem310_sage410_flux_screen/`
- **Compute & execution:** Single-threaded local CPU (`$0` GPU spend, no external package installs), zero disturbance to Wave 20 Track `20A`
- **Artifacts:** [handoff.json](handoff.json), [chow_flux.py](chow_flux.py), [pointfibre_smooth.py](pointfibre_smooth.py), [Rem310FluxObstruction.lean](Rem310FluxObstruction.lean), [reproduce.py](reproduce.py), [test_rem310_flux_screen.py](test_rem310_flux_screen.py), [decisions.tsv](decisions.tsv)

---

## Executive Verdict

**OBSTRUCTED — Recommend KILL for all 3-family, zero-exotic vertical fluxes on the `rem = (3, 10)` ($F_8$, $U(1)_Y \times U(1)_{B-L}$) model in the tested resolution phase across all three Wave 17B $\tau_* \le 24$ hit bases (`KS410_T2`, `KS356_T0`, `KS420_T2`) as well as $\mathbb{P}^3$.**

1. **Class-level blindness:** On canonical slice $(W_2, W_3, S_7, S_9) = (\bar{K}, \bar{K}, \bar{K}, 0)$ over any smooth 3-fold with $\bar{K}^3 = 30$, `c_2(Y_4)` has **even** pairing with all `43/43` basis vertical surfaces of $H^{2,2}_{\text{vert}}(Y_4)$, and the three-family $F=0$ flux gives `0` non-integral pairings across both all `36/36` universal quadratic products and all `43/43` full $h^{1,1}(B_3)=6$ basis vertical surfaces (`KS356_T0`, `KS410_T2`, `KS420_T2`).
2. **Decisive Erratum 26 Hirzebruch $\mathbb{F}_1$ obstruction:** A smooth point-fibre surface $S_{\mathbb{F}_1} = V(e_1, f_0, z_b) \cong \mathbb{F}_1$ sits inside the two-dimensional fibre over tuned points $p \in W_2 \cap W_3 \cap \{d_1 = d_5 = d_6 = 0\}$. Three independent derivations prove $G_{\text{unit}} \cdot S_{\mathbb{F}_1} = -4$ and $c_2(Y_4) \cdot S_{\mathbb{F}_1} = 0$, locking the shifted quantization pairing across the **entire 6D anomaly-free zero-exotic vertical flux space** (including all `5` Stückelberg base directions $F \in \bar{K}^2{}^\perp$) to:
   $$x \cdot S_{\mathbb{F}_1} = -\frac{12}{\bar{K}^3} = -\frac{2}{5} \notin \mathbb{Z} \quad (\text{on } \text{KS410\_T2}, \text{KS356\_T0}, \text{KS420\_T2}), \qquad x \cdot S_{\mathbb{F}_1} = -\frac{3}{16} \notin \mathbb{Z} \quad (\text{on } \mathbb{P}^3).$$
   Furthermore, on the $F=0$ branch, the universal tadpole $N_{D3} = 132/5 \notin \mathbb{Z}$ also fails integrality.
3. **Rigid chiral-exotic tradeoff if $\beta \neq 0$:** Relaxing to the full 7D massless-$U(1)_Y$ vertical space introduces a chiral asymmetry parameter $\beta = -\frac{1}{5}(F \cdot \bar{K}^2)$ with $\chi(Q) = \alpha + \beta = 3$, $\chi(d^c_B) = +4\beta$, and $\chi(H_u) = -4\beta$. Forcing $x \cdot S_{\mathbb{F}_1} = -4\alpha / 30 \in \mathbb{Z}$ proves $|\chi(H_u)| = |\chi(d^c_B)| = |12 - 30k| \ge 12$ for all $k \in \mathbb{Z}$, creating $\ge 12$ chiral weak doublets and $\ge 12$ chiral exotics $d^c_B$ with active $P=0$ couplings.

---

## 1. Universal CY4 & Full $h^{1,1}(B_3) = 6$ Vertical Cohomology ([results/chow_flux.json](results/chow_flux.json))

| Quantity | Exact Result |
|---|---|
| Resolved 5-blow-up CY4 invariants | $c_1(Y_4) = 0$, $\chi(Y_4) = 12\bar{K}^3 + 12c_1c_2$ (`648`, $\chi/24 = 27$ at $\bar{K}^3=30,c_1c_2=24$; `1056`, $\chi/24 = 44$ on $\mathbb{P}^3$) |
| Height pairing in Shioda $(Y, P)$ basis (`R3s = R3 - F1`) | $B_{(Y,P)} / \bar{K} = \begin{pmatrix} 5/6 & -2/3 \\ -2/3 & 4/3 \end{pmatrix}$; orthogonal $U(1)$ $\tilde{\sigma} = \sigma_P^{\text{sh}} + \frac{4}{5}\sigma_Y^{\text{sh}}$ has $-\pi_*(\tilde{\sigma}^2) = \frac{4}{5}\bar{K}$ |
| Universal $H^{2,2}_{\text{vert,univ}}(Y_4)$ | Rank `8` (Gram det $= 1$ in $\bar{K}^3$ units); `0/36` non-integral quadratic surfaces at $\bar{K}^3=30$ |
| Canonical 1-family unit flux `G_unit` | `K*Hx - 2*K*Hy - 2*K*R3 - 2*K*E1 + K*F1 + 4*Hy*E1`, $G_{\text{unit}}^2 = 4\bar{K}^3$; $\chi(Q) = \chi(u^c) = 1$ via `E1*F1` and `S_{uc} = f0*t2*K` |

Across all three smooth unimodular Wave 17B hit bases (`KS410_T2` at $\tau_* = 21$, `KS356_T0` at $\tau_* = 24$, `KS420_T2` at $\tau_* = 24$):

| Base | Cones & $|\bar{K}|$ BPF | Rank $H^{2,2}_{\text{vert}}$ (`FF`) | $\dim$ ($Y=0$ / $+K\sigma_P=0$ / $+B_i\sigma_P=0$) | $\text{sig}(Q)$ & $\bar{K}^2{}^\perp$ | $N_{D3}(F=0)$ | $x \cdot S_{\mathbb{F}_1}$ | Verdict |
|---|---|---|---|---|---|---|---|
| `KS410_T2` ($\tau_*=21$) | `14` unimodular; $h^0(\bar{K})=18$, BPF `True` | `43` (`Hy*E1`) | `7` / `6` / `1` | `(1+, 5-)`; 5D neg-def | `132/5` | **`-2/5`** | **OBSTRUCTED** |
| `KS356_T0` ($\tau_*=24$) | `14` unimodular; $h^0(\bar{K})=18$, BPF `True` | `43` (`Hy*E1`) | `7` / `6` / `1` | `(1+, 5-)`; 5D neg-def | `132/5` | **`-2/5`** | **OBSTRUCTED** |
| `KS420_T2` ($\tau_*=24$) | `14` unimodular; $h^0(\bar{K})=18$, BPF `True` | `43` (`Hy*E1`) | `7` / `6` / `1` | `(1+, 5-)`; 5D neg-def | `132/5` | **`-2/5`** | **OBSTRUCTED** |

- On every 7D basis vector of all three bases, the exact point-fibre identity holds identically:
  $$4\,\chi(Q) - \int_{Y_4} G_4 \wedge \sigma_P^{\text{sh}} \wedge \bar{K} = -\,\bar{K}^3 \cdot \left(G_4 \cdot S_{\mathbb{F}_1}\right).$$
- Across all `5` Stückelberg base directions $F \in \bar{K}^2{}^\perp$, both $\chi(Q)$ and $G_4 \cdot S_{\mathbb{F}_1}$ vanish identically, so $x \cdot S_{\mathbb{F}_1} = -2/5$ is strictly invariant across the entire 6D anomaly-free zero-exotic vertical flux space.

---

## 2. Three-Route Point-Fibre Certification & Global `KS410_T2` Smoothness ([results/pointfibre_smooth.json](results/pointfibre_smooth.json))

Restricting the `rem = (3, 10)` fourfold equation $P$ over $p \in W_2 \cap W_3$ shows `V(e1, f0)` depends solely on `["d1", "d5", "d6"]` (all class $\bar{K}$), whereas the other 5 `(e_a, f_b)` pairs involve nonzero unit constants (`d2, d7, d8, d9`), making $S_{\mathbb{F}_1} = V(e_1, f_0, z_b)$ the unique point-fibre surface.

### Three Independent Pairings on $S_{\mathbb{F}_1} = \mathbb{F}_1$ (`e0=(1,0), f1=(-1,1), t2=(-1,0), s0=(0,-1)`)

| Check | Route 1 (5-Fold Chow) | Route 2 (2D $\mathbb{F}_1$ Restriction) | Route 3 ($\mathbb{F}_1$ Normal Bundle) |
|---|---|---|---|
| $G_{\text{unit}} \cdot S_{\mathbb{F}_1}$ | `-4` | `-4` (`4*Hy|_S * E1|_S`) | — |
| $c_2(Y_4) \cdot S_{\mathbb{F}_1}$ | `0` | — | `0` ($c(T Y_4)|_S = 1$) |
| Topology & Wu check | — | $\mathbb{F}_1$ ($t^2=-1, tf=1, f^2=0$) | $\chi(\mathbb{F}_1)=4$, $S\cdot_{Y_4} S = 4$, `4 == 0 (mod 2)` (`wu_parity_ok = true`) |

### Global `KS410_T2` Witness & Reference Smoothness (`11` vertex-complete monomials, all `9` $\Delta^\circ$ vertices)

| Check Scope on `KS410_T2` | Prime `32003` | Prime `32009` |
|---|---|---|
| Witness 1 ($p_1 = (1,1,1)$) common-zero isolation across `14/14` charts | `0` extra/bad charts | `0` extra/bad charts |
| Reference (sharing `W2, W3` byte-for-byte) common zeros across `14/14` charts | `0` common-zero charts | `0` common-zero charts |
| Witness 2 ($p_2 = (2,3,5)$ in cone 0) common-zero isolation across `14/14` charts | `0` extra/bad charts | `0` extra/bad charts |
| Global smoothness of `W2`, `W3`, and curve `C = W2 cap W3` across `14/14` charts | `0/14` bad (`bad_W2=bad_W3=bad_C=0`) | Transverse `C` rank `2` at $p_1, p_2$ verified (full `14`-chart curve check run at `32003` only) |
| 4D ambient smoothness (exact extracted local jets, `13/13` charts, Wit 1 & Wit 2) | `0/13` bad total; `0/4` bad on $S_{\mathbb{F}_1}$ | `0/13` bad total; `0/4` bad on $S_{\mathbb{F}_1}$ |

---

## 3. Lean 4.36.0 Certification & Universal $\bar{K}^3$ Classification

[Rem310FluxObstruction.lean](Rem310FluxObstruction.lean) compiles in pure `Init` (`0` warnings, `0` `"sorry"`, `0` `native_decide`), rejects all `6/6` live adversarial mutations in [test_rem310_flux_screen.py](test_rem310_flux_screen.py), and checks all `10` theorem axiom sets within `{propext, Quot.sound}` (`3` with no axioms):

- `rem310_chi_formula_sage410`, `rem310_chi_formula_p3`, `rem310_hirzebruch_f1_normal_and_wu` (no axioms)
- `rem310_sage410_erratum26_obstructed` (`30*k != -12`), `rem310_p3_erratum26_obstructed` (`64*k != -12`), `rem310_sage410_tadpole_univ_obstructed` (`5*n != 132`)
- `rem310_exotic_chi_lower_bound`, `rem310_exotic_pair_constraint` ($|\chi(H_u)| = |\chi(d^c_B)| \ge 12$ whenever $\beta \neq 0$ restores $x\cdot S_{\mathbb{F}_1}\in\mathbb{Z}$)
- `rem310_universal_k3_erratum26_divisors` (`K3 in {2,4,6,12}`), `rem310_universal_k3_erratum26_and_tadpole` (**only $\bar{K}^3 \in \{2, 6\}$** survive both Erratum 26 and integral $N_{D3}(F=0)$ across all even $\bar{K}^3 > 0$: $\bar{K}^3=2 \implies x\cdot S_{\mathbb{F}_1}=-6, N_{D3}=4$; $\bar{K}^3=6 \implies x\cdot S_{\mathbb{F}_1}=-2, N_{D3}=12$)

---

## 4. Honest Open Limits & Caveats

1. **Scope of the obstruction:** Covers vertical fluxes $G_4 \in H^{2,2}_{\text{vert}}(Y_4)$ in the tested $F_8$ resolution chamber with $(W_2, W_3, S_7, S_9) = (\bar{K}, \bar{K}, \bar{K}, 0)$. Horizontal/remainder fluxes (not generated by divisor products) and alternative resolution phases/flop chambers were not tested.
2. **Non-toric smooth Fano 3-folds with $\bar{K}^3 \in \{2, 6\}$ (open footnote):** No base in the Wave 17B toric $\tau_* \le 24$ catalog has $\bar{K}^3 \in \{2, 6\}$. A non-toric Fano 3-fold with $\bar{K}^3 = 2$ or $6$ (and $h^{1,1}(B_3) \ge 2$) avoids the $-12/\bar{K}^3$ and $F=0$ tadpole obstructions formally, but remains untested for smooth global realization, gauge-coupling $\tau_* \le 24$ unification window, non-anomalous Stückelberg $U(1)_{B-L}$ mass, vector-like $\chi(d^c_B)=0$ / $N_H=1$ cohomology, and dim-5 proton decay (`QQQL`, `udue`).
3. **Full replay verification:** [reproduce.py](reproduce.py) and `pytest -p no:cacheprovider -W error -v` ([test_rem310_flux_screen.py](test_rem310_flux_screen.py)) certify exact JSON replay, `8/8` `handoff.json` field-mutation rejections, `6/6` live Lean mutation rejections, zero control characters, and clean repo quarantine.
