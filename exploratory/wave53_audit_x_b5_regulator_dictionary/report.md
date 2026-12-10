# Wave 53 Track 3A — Independent Boundary 5 audit

**Verdict: AMENDED.** The numerical dictionary survives on the stated finite grids and pinned scale model. The verified scope should specify the parenthesization of the projected contractions, separate finite observations from asymptotic claims, describe the Lean theorem statements precisely, and bind the verdict to the evidence it accepts. The classification follows the [frozen rules](design_gate.json) committed as `2ebc0cf433d6d369594eb3ed95a1396cfb0b9b97` directly on the audited PR #105 squash commit `340f2f6bc5169b1c2772afa4fdf1d73e40c970ea`.

## A. Fresh clone and tamper coverage

The isolated single-branch clone had 28 files per copy, matched byte for byte, passed 30 upstream tests, and completed the unchanged upstream `reproduce.py --check`. T01–T18 were also exercised individually in child processes using PR #105's registered fixtures and unchanged gate. All 18 rejected their mutations. The cloned repository and the mutation sandbox were removed. The [replay evidence](results/replay.json) records the command outcomes and rejection reasons.

| Fresh vector | Edited evidence | Standalone verdict | Dedicated sidecar check |
| --- | --- | --- | --- |
| L01 | Forged theorem name and signature with stale digest | Rejected | Catalog rejected |
| L02 | Same forgery with recomputed digest and theorem list | Accepted | Catalog rejected against hard-coded pin |
| L03 | Changed exact Padé lower endpoint within accepted width | Accepted | |
| L04 | False density of 0.5 with a collapsed matching bracket at ε = 0.5 | Accepted | |
| L05 | C1 prose reverses the dimensional claim | Accepted | |
| L06 | C2 shrinkage witness reset to unity | Accepted | |
| L07 | C3 spread replaced with 6.0 | Accepted | |
| L08 | C4 swing reset to zero | Accepted | |
| L09 | Well-formed false Lean source digest | Accepted | Lean regeneration rejected |
| L10 | Fabricated Lean theorem name in the mutation map | Accepted | Lean regeneration rejected |
| L11 | Fabricated own-source custody status | Accepted | Catalog accepted |
| L12 | Fabricated index repository count | Accepted | Catalog accepted |

L02 distinguishes the packet entry point from the independently pinned catalog script. The packet gate verifies the self-reported digest against the packet's own declaration array. The catalog script checks against its fixed manifest, which closes the declaration forgery there. L03–L10 demonstrate standalone packet coverage gaps. The full reproduction pipeline separately recomputes artifacts. This audit did not demonstrate that those altered files can survive that full pipeline. L11–L12 concern catalog metadata and leave the declaration pins intact.

## B. Independent physics reconstruction

### Projected products

The [independent calculation](independent.py) integrates exact SymPy polynomials and compares all 4,518 cubic projections to the factorial formula for the squared zero-magnetic-index Wigner 3j symbol. The counts by increasing $L$ are 18, 40, 75, 196, 405, 1,183, and 2,601, with zero discrepancies. On the sphere, $P_L$ is self-adjoint and fixes every test mode of degree at most $L$. The identity therefore extends from the checked zonal sector to arbitrary magnetic indices for that projector.

For a $2m$-point contraction split into two halves of $m$ factors, each intermediate product has degree at most $md$. This yields $d\le\lfloor L/m\rfloor$ for exactness, including iterated multiplication within each such half. Sharpness follows from a nonzero top coefficient of $P_{\lfloor L/m\rfloor+1}^m$ above $L$ and a positive squared projection deficit. All 21 cases across $m=2,3,4$ and the seven bandlimits have exact rational witnesses. The canonical quartic relative squared deficit, sextic absolute deficit, and octic relative squared deficit are $12/35$, $324/77077$, and $5184/339625$, respectively.

All scalar and spin-2 rows agree with the archived finite-grid values. Spin projections use the even associated Legendre basis for axisymmetric spin modes and normalize the input spin-2 mode to unit sphere-average norm. For $L=2$, the quartic relative squared deficits differ by $69/70$ between $s=4$ and $s=0$. Across the reported channels and grid, the full range of missing amplitude is about 11.95% to 100%. The finite grid establishes neither a positive limiting lower bound nor a limiting value as $L\to\infty$.

The balanced sextic contraction for $P_2$ at $L=2$ is $\|P_L(P_2^3)\|^2=1/25$. The contraction formed from the binary-iterated half-products is $5741/300125$. The two octic contractions also differ, $3089/148225$ versus $511769/73530625$. The binary-product associator on $(P_2,P_2,P_1)$ is exactly $(27/175)P_1$, using the convention $(f\star g)\star h - f\star(g\star h)$. The exact window and the canonical witnesses survive. Outside the window the parenthesization is part of the definition.

[Band-edge vector PDF](figures/01_band_edge.pdf) · [300 dpi preview](figures/01_band_edge.png)

### Einstein angular density

The audit integrates the original gradient expression by 80-digit tanh-sinh and independently uses a 64-node Gauss–Jacobi rule for the Stieltjes weight $t^{1/2}(1-t)$. It checks all 50 hundredth-spaced values on $[0.01,0.50]$. The Gauss–Jacobi relative difference is below $10^{-13}$ throughout. The rational moments are $4/[(2k+3)(2k+5)]$. Both moment sequences, with and without a one-step shift, have positive leading Hankel minors through order seven.

The exact [5/6] and [6/6] bounds come from six-node Gaussian quadrature and seven-node Radau quadrature with fixed node zero, respectively. For $z>0$, the Hermite remainder for $(1+zt)^{-1}$ has the sign of $W(t)/W(-1/z)$, with $W(t)$ the nodal polynomial counting interior nodes twice. Gaussian quadrature uses $W(t)=q_6(t)^2$, and Radau uses $W(t)=t\tilde q_6(t)^2$, giving the lower and upper signs. The moment equations recover the archived rational brackets exactly at its seven points. The independent finite multiplication matrices also reproduce all 49 projected inverses and all 11 Taylor coefficient pairs, including the quartic difference $-216/1225$. The largest bracket width in the 50-point scan is about $6.50\times10^{-10}$ relative.

[Angular-density vector PDF](figures/02_angular_density.pdf) · [300 dpi preview](figures/02_angular_density.png)

### Scale dictionary and C1–C4

All 11 threshold rows and 15 rung energies were independently rebuilt from hash-verified pinned parameter cards. In units of Planck area, a sphere of radius $1/E$ gives $A_H=32\pi^2(M_P/E)^2$. The relation $k_H=A_H/4$ gives $E_H/E_C=\sqrt{2\pi}$. The area cutoffs are $A_{\min}(\mathrm{Cinf})=1{,}163{,}622.982627$ and $A_{\min}(\mathrm{W48})=1{,}177{,}177.749871$. Both admit four rungs, $A=2^{21}$ through $2^{24}$ in Planck-area units.

- **C1.** A reference unit $\mu_0$ is required to compare numerical values of the mass dimension one RG scale with a dimensionless level. Rescaling that unit changes the proposed numerical equality.
- **C2.** The log slopes are $+1$ and $-2$. A factor $1.8411209\times10^{14}$ from $M_Z$ to $M_U$ yields a horizon-level shrinkage of $3.3897261\times10^{28}$.
- **C3.** One-loop SM evolution to $4{,}194{,}304$ GeV gives inverse couplings $(52.013414,34.995603,20.483409)$, spread $31.530005$. This scale lies below the first heavy threshold. Using the Planck mass as the unit places all naive levels above the species cutoff, beginning at $15{,}629.18$ times the cutoff.
- **C4.** The archived commutator norms are numerical inputs. Their doubling ratios and the real-valued endpoint model $C/(k+2)^2$ were independently evaluated. The fitted slopes are $+3.999999927$ and $-1.998678964$. The signed log-ratio changes by $85.571648$ dex across the two thresholds. This is a comparison of scaling prescriptions using the archived largest-rung normalization. Re-deriving the underlying commutator norms from cavity operators is outside that comparison.

[Scale vector PDF](figures/03_scales.pdf) · [300 dpi preview](figures/03_scales.png) · [Numerical evidence](results/independent.json)

All figures show deterministic calculations or fixed inputs. There are no statistical error bars.

## C. Lean strength and GigaLean provenance

All 42 upstream declarations compile directly under Lean 4.36.0 with zero explicit imports, sorries, or warnings and 42 empty axiom lists. The source is unchanged. The statement-level audit below rates what the theorem actually models, with VERIFIED applying only at the indicated mathematical scope.

| Upstream theorem | Rating | Statement-level finding |
| --- | --- | --- |
| `divModStep_spec` | VERIFIED | Structural recursion proves the Euclidean identity and strict remainder bound for positive divisors. |
| `pythagorean_orthogonal_decomposition` | AMENDED | Simplifies a scalar formula at a literal zero cross term. A projection and its inner product are absent from the statement. |
| `pythagorean_strict_deficit` | AMENDED | Proves strict natural-number addition under a positive summand. A nonzero orthogonal remainder is an external interpretation. |
| `bandlimit_window_sufficiency` | VERIFIED | Proves the natural-number inequality at the floor cutoff. Spherical product support requires the separate degree argument. |
| `bandlimit_window_sharpness` | AMENDED | Proves that the next index exceeds $L$ after multiplication by $m$. It does not construct a mode with positive missing norm. |
| `compton_antimonotone_sq` | AMENDED | Proves increasing squares on naturals. The positive reciprocal map and dimensionful model require separate arguments. |
| `regulator_nonconflation_R1_ne_R2` | AMENDED | Compares hard-coded product-preservation bits. The actual operator distinction has an exact associator witness. |
| `regulator_nonconflation_R1_ne_R3` | AMENDED | Compares hard-coded signatures, including assigned mass dimensions. |
| `regulator_nonconflation_R1_ne_R4` | AMENDED | Compares assigned signatures, including the designated area-level bit. |
| `regulator_nonconflation_R2_ne_R3` | AMENDED | Compares hard-coded dimension and flow fields. |
| `regulator_nonconflation_R2_ne_R4` | AMENDED | Compares assigned flow and area-level fields. |
| `regulator_nonconflation_R3_ne_R4` | AMENDED | The signature computation is valid. Dimensional conventions and opposite flow are supplied by the model. |

The separate live audit retrieved eight declaration slices by HTTP GET. Their 321 declarations matched all eight pinned ordered signature digests and repository SHAs, with zero reported sorries, zero custom axioms and zero VBM writes. The API fields provide declaration and index metadata. The separate local compiler check supplies kernel-level evidence for the local 42-theorem certificate. [Live records](results/live.json) · [Lean records](results/lean.json)

## D. Counterfactual substitutions and audit certificate

The task does not enumerate the F-set mapping. This audit defines F0 as the archived packet, F1 as the independent angular measurements, F2 as the independent scale measurements, F3 as the directly compiled upstream Lean fields plus live catalog records, and F123 as the union of those substitutions. Unmeasured metadata and the upstream mutation log regenerated by the original fresh-clone replay are retained. All five variants passed the unchanged upstream verdict in separate child processes. These passes measure agreement and compatibility with the frozen gate. The accepted adversarial packets in Probe A bound what such agreement establishes. [Outcomes](results/replay.json)

The [audit certificate](lean/Wave53XB5RegulatorAudit.lean) proves 20 pure-Init finite arithmetic theorems, with zero imports, sorries, warnings, or axioms. It includes an explicit integer-scaled projected multiplication on the $P_0,P_1,P_2$ basis and its nonzero associator. Each of 20 altered statements was rejected separately by Lean at the modified theorem. A second compile proved the negation of each altered proposition with an empty axiom list. The certificate covers the encoded finite witnesses.

## Verification

From the audit lane and its checked-in mirror, and from the audit lane of a temporary single-branch clone with the audit changes squashed onto the pinned base, run:

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```

Replay uses the archived live responses by default and recompiles the Lean source and mutants. `python3 -B live.py` takes a fresh read-only snapshot. `python3 -B replay.py --fresh` also reruns the original PR in a temporary clean clone with its original main ref. Dependencies are Python 3 with SymPy, SciPy, NumPy, mpmath, pytest, Pillow, and Poppler, plus Lean 4.36.0. Figure regeneration additionally uses Matplotlib and Arial.
