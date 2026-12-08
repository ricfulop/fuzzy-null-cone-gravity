# Wave 43 Fusion A · Soft SM48 cuts and the Einstein optical bound

**Frozen verdict · PARTIAL_PROPAGATOR_ONLY.** Three causal inverse-dispersion models have zero first-sheet winding at the proposed SMG scales with a tuned subtraction. They retain the unit Einstein residue and positive upper-lip absorption. A positive Källén–Lehmann measure for the full propagator is incompatible with the stipulated cut sign. The direct residue-one extension of INV-3 fails a two-spin optical test. A full crossing-symmetric helicity amplitude with additional four-point absorption remains open.

Baseline `41c9103d4139b2107d9999b92626c6f3e0ee792d`. Task-0 freeze `db1167a01d42600869fc23779cc31da786bec1aa`. Local CPU only, with USD 0 GPU and remote cloud spend. [Frozen criteria](design_gate.json) · [Results](results.json) · [Replay](reproduce.py).

## A1 · Causal ansätze and the exact signed pole-free region

Use $M_P=2.435\times10^{18}$ GeV and $s$ in units of $M_P^2$. Write $\lambda=\Lambda_{\mathrm{SMG}}/M_P$ and $z=s/\lambda^2$. Set
$$
D(s)=-s+s^2\Pi(s),\qquad F(s)=D(s)/s^2,\qquad
G=-1/D,\qquad H=s^2 G=-1/F.
$$
The flat-space coefficient is $c_W=(4+3\cdot48+12\cdot12)/120=73/30$. Define $k=73/(480\pi^2)$, so $\operatorname{Im}\Pi_m(t+i0)\to\pi k=73/(480\pi)$ when $t/\lambda^2\to0^+$. For each shape put
$$
\Pi_m(s)=k K(z),\qquad K(z)=\int_0^\infty\frac{w(u)}{u-z}\,du .
$$
The Stieltjes transform gives the physical-sheet cut, with the retarded prescription in energy. It fixes the upper-lip sign and has the low-energy real term $-k\log(-s/\lambda^2)$ up to a real local term and corrections that vanish at the tip. The scale $3.29\times10^{15}$ GeV is used as an input benchmark. INV-1 demonstrated an on-site instanton-safe mirror and a separate finite $\mathbb Z_2$ slab. It supplies neither the SM48 stress-tensor correlator nor a derivation of any of these $w$'s. A Brillouin zone can bound single-particle momenta in a lattice model. A hard finite spectral band for a many-body correlator and Lorentz-invariant continuation require further justification. See the INV-1 and INV-3 reports at the baseline under `exploratory/wave42_inv1_instanton_safe_chiral_smg/` and `exploratory/wave42_inv3_ghostfree_sm48_uv_graviton_synthesis/`.

| Model | Positive cut weight $w(u)$ | Analytic $K(z)$ |
|---|---|---|
| Tapered finite band | $1$ on $0<u\le1$, $2-u$ on $1<u<2$, $0$ thereafter | $\log(1-z)-\log(-z)+(2-z)[\log(2-z)-\log(1-z)]-1$ |
| Squared threshold form factor | $(1+u)^{-2}$ | $-\log(-z)/(1+z)^2-1/(1+z)$, with $K(-1)=1/2$ |
| Fractional Stieltjes tail | $(2/\pi)\arctan(1/\sqrt{u})$ | $2\log(1+1/\sqrt{-z})$ |

The band equals the positive average of unit step cuts with endpoints uniform on $[1,2]$. Its absorptive coefficient equals the one-loop value throughout $0<t\le\lambda^2$. The squared form factor corresponds to weighting the spectral matrix element by an amplitude $(1+u)^{-1}$. It needs neither a negative spectral weight nor a Pauli–Villars pole. It softens the cut as $u^{-2}$, with Euclidean $K=O(1/|z|)$. The fractional model has cut and Euclidean transform $O(|z|^{-1/2})$. All three have $s\Pi_m(s)\to0$ at the tip. These are models of a two-point function, with the chiral matter content entering through the low-energy normalization.

### A1.1 · Exact region with a nonnegative gravitational cut

Define the subtraction coefficient $\alpha=\Pi(-1)$ in this dispersion scheme. A bare lattice $C^2$ coefficient must be matched to it. Let $d\mu(t)=k w(t/\lambda^2)dt+d\mu_g(t)$ be nonnegative and supported at $t\ge0$. The once-subtracted Pick class is
$$
F(s)=\alpha-\frac1s+b(s+1)
+\int_0^\infty\left(\frac1{t-s}-\frac1{t+1}\right)d\mu(t),\qquad b\ge0.
$$
Assume the integral converges, the extra cut preserves $s\Pi\to0$ at the tip, and it adds no atom at $t=0$. These are the inverse-dispersion assumptions for the following exact region.

1. **No off-axis zeros.** $\operatorname{Im}F(s)/\operatorname{Im}s=b+1/|s|^2+\int |t-s|^{-2}d\mu(t)>0$ off the real axis on the first sheet. $H=-1/F$ has the same Pick sign. Since $F\sim-1/s$, $\lim_{s\to0}sG=1$.
2. **No Euclidean pole precisely when $b=0$, $I<\infty$, and $\alpha\ge I$.** Here $I=\int d\mu(t)/(1+t)$. For $x=-s>0$, $F(-x)$ strictly decreases from $+\infty$ as $x$ increases, with derivative $-1/x^2-b-\int (t+x)^{-2}d\mu(t)$. Its limiting value is $a=\alpha-I$ in the finite-moment, zero-slope case. It is $-\infty$ if $b>0$ or $I=\infty$, by monotone convergence of the subtracted integrand at $x\ge1$. When $a<0$ or the limit is $-\infty$, there is exactly one simple negative-real zero.
3. **Every open positive-real gap has its own exact endpoint test.** In a gap $(l,r)$ of the combined support, $F'>0$. There is an interior simple pole of $G$ precisely if $F(l^+)<0<F(r^-)$, using one-sided limits and allowing infinity. A zero at a finite cut endpoint must be tested separately. A regular cut point with positive density has $\operatorname{Im}G(t+i0)=\pi(d\mu/dt)/(t^2|F|^2)>0$ and cannot be a zero. For general cuts with nonregular support, the open-gap test concerns the analytic domain, and potential singular boundary points require control of their limiting $F$.
4. **Compact edge.** If $d\mu_g=0$ in the band model, $F(2\lambda^2+) = a-T$ with $T=1/(2\lambda^2)+k(1+\log2)$. After the Euclidean test, the global zero region for analytic points is $a=0$ or $a\ge T$. At $a=T$, the rim at $2\lambda^2$ has a branch singularity with leading inverse behaviour $F=O((s-2\lambda^2)\log(s-2\lambda^2))$. The strictly regular region excludes this threshold. For $0<a<T$, $G$ has a simple timelike gap pole with residue $-1/(s_*^2 F'(s_*))<0$.

These tests describe the entire parameter region in the specified Pick class in terms of $\mu_g$'s moment, support and endpoint limits. They require a positive cut over all $t>0$ for a no-gap shortcut. No value of $\rho_g\ge0$ alone fixes the subtraction, slope or support. A positive persistent gravitational cut reinstates the Euclidean pole even after the matter cut is softened.

**Physical KL region is empty for the imposed signs.** With unit Einstein residue the positive KL representation would be $G(s)=1/s+\int d\nu(t)/(s-t)$, $d\nu\ge0$, modulo real local terms. At a regular cut point its imaginary part is nonpositive, whereas $G=-1/D$ has positive imaginary part on the SM48 cut. Also $G$ itself cannot be Pick since $\operatorname{Im}G(iy)\sim-1/y$ near the tip. The inverse $F$ and rescaled $H=s^2G$ are Pick in the signed construction. The sign difference is physically consequential even when both the Euclidean and timelike winding tests pass.

### A1.2 · Numerical windows and outward-rounded contour checks

For an explicit positive gravitational tail take $\Pi_g=g K_{\rm frac}(s)$, $g\ge0$, in Planck units. It contributes $2g\log2$ to $I$ and fills all positive-real gaps for any $g>0$. The fixed subtraction test $\alpha=1/32$ solves $kK_m(-1/\lambda^2)+2g\log2=1/32$. All three matter moments increase strictly with $\lambda$, since $w\ge0$ and $1/(u+1/\lambda^2)$ increases. Each positive threshold is unique. If $2g\log 2\ge1/32$ no positive bandwidth is admitted in this slice.

| Matter profile | Tuned $a=0$, $g=0$ | Fixed $\alpha=1/32, g=0$ | Fixed $\alpha=1/32, g=1/128$ |
|---|---|---|---|
| Tapered finite band | All $\lambda>0$ | Single tuned point $\lambda_*\simeq2.11487677823$ | $0<\lambda\le1.36662444868\ldots$ |
| Threshold form factor | All $\lambda>0$ | $0<\lambda\le3.84994865473\ldots$ | $0<\lambda\le2.34663785978\ldots$ |
| Fractional Stieltjes tail | All $\lambda>0$ | $0<\lambda\le1.75660665965\ldots$ | $0<\lambda\le0.939780214018\ldots$ |

Entries are signed pole-free windows. The decimal endpoints summarize six outward-certified dyadic brackets of widths below $10^{-12}$ in [results](results.json). In the compact $g=0$ row, for $0<\lambda<\lambda_*$, $a>0$ while $T>1/18>1/32$ since $\lambda_*<3$. Thus that whole interval has a positive-real gap pole. Above each listed Euclidean threshold there is one negative-real pole. There is no universal maximum bandwidth at an adjustable subtraction.

| $\Lambda$ (GeV) | $\lambda$ | Tuned $a=0$, all three profiles | Fixed $\alpha=1/32, g=0$, full-support profiles | Fixed $\alpha=1/32, g=0$, finite band |
|---:|---:|---|---|---|
| $3.29\times10^{15}$ | 0.00135112936 | Zero poles | Zero poles | One timelike pole |
| $10^{16}$ | 0.00410677618 | Zero poles | Zero poles | One timelike pole |
| $10^{17}$ | 0.0410677618 | Zero poles | Zero poles | One timelike pole |
| $10^{18}$ | 0.410677618 | Zero poles | Zero poles | One timelike pole |

All four benchmarks are in the signed window for each model at fixed $\alpha=1/32, g=1/128$. None passes physical KL. At fixed subtraction and $g=0$, the compact band poles have dimensionless $s$ of approximately 32.00004456, 32.00041166, 32.04116511 and 36.12960014 in benchmark order. All are above the Planck scale.

| Arb case group | Rectangle in $s$ | Winding |
|---|---|---|
| All four benchmarks, all profiles, tuned | $[-256,-1]\times[-4,4]$, $[3,11]\times[3,11]$ | 0 on all 24 contours |
| All four benchmarks, fixed subtraction | Same left box for all profiles and same upper box for the two full tails | 0 on 20 contours |
| Four finite bands, fixed subtraction | $[3,128]\times[-2,2]$, beyond the band | 1 on each |
| $\lambda=1, a=-1/32$ or persistent gravitational step cut | Left box | 1 on six contours, poles $s\simeq-32.45$ to $-48.00$ |
| $\lambda=1, a=0, g=1/128$ | Left box | 0 on three contours |
| $\lambda=1$, finite band $a=0, 1/32, 1$ | Right box | 0, 1, 0. Middle pole $s=32.75780331315\ldots$ |

All 60 contours integrate $2/s+F'/F$ counterclockwise with 144-bit complex Arb, enclose a unique integer real part after division by $2\pi i$, and enclose zero imaginary part. Independent adaptive covers totaling 2,034 rectangles bound $D$ away from zero on every edge. The exterior band series uses geometric remainder enclosures for both $K$ and $K'$. Analytic arguments supply the all-sheet classification between and outside the rectangles. [Contour and root replay](dispersion.py).

## A2 · Exact two-spin obstruction for the direct INV-3 extension

The minimal Einstein–Maxwell tree amplitude provides the crossed factorized $hhh$ and $h\gamma\gamma$ residues. It suffices to test a principal matrix entry of the required coupled $hh,h\gamma,\gamma\gamma$ optical condition. For the physical $++\to++$ graviton entry, the phase-stripped MHV Einstein term is $s^3/(tu)=4s/(1-z^2)$, $z=\cos\theta$, after fixing the reduced Planck units and Einstein residue to 1. Use the INV-3 $\tfrac12\int_{-1}^1 P_J$ angular normalization and $S_J=1+2iF_J$. A positive overall physical phase-space normalization $\mathcal N$ multiplies the real coefficients by $\mathcal N$ and the required absorption by $\mathcal N^2$. [Caron-Huot et al., Eqs. (2.3), (2.6), (2.7a)](https://www.alphaxiv.org/pdf/2201.06602v1?page=7).

Test any extension with the Einstein tree term, additive factorized spin-2 two-point dressings in the three crossed channels, and a regular continuum with the literal INV-3 order $s^2\operatorname{Im}K(s)=O(s^{11/4})$ uniformly in the regulated angular projections. The time-like two-point insertion carries spin 2 in its own $s$-channel, hence is proportional to $d^2_{00}(z)=P_2(z)$ in this entry (or vanishes if the cubic current vanishes). Crossed $t,u<0$ insertions are real on the physical interval. The logarithm forced by the two-point anomaly is included in this test. Full one-loop SM four-point cuts and elastic graviton cuts are separate contributions.

### A2.1 · Restricted rational SDP dual

Use a common real subtraction at order $s$ for the even-spin forward/backward tree divergence. Every even $P_J$ has the same endpoint values. The finite tree difference is therefore exact, independently of the finite common term. Bose symmetry reduces the calculation to one hemisphere:
$$
d=a_0-a_4=4\int_0^1\frac{1-P_4(z)}{1-z^2}\,dz
=\frac12\int_0^1(35z^2+5)\,dz=25/3 .
$$
Here $a_J=\lim_{s\to0}\operatorname{Re}(F_J)/(\mathcal N s)$. Define $b_J=\lim_{s\to0}\operatorname{Im}(F_J)/(\mathcal N^2 s^2)$. In this test the IR prescription retains the full $P_2$ angular projection for the regular $s$-channel cut. It gives $b_0=b_4=0$ by Legendre orthogonality and the INV-3 low-energy order. Any additional terms induced by an IR prescription at order $s^2$ belong on the absorption side of the test.

The coupled optical inequality implies $b_J\ge a_J^2$ on this diagonal entry because $(F^\dagger F)_{hh,hh}\ge|F_{hh,hh}|^2$. Equivalently the blocks $B_J=\left(\begin{smallmatrix}b_J&a_J\\a_J&1\end{smallmatrix}\right)$ must be positive semidefinite. The dual witness is the pair of rank-one PSD matrices $Y_0=v_0v_0^\mathsf T, Y_4=v_4v_4^\mathsf T$ with $v_0=(1,-25/6)$, $v_4=(1,25/6)$. Their trace pairing is
$$
\langle Y_0,B_0\rangle+\langle Y_4,B_4\rangle
=b_0+b_4-d(a_0-a_4)+d^2/2=-625/18<0 .
$$
Thus changing the smooth scalar normalization and the common finite subtraction cannot complete the direct factorized ansatz, even for arbitrarily small $s>0$. Additional channels add nonnegative squares on the right of this necessary inequality. Allowing free leading absorption gives the sharp two-row requirement $b_0+b_4\ge625/18$, so $\max(b_0,b_4)\ge625/36$. The two-row problem attains both bounds at $a_{0,4}=\pm25/6, b_{0,4}=625/36$, with zero margin in both rows. A continuous cut could provide this order of absorption. This certificate does not require a narrow pole and gives no general obstruction to a completed crossing-symmetric amplitude with four-point cuts. The physical crossing primal margin, high-spin pole count of a unitary solution and exact full-system dual are undetermined. [Exact arithmetic](optical.py) · [Pure-Init algebra](Fusion.lean).

### A2.2 · Finite-IR diagnostic using MPS(3,2)

Use $z=1-p^2$ on one hemisphere and replace the angular weight $p$ by the W26-1R MPS weight $\phi_\epsilon$. Its first three even moments agree exactly. The cutoff here is relative to the scattering energy via the angle coordinate. It does not use the fixed $M=m_e$ normalization of the Link 1 comparators. For $J=0$ this annihilates the projected spin-2 insertion since $P_2(1-p^2)=1-3p^2+3p^4/2$. The tree coefficient is $8\int_0^1\phi_\epsilon(p)/[p^2(2-p^2)]\,dp$. Its pole integral is evaluated as exact rationals and logarithms, with the regular correction enclosed by Arb. The following numbers are diagnostics obtained by inserting that projection into the optical row. MPS acts on a dispersive functional, so its moment preservation does not establish a unitary partial-wave basis. W26-1R's independently audited C2 corridor supports the functional checks in scope. Its UV evaluator failed the later audit. The baseline source and audit paths are recorded in [the pin map](custody.py).

| Relative angle cutoff $\epsilon$ | $a_0$ | Upper bound on normalized leading optical margin, $b_0-a_0^2$ |
|---:|---:|---:|
| $10^{-2}$ | 22.4931572051 | $-505.9421210516$ |
| $10^{-3}$ | 31.7034975770 | $-1005.1117586172$ |
| $10^{-6}$ | 59.3345186930 | $-3520.5851085258$ |

Displayed values are rounded summaries of the interval results. The unmodified INV-3 projection of the Einstein tree alone diverges logarithmically. Known long-range amplitude prescriptions introduce additional structure at loop order. A crossing-preserving IR-finite amplitude for this specific helicity and SM48 system, with full elastic absorption and Wilson matching, remains necessary. [Bellazzini et al., §§2–4](https://www.alphaxiv.org/pdf/2512.13780v2) · [Taming forward scattering singularities in partial waves, Eq. (4)](https://www.alphaxiv.org/pdf/2510.08784v1).

### Link 1 score

Thirteen pinned inputs were checked at the baseline, including the MPS source rechecked against `2d7ad976`. A5 stays `LINK1-CONDITIONAL` and its pinned C4 record has 30/30 mutation kills. A5 uses $c_1=2801/100$ and $M=m_e$. A1c has policy coefficients $3243/125$ and $19191/250$ in its own audited helicity normalization. The table preserves the pinned raw and tilde coordinates. [Pin verification and corridor checks](custody.py).

| $m_{\rm IR}/M$ | A5 binding $\tilde b$ | A1c $\tilde b$ lower bound, approximate | A2d raw $Mb$ | A3g raw $Mb$ |
|---|---:|---:|---:|---:|
| $10^{-6}$ | 504 | 3,983.587314 | 6,444 | 16,811 |
| $10^{-10}$ | 234,817 | 1,849,017.44 | 2,991,706 | 7,803,746 |
| $H_0/m_e$ | 2539355299168082207482407 | $1.999548351\times10^{25}$ | 32352662580064876080291995 | 84390605673628285723165963 |

| Lane | Fusion A physical score |
|---|---|
| A5 | Unscored. Unit Einstein tree residue input, with no common physical smeared helicity spectrum. The pinned A5 conditional slice has no $h\gamma$ certificate. |
| A1c | Unscored. The two-point anomaly supplies neither the $g_2,f_2,\beta$ Wilson vector nor the mixed photon spectral block. |
| A2d | Unscored. The $hh$ optical dual rejects the restricted ansatz before a candidate can be projected onto $F_{g3,\mathrm{imp}},F_{g4,\mathrm{imp}}$. |
| A3g | Unscored. A physical $h\psi$ amplitude is outside the three-sector construction. |
| W26-1R | Diagnostic only. MPS moments and the $J=0$ tree projection replay. The UV gate's later audit refutes its boundary admission check. |

The paper-specific nonlinear regulators remain distinct.

![Euclidean pole thresholds and optical absorption bounds](figures/cut_window_and_optical_bound.png)

Figure 1. The Euclidean pole threshold falls as the SM48 bandwidth increases at fixed subtraction (a). The dotted marker is the $10^{18}$ GeV benchmark. The finite band also requires its positive-axis gap test. The two graviton spins jointly enforce a positive leading absorption floor at any finite common subtraction (b). Both panels are deterministic with no sampling uncertainty. [Arial PDF](figures/cut_window_and_optical_bound.pdf) · [SVG](figures/cut_window_and_optical_bound.svg).

## Reproduction

Use Python 3.12, Poppler, Arial Regular and Lean 4.36.0. The warning-as-error pytest run passed 17 tests. The replay verifies four deterministic outputs, 60 contours, six frontier brackets and 13 pins. Lean compiles ten Pure-Init theorems with one thread, zero warnings and zero admissions, and rejects all ten altered proofs. Its Lean obligations certify algebraic parts of the signs, gap conditions and optical dual. The analytic dispersion and partial-wave arguments are given above.

```sh
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
uv run --isolated --no-project --python 3.12 --with python-flint==0.9.0 --with sympy==1.14.0 --with matplotlib==3.11.2 --with pillow==13.0.0 --with pytest==9.2.0 python -B -m pytest -p no:cacheprovider -W error
uv run --isolated --no-project --python 3.12 --with python-flint==0.9.0 --with sympy==1.14.0 --with matplotlib==3.11.2 --with pillow==13.0.0 python -B -W error reproduce.py --check
```

`LEAN_BIN` and `ARIAL_TTF` can identify local installations. Exact figure byte replay assumes the same font and compatible rendering stack. For mirror replay, pass `--repo` with the local Git checkout containing the pinned research objects. The external artifact mirror is a byte-identical copy of this lane. The rendered PDF and the 2025 × 992 PNG were both visually inspected. Poppler confirmed embedded ArialMT and Arial-BoldMT exclusively, and the PNG is tagged at 300 dpi.
