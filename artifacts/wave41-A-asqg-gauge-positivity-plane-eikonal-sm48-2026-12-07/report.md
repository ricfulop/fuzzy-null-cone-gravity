# Wave 41 A · Gauge positivity and the eikonal sum rule for Branch B

**HOLD_EXACT_OPEN_GAP.** The finite-cutoff scalar-pole geometry has an exact answer. At positive $\alpha_h$, both scalar poles match the TT pole only at $(\alpha_h,\beta_h)=(1,1)$. The positive-pole Landau limit matches at $(0,1)$, where the published photon-only trajectory violates its standard EFT positivity inequalities. The papers leave the full SM48 gauge-plane overlap undetermined. The minimal-vertex Yukawa obstruction remains strict after correcting a factor of two in the W37-B printed expression. The physical spinful eikonal moment and the dynamical cosmological-constant response remain open. [Photon EFT, pp. 6–9](https://www.alphaxiv.org/pdf/2405.08862v1?page=9) · [Coupled spectral flow, p. 13](https://www.alphaxiv.org/pdf/2606.19321v1?page=13)

## 1. Exact gauge geometry and source coverage

The common gauge functional is
$$
F_\mu=\bar\nabla^\nu h_{\mu\nu}-\frac{1+\beta_h}{4}\bar\nabla_\mu h,\qquad
S_{\rm gf}\propto\frac{1}{2\alpha_h}\int \sqrt{|\bar g|}\,F_\mu F^\mu.
$$
The action prefactor depends on the normalization of $h$. At flat background the longitudinal Faddeev–Popov eigenvalue is $(3-\beta_h)\Box/2$, from $\delta F_\mu=\Box\xi_\mu+(1-\beta_h)\partial_\mu\partial\!\cdot\!\xi/2$. The line $\beta_h=3$ is incomplete. The $\alpha_h=0$ boundary is the Landau limit. Knorr's Appendix A uses the flow from Knorr–Schiffer. In that source Eq. (6) reduces to this functional at $d=4$ and $\gamma_h=0$, which is the fluctuation-flow choice in its Sec. 3.2. [Photon EFT Eq. (13), p. 6](https://www.alphaxiv.org/pdf/2405.08862v1?page=6) · [Self-consistent spectral flow Eq. (A2), p. 7](https://www.alphaxiv.org/pdf/2507.22169v1?page=7) · [Coupled flow Eq. (A1), p. 20](https://www.alphaxiv.org/pdf/2606.19321v1?page=20) · [Scalar vertex Eq. (7), p. 7](https://www.alphaxiv.org/pdf/2610.29717v1?page=7) · [Knorr–Schiffer gauge and Landau flow, pp. 6 and 9](https://www.alphaxiv.org/pdf/2105.04566v1?page=9)

| Source | Gauge and field content | Constraint supported |
|---|---|---|
| 2405.08862 | $\alpha_h=\alpha_A=0$, sampled $\beta_h$, gravity plus a photon | The reported Landau trajectories pass below the vicinity of $\beta_h=-1$ and fail at $\beta_h=1$. The transition is numerical. |
| 2507.22169 | $(1,1)$, pure gravity, TT spectral feedback | Harmonic TT result. |
| 2606.19321 | $(1,1)$ for the pure-gravity coupled flows, general gauges for the classical finite-cutoff poles | Positive coupled TT and sign-changing scalar continuum. The mass-matching constraint used in the coupled calculation singles out the harmonic gauge. |
| 2606.18343 | $\alpha_h=0$, analytic $\beta_h$ dependence, pure gravity with leading-order anomalous dimensions | Landau form factors and their sign diagnostics. The matter additions tested here are conditional insertions. |
| 2610.29717 | Harmonic result plus Appendix C Landau–deWitt comparison, scalar matter vertex | Two gauge choices for selected three-point functions. The appendix gives no two-parameter stability matrix. |

For the photon convention of 2405.08862 Eq. (2), the requested difference is
$$
4c_1+3c_2-|4c_1+c_2|=\min(2c_2,4(2c_1+c_2)).
$$
Strict positivity requires $c_2>0$ and $2c_1+c_2>0$, including the continuous extension of the difference through $4c_1+c_2=0$. The main, minimal-sensitivity fixed-point numbers $(-0.69,2.62)$ give $+4.96$ using the displayed precision. That benchmark is at $\beta_h\to-\infty$, outside the finite rectangle. Fig. 6 gives a separate negative harmonic-condition trajectory at $(0,1)$. A common $\beta_h$ value identifies the gauge condition, while $\alpha_h$ controls its width. Charged SM48 matter changes the four-photon flow through vertices and cuts. The matter counts in a graviton two-point function provide no such matching. [Photon EFT Eqs. (2) and (6), p. 2](https://www.alphaxiv.org/pdf/2405.08862v1?page=2) · [Photon EFT Figs. 6–8, p. 9](https://www.alphaxiv.org/pdf/2405.08862v1?page=9)

### Finite-cutoff scalar poles over the whole rectangle

For $m^2=k^2-2\Lambda\ne0$ and $\beta=\beta_h\ne3$, let $r=p^2/m^2$, $a=\alpha_h$, $q=\beta^2-3\beta+3$, $L=2a-\beta^2+3$. The two Eq. (56) roots solve
$$
P(r)=(\beta-3)^2r^2-2Lr+4a=0,\qquad
D=L^2-4a(\beta-3)^2=4(a-q)^2-3(\beta-1)^2(\beta-3)^2 .
$$
For $a>0$, the roots are complex conjugates precisely between $a_\pm=q\pm\frac{\sqrt3}{2}|(\beta-1)(\beta-3)|$. When real, they have the same sign, given by the sign of $L$. Clipping the exact boundaries to $a\in[0,5]$, $\beta\in[-50,10]$ gives **34.43304** square gauge units complex (11.4777%), **255.80889** both negative (85.2696%), and **9.75807** both positive (3.2527%). These are signed ratios of finite-cutoff poles. The discriminant curves and excluded gauge line have zero area. The numerical areas integrate piecewise quadratic boundaries and were verified by independent quadrature. They have no direct probability interpretation and give no on-shell exclusion percentages. [Coupled flow Eqs. (55)–(58), pp. 12–13](https://www.alphaxiv.org/pdf/2606.19321v1?page=13)

The characteristic value at the TT mass is $P(1)=3(\beta-1)^2$. Then $P(r)=4(r-1)(r-a)$ at $\beta=1$. This forces $(1,1)$ if both scalar modes are present and must match TT. At $a=0$, the gauge scalar decouples and the remaining ratio is $2(3-\beta^2)/(\beta-3)^2$, equal to one only at $\beta=1$. For example, at $\beta=-1$ the physical scalar ratio is $1/4$. With the reported photon sign change near $-1$, a positive scalar mass ratio alone leaves an interval on the Landau edge between $-\sqrt3$ and the vicinity of $-1$. It still gives no same-mass match. The same-mass requirement is a truncation choice. The $m^2\to0$ limit collapses the classical pole locations and does not establish continuum positivity.

### Matter insertion, spectral signs, and wrapping

SM48 here denotes three families with three right-handed neutrinos, four real Higgs components, and twelve vectors. The free-field anomaly coefficient is
$$
c_{\rm Weyl}=\frac4{120}+\frac{48}{40}+\frac{12}{10}=\frac{73}{30}.
$$
The heat-kernel Newton trace in the upstream convention gives $4(1/6-\xi)+24/3-2(12)/3=2/3-4\xi$. With matter anomalous dimensions dropped, the $d=4$ projection in Donà–Eichhorn–Percacci Eq. (27) gives $\pi\Delta\hat\eta_h=-4/60+24(3/40)+12(3/10)=16/3$. It is an imported fluctuation projection, so its use in a separate spectral flow is conditional. In the W37-B additive harmonic cut the TT IR coefficient becomes $\pi A_{\rm TT}=61/60+73/30=69/20$. A positive endpoint coefficient alone leaves intermediate-frequency signs and analyticity unsettled. [Matter projection, p. 6](https://www.alphaxiv.org/pdf/1311.2898v1?page=6) · [Coupled spectral flow, pp. 15–17](https://www.alphaxiv.org/pdf/2606.19321v1?page=15)

On the Knorr Landau slice define $x=2/(3-\beta)$. In the additive IR-cut ansatz the dimensionless TT coefficient $\pi A_{\rm TT}$ is
$$
\frac{90x^4-315x^3+255x^2+55x+249}{120}.
$$
The numerator equals $90(x^2-7x/4-1)^2+(1275/8)x^2-260x+159$. The second term has a positive minimum, so $\pi A_{\rm TT}\ge2701/6120$ for all real $x$. This gives an exact positive **IR** sign for the additive model. In particular, the pure-gravity TT positivity intervals do not survive as necessary IR intervals after this additive insertion. [Knorr Eqs. (7)–(10) and (D2b)](https://www.alphaxiv.org/pdf/2606.18343v1?page=16)

With the UV insertion, $\pi\eta_{2*}/g_*=Q(x)/48$, where
$$
Q(x)=-12x^2+192x+215=983-12(x-8)^2,\qquad g_{\rm wrap}=\frac{96\pi}{Q(x)}\quad (Q>0).
$$
In the W37-B phase convention the UV phase approaches $\pi\eta_{2*}/2$. Strictly above the first wall the asymptotic phase is greater than $\pi$. A continuous phase beginning at zero must then cross an interval with $\sin\Phi<0$, even when the far-UV phase passes more walls. The minimum positive wall is $96\pi/983=0.306809$ at $\beta=11/4$. The wall at $\beta=1$ is $96\pi/395=0.763526$ on **this Landau slice**, and at $\beta=-1$ is $24\pi/77=0.979198$. For the illustrative Knorr coupling $g_*=0.5$, the Landau UV wrap window on $\beta<3$ is $(2.157562,2.853221)$. Formally the UV exponent is negative on $(2.882703,4.903343)\setminus\{3\}$. A positive-massless-residue unsubtracted spectral representation with a nonnegative measure would require $p^2G(p^2)$ to stay above that residue. The negative exponent forces it to zero in this power-law model. For $\eta_{2*}>0$, the same asymptotic makes the total spectral weight infinite if a positive measure represents the propagator. A Stieltjes transform can still exist with infinite total weight when the integrability condition below holds. The continuation past $\beta=3$ is algebraic here. No input fixes $g_*(a,\beta)$ or Knorr's momentum-dependent matter kernel at $a>0$. [Knorr Eq. (11), p. 3](https://www.alphaxiv.org/pdf/2606.18343v1?page=3) · [Knorr Appendix C, p. 11](https://www.alphaxiv.org/pdf/2606.18343v1?page=11)

The spin-zero sign requires a normalization check. Knorr's Eq. (2) has a **negative massless residue** in its signed scalar tensor component. For its Eq. (D3b), let $P_R=225x^4-717x^3+879x^2-455x+110$. The exact identity
$$
100P_R=(150x^2-239x+75)^2+8279x^2-9650x+5375
$$
gives $P_R\ge212190/8279>0$. Expanding the printed signed propagator and taking $2\,{\rm Im}\,G_0(-s-i0)$ gives $+G_N^2 P_R/12$ at small $s>0$, with the opposite continuum sign if the propagator is normalized to a positive pole. The sign quoted for the continuum in Knorr's Fig. 4 agrees with the positive-pole reading and differs from applying the literal signed Eq. (2) and Eq. (D3b) together on this sheet. Either reading has opposite pole and IR continuum signs in this **pure** truncation. No full SM48 scalar cut was imported. [Knorr Eq. (2), Fig. 4, and Eq. (D3b)](https://www.alphaxiv.org/pdf/2606.18343v1?page=16)

The independent pure-gravity Landau-harmonic background reconstruction at $(0,1)$ gives $\hat\rho_{\bar g}^{\rm cont}(0)=-111/190$ with a positive pole and a vanishing total spectral sum. More generally a positive residue with $p^2G_{\bar g}\to0$ excludes a positive unsubtracted measure whenever those assumptions apply. For a positive measure $d\mu(t)$ satisfying $\int(1+t)^{-1}d\mu(t)<\infty$, the Stieltjes transform at $-z$ has ${\rm Im}\,G(-z)={\rm Im}\,z\int |t-z|^{-2}d\mu(t)>0$ in the upper invariant-mass-squared half-plane. This is a conditional Herglotz proof. A positive sample, or exponentiating a finite analytic logarithm to remove zeros in its domain, supplies no proof of that measure for SM48. The pure scalar and background tests cannot determine unseen gauges of the coupled theory. [Background spectral sum and Eq. (66)](https://www.alphaxiv.org/pdf/2102.02217v1?page=16) · [Knorr Eq. (C4)](https://www.alphaxiv.org/pdf/2606.18343v1?page=11)

![Finite-cutoff scalar poles and Landau UV wrapping](figures/gauge-plane.png)

*Figure 1. Panels a and b show the exact finite-cutoff pole classes and a zoom, for nonzero $m^2$ and positive $\alpha_h$. The marker is the unique double TT match. Panel c shows the conditional UV wrapping diagnostic on the Landau slice, including the interval at $g_*=0.5$. Boundaries come from analytic formulas.*

## 2. Eikonal dispersion, the scalar exchange diagnostic, and Wave 25

Haring–Zhiboedov Eq. (2.2) uses a twice-subtracted crossing-symmetric amplitude $T(s,t)$, with $T_s=(T(s+i0,t)-T(s-i0,t))/(2i)$. Their flat-space nonnegative smearing has $\psi_a(q)=(q/q_0)^a(1-q/q_0)^{(d-1)/2}$ with $0<a\le d-4$. Its averaged moment in Eqs. (3.20)–(3.22) is, in the Regge approximation to the impact-parameter partial waves,
$$
\frac{1}{\pi}\int\frac{ds}{s^2}\,{\rm Im}\,a(s,b)
\ \sim_{\rm avg}\
\frac12\,\pi^{2-d/2}\,\Gamma((d-4)/2)\,\frac{G_N}{b^{d-4}}.
$$
The positive-$a$ range is empty in four flat dimensions. A four-dimensional test needs an infrared prescription, and the theorem's high-energy and crossing hypotheses must be supplied for the amplitude being tested. In the holographic AdS case, their scalar double-trace ansatz is ${\rm dDisc}\,\mathcal G_{\rm eik}=\int_0^\infty dh\int_0^h d\bar h\,2\sin^2[\delta(S,L)/2]I_{h,\bar h}$ with $\delta=4\pi G_N S H_{d-1}(L)$, $S=4h\bar h$. The inversion reproduces the stress-tensor residue $d^2\Delta_\phi\Delta_\psi/[4(d-1)^2c_T]$, or $9\Delta_\phi\Delta_\psi/(16c_T)$ for a three-dimensional boundary. Eq. (4.16) gives nonperturbative eikonal intercept $J_{\rm np}=1$ for their ansatz. Eqs. (4.41)–(4.42) evaluate a distinct stringy leading trajectory. Applying either to ASQG requires the corresponding amplitude or OPE input. [Flat-space smearing, p. 4](https://www.alphaxiv.org/pdf/2410.21499v1?page=4) · [Tauberian moment, p. 22](https://www.alphaxiv.org/pdf/2410.21499v1?page=22) · [AdS double trace, pp. 27–32](https://www.alphaxiv.org/pdf/2410.21499v1?page=27) · [Regge residues, p. 33](https://www.alphaxiv.org/pdf/2410.21499v1?page=33)

In the Einstein shockwave benchmark $\delta=\kappa(b)s$, the graviton-pole moment reduces to
$$
\int_0^\infty \frac{\sin^2(\kappa s)}{s^2}ds=\frac{\pi\kappa}{2}\quad(\kappa>0).
$$
The exponential $e^{2i\kappa s}$ decays for ${\rm Im}\,s>0$ when $\kappa>0$. From the normalized CDF $2[\operatorname{Si}(2x)-\sin^2(x)/x]/\pi$, the median phase is **0.84978502 rad**. In the paper's four-dimensional IR-cutoff example $\kappa=2G_N\ln(L_{\rm IR}/b)$, taking $b/L_{\rm IR}=1/2$ gives **$G_Ns_{50}=0.61299032$**. This is an explicitly regulated Einstein check. The inherited $0.628$ evaluated at an unexplained parameter $0.2$ cannot be identified with a source-invariant SM48 median. [Eikonal energy integral Eqs. (2.18)–(2.24) and footnote 8, pp. 11–12](https://www.alphaxiv.org/pdf/2410.21499v1?page=12)

The leading Einstein pole can also be checked for external gravitons, photons, and fermions. For a helicity-preserving on-shell state, the leading soft graviton source is the diagonal matrix element $2p_\mu p_\nu$. With $\kappa_g^2=32\pi G_N$, contracting two such sources through the de Donder numerator at zero transfer gives $4(p_1\!\cdot p_2)^2=s^2$ for massless external legs. This gives the common Born term $-8\pi G_N s^2/t$ in the Haring–Zhiboedov sign convention. It fixes an infrared normalization and gives no inelastic discontinuity, helicity-changing contribution, or UV boundary term for the SM48 amplitude. [Einstein pole convention, Eq. (2.1)](https://www.alphaxiv.org/pdf/2410.21499v1?page=8)

Chiesa–Pawlowski–Reichert reconstruct scalar $s$-channel exchange from Euclidean input in harmonic Landau gauge and give the crossed $t$-channel expression (65). In the massless kinematics $u=-s-t$, its numerator is exactly $s^2-4su+u^2-t^2=6s(s+t)$. Consequently $A_t(s,t)/s^2\to6V_L(t)/t$ at fixed spacelike $t$ where $V_L(t)\ne0$. The isolated $A_t(s,t)$ is polynomial in $s$ and has zero $s$-cut at such fixed $t$, while its twice-subtracted contour boundary is nonzero. The paper identifies the missing four-point term $A_4$ in this limit. This obstruction shows why the isolated exchange fails the required dispersion test. It does not determine the contour or discontinuity of the completed amplitude. No numerical Haring–Zhiboedov or Regge margin is assignable to the full SM48 graviton, photon, or fermion exchange channels. Their helicity-resolved discontinuities, crossed channels, and contact terms are missing from the source calculation. [Scalar exchange Eq. (65), p. 13](https://www.alphaxiv.org/pdf/2603.10168v1?page=13) · [Reconstruction and gauge, p. 14](https://www.alphaxiv.org/pdf/2603.10168v1?page=14)

The pinned Wave 25 A1c result at the base commit gives the pure-$g_2$ log slope $-3243/125$ and floor intercept $-40386049/1008000$. This is a weakly coupled photon–gravity EFT dispersive inequality with an IR prescription and Regge growth below $s^2$. The live baseline file hash is `9745acefe61c2fbc19466a56f21892b65e41ba447ee01ecc7b4c4aea2012dc7c`. The inherited $3.60166628=\sqrt{3243/250}$ is the W40-D2 slope-only massive-pole comparison. Applying the complete floor requires its logarithm and intercept, and matching the actual SM48 Wilson coefficient. No such $g_2$ is extracted from the scalar exchange. <file path="exploratory/wave25_A1c_wgc_matrix_cert/results/e2_wgc_matrix_allspin.json" /> <file path="exploratory/wave25_A1c_wgc_matrix_cert/report.md" />

## 3. Yukawa and the cosmological constant

For the W37-B minimal power law $Z_{\rm TT}(x)=x^{-\eta/2}$, $Z_0=1$, the threshold functional gives
$$
-\frac{f_y}{G}=\frac{75(6-12/(3-\eta/2))+18}{160\pi}
              =\frac{1008-468\eta}{160\pi(6-\eta)} .
$$
The numerator in the upstream printed simplified expression is half this value. The integral agrees with its tabulated $\eta=2$ value, $f_y/G=-9/(80\pi)=-0.03580986$. For the requested $\eta\le2$ bound, this is the largest $f_y/G$ attainable in the frozen minimal power-law family. The zero is $\eta=28/13$, beyond the bound by $2/13$. This strict result uses the stated Litim-regulated minimal-vertex functional. The non-minimal Yukawa stability matrix is a separate calculation.

The published Euclidean NLO result has $N_D=22.5$ and $\Theta_{y,\rm SM45}=2.2^{+1.3}_{-1.0}$. As a sensitivity test, holding the other rounded Table 3 coefficients and the inferred one-loop slope $-0.22/0.17$ fixed while reweighting $40$ by $16/15$ changes the $g^2$ coefficient from $44.27$ to $14081/300\simeq46.936667$. The resulting polynomial crosses at $g=0.02757157$ and gives $+1.13647$, $+0.98630$, $+0.46434$ at $g=0.17,0.1594,0.1142$. These values quantify the deliberately frozen choices. The W40-D2 $+0.924$ and $+0.418$ values came from its separately calibrated model. A resummed Lorentzian SM48 stability matrix, with all entries and the fixed point recomputed, remains undetermined. [Yukawa Eq. (8), Table 3, and Eq. (37)](https://www.alphaxiv.org/pdf/2510.09572v1?page=4)

The scalar-vertex comparison reports an **approximately tenfold average** form-factor spread between harmonic $(1,1)$ and its Appendix C $\alpha_h=0$ Landau–deWitt result, with the metric form factor closer. Eq. (7) specifies the common gauge function. Appendix C gives one comparison and no two-parameter survey. The leading-order vertex truncation omits self-feedback, and its large-momentum form factors outgrow the scaling expected in the classical-vertex approximation. This supplies neither a pointwise max bound nor a transfer function to the $g,\lambda$ stability matrix. [Scalar vertex gauge, p. 7](https://www.alphaxiv.org/pdf/2610.29717v1?page=7) · [Large-momentum limitation, p. 18](https://www.alphaxiv.org/pdf/2610.29717v1?page=18) · [Landau–deWitt comparison, p. 26](https://www.alphaxiv.org/pdf/2610.29717v1?page=26)

For an eigenperturbation with positive ${\rm Re}\,\theta$ and the upstream scale separation, the linear transfer is $D_{\rm dex}={\rm Re}\,\theta\,\log_{10}(M_P/H_0)$ with $\log_{10}(M_P/H_0)=60.22895$. The inherited illustrative interval $1.62$–$3.60$ gives **97.57090–216.82422 dex**. Eq. (34) of 2510.09572 gives a mixed $g,\lambda$ pair $1.7\pm5.7i$ in the Euclidean SM45 model, yielding $102.38921$ dex for that real part. The Lorentzian paper's Eq. (35b) values $(-3.6,-1.8)$ and Eq. (66c) value $-1.6$ concern decoupled scalar or TT mass/flow eigendirections with its stated sign convention. They cannot substantiate a positive SM48 $\theta_\Lambda$ interval across gauges. The EW and QCD input jumps are **54.66925** and **43.79826 dex**, respectively. The audited truncations demonstrate **0.00 dex of screening**. Computing a signed change from a gauge choice requires the common SM48 stability matrix and a physical vacuum-response observable. [Euclidean NLO exponents, p. 14](https://www.alphaxiv.org/pdf/2510.09572v1?page=14) · [Lorentzian scalar exponents, p. 7](https://www.alphaxiv.org/pdf/2606.19321v1?page=7) · [Lorentzian coupled mass exponent, p. 14](https://www.alphaxiv.org/pdf/2606.19321v1?page=14)

![Einstein dispersive moment and vacuum-energy sensitivity](figures/eikonal-and-cc.png)

*Figure 2. Panel a is the normalized Einstein eikonal moment as a function of phase. Panel b gives the linear transfer for selected input exponents and the unscreened EW/QCD threshold shifts. The input exponent range is a sensitivity interval. Both panels are deterministic analytic diagnostics.*

## 4. Reproducibility and the frozen verdict

- Base `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` matched the locally recorded main ref. Task‑0 `fbbf400e9d3b4faa72c8094176955b18afde5c34` froze four files before physics computation. The replay checks the freeze, both sets of quarantine checks, allowed history paths, and the pinned A1c artifact. Local commits and local single-threaded calculations only, with \$0 cloud spend.
- The W40-D2 and W37-B upstream mirrored reports were read first. Their SHA‑256 digests are respectively `1bacedc7e5b616ca7227494c513ad209927ed928009c5dca6caa68eec6d92967` and `6c33fd363f20404e0bea72540bc7371fbc47f0616e5e39817dc70fcfe4817929`. Primary paper references are to the retrieved versions.
- The artifact contains strict [calculation JSON](results.json), an [independent AST-checked replay](crosscheck.json), an [audited Lean certificate record](lean-verification.json), [test and figure metadata](verification.json), and [SHA‑256 checksums](SHA256SUMS). Lean 4.36.0 builds 21 public theorems with only `Init`, zero custom axiom declarations, zero placeholders, and zero warnings. All 11 live mutations fail at proof checking. The independent calculation passes 36 checks and the frozen gate passes 19 warning-as-error tests. The kernel-dependency audit records the standard Lean foundations used by individual tactics. The formal statements cover algebra in the stated truncations.
- The [gauge plane PDF](figures/gauge-plane.pdf) and [eikonal and CC PDF](figures/eikonal-and-cc.pdf) embed Arial. Their PNG companions are rendered at 300 dpi in the Okabe–Ito palette. Replay regenerates the two formats and checks them byte for byte on the audited environment. Run `python3 -B -W error exploratory/wave41_A_asqg_gauge_positivity_plane_eikonal_sm48/reproduce.py --check` from the repository with Python 3.13, Matplotlib 3.10.6, mpmath 1.3.0, NumPy 2.3.3, Pillow 11.3.0, pytest 8.4.2, Poppler, Arial, and Lean 4.36.0. The optional `--mirror` path verifies exact mirror parity.

The arithmetic excludes the minimal power-law Yukawa family under its stated assumptions. Other families retain open pieces: the photon and spectral data sample different gauges and matter content, the Knorr construction omits a self-consistent off-Landau matter flow, the non-minimal NLO Yukawa model has no Lorentzian SM48 closure, and scalar exchange leaves the fixed-$t$ boundary and the spinful physical amplitude uncomputed. A full-plane constructive window and a truncation-independent empty-overlap verdict both lack the required inputs. The frozen result is `HOLD_EXACT_OPEN_GAP`, with `LINK1-CONDITIONAL`, `gate5_credit = "OPEN"`, and `fabricated_proxy_spectrum_used = false`.
