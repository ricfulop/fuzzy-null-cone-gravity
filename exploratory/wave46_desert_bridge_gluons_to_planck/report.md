# Wave 46 · Gluons to Planck

**Frozen verdict — `PARTIAL_DESERT_STABILITY_OR_UNIFICATION_ONLY`.** The scalar threshold gives a stable running quartic in the declared mixed-order flow. A single vector-like quark doublet gives a numerical two-loop gauge-unification root, with a negative quartic at that root. An unbroken native lepton triality independently forbids the bare Majorana mass in A. The calculations leave each architecture's gravitational Wilson coefficients and dynamical matching undetermined.

Baseline `a3877c2a74acfb918fc71d9095581578be6c5df8`. Task-0 freeze `684ed887b72a8403db18041613e64dd8e3b47dbd`. The three quarantine checks each returned exit status 1. The pinned W43 gate, W45 fermion scattering and W45 principal-series trees have byte-identical content at the baseline and their designated source commits. All calculations used local CPU and zero remote or GPU budget.

![Scale ladder from 0.25 GeV to the reduced Planck scale](scale_ladder.png)

**Figure 1.** Panel (a) places the scale references, including the independent pure-gauge Pati–Salam control near $8\times10^9$ GeV and the minimal A species ceiling. The axion label refers to $f_a$, the decay constant scale. Panel (b) shows the three-loop QCD-only comparison and the gravitational diagnostic. Shading marks $\alpha_s\geq0.5$. Panel (c) shows the five top-mass trajectories and the scalar-portal benchmark above threshold. These are deterministic perturbative trajectories, with uncertainty bands from the supplied top-mass shifts. Lines beyond a species ceiling are extrapolations of nongravitational RGEs.

## D1 · Standard Model running

The calculation uses the full gauge, third-family diagonal Yukawa and quartic two-loop coefficients for the seven listed couplings, in the unbroken $\overline{\mathrm{MS}}$ SM, with $g_1^2=5g_Y^2/3$ and $V=\lambda_H(H^\dagger H)^2$. The first two Yukawa families and CKM mixing are neglected. The three massless sterile spectators used in the SM48 UV species count leave this flow unchanged. Inputs are $m_Z=91.1876$ GeV, $\alpha_s^{(5)}(m_Z)=0.1180$, $\alpha_{\rm em}^{-1}(m_Z)=127.95$, $\sin^2\theta_W(m_Z)=0.23122$, $m_t=172.57\pm0.29$ GeV and $m_h=125.20\pm0.11$ GeV. Electroweak inputs anchor $g_1,g_2$ using tree relations at $m_Z$ with a short unbroken-theory evolution to $m_t$. The boundary at $m_t$ uses published fits for $g_3,y_t,\lambda_H$, the supplied top mass interpreted as a pole mass, and representative $y_b=0.0156,y_\tau=0.0100$. This is a specified matching prescription with an independent tighter integration, rather than a full updated electroweak threshold extraction. [Luo and Xiao, Eqs. 3–10](https://arxiv.org/abs/hep-ph/0207271) · [Buttazzo et al., Eqs. 55, 57, 60 and App. B](https://arxiv.org/abs/1307.3536)

| Top shift | First $\lambda_H=0$ (GeV) | $\lambda_H(M_P)$ |
|---:|---:|---:|
| $-2\sigma$ | $3.4355182343\times10^{11}$ | $-0.00720268$ |
| $-1\sigma$ | $9.8188252678\times10^{10}$ | $-0.00909231$ |
| Central | $3.4079906674\times10^{10}$ | $-0.01098779$ |
| $+1\sigma$ | $1.3643421602\times10^{10}$ | $-0.01288912$ |
| $+2\sigma$ | $6.0957562883\times10^9$ | $-0.01479628$ |

At central top mass, shifting the Higgs mass by $-1\sigma,+1\sigma$ moves the first zero to $2.7767008148\times10^{10}$ and $4.2051307838\times10^{10}$ GeV. Tightening relative solver tolerance from $2\times10^{-10}$ to $2\times10^{-12}$ changes the central zero by about $8.2\times10^{-14}$ fractionally on this machine. The zero marks the running quartic's sign change in this scheme. A vacuum lifetime or a gauge-invariant tunnelling calculation requires the effective action.

The central crossings $(12,13,23)$ are $1.0890364309\times10^{13}$, $1.6722608272\times10^{14}$ and $2.6805841680\times10^{16}$ GeV. At $\Lambda_{\rm SMG}=3.29\times10^{15}$ GeV, $\alpha_i^{-1}=(38.446875835,45.045902212,43.742782567)$, giving the signed miss $(-6.5990263773,-5.295906732,1.3031196453)$ for the same pairs. The minimal baseline contains no term for the measured neutrino masses, no dynamical mechanism to suppress $\bar\theta$, and no viable cold-dark-matter component. SM sphalerons alone, with measured Higgs mass and CKM CP violation, fail to account for the observed baryon asymmetry.

The three-loop pure-QCD control uses $n_f=3,4,5,6$ and the first finite matching term at the running masses $1.27,4.18,162.5$ GeV. Running downward gives $\alpha_s=0.5$ at $0.92627604967$ GeV and a formal truncated-flow singularity at $0.50484145210$ GeV. A physical perturbative $\alpha_s(0.25\,\mathrm{GeV})$ is unavailable. The endpoint at $M_P=2.43536\times10^{18}$ GeV has $\alpha_s=0.019528767804$ in the QCD-only computation, $\alpha_3=0.019553760058$ in the coupled flow, and $\alpha_G=1/(4\pi)$. The latter diagnostic is $8.385786788\times10^{-40}$ at $0.25$ GeV and crosses the coupled $\alpha_3$ at $1.2164869132\times10^{18}$ GeV. The crossing lies above the quoted species ceilings. [RunDec, running and decoupling](https://arxiv.org/abs/hep-ph/0004189)

## D2-A · Scalar threshold and the native Majorana conflict

At $M_S=10^7$ GeV, $\lambda_S=0.04$ and $\lambda_{HS}=0.04472135955$, the tree threshold adds $0.05$ to the quartic. The one-loop real-singlet extension of the two-loop SM core takes $\lambda_H$ from $0.023210662569$ just below the threshold to $0.073210662569$ just above. The minimum above the threshold is $0.048115178786$. At $M_P$ it is $0.048136308784$. With three equal, real seesaw Yukawas and $M_N=10^{12}$ GeV, $y_\nu=0.040614084965$ gives $m_\nu=0.05$ eV per eigenvalue in the leading seesaw approximation. The minimum above the scalar threshold and $\lambda_H(M_P)$ become $0.048189916096$ and $0.048217063207$. Both benchmarks stay below the declared perturbativity cut. The 180-point mixed-order grid has 84 positive-quartic perturbative trajectories. For positive portal coupling, the determinant test near the matching scale follows from the positive matched low-energy quartic. Two-loop new-sector and axion matching terms and a loop-level global potential are outside this stability calculation. [Elias-Miró et al., threshold and stability conditions](https://arxiv.org/abs/1203.0237)

A bare $N_RN_R$ mass has $\Delta L=2$ or $-2$ for its conjugate and carries nonzero $B-L$. The native unbroken $\mathbb Z_3^{\rm lep}$ therefore forbids it exactly. A charged order parameter can supply the opposite charge, but a nonzero expectation value with that charge breaks the native triality in the vacuum. The native selection rule still eliminates the $|\Delta L|=1$ dimension-six proton operators in the symmetry-preserving control. In a dressed completion their suppression needs its own derivation. A possible residual symmetry to check is baryon triality on integer-baryon states, because the original instanton vertex changes $B$ by three and the bare Majorana insertion has $B=0$. This argument gives no charge assignment or amplitude bound for unspecified mediators. A common real seesaw texture supplies neither the observed splittings and mixings nor CP asymmetry. Thermal leptogenesis requires CP phases, flavor structure and a thermal history. Pinned repository source `exploratory/wave42_inv1_instanton_safe_chiral_smg/report.md:40`. [Davidson and Ibarra, thermal leptogenesis bound](https://arxiv.org/abs/hep-ph/0202239)

The $f_a=10^{12}$ GeV benchmark corresponds to a QCD axion of roughly $5.7\,\mu\mathrm{eV}$. An axion with a QCD anomaly can relax $\bar\theta$ and produce cold dark matter through misalignment, whose abundance depends on the initial angle and PQ thermal history. The axion and portal scalar add two real-field weights to the 48-Weyl tally, giving $c_W=49/20$ and $\Lambda_{\rm sp}=3.9089504641\times10^{17}$ GeV for the minimal census. A full PQ sector can add a radial mode and anomaly mediators and would change both this count and the running. At the SMG scale the three inverse gauge couplings still span about $6.5990$. [QCD axion lattice susceptibility](https://arxiv.org/abs/1606.07494)

## D2-B · Pati–Salam

The independent control uses one SM Higgs below the intermediate scale, tree matching $\alpha_{2R}^{-1}=(5\alpha_1^{-1}-2\alpha_3^{-1})/3$ and a Pati–Salam spectrum $(1,2,2)_{\mathbb R}\oplus(15,2,2)_{\mathbb C}\oplus(10,1,3)_{\mathbb C}$ above it with three chiral families. The two-loop pure-gauge control omits Pati–Salam Yukawa contributions. It meets at $M_U=6.7306447693\times10^{16}$ GeV with $\alpha_U=0.031659418935$ and maximum inverse-coupling residual $1.8\times10^{-14}$ when $M_{\rm PS}=7.9811470671\times10^9$ GeV, below the requested range. Just below that threshold $\lambda_H=0.0027733673987$. The distinct published two-Higgs and threshold-matched example attains $M_{\rm PS}=6.6\times10^{10}$ and $M_U=7.5\times10^{15}$ GeV in range. It cannot supply the missing scalar potential evolution for our one-Higgs control. [Djouadi, Ouyang and Raidal, Fig. 1 and Eq. 12](https://arxiv.org/abs/2106.15822)

The intermediate 184 real scalars, 48 Weyl fields and 21 vectors give $c_W=29/6$ and a ceiling of $2.7830424795\times10^{17}$ GeV. Above the GUT threshold, a separate degenerate census with real $210_H$, complex $126_H$, real $10_H$, 45 vectors and 48 Weyl modes gives $c_W=289/30$ and a ceiling of $1.9713099549\times10^{17}$ GeV. These are partonic counts. Finite masses and amplitudes at the transition still need matching. A benchmark $\tau_X=10^{34}\,\mathrm{yr}\,(0.04/\alpha_U)^2(M_X/10^{16}\,\mathrm{GeV})^4$ gives $M_X>1.1073229081\times10^{16}$ GeV for the gauge-only root if the benchmark normalization and flavor factors hold. Taking $M_X=M_U$ conditionally gives $3.2759765392\times10^{37}$ yr. Actual GUT gauge and scalar masses, operator coefficients and flavor matrices are required for the physical partial lifetime. [Super-Kamiokande, 90% confidence limit](https://arxiv.org/abs/2010.16098) · [Benchmark normalization](https://indico.cern.ch/event/518614/contributions/1198836/attachments/1278471/1898018/TAMU-CDN-2016.pdf)

## D2-C · Vector-like and dark sectors

The scans vary each one-copy Dirac mass between $10^4$ and $10^{13}$ GeV, with tree-continuous gauge matching, zero mixing Yukawas and two-loop gauge contributions including spectator vacuum polarization in the SM Yukawas and quartic. The one-copy $Q=(3,2,1/6)$ doublet gives a numerical two-loop root at a threshold of $2.3961243125\times10^7$ GeV. The couplings meet at $1.2561078120\times10^{15}$ GeV with $\alpha_U=0.025845500844$ and residual below $10^{-7}$. The quartic there is $-0.0067736793594$, and its minimum is $-0.0067756118257$. The distinct $10^4$ GeV grid point has positive minimum $0.0018586151505$ and its smallest gauge spread is $1.5745948495$. The doublet has $c_W=41/15$ and $\Lambda_{\rm sp}=3.7008110337\times10^{17}$ GeV in this count. The other one-copy gauge portals leave positive nearest spreads. [Hiller et al., gauge-portal running](https://arxiv.org/abs/2207.07737)

| Candidate | Smallest searched spread in $\alpha_i^{-1}$ | Best grid minimum of $\lambda_H$ | $c_W$ | Ceiling (GeV) |
|---|---:|---:|---:|---:|
| $Q$ | Root resolved | $+0.00185862$ | $41/15$ | $3.70081\times10^{17}$ |
| $U$ | $3.51489$ | $-0.00633152$ | $31/12$ | $3.80674\times10^{17}$ |
| $D$ | $3.40974$ | $-0.00691473$ | $31/12$ | $3.80674\times10^{17}$ |
| $L$ | $1.18730$ | $-0.00850429$ | $38/15$ | $3.84412\times10^{17}$ |
| $E$ | $3.27365$ | $-0.01038213$ | $149/60$ | $3.88263\times10^{17}$ |

The scan starts at 10 TeV, above the kinematic reach of the cited 13 TeV pair searches and their quoted TeV-scale limits. Zero mixing changes the lifetime signatures and leaves cosmological relic constraints to be checked. A gauge-only vector-like pair introduces no perturbative baryon-violating vertex. Gauge meeting alone supplies no new baryon-violating mediator or physical lifetime. A decoupled dark $SU(3)$, with $\alpha_D(10^8\,\mathrm{GeV})=0.05$, gives the one-loop formal strong scale $1.0930\times10^3$ GeV and partonic $c_W=97/30$ with ceiling $3.40266\times10^{17}$ GeV. Its visible running is precisely the pure SM control, and a glueball relic density needs a separately specified history. [ATLAS vector-like quark benchmark searches](https://arxiv.org/abs/2212.05263)

## D2-D · Species budget and tower squeeze

For the fixed $s$-channel annihilation horizon $s/M_{\rm UV}^2=20.5$, use the W45 anchor $A=3.92231443625155\times10^{17}$ GeV at weight 292. This yields $\Lambda_{\rm sp}=A\sqrt{292/W}$, with $W=120c_W=n_s+3n_f+12n_v$. The W45 full coupled SM48 root is a different benchmark, $4.00987267814498\times10^{17}$ GeV. The exact integer inequalities for a declared real-singlet and Dirac $Y=0$ color-triplet population are $293+18N_C+N_S<292(A/\mu)^2$ and $-21+2N_C<0$. Weight 293 reserves the stable A scalar throughout. At $10^3$ GeV the weight limit is an integer, and the $-1$ for strictness is essential. This is a conditional count within the annihilation model. Changing representation, spin, thresholds, or the gravitational amplitude changes the problem. Pinned repository source `exploratory/wave45_fermionscat_sm48_chiral_w261r2/report.md:62`.

| Threshold (GeV) | Exact triplet cap, one loop plus species | Largest passing triplet count in sampled mixed-order flow | Exact standalone free-scalar cap on the portal reference |
|---:|---:|---:|---:|
| $10^3$ | 10 | 9 | 44,922,887,567,535,758,307,339,442,015,006 |
| $10^5$ | 10 | 9 | 4,492,288,756,753,575,830,733,943,908 |
| $10^7$ | 10 | 9 | 449,228,875,675,357,583,073,101 |
| $10^9$ | 10 | 10 | 44,922,887,567,535,758,014 |
| $10^{11}$ | 10 | 10 | 4,492,288,756,753,282 |
| $10^{13}$ | 10 | 10 | 449,228,875,382 |
| $10^{15}$ | 10 | 10 | 44,922,594 |
| $10^{17}$ | 10 | 10 | 4,199 |

Here each triplet maximum is evaluated with zero added free singlets. The exact mixed count follows by subtracting $18N_C$ from the scalar cap for the specified $N_C$. The mixed-order Higgs and two-loop gauge signs are numerically tested along the trajectories for every allowed integer triplet count. Free decoupled scalars leave the nongravitational flow of the portal reference unchanged. With the pure SM reference they inherit its unstable quartic and furnish no joint stable point. Dense towers invalidate the fixed-EFT gravitational description once the species inequality fails. The table tests their admission at threshold while extrapolating the nongravitational flow for diagnostic purposes. An architecture whose fixed-horizon species ceiling itself must exceed $M_P$ would already fail for the SM48 reference. The field content and spectral density of a continuous tower are needed for a stronger result.

## D3 · Live gate and matching

The AMD-01-accepted gate ran at $3.29\times10^{15}$ GeV using the pinned bounds. The stored W45 pole-free and hybrid coefficient vectors both return `ADMISSIBLE` under strict $c_{hh}=0$ and the matched $R^4$ substitution, with minimum coupled margins 279.97212987 and 279.97212366 respectively. For A–D the call with only the scale data returns `FAIL_CLOSED_INVALID`, including missing $c_{h\psi}$ and five further required couplings. A Higgs quartic, RG gauge coupling, or species count does not specify those on-shell observables. The live control from W45 therefore cannot be inherited as admission for any desert architecture. Matching needs an amplitude with the new thresholds and pole subtraction, together with an operator map from the INV-1 spectrum and interactions at the SMG scale into the principal-series matter and gravity sectors. The verified principal-series truncation statements do not construct that map. No paper regulators are identified, and the finite EFT tests leave full gravitational consistency open. Pinned repository source `exploratory/wave45_principal3d_unitary_uq_so31/report.md:42`.

## Verification and reuse

- `sm.py` contains the seven-coupling flow, matching and low-energy QCD diagnostic. `architectures.py` contains the four architecture controls and live gate. `results.json` is the durable numerical record.
- `lean/Desert.lean` certifies the one-loop coefficients and pole inequality, strict colored-species cap, positive Higgs threshold shift, species monotonicity, conditional proton mass floor and the triality obstruction. Lean 4.36.0 uses implicit Init only. `lean_status.json` records 12 theorems, zero warnings, zero incomplete proofs, and 12/12 rejected source mutations.
- `scale_ladder.pdf` embeds Arial only. `scale_ladder.png` is 2175 × 1530 pixels at 300 dpi and was visually inspected. The committed files are mirrored byte for byte.
- Replay from the pinned repository with the accepted gate, Arial, Lean 4.36.0, and Python 3.12. See the commands below. Exact fractions and integers are stored without rounding. Numerical ODE outputs are serialized to 11 significant digits to aid replay. The matching and truncation uncertainties are larger than the displayed numerical precision.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
uv run --python 3.12 --no-project --isolated --with numpy==2.3.3 --with scipy==1.16.2 \
  --with matplotlib==3.10.6 --with python-flint==0.9.0 --with pyparsing==3.2.3 \
  python -B -W error reproduce.py --check
uv run --python 3.12 --no-project --isolated --with numpy==2.3.3 --with scipy==1.16.2 \
  --with python-flint==0.9.0 --with pytest \
  python -B -m pytest -W error -q -p no:cacheprovider
python3 -B verify_lean.py --check
```
