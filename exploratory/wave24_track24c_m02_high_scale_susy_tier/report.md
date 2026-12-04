# Wave 24C | High-scale SUSY on the C2-conditional heterotic vacua

**M02-CONDITIONAL for BHOP and six tetraquadric targets. Recommend HOLD.** Strict tier A remains FAIL on all seven. The broken-phase mass spectra, string thresholds and complete proton amplitudes remain open. The marked m8 support also fails C3 by an exact symmetry.

| Core Link | Status | Result and blocker |
|---|---|---|
| 1 | Outside scope | No graviton or matter Wilson-island computation |
| 2 | Outside scope | No emergent-spacetime computation |
| 3 | PARTIAL, C4 M02 OPEN | Exact operator filters and quantitative diagnostic targets. Missing physical spectra and Wilson tensors block C4. |
| 4 | OPEN | Neither proton lifetime has a derived upper bound or lower envelope. |
| Bonus | Outside scope | No Paper I or II input |

| Task | Grade | Finding |
|---|---|---|
| 0. Freeze and controls | PASS | **VERIFIED_PASS.** The synthetic all-PASS class is reachable. Historical scales and 4D-GUT exclusion replay. |
| 1. Physical sheets | OPEN | **MAJOR / OPEN.** Marked geometry and charge supports froze. BHOP lacks an SM-preserving D-flat direction among its massless visible singlets. The soft-breaking phase is OPEN. |
| 2. Higgs | OPEN | **OPEN.** An all-heavy degenerate benchmark fits $m_h=125.10$ GeV inside M02. Physical $\tan\beta$ and threshold masses are missing. |
| 3. Gauge | OPEN | **MAJOR / OPEN.** At the string-scale diagnostic point the relative inverse-coupling offsets at $M_S=10^{11}$ GeV are $(-7.910,0,+1.974)$. Supplied thresholds are OPEN. |
| 4. Proton | OPEN | **VERIFIED_PASS / OPEN.** Charge filters and both single-coefficient targets are computed. The two full partial-lifetime envelopes are undetermined. |
| 5. Consequences | Flagged | **OPEN.** RPV affects the LSP and neutrinos. The $Z'$ scale and cosmological histories need input. |
| 6. Link 4 | OPEN | **OPEN.** No derived $>5\sigma$ discriminator. |
| 7. Verdict | M02-CONDITIONAL on each target | **VERIFIED_PASS** for the verdict logic. All five physical gates are OPEN on each target. |

## 0. Design and positive and negative controls

**VERIFIED_PASS.** The brief checksum is d8c3429fac4f61576dbf703e4cc4c58c384d1df2ea1379c9356229775d90b130. The [design](design_gate.json) froze at fdb499e415e129f18c3b9bfbc77d1b0813d49898. The [vacuum sheets](vacuum_sheets.json) froze at 80df7b164b5ec802da7a52bb38ad20c74d03b1df, before the numerical controls and diagnostics. All three quarantine ancestry checks returned 1 on the base and the six Wave 22 source commits. The sheets name those six pins. No other branch was merged. The archived running code excerpts are from the paths named in the [decision ledger](decisions.tsv) and on the modules. Short local CPU integrations and checks used no paid compute. Experimental and primary-method references are in the [source register](sources.tsv).

| Replayed numerical benchmark | Result |
|---|---:|
| X22E all-heavy, two loops, $\tan\beta=1$ | $9.45765\times10^{10}$ GeV |
| X22E all-heavy, historical PDG-labelled settings | $1.16374\times10^{11}$ GeV |
| X22E split, 1 TeV inos, hybrid RGE | $1.21207\times10^8$ GeV |
| 4D all-heavy GUT with $M_X=M_{12}=5.5821\times10^{13}$ GeV | $\tau_{e\pi}=(0.852–2.61)\times10^{27}$ yr, FAIL |
| Split gauge-exchange benchmark | $\tau_{e\pi}=(2.54–7.78)\times10^{36}$ yr |

The independent archived 22E and X22E formulations give all-heavy roots separated by $0.0066\%$ on the same degenerate matched boundary. X22E A08 uses $|W_0|=0.131\,{\rm GeV}^2$ and the gauge-exchange running factor range $A=2–3.5$. Its longest all-heavy lifetime is over $9\times10^6$ times shorter than the published bound. The split control uses two-loop gauge and one-loop split-specific quartic, Yukawa and ino terms plus SM two-loop pieces. Its original 1 TeV gluino point in the detector-stable regime is excluded. [ATLAS long-lived gluino limit](https://www.alphaxiv.org/abs/2502.06694)

**MINOR.** The X22E top sensitivity of $-1.86$ decades per GeV is a regression slope. Replaying that scan gives $-1.864$. The local derivative around $172.57$ GeV is $-1.639$ decades/GeV on the historical boundary. The A09 product $4.2\times10^{-22}$ against $9.1\times10^{-25}$ gives a ratio 462 at 3 TeV and a fixed-product crossing at 64.45 TeV. Holding that product fixed cannot predict how $\epsilon/\mu$ or the one-insertion baryon vertex changes on a high-scale sneutrino branch.

**VERIFIED_PASS.** At $M_S=10^{10}$ GeV an isolated unit RPV product gives separate lifetimes of approximately $2.58\times10^{11}$ yr and $5.46\times10^{11}$ yr. Both fail the synthetic criterion. A fitted threshold is rejected even if it reduces the residual to zero. Neither negative control assigns a physical-vacuum failure.

## 1. Vacuum sheets

**VERIFIED_PASS, exact hypercharge.** Use the level-one $SU(5)$ generator $Y=\operatorname{diag}(-1/3,-1/3,-1/3,1/2,1/2)$ inside $\mathrm{Spin}(10)$ for BHOP and inside the visible $E_8$ for the line bundles. The integral cocharacter $6Y$ pairs to 1 on $Q$, certifying primitivity. The squared trace gives $k_Y=2\operatorname{tr}_{\mathbf5} Y^2=5/3$. The Wilson embeddings commute with it, the bundle flux is orthogonal to it and the selected VEV charges are neutral under it. The extra Abelian factors still require a kinetic-mixing calculation.

**VERIFIED_PASS for the audited input.** BHOP uses the vector-retained free $(\mathbb Z_3)^2$ Schoen lift with the corrected spinor phases. It has three visible families including $N^c$, one Higgs pair and no color-triplet zero modes, subject to X22A's cohomology and stability conditions. The hidden witness at $\lambda=0.496$ lies just inside the numerical $\lambda\gtrsim0.4957$ FI window. Its $E_7$ index content and free-part five-brane class determine no physical masses. [Minimal model, Eqs. 27–29](https://www.alphaxiv.org/abs/hep-th/0512177) · [Hidden completion](https://www.alphaxiv.org/abs/1301.6767)

**MAJOR, exact at the massless D-flat locus.** The supplied BHOP visible singlets have only $q_{B-L}=+1$ among charged SM singlets, with no $B-L$ FI term from the Wilson line. Their D term cannot vanish with nonzero SM-preserving VEVs. A one-field canonical soft EFT has $V=m_N^2|N|^2+g_{BL}^2|N|^4/2$. With $m_N^2<0$ and $\langle N\rangle=v_N/\sqrt2$, it yields $v_N^2=-2m_N^2/g_{BL}^2$ and $M_{Z'}=g_{BL}v_N$ before mixing. The D term is nonzero. This leaves a candidate M02 soft mechanism. The sign and direction of $m_N^2$, the stability of the other fields, neutralino and F terms and all physical masses are OPEN. The $\mathbb Z_3$ of charge-three breaking acts trivially on SM invariants and supplies no matter parity. [Sneutrino breaking and UV operators](https://www.alphaxiv.org/abs/0904.4509)

**VERIFIED_PASS on the geometry and projected charges.** The tetraquadric sheets use the X22B marked polynomial and integer degrees with a representative from 192 passing configurations per row. For m2, m5, m7 and BCL-V0, use the marked opposite-sign supports and their linearized classical FI witnesses. At an interior split point the slope map onto the three-dimensional flux image has full rank by hard Lefschetz, so a sufficiently small VEV vector whose $\theta$ projection vanishes can be balanced by nearby Kähler slopes. This leaves the normalized scale and quantum F terms open. For m4 and m8 use the exact X22B points $(10,9,45,45)$ and $(2,2,2,1)$ with orthogonal primed-doublet VEVs that cancel the moment maps. The squared VEVs are 360 and 16 in the respective slope units. m1 remains a comparator because two SM families have primed charges at the split locus. [Line-bundle construction](https://www.alphaxiv.org/abs/1106.4804) · [BCL split and monad](https://www.alphaxiv.org/abs/1404.2767)

**OPEN, physical thresholds.** The sheets specify the light fields, candidate vector-breaking charges and every needed threshold category. The vector mass matrices need both metric-normalized Higgs and Stückelberg terms. The deformed chiral mass matrices need the bundle, VEV and soft inputs. The massive Wilson/KK states need spectra of the character-projected covariant operators, including the $X,Y$ vectors and massive triplets. Hidden and five-brane modes have no calculated masses. $M_c$, $g_{\rm str}$, $M_{\rm str}$, the physical $\tan\beta$ and the soft/ino masses are null. The phase and these missing data preclude complete vacuum-specific running or amplitudes.

## 2. Higgs matching

**OPEN, numerical EFT screen.** In the all-heavy diagnostic $m_{\tilde f},m_A,|\mu|,|M_i|$ equal $M_S$, with $X_t=0$. For the SM convention $m_h^2=2\lambda v^2$, match $\lambda=(g_2^2+g_Y^2)\cos^2(2\beta)/8+\Delta\lambda$ with BGSS finite scheme, heavy Higgs and ino pieces. The input set uses the NNLO weak-scale fits and $m_t=172.57\pm0.29$ GeV, $\alpha_s(M_Z)=0.1180\pm0.0009$ and the brief's $m_h=125.10$ GeV. Treating the direct-reconstruction top mass as a pole proxy introduces an extra mass-definition uncertainty. The historical $m_h=125.20$ replay uses the archived X22E settings separately. [PDG top listing](https://pdg.lbl.gov/2024/listings/rpp2024-list-t-quark.pdf) · [PDG QCD world average](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-qcd.pdf) · [BGSS thresholds](https://www.alphaxiv.org/abs/1407.4081)

| EFT proxy | $M_S$ at $\tan\beta=1$ | Matched $\tan\beta$ at $M_S=10^{10}$ GeV |
|---|---:|---:|
| Two-loop SM, central | $9.44\times10^{10}$ GeV | 1.304 |
| Three-loop SM terms where available, central | $1.41\times10^{11}$ GeV | 1.329 |
| Three-loop SM, nine independent $(m_t,\alpha_s)$ displacements | $1.72\times10^{10}$ to $3.19\times10^{12}$ GeV before clipping | 1.147–1.468 |

The central all-heavy interval overlaps M02 at $M_S\in[10^{10},1.41\times10^{11}]$ GeV on the $\tan\beta\ge1$ proxy. The favored corner of the sensitivity grid reaches the upper M02 endpoint $10^{12}$ GeV at $\tan\beta\simeq1.154$. The 1 TeV split replay sits below M02. These are intersections of the degenerate matching curves with the frozen band. Physical thresholds and allowed $\tan\beta$ await the Higgs-sector matrices. [SM inputs and running](https://www.alphaxiv.org/abs/1307.3536)

## 3. Gauge matching

**MAJOR, numerical.** X22E's $\delta_3=-3.791$ is measured relative to the electroweak crossing $M_{12}$. Running to the heterotic scale changes both independent coupling differences. The two-loop visible-only evolution starts at $M_Z=91.1876$ GeV with the frozen $\overline{\rm MS}$ electroweak benchmarks $(\alpha_{\rm em}^{-1},\sin^2\hat\theta_W,\alpha_s)=(127.930,0.23122,0.1180)$. Electroweak inputs use the full SM convention near $M_Z$. Below $m_t$, strong running uses five-flavor QCD with leading continuous top matching. Above the top, the SM integration uses the available higher-loop gauge and Yukawa terms, followed by the finite one-loop $\overline{\rm DR}$ conversion and the MSSM two-loop gauge and third-family Yukawa equations. Extra gauge factors, sterile Yukawas and heavy matter thresholds require the missing spectrum. The visible benchmark applies identically to the seven target rows and is linked from each. At the central diagnostic point DOP853 and Radau agree to $3.3\times10^{-10}$ in inverse coupling. The alternate PDG global-fit $\sin^2\hat\theta_W=0.23129$ changes the relative targets by roughly $(-0.014,-0.009)$. [PDG EWK fit](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf) · [SM RGE](https://www.alphaxiv.org/abs/1307.3536) · [MSSM RGE](https://www.alphaxiv.org/abs/hep-ph/9311340)

Use $M_{\rm str}=5.27\times10^{17}g_{\rm str}$ GeV in $\overline{\rm DR}$ at a fixed diagnostic $g_{\rm str}=0.7$. Define $\delta_i=\alpha_{i,\rm visible}^{-1}(M_{\rm str})-4\pi/g_{\rm str}^2$. An additive string correction measured in units of $16\pi^2/g_i^2$ is $4\pi$ times the inverse-coupling correction. In the equation for required $\delta_i$, the one-loop heavy-field contribution is $+\sum_j\Delta b_i^{(j)}\ln(M_{\rm str}/M_j)/(2\pi)$ after separating modes absent from visible-only running. Finite terms and the string threshold enter separately. [Kaplunovsky's scale and scheme](https://www.alphaxiv.org/abs/hep-th/9205070)

| $M_S$ at $\tan\beta=1$ (GeV) | $M_{12}$ (GeV) | Absolute required $\delta_{1,2,3}$ at $M_{\rm str}$ | Relative to $SU(2)$, $\delta_1-\delta_2,\delta_3-\delta_2$ |
|---:|---:|---|---|
| $10^{10}$ | $9.84\times10^{13}$ | $(2.692,9.975,11.995)$ | $(-7.283,+2.020)$ |
| $10^{11}$ | $4.86\times10^{13}$ | $(3.617,11.527,13.501)$ | $(-7.910,+1.974)$ |
| $10^{12}$ | $2.40\times10^{13}$ | $(4.543,13.078,15.005)$ | $(-8.536,+1.926)$ |

The drift from the crossing follows the one-loop slope differences $b_1-b_2=28/5$ and $b_3-b_2=-4$ plus two-loop corrections. If strings alone supply the central relative correction, the required pair in string loop units is approximately $(-99.4,+24.8)$. Degenerate soft masses have zero log thresholds at the matching point. The computed conversion is $-(0,2,3)/(12\pi)$ and is already included. A degenerate complete $SU(5)$ multiplet provides a universal one-loop log.

**OPEN, physical.** The chiral trace $\operatorname{Tr}[(6Y)3(B-L)]=144$ for BHOP in the nonorthogonal basis. The analogous split tetraquadric traces in the recorded $\theta$ convention are 24 for m2, m5 and BCL-V0, $-144$ for m7, and zero for the sterile primed sectors m4 and m8. These are charge traces, with no unknown mass inserted. To supply matching, determine the broken-phase Abelian kinetic matrices and all intermediate masses, then compute the smooth-CY one-loop thresholds in the actual background. A large-radius calculation would need the relevant bundle-twisted determinants, removal of contributions already counted in the field theory, and a controlled string remainder. No supplied physical $\delta_i$ is available.

## 4. Proton inventory and both channels

**VERIFIED_PASS, exact selection rules.** The [operator inventory](operators.tsv) and [full charge vectors](results.json) record the $U(1)$ charges, VEV order, remnant membership and matching sources. The minimum perturbative order solves the integer VEV charge system on the marked support. An exact-allowed operator without a perturbative monomial requires an additional spurion or axion-dressed process whose leading actual coupling is OPEN. The lattice filter does not compute instanton factors or prefactors.

- **BHOP D4.** All four RPV structures have $(6Y,3(B-L))=(0,-3)$ and one $N^c$ can neutralize them. The three trilinears can descend from quartic contacts $cN^c{\cal O}/M_*$. The bilinear has $\epsilon_i=Y_{\nu,iN}v_N/\sqrt2$ from the cubic neutrino Yukawa. A small-mixing rotation can feed $\lambda'$ and $\lambda$ proportional to $\epsilon_iY_{d,e}/\mu$. Direct and rotated terms, soft bilinear misalignment, scalar mixing and the normalized $N$ direction are open. The tree rank bound from the published Leray placement does not align the soft eigenvector. [BHOP Yukawas](https://www.alphaxiv.org/abs/hep-th/0601204) · [Bilinear RPV](https://www.alphaxiv.org/abs/1503.01473)
- **BHOP D5.** $QQQL$ and $u^cu^cd^ce^c$ are neutral before a VEV. Their coefficient needs both vertices of the inverse triplet mass matrix, higher contact terms and possible VEV supplements. With no triplet zero modes the massive triplet sum remains. For the other spurions in the inventory, holomorphic $QQQH_d$ would need negative B−L charge unavailable from $N$ alone, while nonholomorphic $QQd^{c\dagger}$ can use $N^\dagger$. This distinction leaves higher-order SUSY-breaking contributions open.
- **BHOP D6.** $X,Y$ have no gauge zero modes. The two conjugate $(6Y,3(B-L))=(\pm5,\pm2)$ broken adjoint sectors and the other broken $D_5$ roots have character-resolved multiplicities in the results. Exchange needs normalized light-to-heavy overlaps or the matched massive-vector Green function. The inventory includes the four SM BNV chiralities, sterile-neutrino operator structures that feed the rate through mixing, and RPV squark exchange. $B-L$ diagonal exchange by itself conserves perturbative baryon number. UV contact coefficients enter the same basis.
- **22B.** m2, m4, m5 and BCL-V0 allow trilinears in the full lattice but none with only their marked holomorphic VEV insertions. m5 permits one bilinear charge class at one insertion. m7 permits at least one charge class of each trilinear without insertions. m8's $\mathbb Z_3$ forbids all three trilinears and both quark Yukawa matrices. It allows $LH_u$, both principal D5 families and some D6 structures. BCL-NA's common-center $\mathbb Z_5$ gives no parity. Its shared down-Yukawa and D5 charges and conditional $Y_d\sim10^{-10}$ proxy cap are prior evidence. Direct monad C2 remains OPEN and BCL-NA is outside the M02 verdict set.

**OPEN, dressing.** At equal sfermion and ino masses the per-contraction wino coefficient multiplying a D5 tensor is $g_2^2/(32\pi^2M_S)$. With separate masses, the loop weights the two chiral vertices by
$$
f(M,m_1,m_2)=\frac{M}{m_1^2-m_2^2}\left[
\frac{m_1^2\ln(m_1^2/M^2)}{m_1^2-M^2}-
\frac{m_2^2\ln(m_2^2/M^2)}{m_2^2-M^2}\right].
$$
Higgsino terms use Yukawa vertices and chirality and flavor rotations. A degenerate $y_ty_b$ prefactor is output as sensitivity only. The single-product RPV benchmark uses one right-handed down-squark contraction. For example, a strange squark connects $\lambda''_{112}$ with $\lambda'_{112}$ in an electron projection or with $\lambda'_{i22}$ in a neutrino projection before deriving the true flavor rotations. Two $udd$ couplings can also source six-quark $\Delta B=2$ operators with Majorana gaugino exchange, scaling as $g_3^2(\lambda'')^2/(M_3m_{\tilde q}^4)$ before flavor and hadronic matching. Neutron–antineutron oscillation remains open.

**VERIFIED_PASS for experimental inputs and numerical targets.** At 2 GeV the amplitude is $\sum_I C_I W_{0,I}$ for each helicity or neutrino mass eigenstate. The width multiplies the sum of their independent squared amplitudes by $m_p(1-m_M^2/m_p^2)^2/(32\pi)$ in the negligible-lepton-mass limit. The RBC/UKQCD-associated continuum $\overline{\rm MS}$ lattice inputs are from Table IV. For $\pi^0$ the mixed chirality central magnitude is $0.159/\sqrt2$ GeV² by isospin. For $K^+$ the $(ud)s$, $(us)d$ and $(ds)u$ terms can interfere. Single-component diagnostics use the absolute central form factor plus the three errors combined in quadrature. The published Super-K 90% bounds are $2.4\times10^{34}$ yr and $5.9\times10^{33}$ yr, respectively. The 365 kt-year preliminary collaboration update gives $8.2\times10^{33}$ yr for the same kaon mode, used as a separate stronger screen. [Lattice form factors](https://www.alphaxiv.org/abs/2111.01608) · [Super-K electron mode](https://www.alphaxiv.org/abs/2010.16098) · [Super-K kaon publication](https://www.alphaxiv.org/abs/1408.1195) · [Super-K kaon update](https://zenodo.org/records/4007771/files/Akira_Takenaka.nuphys2019proc.pdf#page=7)

**OPEN, isolated numerical amplitudes.** The diagnostics use leading gauge-diagonal SMEFT running for $duq\ell$ and leading LEFT QCD through bottom and charm thresholds to 2 GeV. The enhancement is 2.19–2.41 in the M02 proxy. The $qqq\ell$ gauge equation gives mixed and symmetric eigencomponents. Its symmetric enhancement supplies an upper running reference for the illustrative $qqq\ell$ unit contraction, with no claim that a physical triplet matches onto that component. Full chirality mixing, high-scale flavor and finite thresholds must be included for the physical amplitudes. [Leading SMEFT running](https://www.alphaxiv.org/abs/1405.0486) · [Higher-order SMEFT](https://www.alphaxiv.org/abs/2510.08682) · [LEFT running](https://www.alphaxiv.org/abs/2505.03871)

| Isolated projection | $p\to e^+\pi^0$ | $p\to\bar\nu K^+$ |
|---|---:|---:|
| Required single $|C_6(2\,\mathrm{GeV})|$ below, GeV$^{-2}$ | $7.17\times10^{-32}$ | $1.78\times10^{-31}$ |
| Maximum single $|\lambda'\lambda''|$ at $10^{10}$ GeV | $3.28\times10^{-12}$ | $8.16\times10^{-12}$ |
| Maximum single $|\lambda'\lambda''|$ at $10^{12}$ GeV | $2.98\times10^{-8}$ | $7.41\times10^{-8}$ |
| Direct/direct BHOP lower envelope, string diagnostic cutoff | $1.95\times10^{40}$ yr | $4.12\times10^{40}$ yr |
| Direct/direct BHOP lower envelope, reduced Planck cutoff | $3.49\times10^{43}$ yr | $7.38\times10^{43}$ yr |
| Single D5 wino stress at $M_S=10^{11}$ GeV, string diagnostic cutoff | $1.57\times10^{33}$ yr | $3.80\times10^{33}$ yr |
| Same single D5 wino stress, reduced Planck cutoff | $6.63\times10^{34}$ yr | $1.61\times10^{35}$ yr |
| Physical combined lower envelope | OPEN | OPEN |

The direct/direct benchmark takes $v_N=M_S$ and one $N$ insertion at each vertex. Each UV prefactor ranges from $1/3$ to 3 in magnitude with arbitrary phase, giving a maximum $9/(2M_*^2)$ for the single coefficient at matching and the smallest lifetime at the high end of the gauge-running range. The D5 reference uses one projected $|c_5|\le3$ and one wino contraction. These ranges are for isolated sensitivity calculations. Adding the bilinear changes the first benchmark. At the lower M02 endpoint and string cutoff, for example, saturating the illustrative $\lambda''$ would require the electron-mode $\lambda'$ projection below $5.70\times10^{-5}$. No such projection bound follows from the sheets. The numerical envelopes do not constrain the sum of all amplitude sources.

## 5–6. Other consequences and Link 4

**OPEN.** LSP stability has no matter-parity protection once RPV is realized. A gravitino or moduli abundance and decay calculation needs their masses, interactions and reheating inputs. A high-scale $Z'$ is short range and outside the long-range MICROSCOPE interpretation. In BHOP the VEV mixes one $N^c$ direction with the $B-L$ gaugino. The $NN$ term has $3(B-L)=+6$ and no source from the $N$-only holomorphic series. Determining the seesaw and complete light neutrino spectrum still needs the Majorana and neutralino mixing matrices. The Higgs hierarchy gives $m_h^2/M_S^2\sim1.6\times10^{-16}$ to $1.6\times10^{-20}$ in the frozen band.

**OPEN.** Hyper-K's one-tank ten-year design reaches $7.8\times10^{34}$ and $3.2\times10^{34}$ yr at 90% CL for the pion and kaon modes, and $6.3\times10^{34}$ and $2.0\times10^{34}$ yr at $3\sigma$ discovery. DUNE projects a $1.3\times10^{34}$ yr 90% CL kaon limit at 400 kt-year assuming no candidate events. The 4D-GUT all-heavy example is excluded already. The split pion benchmark is at least 40 times past the Hyper-K $3\sigma$ discovery reach. Some projected D5 stress points straddle published sensitivity, but none comes from a physical sheet. No derived partial-lifetime upper bound, and no null exclusion power at $>5\sigma$, can be assigned to a target. A 90% CL null reach and median $3\sigma$ discovery are distinct metrics. This track adds zero conditional-falsifier slots. [Hyper-K Tables XLVIII–XLIX](https://www.alphaxiv.org/abs/1805.04163) · [DUNE Technical Design Report Vol. II](https://www.alphaxiv.org/abs/2002.03005)

## 7. Verdict and recommendation

| Target | C2 | C3 information | Strict tier A | M02 |
|---|---|---|---|---|
| BHOP | CONDITIONAL | Published tree rank $\le2$ | FAIL | M02-CONDITIONAL |
| m2 | CONDITIONAL | Charge support leaves rank open | FAIL | M02-CONDITIONAL |
| m4 | CONDITIONAL | Charge support leaves rank open | FAIL | M02-CONDITIONAL |
| m5 | CONDITIONAL | Charge support leaves rank open | FAIL | M02-CONDITIONAL |
| m7 | CONDITIONAL | Charge support leaves rank open | FAIL | M02-CONDITIONAL |
| m8 | CONDITIONAL | FAIL on marked $\mathbb Z_3$ support | FAIL | M02-CONDITIONAL |
| BCL-V0 | CONDITIONAL | Charge support leaves rank open | FAIL | M02-CONDITIONAL |

**MAJOR, exact for the m8 support.** The M02 label describes its missing C4 calculations and leaves its separate C3 failure in force. The two archived comparators m1 and BCL-NA do not receive M02 grades.

**Recommend HOLD.** The thresholds and lifetime targets quantify the remaining tests for **Core Link 3, C4 M02**. Neither that gate nor **Core Link 4, Gate 5** passes. The single next computation is the BHOP marked $LH_uN$ holomorphic product on the candidate $N$ directions, up to 2 local CPU core-hours for a finite linear-algebra pilot after a marked extension is supplied. Canonical normalization and soft-direction selection would follow. This addresses the bilinear bottleneck without a rank-three search. Other missing computations and cost estimates appear in [the handoff](wave24_handoff.json).

## Reproduction

Run **python3 reproduce.py --figures** with numpy, scipy, sympy and matplotlib, plus the brief's thread and bytecode environment. Run **pytest -p no:cacheprovider -W error -v** for verification. The [Lean certificate](Certificates.lean) covers integer charge sums, the mixed trace, level normalization, the rational MSSM $b_1,B_{11}$ and relative threshold slopes, the DR correction ratios and the m8 residues. It formalizes discrete arithmetic only. Three live mutations change a charge, a Dynkin index and a threshold entry. Figure markers give the three calculated scales, with straight lines to guide the eye. Lattice uncertainties are included in the projected targets through the one-error form-factor choice.

![Required relative thresholds and projected RPV product targets](figures/m02_diagnostics.png)

## Honest Open Limits

Every physical extra-vector, singlet, ino, sfermion, KK and hidden threshold still needs a mass calculation. BHOP's soft sneutrino direction and each 22B deformed light-field basis need validation with the rest of the broken-phase scalar spectrum. The Higgs window applies to the stated EFT diagnostic. The required string offsets are extrapolations from the visible sector at a fixed benchmark coupling. The physical triplet, broken-gauge and UV contact Green functions and neutralino/lepton alignment are missing. No physical combined lifetime interval or $>5\sigma$ falsifier has been established. C1 was outside scope.
