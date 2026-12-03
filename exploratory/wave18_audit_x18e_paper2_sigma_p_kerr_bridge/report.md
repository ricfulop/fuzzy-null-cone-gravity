# X18E audit of the Paper II Kerr bridge

**SCOPE-CHANGED.** The published probe–pair model gives a degenerate go on the dissipative coefficient and fails the uniform Kerr gain screen. Its support theorem does not extend to the first interacting particle-number layer. The pre-registered criterion is **not decidable** for a physical interacting port. **HOLD** the broader line on a matched, renormalized rotating-frame response, and retire the specific 18E lossless candidate. This is a recommendation. Echoes remain conditional phenomenology under O33.

## Claim-by-claim audit

| 18E claim | Severity | Audit finding |
|---|---|---|
| F1 / T1 benchmark | VERIFIED_PASS | 2,497 states and independent norms 0.1604771169 / 0.1321015675 / 0.0252588584 at $B=6/14/24$. Missed shifts 0.1586897313 / 0.1304164396 at $B=6/14$. The archived workflow reproduced its $1.21\times10^{-14}$ peak resolvent residual. |
| F2 / T3 structural support | MAJOR | Rigorous in the diagonal probe–pair model. A nonzero, probe-visible pair–triple coupling moves a pole below its bare threshold. The fixed-$g$ lift has no uniform lower edge as the extended cutoff is removed. |
| F3 three-way check | VERIFIED_PASS | The clean replay of sparse LU, Lanczos and pole sums gave a maximum relative discrepancy of $4.714\times10^{-14}$. The new SymPy pole sum gives the published numbers independently. The new lift was also checked against a direct diagonalization. |
| F4 / T4 Kerr scale | VERIFIED_PASS | $\log_{10}s=80.556,80.936$. The chosen frequency maps and sufficient $Q_c$ bounds reproduce. Paper II leaves the choice of frequency map open. The bounds describe the bare gap. |
| F5 passivity and Cayley | VERIFIED_PASS | The stipulated positive constant times $i\Sigma_P$ is positive-real in the upper half-plane. The lossless and classical null cases follow algebraically. Port normalization, paired reality and a reactive subtraction require matching data. |
| F6 / T5 degeneracy | MAJOR | The scalar formal dissipative zero is cutoff independent on separated compact bands in the star model. A sufficient $Q_c$ is not a unique physical step, and the projected coefficient and complex wall remain undecided for the interacting bridge. |
| M1 / T6 gain screen | VERIFIED_PASS | Six of six pinned sampled gains exceed unity. A lossless wall inherits the barrier gains and fails the screen. |
| M2 reactive drift | MAJOR | The uncapped sum and reactive drift reproduce. The reported exponents are finite-range fits. There is no Paper II counterterm or regulator-removal prescription for the port. |
| m1 proposition | MINOR | The resolvent is Proposition 2. Proposition 1 is the constraint reduction. |
| m2 caps | MINOR | The verification j and k caps are essential for the published state count and absent from the manuscript's benchmark description. |
| m3 finite width and cutoff order | MINOR | At fixed rank and nonzero Lorentz width the uncapped tail diverges logarithmically for fixed $g>0$. Taking zero width first gives exactly zero on the separated pair-model band. |
| m4 above-edge density | MINOR | A finite pure-point measure gives width-dependent smoothing. Window overlap with the interval above the edge need not include a pole. |
| O1 / T2 cubic normalization | OPEN | Under the single-scale identification, $g=c_g\,4\sqrt{2}\pi/\sqrt{s}$. The finite toy uses $g=0.08$. Paper II has not matched $c_g$ to the Kerr port or controlled cutoff-dependent vertex renormalization. |
| O2 retained KMS | OPEN | A finite Gibbs response exists for a chosen generator and force. Differences between retained energies can give port weight. The matched operator, generator and limiting linewidth remain open. |
| O3 reactive subtraction | OPEN | The complex wall requires a response subtraction and a matching condition. The reactive drift already obstructs convergence of the raw self-energy. |
| O4 time map | OPEN | None of the four tested maps is obtained by identifying the Paper II Hamiltonian with Kerr time. |
| O5 port normalization | OPEN | The toy's zero set survives multiplication by a finite positive constant. There is no normalized map from the microscopic response to the spin-2 flux port. |
| H1 replay and handoff | MINOR | All three requested numerical JSON mutations are rejected after resealing the digest. A mutated top-level operational instruction passes the original assertion. The audit handoff test checks every serialized field. |

**Tally** · 0 CRITICAL · 3 MAJOR · 5 MINOR · 5 VERIFIED_PASS · 5 OPEN.

## 1. What the support theorem covers

**Certified.** Paper II defines the occupation-cost operator and a general finite Hermitian Feshbach identity. The verification script sets $H_0=\widehat Q_N$ on its diagnostic basis, including its scalar cost convention. The manuscript separately derives a reduced Bondi–Sachs kinetic operator and uses $1\leftrightarrow2$ for the finite example. The cost operator is never identified there with the physical corotating generator of an interacting Kerr patch. The displayed fuzzy contraction is scalar–shear–shear. The $F$ label in the numerical benchmark is a scalar focusing or constraint mode. A physical treatment would have to establish whether it is a propagating bath degree of freedom.

When the probe is retained and the parent contains only that probe and its labeled pairs, each excluded state has $E_q=\omega_F+\omega_Z>B$. In the adopted angular range $j\ge2$, the minima are $7/2$ and $3$, reached in allowed channels. The positive spectral measure of $\Sigma_P$ has support at bare pair energies above $B$ and at or above $6.5$. If $Q$ is empty the measure is zero. Lifting $j\le6$ and $k\le19$ preserves these statements within the same angular rule. Lorentz broadening gives an $O(\eta)$ tail at fixed cutoff. A compact kernel of half-width $h$ gives zero where the observation frequency plus $h$ is below the edge.

For a finite interacting parent with $H_0=\widehat Q_N$, a sufficient lower bound is

$$
\lambda_{\min}(QHQ)\ge\min\operatorname{spec}(QH_0Q)-|g|\,\|Q\widehat V_3Q\|.
$$

The norm in 18E M2 is $\|PHQ\|$ in the probe–pair truncation and cannot be substituted for $\|Q\widehat V_3Q\|$.

### Bosonic extension by one number layer

The audit uses the minimal Hermitian lift of the measured probe amplitudes $v_{ab}$,

$$
V=\sum_{a,b}v_{ab}\,a^\dagger_{F,a}a^\dagger_{Z,b}a_{Z,p}+{\rm h.c.},\qquad p=(j,k)=(2,1).
$$

This rule reproduces the probe-to-pair matrix elements including the published absolute-value convention. It acts on the probe, one-shear pairs and one-shear triples. The triple created from $F_i Z_p$ is $F_iF_aZ_b$. Its amplitude uses $\sqrt{1+\delta_{ia}}$ for identical scalars and each triple is counted once. The extension retains the benchmark's choice of free energy. The star benchmark gives no entries with another annihilated shear and supplies no physical gauge reduction or canonical field matching.

**Certified counterexample.** At $B=6$, an excluded pair $F(2,2)Z_p$ has energy $6.5$, and the excluded triple with two copies of $F(2,2)$ and the probe has energy $10$. Their $2\times2$ principal block has lower eigenvalue strictly below $6.5$ for every $g\ne0$ since the $j=2,2$ probe vertex is nonzero. In the lifted model, a sign flip on the triples makes off-diagonal entries nonpositive. The ground vector of a connected block has a positive pair component and couples to the retained probe. The numerical residue tests visibility directly.

**Certified cutoff obstruction within this lift.** At any finite $B\ge3$, choose one $F_iZ_p$ of cost $e>B$ and retain it and its triples with created modes $F(2,k_1)$ and $Z(2,k_2)$ in the variational subspace. The $j=2,2$ vertex is nonzero at rank 32 and its radial factor stays bounded below as $k_1,k_2$ grow. For fixed test energy $z$ below $e$ and the triple energies, the principal star's Schur value is

$$
e-z-g^2\sum_{k_1,k_2}\frac{|v_{(2,k_1),(2,k_2)}|^2}{e_{i;k_1,k_2}-z}.
$$

Taking both radial indices between $K$ and $2K$ bounds the sum below by a positive constant times $K$. As $B_{\rm ext}\to\infty$ at fixed $B,N=32$ and fixed nonzero $g$, the expression eventually becomes negative for any such $z$. By the variational principle the bottom of $QHQ$ tends to $-\infty$ in this unrenormalized lift. This removes a uniform gap guarantee. It gives no continuum density or physical order of limits.

**Numerical.** Triple elimination gives $D_2-z-g^2T(D_3-z)^{-1}T^\top$. Its lowest root below the first connected triple plus the uncoupled energies determine the total lower edge. Inertia counts bound the number of potential lines in a frequency band. Probe residues from the reconstructed eigenvectors measure only the probe entry. See [independent results](audit_results.json).

At $N=32$, $g=0.08$ and with the uncapped angular and radial rule, the lower $QHQ$ edges are

| $B$ | $B_{\rm ext}=26$ | 40 | 60 | 80 | Edge at 80 minus highest geometric carrier frequency |
|---:|---:|---:|---:|---:|---:|
| 6 | 6.376810 | 6.083434 | 5.378382 | 4.359616 | −9.978826 |
| 14 | 14.016667 | 14.016667 | 13.464306 | 12.565536 | −1.772907 |
| 24 | 24.004329 | 24.004329 | 23.663249 | 22.920794 | +8.582352 |

The highest tested geometric carrier frequency is 14.338442. The union envelope of the signed geometric gain bands has upper endpoint 3. At $B_{\rm ext}\le80$, there are zero spectral values in that gain envelope at $g=0.08$ across all three budgets. At $B=6$, the lower edge crosses below the bare pair edge and the bare budget. The $B_{\rm ext}=80$ pole at 4.359616 has probe residue $5.2530\times10^{-4}$ and lies in the GW150914 $(2,2)$ modular signed echo band. At $B=14$ the cutoff-80 pole lies below the bare budget as well. The $B=24$ low edge at that cutoff lies above the entire geometric carrier envelope, although it has already moved below its bare budget. The inertia counts and residues are separate because some states can be dark to the probe.

At $B=6,B_{\rm ext}=80$, the lowest edges at $g=0,0.04,0.08,0.16,0.32$ are 6.500000, 5.944915, 4.359616, −1.146693 and −17.152996. At the freely chosen $g=0.11830324$, a probe-bright pole is at 2.0467103 within the actual GW150914 $(2,2)$ modular carrier gain interval $(1.093421,3)$. Its residue is $1.20143\times10^{-3}$. This is a finite spectral line, not an Ohmic or Drude coefficient. The 150-dimensional explicit matrix at $B_{\rm ext}=14$ agrees with the Schur edge to $5.17\times10^{-13}$ and with the probe residue to $2.72\times10^{-18}$.

At the published coupling $g=0.08$ and $B=6$, an independent summation of the triple Schur terms gives a probe-bright edge of **2.73972635** at $B_{\rm ext}=104$ and **2.14092567** at 112. Both lie in the same signed gain interval $(1.093421,3)$ using the carrier convention. Their residues are $5.21252\times10^{-4}$ and $5.19895\times10^{-4}$. This crossing needs no coupling tuning. The independent sum and explicit sparse graph agree on the edge to $1.8\times10^{-15}$ and the probe residue to $6.1\times10^{-18}$ at cutoff 26. The finite cutoffs and the carrier-frequency identification remain choices of the diagnostic.

## 2. Kerr scale and gain

Use $k_{\ell m}=\omega-m\Omega_H$ and frequency units of $M^{-1}$. The entropy uses the horizon areal radius and source-frame mass. With $M=1$, $r_\pm=1\pm\sqrt{1-a^2}$, $R_A^2=r_+^2+a^2$ and $\kappa_H=(r_+-r_-)/(2R_A^2)=2\pi T_H$. The geometric scales are $r_+$, $R_A$ and $1/\kappa_H$. Near a nonextremal horizon the corotating lapse is $\kappa_H\rho$ to leading order in proper distance $\rho$. Assuming $\rho=\ell_P$ and local cost time $R_A$ gives the fourth scale $(R_A/\ell_P)/\kappa_H$. The proper distance and local time are added assumptions. [Kerr horizon response](https://www.alphaxiv.org/pdf/2611.05054v1). [Kerr redshift calculation](https://www.alphaxiv.org/pdf/2509.08441v1).

| Source-frame remnant | $\log_{10}s$ | $g/c_g$ | Sampled $b_{22}$ / $b_{21}$ / $b_{33}$ |
|---|---:|---:|---|
| GW150914 | 80.556 | $9.37\times10^{-40}$ | 1.001174444 / 1.000002537 / 1.000020867 |
| GW190519_153544 | 80.936 | $6.05\times10^{-40}$ | 1.005314205 / 1.000006328 / 1.000161897 |

The maximum geometric $|\nu|$ is about 11.34 and the maximum stress $|\nu|$ about $1.9\times10^{41}$. Maximizing $(3+|\nu|_{\max})/s$ gives **$Q_c=3.7439282\times10^{-80}$** geometrically and **$3.1154128\times10^{-40}$** with the stress map. Both are sufficient conditions, obtained from GW150914 $(2,1)$ with the stated echo window. On the actual signed superradiant band, $k_{\ell m}<0$ and $z=3+\lambda k_{\ell m}\le3$, or $z=\lambda k_{\ell m}\le0$. For positive $\lambda$, the bare pair gap thus protects the gain band once the probe is retained, independently of $Q_c$. This conclusion also holds across the quoted critical-spin bracket, which describes a different local mode count. The modular scale is nonuniform as $a\to1$.

For fixed non-tiny $Q_*$, the occupation-budget projector is effectively the identity on free states at the mapped Kerr port scales. **The projector does not act at those port frequencies in the bare cost model.** This empties a direct cutoff-as-wall argument. It leaves open virtual corrections and differences between retained energies. A uniform relative bound $\|g QVQ\|\le cB$ with $c<1$ would protect the band at large $s$ but has not been derived. At fixed rank in the minimal lift the squared coupling row norm is $O(B_{\rm ext}^2)$ and each triple column has at most two nonzeros. Thus $\|T\|=O(B_{\rm ext})$ at fixed rank. Sending $s$ large with bounded $B_{\rm ext}/B$, bounded $c_g$ and fixed rank suppresses the relative edge correction. This differs from fixed-$s$ cutoff removal and provides no bound for growing rank.

Local Planck time is also dimensionally possible. At a Planck-distance wall it gives $\lambda\sim1/\kappa_H$, because the local time and lapse cancel the large conversion factor. A scale of order $sQ_*/|k|$ in $M$ units would reach the cutoff. For $Q_*$ of order unity this exceeds all tested maps by many orders. In the same proper-distance model it would require $\rho$ of order $R_A/s$, up to spin and frequency factors. Paper II supplies neither that scale nor a physical time map that rules it out.

For fixed $c>0$, $Z=ic\Sigma_P$ has $\operatorname{Re} Z\ge0$ in the upper half-plane. The Cayley wall has unit modulus on the gap, independent of reactive phase. Therefore the sampled maxima $\sup |L|=b$ all exceed unity and the Ohmic window excludes $\gamma=0$. The minimum constant ranges from $1.2683\times10^{-6}$ to $2.6501\times10^{-3}$. We independently remaximized the $(2,2)$ archived grids and read the $(2,1)$ and $(3,3)$ gains from 17E. The $(2,2)$ lossless rows are flagged in the frozen bank at 37eb226. The screen failure does not settle fixed-radius instability. The classical $Z=1$ yields $R=0$ and zero loop gain. The bank retains 64 conditional injections, 16 separate thermal entries, 8 null controls and 24 exclusions.

## 3. Uncapped reactive part and limit order

**Numerical.** The clean target replay fits slopes 2.9883, 2.0113 and 1.0947 for the excluded weight sum, $|\operatorname{Re}\Sigma_P(E_0)|$, and the small-width Lorentzian coefficient, respectively, on its high-cutoff interval. The independent rank-32 results are in [audit results](audit_results.json). At $B=6$ the raw real shift grows in magnitude from 0.179 at $B_{\rm ext}=26$ to about 9.42 at 160.

**Certified fixed-rank asymptotics in the pair model.** With at least one nonzero angular channel and no radial cap, grouping terms by $k_1+k_2$ gives $\Theta(B_{\rm ext}^2)$ for the weight sum, $\Theta(B_{\rm ext})$ for the magnitude of the low-frequency real shift and $\Theta(\log B_{\rm ext})$ for the small-width Lorentzian coefficient. The weights become bounded above and below by constants for large radial indices in a nonzero channel. The fitted powers are pre-asymptotic. At fixed nonzero width the remote Lorentzian tail diverges logarithmically. Taking the width to zero first gives zero on a separated band. Compact test functions supported inside the gap see zero at every cutoff despite the divergent real part. The normalized complex response requires an ultraviolet prescription.

## 4. Finite-temperature route and decision

A finite retained sector with a self-adjoint stationary generator $K_P$ supports the Gibbs state $e^{-\beta K_P}/\operatorname{Tr}(e^{-\beta K_P})$. The Lehmann measure of a force has weights $(p_n-p_m)|F_{nm}|^2$ at differences $E_m-E_n$. A physical identification of $T_H$ requires $K_P$ and the port to have the same time normalization. In a rotating setting this means matching $H-\Omega_HJ$ or an already corotating generator. The benchmark furnishes neither this match nor a canonically normalized spin-2 force. A finite closed system gives atoms and a continuum or windowed response needs a separate limiting prescription.

**Computed kinematic example.** Take the retained vacuum and shear states $(j,k)=(2,1),(2,3)$ of costs $0,3,11/3$, with a unit-strength bilinear exchanging the shear states. All states fit at $B=6$. At $\beta_{\rm cost}=2\pi$ under the modular map, the positive line at cost frequency $2/3$ has Lehmann weight $(e^{-6\pi}-e^{-22\pi/3})/Z\simeq6.41\times10^{-9}$. The bilinear is a chosen force for this illustration. A physical force could have a zero or sizable matrix element. Vacuum-to-excited absorption carries no initial excited-state Boltzmann prefactor. Increasing $B$ far above the port scale does not erase retained low-energy differences.

**Inference.** The finite-temperature route can reopen the question in principle. It is a retained-sector dynamical mechanism with little direct leverage from the occupation cutoff if the relevant states are low-cost. The force, thermal weighting, multiplicity of transitioning states and spectral density must be computed before inferring a viable wall.

The literal go clause is met as **GO_DEGENERATE** for the real-axis dissipative zero of the diagonal model. The literal no-go clause concerns unfixed cutoff or budget dependence of $\gamma$ itself. Reactive divergence and gain failure do not establish that clause. The specific probe–pair candidate can still be retired because the signed gain band lies below its support and all six gains exceed unity. Neither clause is established for the interacting physical port.

The **single decisive Wave 19 computation** is the normalized Lehmann response of the constraint-reduced Bondi–Sachs spin-2 force with the corotating Hamiltonian, matched to a Kerr master field and a specified surface. Compute the signed-band windowed dissipative and subtracted reactive parts. Vary resolution and $(N,B=sQ_*,B_{\rm ext})$ at fixed matching and renormalization conditions. The canonical force and cubic normalization are part of that calculation. A regulator-stable, normalized passive response clearing the gain screen would reopen the route. A controlled zero throughout the gain band or unabsorbable budget or cutoff dependence would support retiring it.

**Gates.** Gate 4 gains a scoped spectral obstruction and a concrete response target. Gate 5 gets no injectable derived echo. O33 still places its falsifier weight on $w(z)$/BAO with the binding $A_L$ caveat. Neither gate closes.

## 5. Reproduction and hygiene

From the audit folder, export OMP_NUM_THREADS=2, OPENBLAS_NUM_THREADS=2, MKL_NUM_THREADS=2, TORCH_NUM_THREADS=4, ELAN_OFFLINE=1 and PYTHONDONTWRITEBYTECODE=1. Run python3 -B reproduce.py and then python3 -B -m pytest -p no:cacheprovider -W error -v. The numerical replay checks the one-minute load before each cutoff construction. Versions were Python 3.13.7, NumPy 2.3.3, SciPy 1.16.2, SymPy 1.14.0 and pytest 8.4.2.

The 47-file pinned archive matched its mirror byte for byte before the replay. Both histories descend from the pinned clean base and exclude all three quarantined commits. The archived replay completed all six steps in 153.2 s of execution plus load waits. Original pytest passed 38 with zero failed, skipped or warnings. Lean 4.36.0 compiled ten pure-Init lemmas with zero warnings and zero sorry. The axioms are propext, Classical.choice and Quot.sound. All six live Lean mutations were rejected. The formal scope is finite cost inequalities and conditional scalar support, positivity, Cayley and gain implications. The five original PDFs use ArialMT and Arial-BoldMT only. The five 300-dpi PNGs were visually inspected.

The three required handoff mutations were a 1% shift to geometric $Q_c$, the GW150914 $(2,2)$ sampled loop gain and the bare $B=6$ edge. The original live assertion rejected all three after recomputing the digest. It accepted replacing the top-level template instruction with an injection instruction. The audit suite passed 11 checks with zero failures, skips or warnings, including every serialized audit handoff field. See [replay evidence](replay_evidence.json) and [mutation runner](check_track_mutations.py). The five audited source PNGs are part of the original mirror. No additional audit figure was generated.

Use [wave19_handoff.json](wave19_handoff.json) and [audit_results.json](audit_results.json) for the handoff and [decisions.tsv](decisions.tsv) for methodological choices. [Provenance](provenance.md) identifies all inputs. Remote spend was zero. The commit is local, with no push or pull request.

## Honest Open Limits

- The audited projector is Paper II's occupation-budget regulator. There is no physical identification with Paper I's nonlinear regulator.
- The new lift preserves the measured probe couplings in a one-shear sector. It leaves the full constraint-reduced Hamiltonian, other angular and polarization channels and the physical status of the scalar unresolved.
- A bright finite pole at a free toy coupling and an unrenormalized fixed-coupling cutoff instability do not establish Kerr dissipation or the physical order of limits. The comparison requires a time, flux and surface match. No quantitative edge bound here is uniform in rank.
- The Gibbs example establishes a possible retained energy difference only. The physical state, force, linewidth, reactive subtraction and related renormalization conditions remain open.
- The barrier gains are sampled data with an independent remaximum for $(2,2)$. No new Teukolsky solve, echo search or fixed-radius pole count was performed.
