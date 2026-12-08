# Methods and reproduction

## Evidence and computational scope

The baseline is 1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb. Branch research/wave30-N3-compact-b3-eq-2-g2-existence-2026-12-06 starts from this exact commit. Each quarantine ancestry query returned 1. Task 0 froze the three gate files at cab1aabf before numerical calculations. The inputs retain a byte-exact copy of each audited Wave 25 handoff and the extracted N3 witness, with source hashes for W28-A and W29. The full W28-A and Route II reports were consulted alongside their numerical and witness records. W28-A's Link 1 pillar was outside the permitted evidence set. No remote or tracked compute was used.

Literature retrieval used alphaXiv discovery and PDF page queries, with Oxford-hosted copies of Joyce I and II and Joyce's author summary of the 2000 monograph. The full monograph was unavailable through this route. The topology audit covers specified theorem families, representative later constructions and explicit counterexamples to inherited floors. A quantitative survey of every possible resolution and matching is open. The exact formulas in a theorem's hypotheses have greater scope than their tabulated examples. Papers with unrelated identifiers are identified in the report. Experimental cuts are sourced to their published analyses or explicitly identified projections or inherited benchmarks.

## Reduced SUGRA calculation

Set \(M_P=1\). The two-derivative ansätze take \(W=A_1\Phi^{-2/P}\exp(2\pi i f/P)-A_2\exp(2\pi i f/Q)\) at the anti-aligned phase choice, with \(f=z_1+z_2\) and \(z_i=t_i+i s_i\). Let \(x=s_1+s_2\), \(r=s_1/x\), and \(V_7=x^{7/3}C(r)\). The volume choices are the democratic monomial and the three-term non-diagonal Eq. (147) of Acharya–Bobkov. On a branch with \(C'(r)=0\), the angular Kähler derivative and mixed radial-angular metric vanish. The angular derivative of the radial F-term potential vanishes there because the radial metric entries and \(K\) depend on \(C(r)\), whose first derivative vanishes. The angular metric is nonsingular for these charts. The radial and meson stationary equations use the exact analytic reduction on this branch.

With raw meson \(u=\Re\Phi\), \(\rho=u^2/V_7\), and \(h(\rho)=\rho+c_4\rho^2\), take \(K=-3\log(4\pi^{1/3}V_7)+h(\rho)\). In the coordinates \((f,\Phi)\), the Kähler metric entries have the real values \(a,c\) on the diagonal and \(i b,-i b\) off diagonal. For \(p=7/3\) and \(H=h'+\rho h''\),
\[
 a=\frac{7+p\rho h'+p^2\rho H}{4x^2},\qquad
 b=\frac{p\rho H}{2xu},\qquad
 c=\frac{\rho H}{u^2}.
\]
Compute \(D_fW=i d_1\), \(D_\Phi W=d_2\) on the real slice. The contraction is \((cd_1^2-2bd_1d_2+ad_2^2)/(ac-b^2)\). The solve uses \(x,\rho,\log(A_2/A_1)\) for tuning and follows the result at fixed prefactor with \(c_4\) steps of 0.005. W28-A's rounded stationary data seed the tuned branch. The first independent Newton seed away from that branch failed, and a direct jump to \(c_4=0.05\) also failed. Continuation resolves both requested correction points. All nine exported states have normalized gradient infinity norm below \(10^{-90}\) and a positive reduced Hessian. The meson screen uses the benchmark convention \(\sqrt{\rho}\); higher terms in the physical Kähler metric can alter the nonlinear canonical distance. The positive reduced Hessian is a two-coordinate check. The exact shift argument covers the flat modes of the complete real Hessian. No full numerical Hessian or interval enclosure of the solutions is asserted.

### An exact local F-term control

For \(K=-3\log V_7\), Euler homogeneity implies \(s^iK_i^{\rm real}=-7\) and \(K_{ij}^{\rm real}s^j=-K_i^{\rm real}\), yielding \(K_iK^{i\bar j}K_{\bar j}=7\). The radial complex section has curvature \(2/7\) since its induced metric is proportional to \(1/(\operatorname{Im}z)^2\) with logarithmic coefficient 7, and its normal second fundamental form vanishes by homogeneity. For F-only breaking, \(R(f)<2/[3(1+\gamma)]\), with \(\gamma=V/(3m_{3/2}^2)\), is a necessary stability condition for the normalized Goldstino direction. Radial breaking passes the curvature test for \(0<\gamma<4/3\).

One can prove local existence with free holomorphic derivatives. Take the separable \(V_7=(s_1s_2)^{7/6}\), at \(s_1=s_2=S\gg1\). Its metric is a product with \(R_{1\bar1 1\bar1}=R_{2\bar2 2\bar2}=4/7\) in a unitary normal frame and vanishing mixed curvature. In Kähler gauge \(K=0\) at the point, write \(w=W>0\), \(F_i=D_iW\), \(Z_{ij}=D_iD_jW\), and \(U_{ijk}=D_iD_jD_kW\). Prescribe real jets
\[
 F=(f,0),\quad f^2=13w^2/4,\qquad
 Z_{11}=2w,\quad Z_{12}=Z_{22}=0,\qquad
 U_{ij1}=wZ_{ij}/f.
\]
Symmetrize \(U\) and take \(U_{222}=0\). The stationary equation is \(Z_{ij}\bar F^j-2\bar wF_i=0\), and \(V=f^2-3w^2=w^2/4>0\). The holomorphic Hessian block \(U_{ijk}\bar F^k-\bar w Z_{ij}\) vanishes. The Hermitian block has diagonal entries \(2w^2-(4/7)f^2=w^2/7\) and \(f^2-2w^2=5w^2/4\), with off-diagonal zero. This gives a strictly positive four-real-field Hessian. Specifying each successive covariant jet fixes a holomorphic Taylor coefficient through cubic order, so such a local \(W\) exists. \(S\) can be arbitrarily large in the formal chart. This is a formal existence proof in the effective theory. Arbitrary Taylor coefficients are not furnished by compact geometry. In particular they can break both shifts and cannot arise from only the two proportional condensates. No particle spectrum, abundance, coupling, or microscopic claim is assigned to this proof. [Covi et al., §2](https://arxiv.org/abs/0812.3864).

## Widths and thresholds

For the dark-radiation check we use the W28-A expression \( (43/49)(n-2)/(1+c/(n-1))\) with \(c=6/7\) and \(9/7\). For integer \(n\ge3\), the numerator grows and the denominator decreases. Both choices give at least \(0.53416\) at \(n=3\). More loosely, \(1+c/(n-1)\le23/14<8/7\cdot2=16/7\), so \((43/49)(n-2)\,7/16\) is a conservative lower bound. Cross-multiplication for the conservative bound uses \(30100(n-2)>17\cdot49\cdot16\). The non-diagonal cubic is the single light axion direction orthogonal to the hidden period covector, normalized with \(\tfrac12\partial_s^2K\). Its derivative, the visible \(f_{\mathrm{vis}}=z_1\) amplitude, and low-temperature factor \(43/7\) reproduce the predecessor's single-channel check. Including additional open channels or a different light direction can change the branching fraction.

For the proton calculation we use \(E=(C/2)L^{2/3}\alpha^{-1/3}\) and the inherited lifetime \(5\times10^{35}\ {\rm yr}/(0.8E^2+0.2)\) from the W28-A benchmark. The coefficient \(0.8\), baseline rate, and light-matter localization are model inputs. For BBN we assume immediate conversion of dominant visible energy using \(T=(90/(\pi^2g_*))^{1/4}\sqrt{\Gamma M_P}\), with \(\Gamma=D_{\rm vis} m^3/M_P^2\) in the visible-dominated limit. For a nontrivial visible branching fraction use \(\sqrt{\Gamma_{\rm tot}M_P}\,{\rm Br}_{\rm vis}^{1/4}\) in the instantaneous approximation. The BHSR prior calculation is exact rational arithmetic and inherits a stipulated log-uniform independent population. No likelihood is assigned to the unresolved axion masses.

## Reproduction and verification

Python 3.13, mpmath 1.3.0, pytest 8.4.2, Matplotlib 3.10.6, Pillow 11.3.0, Lean 4.36.0, Arial regular and Poppler's pdffonts were used. Set N3_ARIAL_TTF if Arial lives outside the script's system font locations. N3_LEAN points to the executable from the pinned Lean toolchain. Use the tracked experiment folder or the standalone artifact directory.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 MPLBACKEND=Agg
export N3_LEAN="$HOME/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
nice -n 19 python3 reproduce.py
nice -n 19 python3 reproduce.py --check
nice -n 19 python3 -m pytest -p no:cacheprovider -W error
pdffonts figures/racetrack_sensitivity.pdf
~~~

The check regenerates and byte-compares all five numerical, kernel, font and figure outputs in a temporary directory. JSON rejects duplicate keys and non-RFC numeric constants, and serialization rejects nonfinite numbers. Lean has no explicit imports and uses the implicit bundled Init. Its ten declarations certify arithmetic consequences and identities. The compiler checks the axiom list, and eight live altered propositions fail in Lean. The mathematical input about geometric matchings and supergravity remains documented separately. The figure is rendered at 300 dpi, with one embedded ArialMT font in its PDF.
