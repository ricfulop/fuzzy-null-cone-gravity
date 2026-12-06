# Wave 28 C verification

Track code is under the repository's exploratory directory for Wave 28 C. The first commit, $a86e2ebb4fb2d9f6be0e0a214d4cc43dc3b4e596$, freezes the decision logic, evidence requirements, tests, and all eight W26-1 SHA-256 digests taken from the Wave 27 3A provenance record. The experiment branch begins directly at $86058231da7fe02bdb454ce7ff76a36a8bbbe6a9$. Each of the three quarantine ancestry checks returned 1 at the original checkout and at the new branch point.

## Algebra and numerical checks

The spin projectors for conserved sources use $\theta_{\mu\nu}=\eta_{\mu\nu}-p_\mu p_\nu/p^2$, $P^{(0)}=\theta_{\mu\nu}\theta_{\rho\sigma}/3$, and $P^{(2)}=(\theta_{\mu\rho}\theta_{\nu\sigma}+\theta_{\mu\sigma}\theta_{\nu\rho})/2-P^{(0)}$. The quadratic kinetic factors are $s(1+2\beta_Cs/M_P^2)$ and $-2s(1-12\alpha s/M_P^2)$. They follow from the Einstein Hessian and $C^2=E_4+2R_{\mu\nu}^2-2R^2/3$, where $E_4$ is the Euler density. For example, on a transverse traceless perturbation $R_{\mu\nu}^{(1)}=-\Box h_{\mu\nu}/2$, giving the spin-2 factor. The curvature-squared scalar Hessian follows from $R^{(1)}=-\Box h$ on the transverse trace. The identity $1/[s(1-s/m^2)]=1/s-1/(s-m^2)$ fixes the relative residue. In the tree-level EFT extraction, $R=-T/M_P^2$ and $R_{\mu\nu}=(T_{\mu\nu}-g_{\mu\nu}T/2)/M_P^2$ may be substituted in higher-order operators up to first order using a field redefinition.

For the tanh model, roots of the inverse form factor solve $\cosh z+z\sinh z=0$. Put $u(x)=\cosh(zx)$ on $[0,1]$. It satisfies $u'(0)=0$ and $u'(1)+u(1)=0$. Integration by parts gives $-z^2=(\int_0^1|u'|^2+|u(1)|^2)/\int_0^1|u|^2>0$. On the imaginary axis, $y\tan y$ increases from zero to infinity on every positive bracket used. The derivative of $z(1+z\tanh z)$ at each root is $z^2-2$. The numerical check bisects the first six brackets with 55 working digits and records residuals.

For the cut kernel, $\operatorname{atanh}(z)/z=\int_0^1(1-z^2t^2)^{-1}\,dt$ on the sheet continued from the origin. For nonreal $w=z^2$, the imaginary part of the integral shares the strict sign of $\mathrm{Im}(w)$. For real $w<1$, the integrand is positive. The Taylor polynomials and the $[1/1]$ Padé were derived from this published example. The Padé numerator zero is at $w=105/53$ and its denominator zero at $w=5/3$. For Taylor orders 1, 2, 4 and 8, companion roots are checked by polynomial substitution and discretized argument-principle winding at radii 0.9, 1.2 and 5.0. Each count is stable from 2,048 to 8,192 nodes. The sampled windings serve as numerical corroboration.

For any nonconstant entire $H$, $e^{-H}$ is entire and zero-free. A globally polynomial-bounded entire function is a polynomial, and a zero-free polynomial is constant. Therefore this class of dressings is not globally polynomial bounded. Fixed-ray growth follows separately for the verified examples. With $p(z)=z^4$, $H(z)=\tfrac12\operatorname{Ein}(z^8)$, where $\operatorname{Ein}(w)=\int_0^w(1-e^{-t})\,dt/t$. On $z=r e^{i\pi/8}$, $\operatorname{Ein}(-r^8)=\gamma_E+\ln(r^8)-\operatorname{Ei}(r^8)$, which yields the reported out-of-cone growth. These are bare or model propagator checks. The linear-exponential scalar amplitudes give a separate explicit boundedness failure.

In the optimized-flow matter calculation, write $x=-\Lambda\ge0$. The $f_g/G$ shape is proportional to $(1+4x)/(1+2x)^2$. The $A_\lambda/G$ numerator is $165+488x+392x^2+32x^3$ with denominator $6\pi(3+10x+8x^2)^2$. Its derivative has numerator proportional to $-1836-7808x-11424x^2-5952x^3-256x^4$. This establishes the reported ranges. For the second regulator comparison, App. A of arXiv:2508.03563 gives a Litim maximum at regulator amplitude 1 and an exponential supremum at infinity in the fixed zero-cosmological-constant setting, with the positive prefactor $5/(3\pi)$ in gauge $\beta_h=0$. We evaluate the removable $a=1$ limits as $1/6$ and $1/2$ before that prefactor. The spectral values are selected trajectories from a different matter system, so the audit makes no common-trajectory fit across the three regulators.

The pinned evaluator is imported in an isolated interpreter from the original pinned directory. No file is copied into or edited inside that directory. Its loader checks the W1 and W2 certification statuses. The replay stores its responses verbatim, with missing inputs left absent. We separately calculate the exact analytic offsets $12c_1+c_0$ of the six scalar inequalities and five coupled inequalities. To verify $\ln(10^6)>12$, note that $3\ln 2\le\ln10$ and $\ln2>2(1/3+1/81)=56/81$. The finite inequalities use this conservative lower bound. The polynomial growth test uses phase angles where the leading $i s^{J-1}$ correction points along the positive real axis. It evaluates spins 3–12 at perturbative correction magnitude $0.01$, as a check of the general algebra. It introduces no physical spectrum.

The Lean certificate uses only Init. It proves the scaled integer inequalities for the eikonal eigenvalues and exact rational comparisons by positive-denominator clearing. The Python check appends reproducible lemmas for all eleven pinned witness offsets. Nine independent mutations are passed to a fresh Lean kernel and must each fail. The certificate concerns finite algebra, with the analytic derivations, transcriptions and physical domain assumptions supplied in this report and the cited papers.

## Reproduce

From the repository root, set the environment and enter the track directory. Python 3.13 was used with pytest 8.4.2, NumPy 2.3.3, mpmath 1.3.0 and Matplotlib 3.10.6. Use Lean 4.36.0 and Poppler's pdffonts. If the system Arial location differs, set ARIAL_TTF to the path of Arial Regular.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
export PATH="$HOME/.elan/bin:$PATH"
export W26_PIN="$HOME/.local/share/openresearch/files/scratch-db17dab4/wave27-3A-constructive-iib-hydra-killer-2026-12-06/inputs/pinned_w26_1"
cd exploratory/wave28_C_asymptotic_safety_nonlocal_smatrix_positivity
nice -n 19 python3 -m pytest -p no:cacheprovider -W error
nice -n 19 python3 -W error reproduce.py --check
git diff --exit-code a86e2ebb4fb2d9f6be0e0a214d4cc43dc3b4e596 HEAD -- design_gate.json verdict.py test_gate.py
shasum -a 256 design_gate.json verdict.py test_gate.py
pdffonts ../../artifacts/wave28-C-asymptotic-safety-nonlocal-smatrix-positivity-2026-12-06/analytic_checks.pdf
~~~

For regeneration, run the same reproduction command without the check flag. Check mode builds into a temporary directory and compares the two figures and strict JSON byte for byte. SHA-256 hashes of the frozen files are also recorded in the results. The PNG is 300 dpi. The PDF embeds ArialMT. No tracked runs or remote compute were used.
