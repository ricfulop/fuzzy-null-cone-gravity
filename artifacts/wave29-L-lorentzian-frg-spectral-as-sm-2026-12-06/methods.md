# Wave 29 L · Methods and reproduction

## Provenance

The branch starts at 1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb. The three quarantine ancestry checks return 1. The decision logic, gate schema and gate tests were frozen in 50749408e00470eebc49d7e781a36461d29dd7d9 before any numerical audit. The predecessor’s report, methods and output guided source selection. The four Wave 25 handoffs are read from the pinned baseline commit and checked against the working copies. Their SHA-256 fingerprints and scoped verdicts are in [results.json](results.json). The audit used single-threaded local CPU with zero tracked runs and zero remote compute spend.

## Spectral calculations

The continuation uses $D_E(-\omega^2-i0)$ and $\rho(\omega)=2\,\mathrm{Im}\,D_E(-\omega^2-i0)$. The pole enters separately as $Z_0=1$ in normalized spectral weight. For a positive measure, $Q^2/(Q^2+s)$ increases monotonically to 1 and equals 1 on the pole at $s=0$. For a signed finite measure it is uniformly bounded by 1, so the convergence theorem applies to each sign. For a noninteger momentum power $-2+\eta$ the positive Euclidean prefactor $C$ yields the branch discontinuity $2C\sin(\pi\eta/2)\omega^{-2+\eta}$ in this convention.

- The Fehre numerical integral uses the authors’ Eq. (45) continuum in Planck units. All coefficients in both denominators and both numerators are positive. The fit has a tail proportional to $\omega^{-0.96}$, while the full-flow UV power reported in Eq. (10) is $-1.04$. Both imply divergent continuum weight. We did not reintegrate the authors’ full Fig. 3 flow. [Fehre et al., Sec. S.7](https://www.alphaxiv.org/pdf/2111.13232v2?page=12).
- The Knorr calculation evaluates $D_E=\exp(-\ln Z_2)/(g_*X)$ with $X=G_Np^2/g_*$. The rim displacement is $10^{-48}$ in $X$ and working precision is 65 decimal digits. For large timelike arguments we use Euler integrals for the two entire special functions in Eq. (C7). With $S(x)=\sum_{n\ge1}x^n/(n^2 n!)$, the first is $S(x)/x$ and $S(x)=\int_0^1[\mathrm{Ei}(tx)-\gamma-\ln(tx)]\,dt/t$, with paired branches. The second derivative with respect to the first hypergeometric parameter in Eq. (C8) is $2\int_0^1(e^{xt}-1)[\ln t-\ln(1-t)]\,dt/t$. The exact constant terms from App. A after multiplying by $\pi/g$ are $-41/48,4,-1/4,0,0$ in ascending powers of $\tilde\beta=2/(3-\beta)$. We apply composite Simpson quadrature to $\omega^2\rho(\omega)/\pi$ in $\ln\omega$, with 24 intervals per decade. We add the deep-IR contribution using Eq. (D2b) and compare to half-resolution quadrature. The $\beta=2$ checks sample isolated points from the same analytic expressions. [Knorr, Apps. A, C–D](https://www.alphaxiv.org/pdf/2606.18343v1).
- The Bonanno reconstruction uses the rounded parameters in Tables I and II and the products in Eq. (58). We continue $p\to0^+-i\omega$. The logarithmic continuum of $U(1,1,p^2)=e^{p^2}\Gamma(0,p^2)$ is $2\pi e^{-\omega^2}$. We add the background compensators at $\Delta\Gamma_1=\Delta\Gamma_2=2$ and average the published fits. The pole, logarithmic term and first compensator have leading Euclidean weights $1,A,-(1+A)$. The remaining terms decay faster than $p^{-2}$. The resulting zero total background weight follows from that cancellation. Rounding and finite-cutoff cancellation affect the residual. [Bonanno et al., Eqs. (58), (F1) and (F2)](https://www.alphaxiv.org/pdf/2102.02217v3?page=20).

## Abelian flow and SM matching

The zero-$\lambda$ sign comparison uses Riabokon et al. App. A at $G>0$. The exponential factor follows from $\log a<a-1$ away from $a=1$. For Litim, $h(a)=(1+a)\ln a+2-2a$ has $h(1)=0$ and $h'(a)=\ln a+1/a-1\ge0$, so $h(a)/(a-1)^3>0$ away from 1. The removable limits are $1/2$ for exponential and $1/6$ for Litim. The second root $5+\sqrt{10}$ is outside the stated gauge domain. We did not run a coupled gravity fixed-point scan at nonzero cosmological constant. [Eqs. (A2)–(A4)](https://www.alphaxiv.org/pdf/2508.03563v1?page=10).

The strong input is the five-flavour PDG coupling at $M_Z$. Buttazzo’s Eqs. (55) and (57)–(60) provide linearized matching to the six-flavour SM at the top pole mass. We update the central $W$ mass to $80.3625$ GeV and use small-coupling threshold values $y_b=0.0156$, $y_\tau=0.0100$. The scale variable is $\ln\mu$ and $g_1=\sqrt{5/3}\,g_Y$. The flow includes the three-loop terms printed in Eqs. (96)–(101) for the five large couplings and the small-Yukawa contributions through two loops in Eqs. (96)–(103). We omit the extra pure-QCD fourth-loop term for the comparison. DOP853 locates the first downward quartic zero. A separate scalar root solve varies $M_H$ to reach $\lambda_H(M_{\rm Pl})=0$ at the unreduced Planck scale of $1.22\times10^{19}$ GeV. Tightening the solver tolerance changes the benchmark Planck values by under $2\times10^{-14}$. The weak-coupling diagnostics at $M_Z$ use a backward segment in the same six-flavour equations and no separate electroweak decoupling fit. [Buttazzo et al., Sec. 3 and App. B](https://www.alphaxiv.org/pdf/1307.3536v4).

For the reduced post-Planck flow, set $u=1/g_Y^2$, $b_Y=41/(96\pi^2)$ and $t=\ln(k/M_{\rm Pl})$. The equation $\partial_t u=2f_gu-2b_Y$ has a finite-time pole in $g_Y$ when $f_g<b_Yg_Y^2(M_{\rm Pl})$. Equality gives the interacting fixed point and $f_g>b_Yg_Y^2(M_{\rm Pl})$ gives the Gaussian limit. The coupled gravity computation remains unexecuted because the same-model inputs and matching are missing. No missing gravity coefficient was set to zero to manufacture a triplet.

## Reproduce

Run from the repository root. Python 3.13.7, NumPy 2.3.3, SciPy 1.16.2, mpmath 1.3.0, Matplotlib 3.10.6, Pillow 11.3.0 and pytest 8.4.2 were used, together with Lean 4.36.0 and Poppler pdffonts. Set LEAN to the executable or ARIAL_TTF to Arial Regular if their default paths differ.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
cd exploratory/wave29_L_lorentzian_frg_spectral_as_sm
nice -n 19 python3 -m pytest -p no:cacheprovider -W error
nice -n 19 python3 -W error reproduce.py --check
git diff --exit-code 50749408e00470eebc49d7e781a36461d29dd7d9 HEAD -- design_gate.json verdict.py test_gate.py
shasum -a 256 design_gate.json verdict.py test_gate.py
pdffonts ../../artifacts/wave29-L-lorentzian-frg-spectral-as-sm-2026-12-06/audit.pdf
~~~

Omit the check flag to regenerate the strict JSON and figures. Check mode compares those three outputs byte for byte. The PNG is 300 dpi and the PDF embeds ArialMT. The Lean certificate imports only Init and rejects eight live mutations in fresh kernels. Its scope is finite arithmetic and the lower bound from adding a discrete nonnegative cut to a positive pole. The continuum argument and numerical source transcriptions are described above.
