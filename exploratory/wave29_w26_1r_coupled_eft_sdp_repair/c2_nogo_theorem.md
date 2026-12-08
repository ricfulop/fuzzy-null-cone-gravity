# C2 no-go: no finite-IR prescription keeps every spin positive

This note proves why finding C2 is closed as a scoped result and not as an
unconditional repair. The proof is self-contained. Exact finite-spin witnesses
are in `results/c2_finite_ir.json` (key `nogo_witnesses`).

## Setting

A finite-IR prescription replaces the zero-cutoff functional
phi(p) = 23 p + O(p^2) on [0, 1] with a function phi_eps whose graviton-pole
term int_0^1 phi_eps(p) / p^2 dp is finite. The sharp cut
phi 1[p >= eps] and the moment-preserving smearing MPS(3, 2) used in this lane
both qualify. Each smeared diagonal entry has the form

    d_J(x) = int_0^1 phi_eps(p) P^(0,beta)_n(1 - 2 x p^2) w(x, x p^2) dp,   n = J - j,

with a polynomial weight w that tends to 1 as x -> 0. For example,
w = 1 + 3x/4 - 3y/4 for the lambda = -1 h-gamma diagonal and
w = 1 - 3x/4 - y/4 for the lambda = +3 diagonal.

## Theorem (no uniform finite-IR positivity)

Let phi_eps be real on [0, 1] and not almost everywhere zero, with

    int_0^1 |phi_eps(p)| dp < oo   and   int_0^1 |phi_eps(p)| / p^2 dp < oo.

Then F(b) = int_0^1 phi_eps(p) J_0(b p) dp < 0 for some b > 0.

**Proof.**

1. Extend phi_eps by zero to [0, oo) and set f(x) = phi_eps(|x|) / (2 pi |x|) on R^2.
   Then int |f| d^2x = int_0^oo |phi_eps(r)| dr < oo, so f is in L^1(R^2). Its
   Fourier transform is radial and equals F:

       f^(k) = int f(x) e^(-i k.x) d^2x = int_0^oo phi_eps(r) J_0(|k| r) dr = F(|k|).

   It is continuous and bounded.
2. Suppose F(b) >= 0 for every b >= 0. For t > 0 take the Gaussian
   G_t(k) = exp(-t |k|^2), whose transform is G_t^(x) = (pi / t) exp(-|x|^2 / (4t)).
   By Fubini,

       int F(|k|) G_t(k) d^2k = int f(x) G_t^(x) d^2x.

3. The right side is bounded by

       pi int_0^oo (|phi_eps(r)| / r^2) h_t(r) dr,   h_t(r) = (r^2 / t) exp(-r^2 / (4t)).

   Here 0 <= h_t <= 4/e, and h_t(r) -> 0 as t -> 0 for every r > 0. Since
   |phi_eps| / r^2 is integrable, dominated convergence sends the right side
   to 0.
4. On the left, F >= 0 and G_t increases to 1 as t decreases to 0. Monotone
   convergence therefore gives int_{R^2} F(|k|) d^2k = 0.
5. A continuous non-negative function with zero integral vanishes, so f^ = 0.
   Uniqueness of the L^1 Fourier transform gives f = 0 almost everywhere, so
   phi_eps = 0 almost everywhere. This contradicts the hypothesis. ∎

## Remarks

* **The hypothesis is what separates the two cases.** The zero-cutoff
  functional fails the hypothesis: its 2D lift has f(0) = 23 / (2 pi) != 0, and
  int F d^2k = (2 pi)^2 f(0) > 0. So positivity at every spin is possible at
  zero cutoff, and the zero-cutoff certificates in this lane establish it for
  the four gate witnesses. Every prescription with an absolutely finite
  graviton-pole term satisfies the hypothesis, whatever its form.
* **Transfer to finite spin (Mehler-Heine).** For fixed b and J -> oo with
  x = (b / (2J+1))^2, write 1 - 2 x p^2 = cos(theta), so n theta -> b p
  uniformly for p in [0, 1]. Mehler-Heine,
  P^(0,beta)_n(cos(z/n)) -> J_0(z), holds uniformly for z in compact sets.
  Hence every smeared diagonal d_J(x) tends to F(b), because the weights w
  tend to 1. If F(b0) < 0, the smeared h-gamma diagonals at
  x = (b0 / (2J+1))^2 are negative for every sufficiently large J. The same
  argument applies to the gamma-gamma functional phi_g.
* **What is certified instead.** The certified statement is positivity on the
  corridor B = (2J+1) sqrt(x) <= B*(eps). This corridor contains every spin
  J <= (B* - 1)/2 at every x.
  * Measured growth: B*(eps) is about eps^(-8/9) for small eps. The log-log
    slope is 0.889 between eps = 10^-10 (B* = 5.85e8) and eps = H0/m_e
    (B* = 1.41e34). Between eps = 10^-3 and 10^-6 the slope is 1.04, still
    pre-asymptotic. The certified table is `results/c2_corridor_table.json`.
  * The exact witnesses show negative values beyond every witness corridor:
    at eps = 1/100 for J = 201, 500 and 1000, and at eps = 1/1000 for
    J = 2000.
  * B = (2J+1) sqrt(x) with x = M^2/m^2 is approximately the impact parameter
    b = 2J/m in units of 1/M. So the corridor reads: positivity holds for
    impact parameters b <= B*(eps)/M, a scale set by the IR cutoff.
* **Relation to the literature.** This obstruction is known in D = 4. The
  proof above is a self-contained version for this lane's smeared functionals,
  not a new result. All three papers below were read from the PDFs.
  * Caron-Huot, Mazáč, Rastelli and Simmons-Duffin (arXiv:2102.08951,
    Sec. 3.7) show that in D = 4 the forward limit of a smeared functional is
    proportional to the integral of its impact-parameter transform. They
    therefore require positivity only for b < b_max (Eq. (3.34)).
  * Henriksson, McPeak, Russo and Vichi (arXiv:2203.08164v2, Sec. 3.1.4)
    note that the positivity conditions are incompatible with a finite
    graviton pole (around Eq. (3.32)). They accept a small negativity at large
    impact parameter, with b_max set by (M/m_IR)^(4/5) (Eq. (3.36)).
  * Caron-Huot, Li, Parra-Martinez and Simmons-Duffin (arXiv:2201.06602,
    Secs. 3.1 and 3.2) describe the same tension between finiteness and
    positivity in D = 4. They locate the negativity at large impact parameter,
    around b ~ m_IR^(-2/3) in cutoff units (Eq. (3.6)).
  * The corridor here plays the role of their b_max. The exponents are not
    comparable as numbers: the functionals, the channels and the prescriptions
    all differ.
* **Scope.** This is a statement about the smeared functionals of this lane's
  coupled system at finite IR cutoff. It is not a statement about full
  gravitational consistency, and it does not equate the regulators used in
  different papers.
