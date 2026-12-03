# Bridge note: what a D = 4 result does and does not say about the 10D (polarized) IKKT model

**Status of this track.** The pre-flight is a HOLD, not a PASS. P1–P3 are met: P3 under the declared level convention only, with HOLD under the strict reading. P4 is not met. The points below would apply to a full PASS, and they apply even more strongly to the HOLD actually measured.

**What a D = 4 pass would imply (method level only).**

- In a sign-free massive SYM matrix integral, the toolchain gives correct, certified numbers. The toolchain is: an own fermion matrix with a proven constant Pfaffian phase, an exact reduction for SU(2), a loop-equation and positivity SDP with the fermion-insertion (Pfaffian-cofactor) hierarchy and exact rational dual certificates, and positive-weight HMC with standard diagnostics.
- The code paths that 10D work would reuse can be checked against an exact answer at SU(2). These are the Pfaffian, the cofactor identity, the certification arithmetic and the MC error analysis.

**What it does not imply.**

1. **No statement about 10D.** In D = 10 the Pfaffian is sign-changing (Martina arXiv:2507.17813, p. 3), and so is it in D = 3 and 6 (p. 5). The D = 4 positivity rests on an antiunitary J with J² = −1 that has no D = 6 or D = 10 analogue (Martina p. 32; Ambjørn et al. hep-th/0003208). Positive-weight MC and positivity-based bootstraps therefore do not transfer to the polarized IKKT model: there the measure is not positive and moments such as Tr(X_I X_I)^p need not be positive (Martina p. 3).
2. **No statement about pure (massless) IKKT.** X15E quotes Martina p. 4: *"once mass-deformed, pure SYM matrix models cannot be recovered."* The massive partition functions diverge as the mass goes to 0, even though the undeformed integrals converge (Martina p. 4; KMPVZ-II arXiv:2411.18678, Eqs. (1.9) and (4.1)). The IKKT value is recovered only by a conjectured contour prescription, proved for N = 2 and 3 (KMPVZ-II pp. 26–27). A D = 4 massive result therefore says nothing about the massless D = 4 or D = 10 integrals.
3. **No large-N statement.** Our numbers are at SU(2)–SU(4). The SU(2) closure that makes P3 work (a 3-dimensional orbit space and a Pfaffian of degree 6 in the Gram eigenvalues) does not exist at N ≥ 3. P4 shows the general-N relaxation we built is far from the 5% target.
4. **No gravitational statement.** Nothing here tests emergent geometry, the electrostatic dual of KMPVZ-I/II, or any gravitational consistency condition. A limited numerical-method check must not be promoted to a proof of full gravitational consistency. The Wave 16 errata items stay as they are: a₃, 1-loop, Gate 3, heterotic, cosmology, F-theory, provenance and regulator. In particular, this track does not equate Paper II's diamond projector with Paper I's nonlinear regulator; neither object appears here.

**What a 10D programme would need beyond D = 4.** It needs a sign-problem treatment for which D = 4 offers no test, since Complex Langevin and linear-contour methods are excluded by the brief. It also needs a bootstrap that does not rely on positivity of the fermion-integrated measure; the 16-supercharge localization targets in `localization_survey.md` are the natural exact checks for one. The N = 2 targets are reproduced there to better than 1%, which validates only our quadrature of those formulas.
