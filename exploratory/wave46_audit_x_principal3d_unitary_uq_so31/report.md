# W46-XPRINCIPAL3D independent audit

## Verdict

**AMENDED.** The finite infrared principal-series result survives independent
reconstruction. Exact finite Hopf closure and unitary braid exchange are
stronger conditions. A highest-weight matrix element directly obstructs the
former. The measured real-q exchanges fail norm preservation at finite
deformation, including for some low-shell inputs. The chirality separator
also depends on the principal-series parameter and the measured centrality
depends on the cutoff. The frozen disposition uses the custody, finite core,
replay and extension fields in `results/summary.json`. Wave 45 already
reported the small-p matrix defect, finite edge leakage and cutoff
sensitivity. The audit adds a cross-commutator witness, input-norm and
spectral measurements, three-particle and sewing tests, and the rho sweep.
These extensions preserve the published finite infrared result.

## Custody and reproducibility

The audit branch starts directly at
`a3877c2a74acfb918fc71d9095581578be6c5df8`. Task 0
`d0ed1a4f1795fdc67637ee7f677eb0f3c3cd6335` predates all live tests and probes.
Wave 45 freeze `3f5afd8bdb97e983d88049e231b46af256c01503` is an ancestor of
source `e0a76d1d548a4aa6d7b9bb06a42eed93f8499b3c`. Four frozen files are
unchanged, including `conftest.py`. All 39 source files match their pinned
Git blobs and repository mirror. All three quarantine tests returned 1.
The strict suite runs in a temporary snapshot with its Git HEAD at the source
commit because the scope test measures paths against its own baseline.
The independent solver reads no Python modules from the source lane.
The eight W45 reproduction stages passed and the regenerated results,
decisions, figures and verdict matched byte for byte. The pinned
warning-strict suite passed 61/61. Running that same suite from the merged
audit worktree gave 60 passes and the expected source-scope assertion
failure. The pinned Lean run compiled 124 theorems, rejected 73/73
mutations and recorded zero admissions and warnings. The independent
reproduction matched all ten generated files byte for byte. After the
baseline replay completed, its recorded exit status and the associated
verdict evidence field were updated and the final reducer was checked
against the saved measurements. The independent warning-strict suite
passed 33/33. Commands and live check records are in [README.md](README.md)
and [baseline.json](results/baseline.json).

## Independent reconstruction

The magnetic basis resolves compact spins from `|m|` to `|m|+N`, including
both endpoints. The code builds only the compact ladder and the boost
`Kz` from the GN coefficients. It obtains `K+ = [Kz,L+]` and uses the adjoint
for `K−`. This avoids reproducing the source's entry-by-entry transverse
boost formulas. Truncation is orthogonal compression with the standard
positive Euclidean inner product on these coefficients. Each Cartan is
diagonalized in a fixed magnetic weight block and evaluated with a stable
analytic ratio `[z]_q / z`. Cartesian generators are recovered from the two
complex chiral triples. The coproduct is implemented as sums of tensor
products. Residuals use the spectral norm of all output rows on the stated
IR input columns, permitting leakage out of the input subspace.

The real-q map uses `h = −π/p`, where `p = A/4 + 2`, and the classical
control uses `h = 0`. The circle control applies the same spectral
functions with `h = iπ/p`. Its q-number ratio is even in `h`, so the
single-factor star survives on this branch. Complex conjugation reverses
the group-like exponents. The real-q coproduct star rule thus fails for the
circle control at order `1/p`.

The 15 residuals subtract the classical Lorentz right-hand sides on every
area rung. IR inputs are the first three compact types for singles and the
first two per factor for pairs. Single factors follow `N = floor(log2 A)−2`
and pairs use `N2 = min(N,10)`. The range from finite nonunitary weight
modules is independent of this GN construction. Taking twice the maximum
absolute difference of the two compact weights yields floors 1, 4, 5 and 8
in the four W44 sectors.

At q=1 the compressed graviton defect
`[Kx,Ky] + i Lz = i(2J+3)|C_(J+1)|² Lz P_top` comes from the unique
omitted next shell. The audit evaluates the full matrix identity, beyond
the IR input space, at all ten cutoffs. Removing the intermediate states
above J gives the coefficient through the difference of the squared
raising and lowering amplitudes. The norm grows with J even though the
unprojected IR columns converge.

| Rebuilt finite check | Real q | q=1 |
| --- | ---: | ---: |
| Maximum IR boost defect, singles | 4.8094e−16 | 0 |
| Maximum IR boost defect, gg/gf pairs | 7.2907e−16 | 0 |
| Worst single commutator, A=128 → 65536 | 0.0849445 → 3.64650e−7 | ≤9.805e−15 |
| Worst pair commutator, A=128 → 65536 | 0.271984 → 1.15726e−6 | ≤9.058e−15 |
| Theorem A minimum, 360 cases per design | 1.8938145753835864 | 1.8940189577493691 |
| Theorem A maximum relative residual | 1.89470e−15 | 1.08956e−15 |

All above-roundoff real-q single and pair tails have log slopes within
`[−1.999193,−1.999188]` over the last four rungs. The independently
measured pair star defect is slightly above the published 7.1e−16,
a difference of 1.91e−17 between floating-point constructions.
The classical top-shell law has a maximum relative residual
`2.681592292832817e−15`. Its norm grows from 28.4375 to
138.659955960994. For the circle control the g–f IR boost defect falls from
0.5739383930729305 to 0.0011893380296948053.

The chirality test computes the nullity of the simultaneous intertwiner
equations for six generators, using three compact types and a singular
value threshold of `1e−9` times the largest singular value. It finds
zero intertwiners at equal `rho=1` between the two Weyl labels in both
designs at every area rung. This tests chirality of the supplied kinematic
representations. It leaves the dynamical origin of the matter content open.

For Theorem A the six ordered directions use
`X=K_a, Y=−i[L_b,X], D=[X,Y]+iL_b`. Matrix traces are evaluated in the
Gibbs eigenbasis of X, with inverse temperature `2π`, and with the
normalized trace. Two-particle Gibbs calculations use the first four
compact types. There are 360 instances per design. The identity
`Tr(ρ_state L_b D)=i Tr(ρ_state (Y²+L_b²))` follows by trace cyclicity
and stationarity. Its numerical residual and minimum weighted norm ratio
are independently evaluated.

The entropy count uses two Catalan corner factors, the fixed 48-component
fermion grading count and the two-graviton compression dimension.
Exact binomial ballot convolution at the first rung checks the split
identities. Log-gamma arithmetic over the ladder gives the terminal
exponent 0.9956493067852206. This exponent pertains to the specified
state-counting model.

## Probe 1. Algebra and exchange

### Factor relations and the finite obstruction

The formal Curtright–Zachos construction rescales raising and lowering
operators by functional calculus of Cartan and Casimir. The Cartan-weight
shift and the scalar q-number difference give the formal relations of each
factor. On commuting chiral algebras, functions of the two Cartans and
Casimirs commute across the factors as well, wherever defined. Each
Drinfeld–Jimbo coproduct is installed with its group-like Cartan
exponential. Cocommutativity of the original primitive coproduct and
noncocommutativity of the real-q coproduct rule exclude a Hopf
isomorphism that transports the primitive coproduct unchanged.
The original article discusses separate algebra maps and how coproducts
are related by substitution and, in some cases, similarity transformations.
[Curtright and Zachos, section 3 and pp. 241–242](https://doi.org/10.1016/0370-2693(90)90845-W).

The exact finite obstruction already occurs in `[E_A,F_B]`. The Lorentz
star makes `F_B = E_A†`. The finite magnetic ladder makes `E_A`
nilpotent. A normal nilpotent finite matrix is zero, so every nonzero
raising matrix under this star has a nonzero cross-factor commutator.
The top magnetic vector is an explicit witness. At p=34 and J=7 the
independent diagonal commutator is **14.678583027242718**. The raising
operator kills that vector exactly and the observed value equals its
squared lowering norm. The undeformed control gives **14.21875**.
Both sets of full finite matrices therefore violate exact closure.
In the lowest three graviton types, the 16-offset-shell rebuild gives
rounding-level same-factor and cross-factor errors. On narrow cutoffs
low-shell inputs show measurable leakage, consistent with the deformation
being computed after compression. The finite test supplies no common
invariant domain for an infinite-dimensional real form.

### Physical inner product and spectra

With ordered source spaces, the exchange is `B_ab = flip R_ab`, using
`R_A (R_B)_21^−1`. For unequal factors the return operator
`B_ba B_ab` is an endomorphism. A one-step eigenvalue computed after an
arbitrary identification of the two orders would depend on that
identification. Equal-factor exchanges admit ordinary spectra.
The direct singular-value test distinguishes the entire-column defect
`||(R†R−I)P||` from the restricted input Gram
`||P(R†R−I)P||`. The first includes leakage under the Gram operator.
The second controls squared output norms for unit vectors in that input
space.

For the g–f space with five compact types per particle the complete
p=34 squared output norm interval is
**[0.00649341877132405, 190.8918551587039]**. The full defect is
**189.89185515870324**, and the first two compact types give a
column defect **2.8239276736897385** and squared output norm interval
**[0.9999143821592293, 1.106191023312664]**. In the same full space the
return spectrum has moduli **0.10239144038988714–9.766441376273196**.
The g–g one-step exchange on three types has moduli **0.7517465–1.3302356**
and the f–f control has **0.9274451–1.0782310**, exhibiting non-phase
eigenvalues. A unitary endomorphism for any positive-definite inner
product has eigenvalues of modulus one. For mixed labels, two unitary
exchanges between the two positive inner-product spaces would make the
return endomorphism unitary. The off-circle return eigenvalues therefore
also obstruct repair by a positive metric change with those finite
exchange matrices held fixed. Physical asymptotic particle exchanges
remain outside the tested finite model.
At p=1026 and 16386 the full defects are respectively
**0.006188583653311956** and **2.425307197986224e−5**. The IR-column defects
are **4.204992578256386e−9** and **4.1564097261961964e−15**. The restricted
input squared norms at those two rungs are within 5e−15 of one.
The largest full g–f return modulus is still 1.000006369576021 at p=16386.

![Exchange norm stress](figures/braid_norms.png)

Figure 1. (a) Full g–f exchange versus IR input and column diagnostics at
three deformation scales. (b) Squared-norm envelopes for longest triple
exchange at p=34 for full small-cutoff inputs and low-shell larger-cutoff
inputs. All curves and ranges are deterministic matrix evaluations.

## Probe 2. Three-particle nesting, Lorentz residuals and sewing

The two groupings exponentiate separate sums of joint Cartan eigenvalues,
then apply the two nested coproducts to the same ordered product basis.
The grouping identity is exact algebraically for these expressions and
the observed discrepancy is due to numerical evaluation. Closure is a separate test. The audit tests the defining relations directly with the total
q-number Cartan and the nine cross relations. For the ladder every
one of the 15 Cartesian commutators is checked on lowest compact types
with three retained types per factor. Three-particle exchange uses the
literal adjacent matrices, moves the tensor order after each exchange,
and compares the two longest words. A mixed-word spectrum uses a return
exchange. The disjoint tests distinguish coproduct coassociativity and
the braid relation.

The worst grouping residual is **1.162700127649931e−15** and the maximum
triple IR boost defect is **4.1229114290513005e−16**. In each real-q triple
there are six above-roundoff pairs with slopes near −2, four near −3
and five at roundoff. The undeformed triple maximum is 2.82e−15.
The largest nonclassical residual in each triple is:

| Word | A=128 | A=65,536 |
| --- | ---: | ---: |
| ggg | 0.3405444784470036 | 1.4539548657957218e−6 |
| ggf | 0.15654926697900068 | 6.741758692449978e−7 |
| gff | 0.065019356979357 | 2.7983237144770695e−7 |

At p=34 the combined longest exchanges give:

| Word | Full two-type squared norms | Lowest-type squared norms with four retained types | Full exchange/return spectral moduli |
| --- | --- | --- | --- |
| ggg | 0.36308933–2.75414320 | 0.99975855–1.08106307 | 0.84889617–1.17800037 |
| ggf | 0.51149059–1.95828216 | 0.99998568–1.00795080 | 0.80765749–1.23814862 |
| gff | 0.64769508–1.53686474 | 0.99999808–1.00043191 | 0.88758252–1.12665581 |

For the larger cutoff with low-shell inputs, the relative differences
between longest braid words are **0.30251945 / 0.09130874 / 0.02047693**
at p=34 in table order. They fall to **3.60e−15 / 1.23e−15 / 3.72e−16**
at p=16386. The full two-type inputs still give
**3.3972e−6 / 1.7941e−6 / 7.1024e−7** at that p.
At p=34 the direct defining-relation defects also persist for narrow
cutoffs. For example the `[E_A,F_B]` defect on ggg lowest-shell inputs
is 0.00666581. The small defects in the large-cutoff fixed-IR tests and
the nonzero full finite obstruction therefore coexist.

The gff spin word has six elementary endpoints, which excludes a
three-through-line link module by parity. The audit uses gfff and ggf for
nontrivial mixed charged sectors plus fff as a control. On each link module
the Gram with loop value `−δ` is conjugate by the parity of the sum of
left cup endpoints to the positive-loop Gram times
`(−1)^((n−t)/2)`. Jones–Wenzl projectors satisfy the same diagonal
conjugation in the tested sectors, and the outgoing sign
`rev(n_f) rev(t)` equals that phase for `n=4 n_g+n_f`. For t=3, the
outgoing phase reverses the inherited reversal rule. In the tested
gfff/ggf/fff forms this removes respectively 3/2/1 negative directions and
leaves positive ranks 3/2/1. Kernel dimensions of the projected forms in
the original link bases are 11/46/0. No negative direction survives
after restriction to the images. At p=34 the minimum corrected eigenvalues
are 0.1551108184050825, 0.035795233740826854 and 1 in that order.
The Gram and projector gauge residuals vanish to machine precision.
This is positivity for the computed
link forms.

The two-through-line gff norm of the projected diagram is exactly
`(δ⁴−3δ²+1)/(δ²−1) = [5]_q/[3]_q` with `δ=[2]_q`.
The q=1 value is `+5/3`. The finite independent symbolic projection uses
an explicit union-find gluing calculation and the Jones–Wenzl recursion.

## Probe 3. Rho and cutoff

For classical q=1 the pseudoscalar Casimir is `C2 = rho*m`. With
`t=π/p`, the real-q deformation has scalar
`sinh(t*m) sin(t*rho) / sinh(t)²` in the large-cutoff IR calculation.
This follows by taking twice the imaginary part of
`[j_A]_q [j_A+1]_q`. Therefore the equal-rho f versus conjugate gap
tends to rho. At rho=0, signs of m give identical GN matrices and the
q-number deformation factor is unchanged under `j_A → −j_A−1`.
The gap collapses exactly and the intertwiner nullity rises to one.
Every sampled positive rho retains nullity zero.

| rho | Real-q gap at p=34 | Real-q gap at p=16386 | Weyl nullity |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 1 |
| 0.25 | 0.24935625016662633 | 0.24999999722399263 | 0 |
| 1 | 0.9960949020992553 | 0.999999983152507 | 0 |
| 4 | 3.899830713452535 | 3.9999995650283755 | 0 |
| 10 | 8.615097271750955 | 9.999993766428737 | 0 |

A direct tensor test computes the commutators of each one-factor Casimir
with the six coproduct generators. The published 16-offset-shell
calculation and the literal declared `N2(A)=min(N(A),10)` cap give
different answers on the early rungs. In particular the low-rung
p=34, rho=1 literal cap yields **8.148089620369183e−4** (g–f), versus
**1.649142411031287e−13** for 16 offsets. At rho=10 and the same p those
values are **0.037459177007825355** and **4.120446010175001e−13**.
The rho=1 g–f defects of the literal cap fall to 1.42138e−7 and
1.26767e−9 at the next rungs, then stay below 8.58e−14. The 16-offset
rho=1 g–f maximum is 1.66330e−13 across the ladder.
The independent code uses a small exact Gram of the restricted output
columns, without building full tensor operators. The audit also evaluates
the literal square of the shell offset, `N(A)^2 = 25…196`, at every rung
for both designs. A computation by full magnetic-weight blocks retains all
intermediate weights reached by each tested Casimir commutator. It
reproduces the direct five-offset-shell answer at p=34, and evaluates the
larger cutoffs without forming full tensor product operators. At p=34 the
25-offset-shell real-q maximum is **3.9825335788112445e−13**. Over the full
literal-square ladder the maxima are **4.50799185265864e−12** (real q) and
**3.515071182562741e−12** (q=1). The increasing residual scale also occurs
in the classical control and is consistent with accumulating roundoff in
larger matrices.

![Chirality and cutoff](figures/chirality_cutoff.png)

Figure 2. (a) The f versus conjugate pseudoscalar gap at five rho values
for small and large p. (b) The maximum g–f/f–f Casimir centrality defect
at rho=1. The plotted cap uses `N2(A)`, and the large cutoff uses 16 shell
offsets. Roundoff controls the residual plateau.

## Certificate and interpretation

The Pure-Init certificate targets the sign identities, rational numerator
at q=1, three-factor group-like expansion, top-weight witness skeleton,
and vanishing chirality gap. Lean 4.36.0 checks the abstract identities
without admissions and the verifier inspects theorem axioms and mutates
one statement per theorem. All **19/19** mutations were rejected, with
zero admissions and warnings. The matrix measurements are checked in
Python. Both exported PNGs were visually inspected. The PDFs embed only
Arial and the PNG metadata records 300 dpi.

This audit preserves distinct Paper I and Paper II regulators. The
tested matrix cutoffs and counting model establish their stated finite
properties. An infinite-dimensional positive braided representation,
the regulator-removal limit, and four-dimensional gravitational
consistency are open.
