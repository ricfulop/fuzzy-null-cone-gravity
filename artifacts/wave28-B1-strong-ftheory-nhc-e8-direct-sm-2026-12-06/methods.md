# W28-B1 methods and reproduction

## Exact geometry

For $B_n=\mathbb P(\mathcal O\oplus\mathcal O(n))$ over $\mathbb P^2$, use $S^2=-nSH$, $SH^2=1$ and $H^3=0$ for the negative section and pullback line. Adjunction gives $\bar K=2S+(n+3)H$, so $\bar K^3=54+2n^2$. The slice at order $k$ of a section of $m\bar K$ is a plane polynomial of degree $3m-(m-k)n$ for $0\le k\le2m$. The first nonnegative degree gives the generic order. The other section has a nonvanishing top slice. Away from $S$, the positive-degree system at that slice generates the bundle. For $n>0$, a divisor class $aS+bH$ with $b>0$ has at least $h^0(\mathbb P^2,\mathcal O(b))$ sections, and $aS$ has only the section $S^a$. The only rigid prime is $S$. The class $\bar K$ is nef exactly for $n\le3$. [Bundle construction, p. 13](https://www.alphaxiv.org/pdf/1506.03204?page=13), [toric section orders, p. 9](https://www.alphaxiv.org/pdf/1710.11235?page=9)

For $I_0^*$ at $n=6$ the leading $f_2,g_3$ are constants on the negative $mathbb P^2$, so the generic monodromy cubic splits over $\mathbb C$. At $n=5$ its generic degrees are 2 and 3 and the cubic is irreducible over the plane function field. For example $f_2=0$ and $g_3$ a smooth plane cubic makes the cubic irreducible by the valuation on $g_3=0$. A rational root of a monic polynomial in a polynomial chart would be polynomial, with degree bounded by 1 here. The homogeneous polynomial root condition is a closed condition in the coefficient space, since the cubic factorization extends using the corresponding projective spaces of factors. For $IV^*$ the cover splits when $g_4$ is a square. A generic positive-degree $g_4$ has a simple zero and fails that criterion. For $n=9$ it is constant. For $n=10,11$, the orders become at least $(4,6)$ at intersections of the leading $f_3$ and $g_5$ plane curves, with Bézout counts $(12-n)(18-n)$. On an $E_8$ section the zero curve of $g_5$ itself is non-minimal, and $g_5$ is a nonzero constant at $n=18$. The finite scan stops at $n=19$ because both leading-degree inequalities only tighten beyond it. [Kodaira–Tate and covers, p. 27](https://www.alphaxiv.org/pdf/1806.01854?page=27), [non-minimal curves, pp. 10–11](https://www.alphaxiv.org/pdf/1710.11235?page=10)

At $n=17$, $C=(g_5=0)\subset S$ is a line. A coordinate change makes it toric. Locally write $S=(s=0)$ and $C=(s=t=0)$, with $f=s^4 f_4$ and $g=s^5(t+s g_6)$. In the blow-up chart $s=ut$, dividing by $t^4,t^6$ gives $f'=u^4f_4$, $g'=u^5(1+u g_6)$. The strict $E_8$ section is $u=0$, where the leading coefficient is a unit. In the chart $t=vs$, $f'=f_4$ and $g'=v+g_6$. Along the exceptional divisor outside the strict section the latter has a simple zero in the fiber coordinate. There is no forced non-minimal curve after the blow-up. The smooth base fan is the star subdivision adding the sum of the two center rays. In the basis $(S,H,E)$, the new rigid classes $(S-E,E,H-E)$ have determinant $-1$. The curve has $\bar K\cdot C=-14$ and $\deg N_{C/B}=-16$. Thus $E^3=16$, and the transformed anticanonical cubic is $632+42-16=658$. The exact section count verifies the three rigid prime classes. With flat elliptic Leray data, $\chi(\mathcal O_{Y_D})=-\bar K' D^2/2$ by surface Riemann–Roch. This gives 1 for $E$ and $H-E$. In the smooth Leray benchmark, $K_{B'}|_E$ and $K_{B'}|_{H-E}$ restrict with degree $-1$ on the ruling fibers, so both have vanishing cohomology. Flux, charged zero modes and the actual M5 prefactors require separate calculations. [Blowing up forced curves, pp. 12–13](https://www.alphaxiv.org/pdf/1511.03209?page=12)

The residual discriminant of the pushed-down minimal model on $B_{17}$ restricts to degree $36+(10-12)17=2$ on $S$. Indeed $f,g$ have orders at least 4 and 5 along $S$, and minimality requires $g_5$ nonzero so the discriminant has order 10. A nonexceptional vertical divisor pushes down to the preimage of a plane curve and consumes residual degree at least its multiplicity. Along $C$ the residual order is at most 2 by the same restriction. The blow-up subtracts 12 from the total discriminant order at $C$, giving order at most zero on $E$. A generic bundle fiber away from $C$ supplies the degree-24 bound for horizontal primes. For the original negative sections this bound uses only the effective residual discriminant and hence applies to minimal Weierstrass tunings beyond a choice of Tate form.

To check the coefficient weights in the fixed-divisor argument, set $v=tu$ in the published cubic and remove $u$ on the open chart. Completing the square gives the branch polynomial $(s_5+ts_6)^2-4ts_9(s_1+ts_2+t^2s_3)$. Its binary-quartic homogenization is quadratic in the six coefficients. The quartic invariants of degrees 2 and 3 give the Weierstrass degrees 4 and 6. The specialization of the primary Weierstrass formula gives the same weights. The discriminant then has degree 12. [F11 cubic, p. 2](https://www.alphaxiv.org/pdf/1903.00009?page=2), [Weierstrass formula, p. 68](https://www.alphaxiv.org/pdf/1408.4808?page=68)

The weak-Fano controls use all listed fan rays. For $D=\sum a_iD_i$, enumerating integral $m$ with $m\cdot v_i\ge-a_i$ gives $h^0(\mathcal O(D))$. The exact rational vertex enumeration bounds each lattice scan. Principal divisor relations are the three coordinate rows of the ray matrix. The code computes each toric rigid rank in that quotient. The anticanonical polytope is integral and each fan chart has a trivializing section. Its degree follows from the third finite difference of its Ehrhart count. For the product controls, the base polygons give smooth weak del Pezzo surfaces after the listed boundary subdivision. Taking the product with $\mathbb P^1$ adds a Picard direction unspanned by the rigid toric divisors. The volume-6 flux calculation uses the published volume of the $\Delta_8$ family. Individual triangulation ranks for $\Delta_8$ were outside the concrete fan sample. [Quadrillion ensemble and $\Delta_8$, p. 3](https://www.alphaxiv.org/pdf/1903.00009?page=3) <file path="exploratory/wave28_B1_strong_ftheory_nhc_e8_direct_sm/geometry.py" />

## Replay

Use Python 3.13, pytest 8.4.2, Matplotlib 3.10.6, Arial, Poppler and Lean 4.36.0. The W26-1 bundle is opened read-only. Its seven hashes are transcribed from the upstream W27-3A design manifest. The predecessor W27-3B inputs read for the audit had SHA-256 digests `a51acd93879c6a0928a4a5eb20335be8c0c63dc8f7c597ff434f0fd1ff435d26` (report) and `1bf82cdb27a925093cbaf22a424e338391463efc3fa12df2c254bc655b1c8c6a` (results).

From the repository root, set `W26_1_PIN` to the pinned bundle directory and `LEAN` to the Lean 4.36.0 binary if it is outside PATH. Then run

```sh
cd exploratory/wave28_B1_strong_ftheory_nhc_e8_direct_sm
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
nice -n 19 python3 reproduce.py --pin "$W26_1_PIN" --check
nice -n 19 python3 figure.py --check
nice -n 19 python3 verify_lean.py
nice -n 19 pytest -p no:cacheprovider -W error -q
```

The Lean file imports only Init. It checks finite arithmetic implications, the common-factor inequality and the exceptional-only phase identity. Geometric assignments are justified by the toric and local calculations above. The mutation verifier requires ten live arithmetic substitutions to be rejected. Zero remote spend and zero tracked runs. <file path="exploratory/wave28_B1_strong_ftheory_nhc_e8_direct_sm/Certificate.lean" /> <file path="exploratory/wave28_B1_strong_ftheory_nhc_e8_direct_sm/verify_lean.py" />

The first commit `c7968c618d20bffa8ff6ef65fe42df3233b1b423` sealed the three gate files before the main calculations. Check that the diff of those paths from the frozen commit to HEAD is empty and compare SHA-256s with the values below.

| File | SHA-256 |
|---|---|
| design_gate.json | `a52d2e9eefc727b2a0f00f00fd4e2142eaca1828acd3b2de29e51947502eef5f` |
| verdict.py | `4524b50537e96a8683e74fd9b266481c97283dff059b810bdebcdeddc8c9cabc` |
| test_gate.py | `155a0a842e7348f4b86d24b99c5688a9a273d7cc72a5fc312ef9dc903e67a774` |

<file path="exploratory/wave28_B1_strong_ftheory_nhc_e8_direct_sm/design_gate.json" /> <file path="exploratory/wave28_B1_strong_ftheory_nhc_e8_direct_sm/verdict.py" /> <file path="exploratory/wave28_B1_strong_ftheory_nhc_e8_direct_sm/test_gate.py" />
