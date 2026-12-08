# Wave 42 X26-1R independent audit

**Frozen verdict is REFUTED.** The pinned UV evaluator accepts an input whose exactly normalized physical-units $g_2$ equals $10^{300}$. The advertised guard requires every product term to stay below $10^{300}$. The evaluator returns `ADMISSIBLE` with no validation errors. The same calculation just below the threshold is admitted, and the value just above it is rejected. The finding concerns the evaluator's input contract. The independently checked mathematical claims retain the scope described below.

| Probe | Finding | Evidence |
|---|---|---|
| 1. Custody and live replay | Target and freeze matched, with zero quarantined ancestors, all 52 mirror files byte-identical and zero hygiene hits. Live replay gave 47 pytest passes, 15 regeneration checks and 53 Lean theorems with 25/25 mutations killed. | [Custody and replay record](results/custody.json) |
| 2. C1 and M2 | Exact residue, weights and $c_1$ values matched. Independently composed 5,432 PSD cell certificates and verified all four witnesses at 127 exact seam points. Corrected one seam count description. | [C1 and seam record](results/cells_and_seams.json) |
| 3. C2 finite IR | Three moment constraints hold exactly. Independent quadrature and the finite-spin corridor attack are documented below. | [Sum rules](results/sum_rules.json), [corridor sweep](results/corridor.json) |
| 4. M1 UV evaluator | All 21 historical cases passed. Four of 216 new cases differed from the documented expectation. The exact product boundary yields an invalid admission under the advertised guard. | [Black-box responses](results/uv.json), [probe source](uv_probe.py) |
| 5. Minor and primary papers | The corrected decimal is outward and both rational labels match. Four requested primary PDFs were checked. | [Exact witness](results/minor.json), [primary-paper notes](literature.md) |

## 1. Custody and live replay

The target was `2d7ad976731483480fc7aa340900f0ed10494a7c`, the target freeze was `3807f3d8c7ffe8664ef6215c6ecb236c96a4a6e3` and the audit baseline was `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. The audit froze its decision rules at `eb92bb72429538b4b2a7d53011928784cdcc9c47`. Each of the three quarantined ancestry checks returned exit 1 on both baseline and target. The external target mirror matched the 52 Git blobs. The target's test, check and Lean scripts ran on a sparse detached snapshot at the target hash. A preliminary replay with an unpopulated Git index produced two scope-related test failures. The indexed snapshot cleared those failures with the pinned files intact.

The target Lean certificate used only `propext` across 53 theorems. It had zero warnings and zero admissions. This audit's independent pure-Init certificate checked 17 facts without axioms and rejected 6/6 arithmetic mutations. Both used Lean 4.36.0 with one thread.

## 2. Exact C1 and seam PSD

Integrating $\phi(p)=(1-p)^6(23p+30p^2+395p^3)$ gives $\mu_0=1$ and $\mu_2=221/1980$. The heavy-side Compton weight $a(p)=3(1-p^2)/4$ contributes $4\int_0^1 a(p)\phi(p)\,dp=3(\mu_0-\mu_2)=1759/660$. At $J=3$ the degree-zero Jacobi factor is 1. For $x=1$, replacing $a$ with $3/4$ gives $\mu_0/4-\mu_2=137/990$, below the repaired envelope value $1759/7920$.

For each photon functional I reconstructed the exact polynomial blend from its literal coefficient inputs and integrated the photon coefficient $\gamma=4\mu_2(\phi_g)+5\mu_2(\phi_f)-\mu_2(\phi_b)$. The rule keeps the pinned $w_{hg}$ if its net $\gamma-(1759/660)w_{hg}$ is nonpositive and otherwise rounds $\gamma/(1759/660)$ upward to the $1/10000$ grid. The total logarithmic coefficient adds 23 times the sum of the four elastic weights to the linear coefficient of $\phi_g$.

| Witness | Resolved $w_{hg}$ | Net $\beta^2$ | $c_{1,mathrm{tot}}$ |
|---|---:|---:|---:|
| Pure g2 | $2753/10000$ | $-5218553/72072000000$ | 21.605595 |
| RN 2×2 | $1261/5000$ | $-1548803/64864800000$ | 68.97105 |
| RN 4×4 | $7/25$ | $-4807460459/64864800000$ | 72.37045 |
| RN 5×5 | $7/25$ | $-4807460459/64864800000$ | 74.21045 |

I recomposed each cell using a comparison matrix with the certified diagonal floors and worst off-diagonal magnitudes. Congruence normalizes the two photon diagonal entries to 1 and the photon off-diagonal is bounded by the recorded $\rho$. A positive definite comparison matrix certifies positivity for all signs by bounding the quadratic form below on the component-wise absolute vector. A separate direct calculation generated the Jacobi coefficients from their differential equation, integrated the polynomial and rational pieces and used a unit-triangular LDL factorization for all off-diagonal sign assignments. The all-zone composition uses the supplied constituent interval bounds. The direct calculation independently tests those formulas at the 127 pinned seam coordinates. Its smallest certified pivot was about $1.69152\times10^{-8}$.

The Arb enclosures give $\kappa_0\approx1.01746459031529253$ and $\kappa_{20}\approx1.00041094189792561$. The positive Taylor coefficients of $\arcsin t/t$ give monotonicity. At $J\ge 201$ and $B\le 20$, $b\le 20\kappa_{20}<130$. At $x\le 1/10$, $B\le  b\le \kappa_0 B$. The two shifted native coordinates are $B+3\sqrt{x}$ and remain below 21 on the $B\le 20$ cell. The exact low-spin bins and four tail domains cover the stated region.

The target prose describes 21 points in $B<20<b$. Its 21 deliberately labeled angular-gap points consist of nine straddling 20, seven straddling 130 and five straddling 165. Across all labels, 18 points satisfy $B<20<b$. Every one of the 127 points passed.

![Seam pivots for the four witnesses](figures/seam_pivots.png)

The dashed guides show $B=20,130,165$. Markers show rounded interval lower endpoints from deterministic calculations. [Vector PDF](figures/seam_pivots.pdf)

## 3. MPS moment constraints and finite-IR attack

The moment system is independent of $\epsilon$ after removing the row scale $\epsilon^{2m+1}$. Its $m,k$ entry is $\int_0^1 s^k(1-s)^2(1+s)^{2m}\,ds$ for $m,k=0,1,2$. I solved it in exact rationals for the three graviton-pole polynomials at all five named scales. The first three even moments are unchanged and the next even moment changes. The photon normalizations, zero conditions and RN forward duality cancellation follow from those equalities. Integrating each monomial divided by $p^2$ leaves rational terms plus logarithms of $\epsilon$ and 2. Independent 80-digit quadrature in $\log p$ matched the closed forms to $2.6772123\times10^{-76}$ or better in 15 checks, including $H_0/m_e$.

For $P_n^{(0,\beta)}(1-2y)$, the absolute coefficient of $y^k$ is $\prod_{j<k}(n-j)(n+\beta+1+j)/(k!)^2$. The arithmetic mean of the two factors is $\omega=n+(\beta+1)/2$. The series with terms $\omega^{2k}t^k/(k!)^2$ is $I_0(2\omega\sqrt t)$. The bound for the moment-annihilated perturbation follows by factoring $(y_{\max}/t)^3$ out of the absolute tail when $t\ge  y_{\max}$. For a kernel multiplied by $1-y$, the absolute series bound acquires $1+t$. The rational photon kernels use $(I_0+t)/(1-t)$ and $I_0+t/(1-t)$, respectively, with $t<1$.

The attack used 574 distinct spin-scale-coordinate triples, including corridor-edge points, angular-seam neighborhoods and high-$x$ points where permitted. It enclosed 6,025 finite-IR diagonal values and checked 5,995 error bounds. Every tested diagonal was positive and every bound held. The smallest tested lower endpoint was about $3.3744924650\times10^{-12}$ for $d_3$ at $J=10{,}000$, $x=1$ and $\epsilon=10^{-6}$. At the forward boundary the exact RN $V_-$ null mode was treated separately. The sampled result covers the five named scales and eight required spins. The AM–GM argument establishes the uniform perturbation bound.

![Lowest finite-IR diagonals by spin](figures/corridor_diagonals.png)

Each marker is the minimum over the deterministic grid for the indicated spin and IR ratio. The horizontal axis lists the eight tested spins at equal spacing. The three smallest IR ratios give nearly coincident minima. [Vector PDF](figures/corridor_diagonals.pdf)

## 4. UV guard counterexample

The physical-units input below has $M_{\rm eff}=10^{40}$ and $M_P=10^{60}$, which satisfies $M_{\rm eff}<M_P/2$. All individual input magnitudes are within their input caps. The normalized $g_2$ is exactly $10^{100}(10^{40})^2(10^{60})^2=10^{300}$.

```json
{
  "units": "physical_GeV",
  "M_s": "1e40",
  "M_KK": "1e40",
  "M_P_GeV": "1e60",
  "g_2": "1e100",
  "f_2": 0,
  "g_3": 0,
  "beta": 0,
  "c_R2": 0,
  "c_hpsi": 0
}
```

The isolated evaluator returned `ADMISSIBLE` with minimum single-channel margin 108.1333 and minimum coupled margin $10^{300}$. Multiplying the input $g_2$ by $0.999999999$ preserved admission, while the factor $1.000000001$ gave a structured `term_magnitude_guard:g2` rejection. This pins the equality discrepancy. A second boundary test at $\beta^2=10^{300}$ proceeded to a single-channel rejection, bypassing the documented numerical guard. The source comparator is strict greater-than.

Other findings were admission of a numeric string with 65 leading spaces after trimming, and an uncaught integer-to-string `ValueError` on an oversized integer supplied directly in the `units` field. The JSON adapter rejected malformed syntax before calling the evaluator. The Python API handled JSON-decoded nonfinite numbers with structured rejection. A changed byte in the bounds file and a missing bounds file each produced structured rejection in isolated children. The numeric subnormal $5\times10^{-324}$ produced a finite logarithm of about 744.4281 and retained the large-negative-$g_2$ rejection.

## 5. Outward rounding and primary papers

The audited high-spin cutoff witness gives an upper-side evaluation near $-2.70129678676\times10^{-21}$. It is below $-2.70129\times10^{-21}$ and above $-2.7013\times10^{-21}$. Independently integrating the exact degree-two Jacobi kernel for the $\phi_{30}$ negative control gives $I_3=-43/77$ and $K_3=-61/572$. The older cutoff lane supplies a refuted negative control and a pinned witness location.

The HMRV attribution, Eq. (1.12), and the three other PDF checks are recorded in [primary-paper notes](literature.md). The finite-IR tests concern the specified mathematical functionals and the software input contract. The MPS smearing is a separate construction from the two papers' nonlinear regulators.

## Reproduction

The audit passed 11 pytest tests and 13 of 13 reproduction checks with both the live-target and full interval replay options enabled.

Run these commands from the audit lane in a Git checkout with the pinned commits and the target artifact mirror available. The defaults use a local CPU with one computational thread. The optional live-target flag also executes all four original commands on a temporary detached snapshot and checks their counts.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
uv run --offline --no-project --with python-flint==0.9.0 --with mpmath --with matplotlib --with pytest python -B reproduce.py --check
uv run --offline --no-project --with python-flint==0.9.0 --with mpmath --with matplotlib --with pytest python -B -m pytest -W error -p no:cacheprovider
python3 -B lean_verify.py
```

For the original live-target replay add `--live-target` and make `sympy`, `numpy` and `scipy` available to the selected Python environment. The target artifact directory can be supplied through `AUDIT_ARTIFACTS_ROOT`. Pass `--full` to regenerate the interval seam and corridor sweeps. The font can be supplied through `AUDIT_ARIAL`. Both figures regenerated byte-for-byte. The PDFs embed ArialMT exclusively, and the 2070 × 1110 PNGs are tagged at 300 dpi. Both formats were visually inspected. Remote cloud and GPU spend was \$0.
