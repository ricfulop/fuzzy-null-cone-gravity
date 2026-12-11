# Wave 56 Track 1A | Independent audit of PR #140

**AMENDED.** The boundary and matter obstructions reproduce. The favorable observer value is a maximum-based proxy assembled from two separate defects. It remains small on several low-angular-momentum states with an independent dressing clock. Excited geometry, a matter-entangled state, and the angular cutoff break that tolerance. Identifying the dressing clock with the orbital radial register introduces a mixed boost commutator, even on the headline state.

## Custody and method

Pinned base `42f5bde5fddc7a2c325381e58d131728b76ce496`. Task-0 freeze `66847e4c67a0ddf76d34b8b83383349da3e0b2dc` has the base as its immediate parent and adds exactly the gate, verdict implementation, and gate tests in each of two byte-identical directories.

| Frozen path in each directory | SHA-256 |
|---|---|
| `design_gate.json` | `01c826c4e99bd5507f6a843ccbc3ee02ea20e86937421373b33ee9fc3445c58f` |
| `verdict.py` | `d8d708963af3f73d2f25317c5afa71b8592bd4390d840802dcbc100ac41d16c2` |
| `tests/test_gate.py` | `acc994aecd56056fcd3327772e2124f6e6e25ba9bc02bc0e82cfd127cb01454e` |

All work uses local CPU. No paid compute, Spark jobs, cloud GPUs, pushes, PRs, or GigaLean VBM writes occurred. The pinned target was replayed in a fresh nonshallow single-branch clone. The archive verifier can replay the independent numerics, both Lean checks, and figure encoding offline. Target tamper fixtures and current declaration pins are replayed separately with a disposable target clone and live GET requests, respectively.

## 1 | Target replay and hostile evidence

The untouched target passed 9/9 pytest tests and its offline verifier. The 39-fixture table records 30 rejections and nine acceptances at the layer tested. Typed metrics, duplicates, nonfinite literals, unhashed changes, and a frozen threshold edit were rejected. A changed selected metric could keep the original verdict. Rehashing the provenance only binds bytes. The target still accepted mutations to unpicked E1/E2/E3 rows, an extra Lean-audit field, and an extra verdict field. The dedicated pin and figure checks rejected the altered role and extra figure-audit field. The full target verifier passed a committed composite with the three unpicked-row edits, an extra Lean-audit field, a substituted headline metric, and an extra verdict field after the files were rehashed. See [fixture ledger](results/hostile.json).

For the counterfactuals, F0 uses frozen evidence. F1, F2, and F3 set the selective-success metrics for E1, E2, or both E3 paths to unity, respectively. F123 sets all of them to unity. F0–F3 returned `PARTIAL_ESCAPE_WITH_BOUNDARY_COST`. F123 returned `OBSTRUCTED_NONFACTORIZED_NO_GO`. These are classifier ablations.

## 2 | Edge modes and covariant matter

The independent implementation uses occupation-bit CAR signs for the slab, principal-series radial links for the geometric shell, Cartesian spin-1 intertwiners for the corner, and a Hermitian basis for the projected linear least-squares problem.

| Check | Independent result |
|---|---:|
| Width-two slab dimension and Gauss violations | 480 and 0 |
| Transverse flux populations | 256 and 224 |
| Vertical parity populations | 240 and 240 |
| Slab gap and stress norm | 1.166277859729 and 8.788626737872 |
| Two even-sector norms and odd norm | 6.618429363, 7.921788034, 2.000000000 |
| Normalized even floor, including arbitrary deformation mixing of fixed sectors | 1.000000 for Z2 and U(1) |
| Covariant corner, all nine first-order rotation–boost defects | Exactly zero in the Cartesian basis |
| GN corner, three first-order boost–boost defects | $2\sqrt{2/3}=1.632993162$ each |
| Breaking corner charge with rotation mixing of size 0.25 | Charge commutator 0.5, rotation defect 0.25 |
| E2 spin-1 rotation–boost and fitted all-15 residual | $3.55\times10^{-16}$ and 1.041008464 |
| E2 classical Whitehead coboundary, boost–boost | $3.83\times10^{-16}$ |
| Real-q coboundary at area $2^{14}$, boost–boost | $2.58\times10^{-7}$ |
| Non-Hermitian Minkowski-vector control | Exact undeformed and coboundary closure, boost–boost defect 2 for the direct spin-1 shift |
| Arbitrary scalar deformation, full-shell floor | 1.000000, including active matter rotations |
| Arbitrary Hermitian deformation, projected all-15 and edge | Interior below $5\times10^{-15}$, edge 2.000000, trace bound 1.500000 on $f_{N=2}\otimes V_1$ |

The two transverse populations follow from $8\cdot8$ split-site pairs and $2\binom82$ same-site pairs, with four gauge labels per pair. For the even-sector lower bound, the undeformed generators are sector diagonal. Each diagonal block of a commutator is traceless even when the searched deformation mixes sectors. Vanishing deformation attains the single-relation lower bound. The control that inserts mixing into an undeformed rotation loses the charge and rotation conditions used there. The E2 scalar has the same obstruction within an invariant matter eigenspace, including the tested globally traceless choice. If $PR_{xy}P=0$, then $\mathrm{tr}(QR_{xy}Q)$ carries the full scalar trace. Thus $\|QR_{xy}Q\|\ge d/d_Q$ for the unit scalar source. The Whitehead result tests the linear variation of the finite-regulator defect. [Numerical ledger](results/physics.json).

## 3 | Observer stress tests

E3a independently gives the compressed oscillator identity $[q,p]-iI=-iK|K-1\rangle\langle K-1|$. At $K=128$ the full defect norm is 128 and the shape-28 clock sees $5.50\times10^{-15}$ before geometric contributions. The corresponding rotation defect has state norm 6.84. With exact rotations the fixed-axis scalar has normalized trace floor 1.

For E3b, both constructions below use $K_i^{obs}=\{q_i,H(T)\}/2$ and $H(\tau)=\sqrt{P^2+9+6\lambda_\tau}$. Norms in the table use $4\pi\|T\|/A$ as the denominator. The headline inputs are $A=2^{23}$, $K=128$, shape 28, $N=16$, $l_{\max}=3$ and $\rho=1$.

| Headline diagnostic | PR #140 | Independent |
|---|---:|---:|
| Full observer rotation Frobenius error | $3.7091\times10^{-14}$ | $3.7091\times10^{-14}$ |
| Largest observer block Hermiticity Frobenius error | $6.2647\times10^{-14}$ | $6.2145\times10^{-14}$ |
| Quadrature proxy | $2.9699\times10^{-7}$ | $2.9729\times10^{-7}$ |
| Proxy ratio $K=128$ to $K=16$, fixed shape | $5.0993\times10^{-14}$ | $5.1044\times10^{-14}$ |
| Full $xy$ boost–boost norm, 30 power steps | $2.03239\times10^9$ | $2.03239\times10^9$ |
| Full $xy$ norm, converged Lanczos estimate | — | $2.03407\times10^9$ |

### 3a | State and Brown–York ceiling dependence

| State or energy test | All-15 relative residual or outcome |
|---|---:|
| Independent clock, headline $l=1,m=1$, $\omega_0=0$ | $2.997\times10^{-7}$ |
| Independent clock, $l=0,m=0$ | $2.841\times10^{-7}$ |
| Independent clock, $l=2,m=2$ | $3.038\times10^{-7}$ |
| Independent clock, equal $l=1+2$ superposition | $3.028\times10^{-7}$ |
| Independent clock, $j=4,m=2$, $\omega_0=4$ | $1.486\times10^{-6}$ |
| Independent clock, coherent matter-correlated branches at $\tau=-5.62107,8.78863$ | $1.064\times10^{-6}$ |
| Ceiling stamp $q=123$, $\omega_0=4$ | $E=127$, survives at the ceiling |
| Ceiling stamps $q=124,127$, $\omega_0=4$ | $E=128,131$, removed completely |
| Excited geometry, total probability removed from shape-28 profile | $6.486\times10^{-36}$ |

The matter state uses equal amplitudes with different observer and geometric states in the two orthogonal eigenbranches of the independently rebuilt stress operator. For the common radial register the last admitted stamp $q=123$ already has all-15 residual $3.691\times10^8$. Ground-state $\omega_0=0$ admits every input $q$ in the finite grid. The fibers use the implemented shell cost $\omega=2(j-s)$.

### 3b | Tensor product and the mass shell

For independent registers the residual of each relation is $R_G\otimes I+I\otimes R_O$. On a unit product vector its squared norm equals
$\|R_G\phi\|^2+\|R_O\psi\|^2+2\operatorname{Re}(\langle R_G\phi,\phi\rangle\langle\psi,R_O\psi\rangle)$.
An explicit Kronecker witness gives exact norm 3 and quadrature $\sqrt5$. Even when the cross term vanishes, quadrature of separately maximized residuals need not equal the maximum of relation-by-relation quadratures. The target uses only the geometric $xy$ boost defect in its proxy.

For the shared register, the total generators act on $H_G\otimes H_{obs}\otimes H_M$. The geometry step $\Delta\omega$ shifts the same radial label by $-\Delta\omega$. Both generators are compressed to $\omega+q\le K-1$ with $0\le q<K$. Consequently $[K_i^G,K_j^{obs}]+[K_i^{obs},K_j^G]$ contributes. The headline state gives $1.293\times10^{-7}$ maximum rotation–boost residual and $1.013\times10^5$ maximum boost–boost residual. The excited state gives $2.060\times10^5$ overall. This is a specific coupled realization. A different shared-clock generator or constraint would require its own calculation.

The observer mass-shell difference $K_i(H(T))-K_i(H(0))$ acts on all three axes. On the headline state the relative norms are 6.131, 6.131, and 4.333. The raw scalar shift of Paper VI has a different operator structure. It is proportional to the identity on each finite geometric and angular block in a fixed matter eigenspace. There the trace of the linearized $xy$ commutator vanishes, while the scalar insertion carries nonzero trace. The normalized defect floor is exactly 1 for the fixed-axis source. The clock proxy depends on the covariant Hamiltonian substitution.

### 3c | Resolution and cutoff

| Radial grid and angular cutoff | Full $xy$ norm (Lanczos) | State on angular wall |
|---|---:|---:|
| $K=128, l_{\max}=3$ | $2.0341\times10^9$ | $3.1753\times10^7$ |
| $K=160, l_{\max}=3$ | $3.1811\times10^9$ | $3.1753\times10^7$ |
| $K=160, l_{\max}=4$ | $3.3198\times10^9$ | $3.3848\times10^7$ |

At fixed angular cutoff the last grid step gives a norm ratio of 1.564, close to $(160/128)^2=1.5625$. This is finite-grid scaling. The missing $l\to l+1$ boost link creates an angular wall. The $K=160$ interior seed with $l=1$ remains near $3\times10^{-7}$ in the independent-clock construction. The measured proxy ratio compares finite grids and leaves the deformation and roundoff floor at large $K$.

![State dependence](figures/clock_state_dependence.svg)

*Figure 1. The independent-clock residual crosses the target tolerance with excited geometry and matter entanglement. The shared radial clock raises the boost–boost residual further. Dots and diamonds report deterministic single-state values.*

![Cutoff dependence](figures/clock_cutoff_norm.svg)

*Figure 2. The observer's full $xy$ boost–boost residual grows close to quadratically at fixed angular cutoff over the last grid increment. The angular-wall state remains large at each tested cutoff. Points are deterministic estimates.*

## 4 | Formal and live checks

Lean 4.36.0 compiled 30 target and 26 audit theorems under `-j1 -DwarningAsError=true`. All axiom lists were empty, and 30/30 and 26/26 live semantic mutations failed. Each suite has zero explicit imports, sorry declarations, warnings, and ground-arithmetic filler. The target opening comment says 28, while its file has 30 public parametric declarations. Some are supporting algebra and inequality lemmas. The independent suite proves integer/natural balance identities for sector counting, the corner coefficient, quadrature, the two projection boundaries, and the fixed-axis trace. The Lean results do not certify the numerical operator builds.

The four HTTPS GET responses matched the frozen heads and declaration signature digests. Counts were 50, 8, 12 and 41, summing to 111. [Lean ledger](results/lean.json) · [Pin ledger](results/pins.json).

## 5 | Portability and scope

The two figures use embedded Arial, vector PDF/SVG and 300-dpi PNG. The PDFs and SVGs contain zero embedded raster images. The PNGs were inspected at their delivered dimensions. [Figure ledger](results/figures.json).

The audit is specific to a width-two INV-1 slab, finite principal-series shells, oscillator grids, selected states, and explicit projection prescriptions. Paper I, Paper II and Paper VI retain distinct nonlinear regulators. The calculations provide state- and regulator-scoped evidence for selective covariance and finite boundary costs. Full Lorentz closure, continuum gravitational consistency, and a construction absorbing the raw fixed-axis scalar shift remain open here.
