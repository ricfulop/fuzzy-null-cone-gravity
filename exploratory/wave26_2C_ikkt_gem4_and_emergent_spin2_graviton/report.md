# Wave 26 Track 2C

**GEM-ONLY.** `link2_full_pass_granted = false`. The fourth-order planar calculation extends all ten inherited ten-dimensional Gaussian charts. SO(3) retains the lowest free-energy density among the compact-window roots at both orders, while every branch fails the frozen two-order stability rule. The gravity audit establishes a positive leading induced Einstein–Hilbert coefficient and a two-polarization Fierz–Pauli control. Establishing a healthy sourced infrared GR sector on a dynamically selected Lorentzian background remains open.

## Planar Gaussian expansion

Each cell is the lowest free-energy density $f$ among strictly extended roots in the compact-extent window, followed by the sampled directional plateau radius $w$. The window is $0.075\le r^2\le0.22$. A dash indicates that the bounded search found no qualifying window root. Root totals include all admitted stationary points in each sector, including contracted or nonpositive extents.

| Sector | Order 3 $f$ / $w$ | Order 4 $f$ / $w$ | Window-minimum $\Delta f$ | All roots 3 / 4 |
| --- | ---: | ---: | ---: | ---: |
| SO(2) | 2.552271 / 0.022 | 1.461431 / 0.019 | −1.090839 | 13 / 33 |
| SO(3) | −1.470140 / 0.013 | −3.368644 / 0.017 | −1.898504 | 8 / 19 |
| SO(4) | 0.696885 / 0.009 | 1.171407 / 0.006 | +0.474522 | 2 / 4 |
| SO(5) | 1.327288 / 0.009 | — | — | 4 / 0 |
| SO(6) | 1.533266 / 0.010 | — | — | 4 / 1 |
| SO(7) | 1.620943 / 0.011 | — | — | 2 / 0 |

The inherited extreme SO(2) stationary branch continues from $f=-16.183640$ to $-18.693022$. Its compact extent stays below the window ($r^2=0.02750\to0.02967$). Its radius stays at 0.008. The maximum sampled $|\delta f|$ at the required radius 0.05 grows from 2.024 to 2.156 against a tolerance of 0.05. The branch survives as an unstable PMS candidate in the truncated-order sense. There is also a distinct order-4 SO(2) stationary candidate at $f=-187.722199$, with $r^2=3.34290$ and radius 0.002.

The lowest window SO(3) root continues in the same A.37 chart. Its radius grows from 0.013 to 0.017, its free energy shifts by −1.898504, and its maximum log-covariance shift is 0.359860. The frozen requirements are $w\ge0.05$ at each order, $|\Delta f|\le0.25$, and log-covariance shift at most 0.35. None of the order-4 window roots reach the width threshold. The SO(3) ranking is a restricted Euclidean result. It gives insufficient evidence for a converged physical minimum or dynamical Lorentzian $3+1$ selection.

The pipeline matches 30 inherited exact polynomials, replays all 33 inherited order-3 roots, finds 57 order-4 roots and has maximum refined PMS residual $4.787\times10^{-60}$. The order-4 two-flavor coefficient is exactly −201 under independent moment-to-cumulant extraction. The [root and continuation data](gem_results.json) retain window and unrestricted rankings. The [rational polynomial coefficients](gem_polynomials.json) include all vertex compositions at each order.

![GEM free energy and plateau radius](summary.png)

**SO(3) has the lowest free energy in the sampled compact-extent window, with a width below the frozen threshold at both orders.** Panel (a) shows the lowest sampled window root and panel (b) its directional width. Missing points indicate an empty window. These are deterministic finite-order calculations with no sampling error bars. [Vector figure](summary.pdf)

## Gravity on the projected fuzzy hyperboloid

| Audit | Result | Scope |
| --- | --- | --- |
| Induced Newton sign | $G_{\rm mix}^{-1}=\frac{203316843}{8739962}\frac{m_K^2}{\pi\rho^2}>0$ in the finite trace control | Leading mixed quartic term on open FLRW times spin-$1/2$ fuzzy $S^2$, with $n=3$ and $m_KR=10$. The rigid product is off shell in the bare massless model. |
| Spin 2 and Ward identity | Two positive TT residues in the Fierz–Pauli control. Exact symbolic Ward identity and 16 exact-arithmetic probes. | Matrix covariance gives $\delta E_B([\Lambda,T])=[\Lambda,E_B]$. The full reduced one-loop operator and sourced TT residues remain unverified. |
| Scalar, vector and ghost modes | The published local matrix calculations include an extra scalar or additional non-Ricci-flat branches under their respective assumptions. | The extra pole in the truncated local frame kernel can have a negative inverse slope relative to the massless branch. Physical source-coupled residues and stability on an on-shell product remain unresolved. |
| Higher-spin decoupling | Exactly zero compact gap for compact singlets at every fiber spin. The spin-3 scalar-Laplacian proxy is $m/H\to2$ with the positive trace prescription. | The rigid alternative prescription has signed proxy $m^2/H^2\to -4/3$. These are matrix-Laplacian terms. A physical frame pole gap or exact sourced decoupling remains unverified. |

[Derivations, primary sources and replay commands](methods.md) · [Gravity data](gravity_results.json) · [Frozen design](design_gate.json) · [Verdict evidence](result.json) · [Lean verification](lean_status.json)
