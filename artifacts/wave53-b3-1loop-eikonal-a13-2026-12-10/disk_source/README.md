# Wave 53 direct disk source

The source is the Wave 51 five-point audit merged at
`9861f1d2d87083e2f16fbb0b0dd71d1960064a86`. The pinned files in that tree are
`exploratory/wave51_audit_x_horizon_page_5pt_r3/regge.py` (Git blob
`ab10b5cf1408cde6c4be2d880d8baf4253a4a62d`) and
`exploratory/wave51_audit_x_horizon_page_5pt_r3/five_tree.py` (Git blob
`832afa9fd9919aaa57100099fd3434f46080376d`). The first supplies geometry,
sector labels, cyclic order selection, and the direct series. The second
supplies the spinor components, KLT sine weight, gamma quotient, and bump
prescription. The runtime needs Python and mpmath.

The optimized evaluator keeps 112-digit kinematics and tests successive
doubled cutoffs of the order-22 tail recurrence. Integer Horner evaluation
accelerates the summand recurrence, with an independent scale for the
summand mantissa. When a shifted polynomial comparison gives a sufficiently
small absolute tail bound, the evaluator can finish before the next doubled
cutoff. The reported cancellation estimate includes the series cutoff drift
or absolute tail bound, plus a rounding allowance. It is a numerical
diagnostic. Each fixed-tension point is repeated with the audit's initial
cutoff and relative tail tolerance. The reference values use the latter run.

Tensions use `T=(7+3z)/4` with `z=x` or
`z=x-i(1-x*x)/5` for `-1<x<1`. Integration includes the complex path
derivative and normalizes the bump by its real-line integral in the
`x` coordinate. Composite 16-node Gauss–Legendre panels are compared
with both halves at order 16. The stopping criterion sums the magnitudes
of the complex local differences and divides by the magnitude of the fine
integral, independently in each sector. The signed global drift is also
reported. A row that reaches the panel limit retains its measured drift and
a false convergence flag. This is a finite mesh comparison at width 1.

Tiny fixed-point probes took about 0.13–0.25 seconds per optimized node
locally, with roughly 5,000–30,000 recurrence terms. Production time scales
with the number of evaluated nodes, which is reported per contour. For
example, 4,000 nodes at 0.20 seconds each cost about 13 worker-minutes.
The high-energy real contour has the most rapid tension variation and may
need several thousand nodes. The budget estimate has no Spark timing input.
