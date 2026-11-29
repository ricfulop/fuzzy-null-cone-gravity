# Replaying saved radial-stencil evidence

The [256-interval refinement](collected-third-radial-refinement.md) records
the five neighboring raw unknowns at each prescribed physical probe. The
standalone [replay utility](../../verification/quantum_bridge/replay_raw_grid_diagnostics.py)
uses only terminal result JSON. It imports no project solver, constructs no
field, and evaluates no source or inverse. It does not enter the active
experiment's source manifest or change any acceptance threshold.

Three output statements have different meanings:

- `record_integrity_passed` checks the retained field/mode/probe coverage,
  saved normalizations, aggregate gates and available arithmetic records.
- `operand_replay_complete` states whether every expected mode has all six
  probes and all five operands. The historical parent lacks those operands.
- `recorded_raw_gate_passed` preserves the actual numerical gate. A consistent
  record of a failed gate remains a failed scientific result.

Expected mode sets come from the separately saved `second_fields` base
diagnostics, including each of the three York first inverses and its second
inverse. They are not inferred from whichever probe rows happen to survive.
Input file and decoded JSON hashes are retained. Compressed inputs are decoded
from the same bytes that were hashed. Outputs are created exclusively; an
earlier audit is never overwritten.

## Exact finite-stencil identity

Let $v_j$ be the saved raw unknown at $r+jh$, for $j=-2,\ldots,2$.
Let $L_4$ be the fourth-order diagnostic and $L_{\rm n}$ the native
three-point radial operator. Both include the identical modal potential
$-\ell(\ell+1)v_0/r^2$ and forcing $\alpha f$. On these finite data,

$$
\begin{aligned}
(L_4-L_{\rm n})v
={}&-\frac{v_{-2}-4v_{-1}+6v_0-4v_1+v_2}{12h^2}\\
&+\frac{v_{-2}-2v_{-1}+2v_1-v_2}{6rh}.
\end{aligned}
$$

The potential and forcing cancel exactly in this identity. Separate floating
operation orders need not cancel them bit for bit. The utility therefore
performs two different checks: it reproduces the recorded binary64 operation
order, and independently forms both stencil coefficient vectors as exact
rationals on the serialized inputs. The exact coefficient difference must
equal the displayed identity.

If $R_4^{\rm fl}$ and $R_{\rm n}^{\rm fl}$ are the replayed binary64 outputs,
and $R_4^{\rm ex},R_{\rm n}^{\rm ex}$ are the exact rational stencil values,
the computed quantities

$$
e_4=|R_4^{\rm fl}-R_4^{\rm ex}|,\qquad
e_{\rm n}=|R_{\rm n}^{\rm fl}-R_{\rm n}^{\rm ex}|
$$

are exact rational differences with upward binary64 displays. Their sum
bounds the discrepancy between the **exact difference of the two binary64
outputs** and the exact stencil defect. An additional rounded floating
subtraction of those outputs has its own rounding error; it is not included.
These quantities bound only evaluation arithmetic on the stored floats.
They do not bound the linear solve, spatial truncation, source construction,
interpolation, or physical solution error.

For a sufficiently smooth resolved function, Taylor expansion gives

$$
(L_4-L_{\rm n})u
=-h^2\left(\frac{u^{(4)}}{12}+\frac{u^{(3)}}{3r}\right)+O(h^4).
$$

A small native residual can establish consistency with the sampled discrete
equations. It cannot replace the fourth-order acceptance test. A smaller
fourth-order residual on a finer grid is useful comparative evidence, but two
grids do not by themselves certify a solution error, an asymptotic convergence
order, or the unresolved first-field errors. In particular the second York
source changes when its computed first inverse changes with the radial grid.
Comparisons therefore retain each saved source value rather than assuming
that all five fields have identical forcing across grids. This radial mesh
comparison is not the gravitational free-mode large-N limit.

## Applying the audit

From `paper2/`, after both result files are terminal and archived:

```bash
python3 -B verification/quantum_bridge/replay_raw_grid_diagnostics.py \
  --result /absolute/path/refined-results.json \
  --parent /absolute/path/collected-third-initial-results.json \
  --output /absolute/path/new-stencil-audit.json
```

The optional parent comparison matches exact `(field, ell, m, radius)` keys,
records source equality or change and raw-value differences, and reports
residual ratios only when the parent residual is nonzero. It never assigns a
convergence order. Both current and parent record-integrity flags enter the
combined printed flag and exit status. Exit zero can accompany a faithfully
recorded failed physics gate or unavailable historical operands.

The first application used only the archived failed parent
`469b40c7-ff18-4f4d-82fd-4fbada6d1dfa`. The
[reviewed replay output](data/collected-third-initial-stencil-replay-reviewed.json.gz)
and [provenance](data/saved-radial-stencil-replay-provenance.json) identify the
final utility and input bytes separately from the preserved preliminary audit.
Its 3,336 saved normalizations and five
aggregate gates reconcile; exactly the previously reported two u3 samples
fail. All 3,336 operand replays remain unavailable because the parent did not
store its neighbors. This reproduces a limitation of the historical evidence,
not a fresh field calculation. The new full-operand path awaits terminal
refinement data.
