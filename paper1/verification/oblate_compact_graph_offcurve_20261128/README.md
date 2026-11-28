# Exact off-curve test for the compact odd graph

This is the source preparation for `n3_odd_compact_graph_offcurve_v1`. It tests the candidate graph in the original odd polar sector at $N=3,m=0,\ell=1,\epsilon=1/100$. Its single specialization in the differential field is $(\hat r,\hat\tau)=(3/2,1/2)$. Runtime and the graph defect are unmeasured. [Exact field method](../../reports/oblate-compact-graph-identity-preparation-2026-11-28/README.md)

## Public interface and authorization

```text
python check_graph_offcurve.py --config CONFIG --output OUTPUT
```

`OUTPUT` denotes a directory. On a future authorized invocation the checker would atomically create `OUTPUT/graph-offcurve-certificate.json` without overwriting an existing certificate. The supervisor uses the run's `outputs` directory. Both entry points in this preparation deny dispatch. The committed configuration has `launch_authorization: null`. The public checker rejects a replacement configuration and every unsupported non-null authorization before any scientific import or runtime probe. A separate reviewed launch revision must bind the trusted configuration bytes, explicit approval, method, UTC expiry and resource limits before either entry point can admit a science invocation.

The prospective budget is one local scientific thread and 2 GiB aggregate, under a single 300 s monotonic deadline starting before preflight. The child must finish by second 165. Replay must finish by the earlier of 120 s after replay starts and second 285. Cleanup and publication finish by second 300. A budget overrun is an operational failure. The intended child is Python 3.12 with SymPy 1.14.0. The checker authenticates three helper buffers and eight governing report READMEs pinned at `fbd43c264d2c7dad7acd1b5335e7305c990ee0ea`, then privately loads the three helpers for geometry. The paths, dependency labels and full digests are in [run-config.json](run-config.json).

## Geometry and exact replay

The six columns are the normalized $\lambda,X,V$ tangents, the two subtracted and scaled shift columns, and the extra symmetric mixed column $C=-x^2 E$. Restore their physical coordinate components at fixed $\epsilon$ before differentiating. The primitive density is $\Sigma/r^2$. The Einstein table uses the positive tensor contraction of the test column with the **full** covariant linearized Einstein tensor. The Gram table uses the DeWitt trace subtraction. The covector on the physical three-component configuration space has rows $(r^2 f_\lambda,f_X,r^3 f_V)$. The scalar kernels are separately checked against the physical DeWitt pairing with the two Hessian coefficients of a lapse $F(r)x$. [Six-column normalization](../../reports/oblate-compact-second-condition-preparation-2026-11-28/README.md)

There are 133 variable-radius primitive kernels. For each one the source derives the raw rational function of $(r,x)$ and checks the exact representation

$$
 \sum_{n,k} c_{n,k}(r)x^{2n}/S^k,\qquad S=1+x^2/(100r^2).
$$

The checker performs this step before specialization. The raw numerator and denominator use lexicographically ascending, unique nonzero sparse monomials. The raw denominator is monic. Replay checks equality by polynomial cross multiplication. Raw multivariate coprimality is outside the replay claim. Each nonzero univariate coefficient fraction **is** reduced and has a monic denominator. All terms of an entry share its angular exponent $k$. The child owns the tensor-to-weight derivation. Independent arithmetic replay starts with the 133 raw weights and their decompositions.

The field specialization uses normalized Taylor grades $u^{(j)}/j!$ through grade 16, with $r\tau'=\tau-1/(1+\delta)$, $\delta=1/(100r^2)$. Memoized exact angular moments start at $J_{n,0}=1/(2n+1),J_{0,1}=\tau$. The checker uses the two recurrences

$$
 J_{0,k}=\frac{(1+\delta)^{1-k}+(2k-3)J_{0,k-1}}{2(k-1)},\qquad
 J_{n,k}=\frac{J_{n-1,k-1}-J_{n-1,k}}{\delta}
$$

for $k\ge2$ in the first and $n,k\ge1$ in the second. Every derivative consumes a known grade. Matrix inversion pivots at grade zero on the first remaining nonzero row, then uses
$I_j=-I_0\sum_{k=1}^j M_k I_{j-k}$. Both inverse products must agree with the identity through the required grade.

Use $G=\Gamma_6,M=r^2G$ and the embedding $B=[\mathrm{diag}(1,r^{-2},r);0]$. In the six-column coordinates the value columns of $D_0$ are $(0,2,1,\delta,0,0)^t/r$ and $(0,-2,0,0,\delta,0)^t$. The slope columns are $BJ_1$, where $J_1s'=(2b',0,\omega')^t$. Check both value and slope tensors against the coordinate Lie derivative. With $W=B^tMB,N_s=B^tMD_0,J_0=W^{-1}N_s$, use

$$
 A_R=-\tfrac12(D_0^t MD_0-N_s^tJ_0),\quad
 J=J_0+J_1\partial_r,\quad J^*p=J_0^tp-(J_1^tp)',\quad
 K=2W^{-1}-JA_R^{-1}J^* .
$$

The field expression for $P$ is $-r^2\delta^2/[8(G^{-1})_{55}]$, with zero-based indices. Define $U_6 v=\sum_{l=0}^2 U_l v^{(l)}$ from the Einstein stencil. Then $Hq=r^2B^tU_6(Bq)$. The local constrained operator is $K_cH$ with $K_c=K-K\mathscr C^*P^{-1}\mathscr CK$. All formal adjoints use $dr$. The source implements the compact parametrization $\mathcal P$ and first-order operators $\mathscr C,\mathscr C^*$ directly. The global weighted mean belongs to the full Dirichlet realization and vanishes on the first compatible compact space. [Local constraint projection](../../reports/oblate-local-constraint-projection-2026-11-28/README.md)

Solve $Ga_0=(4/\epsilon)e_5$, compute $F_0=U_6a_0$, solve $Ga_1=2F_0$, then compute $F_1=U_6a_1$. These four vectors have grades 16, 14, 14 and 12. For $w=r^2B^tF$ and $v=w_V/\beta_V$, form the pair

$$
 f=w_\lambda-\beta_\lambda v,\qquad h=w_X-(a/r+\beta_X)v-av'.
$$

Retain $f$ through 12 and $h$ through 11. The two pairs determine $h_i=df_i'+ef_i$, including all grades through 11 of $d,e$. Put $T_g X=(dX)'-eX$.

Apply $(1,-T_g)\mathcal P^{-1}K_cH\mathcal P(T_g,1)^t$ to each of the twelve exact polynomials $X_j=(r-\hat r)^j/j!$, in increasing order. Their ordinary derivatives at the center give the Kronecker delta. The value for probe $j$ is the normal-ordered coefficient $A_j$. The maximum order of this composition is $1+1+2+2+1+1+2+1=11$. The grade path for the inner graph pair, configuration, curvature, first kinetic image, scalar constraint, correction covector, projected pair and final value is $10,9,7,5,4,3,1,0$. Underflow is structural. A zero of a finite jet leaves the structural order intact.

## Certificate v1

The closed top-level keys are `method_id,status,failure_mode,graph_nonidentity_certified,point,jet_grade,max_operator_order,input_sha256,dependency_sha256,dependency_commits,runtime,controls,evidence,decision,scope`. The point object is exactly the one in the config. Input hashes have keys `checker,config` and the eleven dependency names. The two dependency maps use those eleven names. Runtime contains `python_version,sympy_version` as version strings. All mathematical rationals in the evidence are coprime lowercase hexadecimal `numerator/denominator` strings, with positive denominator, no base prefix and canonical zero `0/1`. Counts, powers and indices are JSON integers. Each jet stores grades in ascending order on the innermost axis.

| Evidence block | Closed layout |
|---|---|
| `specs` | `gram[21]` lexicographic upper triangle, `einstein[3][6][6]` derivative order/test/input, `scalar[4]` in order $a,\beta_\lambda,\beta_X,\beta_V$. Each entry has `num,den,terms`. A raw monomial is `[r_power,x_power,Q]`. A term is `[n,k,num_r,den_r]`, in increasing $n$; radial polynomials are dense in ascending degree. Zero has empty numerator and empty terms. |
| `field_jets` | `r,tau,moments,angular`. Moments are lexicographically sorted distinct requested `{n,k,jet}` records. Angular arrays retain the three primitive layouts. Every jet has 17 entries. |
| `matrices` | `Ginv[6][6],Winv[3][3],ARinv[2][2],J0[3][2],P,betaV`, all through grade 16. `operator_checks` has `H_symmetric,K_symmetric,C_param_zero,CKCstar_P,CKc_zero,KcCstar_zero`. Each requires equality at the formal pair of all normal coefficients through orders 2, 2, 2, 4, 7, 7 respectively. The symmetry checks differentiate the transposed coefficients in the formal adjoints. |
| `witness` | `a0,F0,a1,F1` have six components each. `w0,w1` have three, through grade 12. `rho0,rho1` each have `f,h` through grades 12 and 11. |
| `graph` | `wronskian,d,e`, each through 11, with $W=f_0f_1'-f_0'f_1$. |
| `probes` | Twelve records with `j,graph_input[2],q[3],Hq[3],KHq[3],CKHq,correction_covector[3],projected_pair[2],value`. Grades follow the probe path above. The correction is $\mathscr C^*P^{-1}\mathscr CKHq$; apply $K$ before subtracting. `value` is a single rational. |
| `defect` | `coefficients[12],first_nonzero_index,first_nonzero_value`. The last two are null exactly for a complete zero vector. |

Every evidence key is present. The decision object always has `stage,operand,index,zero_value,failed_pivot_col`. The two dense outcomes have stage `defect_probes`, operand `dense_vector`, empty indices and both final fields null. Each complete scientific outcome exits zero.

| Outcome | Evidence and scientific interpretation |
|---|---|
| `passed`, failure mode null | Twelve replayed coefficients and at least one nonzero coefficient. The first nonzero index and value certify nonidentity of this graph over the field. |
| `unresolved / all_coefficients_zero_at_pair` | All twelve exact values are zero. The graph identity remains undecided. |
| `unresolved / singular_formal_specialization` | Record the first required zero divisor. Ordinary scalar failures record `0/1`. Singular matrices record the first failed pivot column after valid swaps. This is a property of the formal specialization. |

Singular guard order and completed prefixes are fixed. At `field_jets/term_den`, `index=[flat_entry,term]` and only `specs` is complete. At `local_operators`, guard `G6,W,AR,Ginv55,P,betaV` in sequence, with empty indices and the first two evidence blocks complete. At `graph_coefficients/wronskian`, the first four blocks are complete. Replay follows all earlier divisions within the deciding stage. Later evidence keys are null. A failed structural identity, unsupported kernel, precision error, cap violation or incomplete vector is an operational or structural failure with nonzero exit.

`graph_nonidentity_certified` is true only on a pass. `scope.formal_pair_only` is true. The other scope fields are all false: `graph_identity_established,physical_point_value_established,nonzero_all_orders_data_established,E_infinity_trivial_established,finite_stabilization_established,invariant_domain_established,well_posed_evolution_established,final_Dirac_classification_established,physical_DOF_count_established`.

## Controls, telemetry and replay bounds

`controls={case_count,cases}` lists eight ordered `{name,passed}` records. Their names are `variable_kernel_reconstruction`, `fixed_epsilon_einstein_and_gram`, `full_physical_shift_and_adjoint`, `field_derivation_and_moments`, `exact_matrix_jet_pivoting`, `jet_depth_and_factorials`, `graph_leibniz_and_gauge`, and `witness_and_outcome_semantics`. Controls include a variable-radius kernel with a radial denominator, forbidden angular weights, a conformal Einstein fixture, both Lie slope columns, a variable-coefficient adjoint, a required pivot swap, derivative underflow, a nonconstant change of representative, and both signs at derivative order 11. These checks precede production divisions. The actual reconstructed operators must separately satisfy the six identities in `operator_checks`.

Child phases and units are `input_verification/input`, `manufactured_controls/control`, `primitive_kernels/entry`, `field_jets/jet`, `local_operators/operator`, `residual_witness/solve`, `graph_coefficients/graph`, `defect_probes/probe`, `final_export/file`. Each complete phase emits begin/end events with `phase,state,step,of,unit,m,elapsed_seconds`. On singularity the deciding phase ends and export follows immediately. Only export-end adds `output_sha256`, the digest of the raw published bytes. The supervisor owns the terminal evidence marker and acceptance.

The bounded stdlib replay uses the fixed recipe and these ceilings:

- Raw certificate 32 MiB, depth 24, two million JSON nodes, at most nine decimal digits in JSON integer tokens. Duplicate keys, floats, nonfinite values and malformed rationals fail validation.
- Each raw polynomial has at most 4,096 monomials, with at most 65,536 in total. Maximum input degrees in $r,x$ are 256 and 128. Moment indices are at most 64, with at most 128 terms per entry, 8,192 in total and 257 coefficients per radial polynomial.
- Each serialized rational component has at most 8,192 hex digits. Intermediate arithmetic has a 131,072-bit ceiling. Polynomial products have degree at most 2,048 and at most 65,536 intermediate monomials. Replay budgets 20 million primitive work units and guards polynomial products before expansion.
- Archived child telemetry is bounded to 2 MiB with 64 KiB per line. The time, process cleanup and aggregate memory ceilings apply independently of the arithmetic outcome.

A nonzero formal coefficient rejects invariance of this particular graph. The physical value, other constructions of compact all-orders data, and well-posed Hamiltonian evolution remain open.
