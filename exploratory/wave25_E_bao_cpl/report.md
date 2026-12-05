# E-BAO: BAO-only corridor for flat CPL dark energy, gate frozen before any grid

**Verdict at this commit: `OPEN_GATE_PENDING`.** The gate is frozen. G0 (data pins) and G1 (Planck sound-horizon anchor) pass. The calibration fits G2a–c and the map gates G3–G4 are pending. No (w0, wa) map has been computed, and no Σ bound is claimed.

## Question

Which points of flat CPL dark energy, (w0, wa), does DESI DR2 BAO alone allow at Δχ² ≤ 5.991 (2 dof, 95%) when a BBN prior is placed on ω_b? No supernova, CMB or Σ input enters. Is flat ΛCDM, (w0, wa) = (−1, 0), inside the region? The output is a corridor map. It is not a Σ bound.

## Frozen gate

| Gate | What it tests | Grade at freeze |
|---|---|---|
| G0 | sha256 of both DR2 files match the pins; 13 rows in the frozen layout; 13×13 covariance, symmetric and positive definite | PASS |
| G1 | eq. (2) sound horizon at the Planck base within 1% of r_drag = 147.09 Mpc | PASS (147.209 Mpc, 0.081%) |
| G2a | flat ΛCDM, BAO-only: MAP reproduces Ω_m = 0.2975 ± 0.0086 and h r_d = 101.54 ± 0.73 Mpc within 0.5σ; Hessian σ ratios in [0.85, 1.15] | PENDING |
| G2b | flat ΛCDM with the BBN prior: MAP reproduces Ω_m = 0.2977 ± 0.0086 and H0 = 68.51 ± 0.58 within 0.5σ | PENDING |
| G2c | flat w0waCDM, BAO-only: Δχ²_MAP against ΛCDM inside [4.626, 5.049], the paper's 1.7σ band | PENDING |
| G3 | region recomputed at r_d × {0.99, 1.00, 1.01}; ΛCDM membership recorded at each factor | PENDING |
| G4 | continuous MLE agrees to 0.01 across 4 starts; all 72 boundary rays resolved to 0.005 | PENDING |

Pre-registered region rule: profile χ² over (Ω_m, h, ω_b), with the Gaussian BBN term on ω_b, and Δχ² measured from the minimum over the prior box. Threshold 5.991. Prior box w0 ∈ [−3, 1], wa ∈ [−3, 2], w0 + wa < 0. ΛCDM is inside iff its Δχ² ≤ 5.991.

## Verdict classes

| Class | Meaning |
|---|---|
| STOP_DATA_PIN | G0 fails. No physics output. |
| STOP_CALIBRATION | G1 or a G2 calibration fails. No region claim. |
| OPEN_GATE_PENDING | A pre-grid gate is not yet evaluated, or a post-grid gate is pending when a region exists. |
| GRID_UNRESOLVED | G3 or G4 fails. No region claim. |
| GRID_PERMITTED | Pre-grid gates pass and no region has been computed yet. |
| RD_SENSITIVE | ΛCDM membership differs across the r_d bracket. |
| REGION_TOUCHES_PRIOR_BOX | The region reaches a box edge or the w0 + wa = 0 line. Reported as truncated and prior-dependent. |
| LCDM_INSIDE_95 | Region closed inside the box, with ΛCDM inside. |
| LCDM_OUTSIDE_95 | Region closed inside the box, with ΛCDM outside. |

## Pre-grid evidence

- **G0.** DR2 mean: sha256 `9ac154ab…0585`, 13 rows. Covariance: sha256 `252a1432…e509`, 13×13, symmetric, Cholesky succeeds. Both hashes equal the pins and the hashes recorded in the wave17 (17F) and wave19 (19F) data manifests.
- **G1.** eq. (2) at ω_b = 0.02237, ω_bc = 0.02237 + 0.1200 = 0.14237, N_eff = 3.046 gives r_d = 147.209 Mpc. The difference from 147.09 ± 0.26 Mpc is 0.12 Mpc, or 0.081%, inside the 1% tolerance. This checks the sound-horizon fit on the BBN path only. It does not test the BAO likelihood.
- **G2c window.** Using the two-sided coverage convention of the paper (eq. 22), the 1.7σ preference with its ±0.05 rounding (N in [1.65, 1.75)) maps to Δχ² in [4.626, 5.049] for 2 dof.
- Machine record: `gate_status.json`, written by `verdict.py`.

## Source notes

- arXiv:2503.14738 (DESI DR2 BAO). eq. (2): r_d fit. eq. (14): BBN prior. eq. (17): BAO-only ΛCDM, with r = −0.92. Table V: DESI+BBN ΛCDM row. eq. (19): H0. Sec. V: Σ = 0.06 eV when not varied; the profile and MAP conventions. Sec. VI: the text value H0 = 68.50. Sec. VII: priors and constraint; BAO-only w0 = −0.48 (+0.35/−0.17) and w_a < −1.34 at 68%; the 1.7σ preference; the statement that BAO-only posteriors are cut off by the prior; the statement that w_a = 0 is not excluded at 95%.
- arXiv:1807.06209 (Planck 2018 VI). Base ΛCDM, TT,TE,EE+lowE+lensing: r_drag = 147.09 ± 0.26 Mpc.
- DR2 BAO data: CobayaSampler `bao_data` at commit `b7b8a36e`, `desi_bao_dr2/`, Gaussian ALL_GCcomb mean and covariance. Copies are in `data/`.

## Honest Open Limits

1. **The likelihood is not DESI's chain.** The 13-point Gaussian BAO file replaces DESI's MCMC. G2 tests whether our implementation reproduces DESI's published ΛCDM and w0waCDM numbers. It does not reproduce DESI's chains.
2. **The BAO-only w0wa posterior is prior-dependent.** The paper says its posteriors are cut off by the prior box. The Δχ² region is a likelihood statement, but its extent can be set by the box. The touch flags report contact with the edges, and a region touching an edge is not presented as closed.
3. **N_eff is fixed at 3.044.** The DESI BBN prior is quoted at fixed N_eff (eq. 14). The paper quotes 0.02196 ± 0.00063 with N_eff free. That variant is not in this gate.
4. **r_d comes from the eq. (2) fit, not from a Boltzmann code.** A constant fractional r_d bias rescales every BAO prediction and is not absorbed by h. The ±1% bracket (G3) is the guard. The Planck anchor (G1) checks consistency only at the Planck point, to 1%.
5. **Σ is fixed at 0.06 eV.** That is DESI's default when Σ is not varied. The NuFIT floors are sensitivities only. They shift ω_ν by 1.3 × 10⁻⁵ (normal ordering) and 4.2 × 10⁻⁴ (inverted), so the effect on BAO is expected to be small. No Σ bound is produced, and the Σ table is not changed.
6. **Flat CPL only.** No supernovae, CMB, DR3 or Lyα full-shape information enters. The region says nothing about other dark-energy parametrizations or about the physics of dark energy.
7. **Wilks is an approximation.** Δχ² ≤ 5.991 for 2 dof assumes a regular likelihood near the boundary. Near the prior edges this may fail, which is why contact with the edges is flagged separately.
8. **H0 has two values in the DESI paper.** Eq. (19) and Table V give 68.51 ± 0.58. The Sec. VI text gives 68.50. The 0.5σ tolerance in G2b covers both.
9. **Scope of the claim.** Nothing here claims evidence for or against evolving dark energy. The paper's statement that w_a = 0 is not excluded at 95% for BAO-only data is a prediction that the map will be checked against (G2c and the map), not an input.

## Reproduce

From the worktree root:

```
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 python3 exploratory/wave25_E_bao_cpl/verdict.py
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 python3 -m pytest -p no:cacheprovider -W error -v exploratory/wave25_E_bao_cpl/test_gate.py
```
