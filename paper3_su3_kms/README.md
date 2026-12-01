# Paper III: Finite-$N$ Gauged Thermal KMS Bootstrap for $SU(3)$ Matrix Quantum Mechanics and 3-Matrix BMN Fuzzy Spheres

- **Manuscript PDF:** [`su3_thermal_kms_bootstrap.pdf`](su3_thermal_kms_bootstrap.pdf) (23 pages, 5 Arial vector figures)
- **LaTeX Source:** [`su3_thermal_kms_bootstrap.tex`](su3_thermal_kms_bootstrap.tex)
- **Associated Code & Lean 4 Proofs:** [`exploratory/bmn_3mat_kms_bootstrap/`](../exploratory/bmn_3mat_kms_bootstrap/) (and 4-matrix Mini-IKKT extension in [`exploratory/mini_ikkt_4d_bootstrap/`](../exploratory/mini_ikkt_4d_bootstrap/))

## Key Verified Results

- Exact finite-$N$ Cayley–Hamilton and coset-superselection closure for gauged 1-, 2-, and 3-matrix $SU(3)$ quantum mechanics (`829x–830x` bound collapse in 1-matrix, `52,122x` in free 2-matrix, `97.3x` in 3-matrix $SU(2)$, `12.8x` in Pure 3-matrix $SU(3)$ Yang–Mills).
- `18` zero-`sorry` Lean 4.36.0 theorems (`12` `TracialAlg` / coset superselection + `6` 3-matrix BMN $SU(2)/SU(3)$ theorems).
- Non-circular `99,124`-state $SU(2)$ 3-matrix exact diagonalization (`1.31e-15` free Molien series match at `T = 0.50`), certified `closed_deg8 + kappa_lmi` BMN KMS SDP separating $SU(2)$ (`H_min = -9.383`) from $SU(3)$ (`-43.530`), and emergent $SU(3)$ short-range thermal entropic attraction (`dF_W = -1.50` at `r = 2.0`).

## Build

```bash
cd paper3_su3_kms
pdflatex -interaction=nonstopmode su3_thermal_kms_bootstrap.tex
pdflatex -interaction=nonstopmode su3_thermal_kms_bootstrap.tex
```
