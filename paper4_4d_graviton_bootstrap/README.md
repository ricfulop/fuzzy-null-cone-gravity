# Paper IV: Four-Dimensional Graviton S-Matrix Bootstrap, Non-String Causality Obstructions, and Black-Hole Entropy Ceilings

- **Manuscript PDF:** [`four_d_graviton_bootstrap.pdf`](four_d_graviton_bootstrap.pdf) (44 pages, 23 Arial vector figures)
- **LaTeX Source:** [`four_d_graviton_bootstrap.tex`](four_d_graviton_bootstrap.tex)
- **Associated Code & Verification Suites:** [`exploratory/nonstring_4d_graviton/`](../exploratory/nonstring_4d_graviton/) (Attacks 1–4, Sprint 2 Fronts 1 & 3, and follow-on Moonshots 1, 2, and 4)

## Key Verified Results

- **Zero-Truncation & Non-Projective 4D Spinning Bootstrap (Attacks 1 & 4):** Exact coupled $(f,g,h)$ non-SUSY 4D islands (`p_max = 0.995`, `R = 8, 10, 12`), first non-projective 4D spinning graviton bootstrap, universal threshold pileup + fixed-$b$ quadratic zebra bands (`s ~ J^2`), and exact Bessel ceiling `16 j_{0,1} J_1(j_{0,1}) = 19.9754`.
- **Finite-$s$ Dynamical Eikonal & Bekenstein–Hawking Self-Completion Obstruction (Attack 2 + Sprint 2 Front 3B):** `4,926` certified LP/SDP solves (`0` dual-gap violations `> 1e-9`); unconstrained absorptive cores dynamically converge to 4D Schwarzschild growth `J_BH(s) ~ s^{0.990}`; strict BH-disk-only spectra are Farkas-infeasible across `12/12` scales; removing the artificial `[R_S, 3 R_S]` elastic greyzone forces a strictly sub-Planckian ceiling **`M_new <= 0.6016 M_Pl,std`** (`3.0161 M_Pl,red`) at refined `R = 12`; BH entropy melts reflective zebra stripes (`1.000 -> 0.000`) and contracts the `(g_4, |g_3|)` island by `42.1%`.
- **110-Digit Tree-Level & Non-KLT 5-Point Analysis (Attack 3 + Sprint 2 Front 1):** 14/14 KLT non-string tree families fail; new concave-spectrum $D=4$ spinning ghost theorem; `112,876x` $D_4/D_{10}$ positivity separation; exact leading-Regge isolation (`delta G_11(n, 2n-2) = 0`), Rank-1 Virasoro–Shapiro leading Regge Gram (`7.25e-108`), and Basis-Independent Cauchy Dispersion Law (`1.33e-12` on EH, `1.95e-3` on `VS - EH`).
- **24-Model 4D Spinning Causality Audit of Asymptotic Safety & Nonlocal IDG (Sprint 2 Front 3A):** `0/17` AS/IDG/Lee–Wick/Fakeon models pass (`Phi_min = 0.9622` via global Differential Evolution vs. `VS_typeII` passing all 5 gates with `1.04e-6` dispersive closure), proved via the 2-Point Spin-2 Stieltjes Obstruction Theorem (`Q^2 G_2(-Q^2) >= 1`).

## Build

```bash
cd paper4_4d_graviton_bootstrap
pdflatex -interaction=nonstopmode four_d_graviton_bootstrap.tex
pdflatex -interaction=nonstopmode four_d_graviton_bootstrap.tex
```
