# Wave 26 Track 2B

**GEM-ONLY**. **link2_full_pass_granted = false**. The exact-Jacobian contour met the kernel and boundary controls. The learned contours did not deliver a qualified sign-problem improvement. The independent planar calculation reproduced the published SO(4) and SO(7) third-order values. SO(3) has the lowest free energy within the literature-guided extent window. The unrestricted ranking of extended stationary roots selects an extreme SO(2) branch.

## Held-out contour results

| Benchmark | Phase modulus, real → trained (1 SE each) | Denominator SNR, real → trained | Map + log det / real evaluation | Complex evaluation / real evaluation |
| --- | --- | --- | ---: | ---: |
| Euclidean SU(3) | 0.784 ± 0.106 → 0.784 ± 0.106 | 7.366 → 7.366 | 0.320% | 1.086× |
| Euclidean SU(4) | 0.335 ± 0.186 → 0.335 ± 0.186 | 1.796 → 1.796 | 0.056% | 0.922× |
| Euclidean SU(5) | 0.217 ± 0.092 → 0.182 ± 0.067 | 2.272 → 2.236 | 0.015% | 0.830× |
| Lorentzian SU(4), 0.5 | 0.766 ± 0.203 → 0.766 ± 0.203 | 1.576 → 1.576 | 0.106% | 1.004× |
| Lorentzian SU(4), 1.0 | 0.353 ± 0.242 → 0.354 ± 0.242 | 1.322 → 1.326 | 0.113% | 1.010× |
| Lorentzian SU(4), 1.25 | 0.483 ± 0.135 → 0.483 ± 0.135 | 1.759 → 1.760 | 0.114% | 1.004× |

The maximum analytical-versus-dense log-det difference was 3.140e-16 across 48 tests. The maximum real/deformed toy quadrature difference was 6.789e-16. The SU(3) conditional-Gaussian holdouts crossed the sign boundary 10 and 12 times. The partition, Ward and angular insertion differences for the fixed nonzero chart were 3.00, 0.19, 0.34 standard errors for SU(3) and 0.65, 0.95, 0.61 for SU(4). The exact Ward values are 144 and 270. Euclidean phase errors are wider than in X24I.

## Independent planar PMS results

Each populated cell shows free-energy density / extent ratio R/r. An empty order-two cell means the scan found no physically extended stationary point. Every root and covariance curve is retained in [gem_results.json](gem_results.json). Exact coefficients are in [gem_polynomials.json](gem_polynomials.json).

| d | Order 2 roots found | Order 2 extended | Order 3 lowest extended | Order 3 extent window |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 2 | — | -16.183640 / 27.2634 | 2.552271 / 2.7494 |
| 3 | 1 | — | -1.470140 / 5.7886 | -1.470140 / 5.7886 |
| 4 | 0 | — | 0.696885 / 3.0593 | 0.696885 / 3.0593 |
| 5 | 0 | — | 1.327288 / 2.5327 | 1.327288 / 2.5327 |
| 6 | 1 | — | 1.533266 / 2.1686 | 1.533266 / 2.1686 |
| 7 | 0 | — | 1.620943 / 2.1568 | 1.620943 / 2.1568 |
| 10 | Singular | — | — | — |

Maximum refined PMS residual 6.704e-63.

| Dimensional control | Order 2 roots | Order 3 lowest extended root |
| --- | ---: | ---: |
| D4_SO3_vector | 0 | -0.456191 / 2.1592 |
| D6_SO5_vector | 0 | -1.576807 / 1.9327 |

![Finite-N phase and planar free energy](summary.png)

E denotes Euclidean. L denotes Lorentzian and includes the temporal cutoff. Phase error bars are one block-jackknife standard error. Planar points are results of the truncated calculations. [Vector figure](summary.pdf)

[Methods, benchmarks and replay](methods.md) · [Evidence hashes](manifest.json)
