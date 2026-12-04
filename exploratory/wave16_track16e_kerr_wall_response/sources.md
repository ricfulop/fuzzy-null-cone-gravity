# Sources (Wave 16 Track 16E)

Every published number used for validation or as an input, with the page it was read from.
Papers were read through a literature connector; no file was downloaded to disk, so there is no
download manifest. No code from any paper, repository or earlier wave was imported or executed; the
quarantined commit `c3c4dca` and its descendants were not read.

## Remnant parameters (inputs)

| Event | Quantity | Value used | Source |
|---|---|---|---|
| GW150914 | final spin a, 90% | 0.69 [0.65, 0.74] | GWTC-1, LVC, PRX 9, 031040 (2019), arXiv:1811.12907v3, Table III, PDF p. 12 |
| GW150914 | source-frame final mass, 90% | 63.1 [60.1, 66.5] Msun | same table |
| GW150914 | redshift | 0.09 | same table |
| GW190519_153544 | final spin a, 90% | 0.79 [0.66, 0.86] | GWTC-2, LVC, PRX 11, 021053 (2021), arXiv:2010.14527v3, Table VI, PDF p. 27 |
| GW190519_153544 | source-frame final mass, 90% | 101.0 [87.2, 113.4] Msun | same table |
| GW190519_153544 | redshift | 0.44 | same table |

GM_sun/c^3 = 4.925490947e-6 s (IAU 2015 nominal GM_sun).

## Exterior validation (Task 2)

| Use | Reference | Location |
|---|---|---|
| Leaver QNM, a = 0: 0.37367166 - 0.08896229 i | Blazquez-Salcedo, Khoo, Kunz & Gonzalez-Romero, arXiv:2312.10754v2 | Table 1 (polar-led), p. 16 |
| Leaver QNM, a = 0.68965517: 0.5280722 - 0.08117468 i | same | Table 1, p. 16 |
| 4-digit cross-reference for a = 0 (0.3737 - 0.0890 i) | Berti, Cardoso & Starinets, arXiv:0905.2975v2 | p. 33 |
| Leaver QNMs a = 0.25, 0.5, 0.75 | Huang & Li, arXiv:2512.23510v2 | Table II, p. 6 |
| Leaver QNM a = 0.8 (m = 2) | same | Table III, p. 6 |
| Leaver QNM a = 0.9 | same | Table IV, p. 8 |
| Teukolsky-Starobinsky constant as printed, 48(2Q - 1)(a^2 w^2 - m a w) (variant `rejected48`, breaks flux conservation) | same | Eq. (3.5), p. 8 |
| Teukolsky-Starobinsky constant, (2Q - 1)(96 a^2 w^2 - 48 a m w) form (adopted) | Brito, Cardoso & Pani, Superradiance, arXiv:1501.06570v8 | Eq. (4.84) |
| Low-frequency Kerr greybody factor, with T = (r+ - r-)/(4 pi r+^2) | same | Eqs. (4.103)-(4.104), p. 62 |
| Maximum superradiant amplification thresholds: about 0.3% (chi <~ 0.7) and 6% (chi <~ 0.9) | Maggio, Cardoso, Dolan & Pani, PRD 99, 064007 (2019), arXiv:1807.08840v3 | abstract p. 1; Sec. IV and Fig. 5, pp. 10-11 |

Papers checked for a numeric s = -2 Kerr greybody table, none found: arXiv:2611.15889,
arXiv:2610.24356, arXiv:2406.11694, arXiv:1904.10333.

## Edge-mode model (Task 1)

| Use | Reference | Location |
|---|---|---|
| Independent-oscillator bath, spectral density J, counterterm (model provenance only; no number is taken from it, section not re-read here) | Caldeira & Leggett, Ann. Phys. 149, 374 (1983) | provenance |
| Independent-oscillator model as a passive, causal heat bath (model provenance only; section not re-read here) | Ford, Lewis & O'Connell, PRA 37, 4419 (1988) | provenance |
| Membrane wall: Ohmic boundary condition, gamma = eta_BH/eta, eta_BH = 1/(16 pi) | Maggio, Buoninfante, Mazumdar & Pani, arXiv:2006.14628 | Eqs. (11) and (16), p. 4 |
| Boltzmann reflectivity exp(-abs(wt)/(2 T_H)), its phase left model-dependent, viscosity eta = (1/16 pi G) tanh(abs(wt)/4 k T_H) | Oshita, Wang & Afshordi, arXiv:1905.00464v3 | abstract p. 1; Eq. (2.3) p. 2; Eq. (2.16) p. 5; Eqs. (2.18)-(2.19) p. 6; Eq. (A.14) p. 12; footnote 3 |
| Diamond total-budget projector P_{N,B} = 1_[0,B](Q_N), cost omega_{k,j} = k + t_j^2/k, t_j^2 = (j-1)(j+2)/2 | Paper II, `paper2/paper2_einstein_gravity.tex` (read-only) | lines 74-78 |

## Echo context (Task 4)

| Use | Reference | Location |
|---|---|---|
| Predicted GW150914 echo delay 0.2925 s (Planck-length wall); remnant inputs M_det = 67.8, a = 0.68 | Abedi, Dykaar & Afshordi, arXiv:1612.00266 | Eq. (6), p. 3; D7, p. 11 |
| Echo evidence inconclusive (published p-values do not reproduce: 0.041 vs 0.151 for GW190519) | Wave 16 binding errata (orchestrator brief) | — |
