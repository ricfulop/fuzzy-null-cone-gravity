# D2 notes: probes P2a, P2c, P2d (triggers A6, A8, A9)

Audit target: W48-COSMO-DM-INFLATION-CC at 4d4348c9 (`exploratory/wave48_cosmo_dm_inflation_cc/`).
No code here imports W48 or W47; their constants are transcribed with file:line comments, and
`singlet.py` reads their source files as text only.

## P2a: PQ anomalies and selection rules (`pq_selection.py`, `results/pq_selection.json`)

- Exact `Fraction` recomputation. Conventions are left-handed Weyl fields, 2N = sum q 2T dim(SU2),
  E = sum q d_c Q^2 and N_DW = |2N|. All 8 rows match W48:

  | Row | 2N | E | E/N |
  |---|---|---|---|
  | A | 1 | 1/3 | 2/3 |
  | E | 1 | 4/3 | 8/3 |
  | B | 2 | 2/3 | 2/3 |
  | C | 2 | 5/3 | 5/3 |
  | D | 6 | 4 | 4/3 |
  | F | 6 | 8 | 8/3 |
  | G | 6 | 2 | 2/3 |
  | H | 3 | 4 | 8/3 |

  The anomalies do not depend on how the axial charge is split between chiralities.
- Operators enumerated: psi psi and psi psi S, with S in {1, H, H*, Phi, Phi*} (plus H_u and H_d for DFSZ).
  A vector-like multiplet has a decay path iff the graph of PQ-allowed bilinears connects it to an SM fermion.
- A6, read under W48's stated chirality (row E: Q1_L = +1, D1_L = -1, right-handed fields neutral):
  - (i) no
  - (ii) yes: `Q1 dc Hc` and `Q1 uc H` are PQ-forbidden
  - (iii) no: Q1 still decays through the mass mixing `q Q1c`
  - (iv) no

  Under any-consistent-chirality: (ii) no, because Q1 = (0, -1) with D1 = (-1, 0) allows every W48 width operator.
- Axion quality uses theta_bar = 2 n (f_a/sqrt2)^n / (M_P^(n-4) chi_0) < 1e-10, giving n_min = 12, 13, 13, 14
  at f_a = 8.68e10, 1.23e11, 2.22e11 and 1e12 GeV. The |Phi| = f_a convention with no h.c. factor gives the same values.

## P2c: misalignment relic (`axion_relic.py`, `results/axion_relic_local.json` = smoke grid)

- ODE on u = -ln T: vectorized RK4 with c_step 0.05. The step-halving change is 2.9e-6 and the DOP853 anchors agree to <= 3.0e-6.
- Relic estimator: exact pendulum action plus a first-order non-adiabatic correction, read at m/H = 2000.
  The stop at 1000 differs by 1.1e-5. A naive rho/m read at m/H = 120 (W48's rule) oscillates by about 3%.
- theta_i average: Gauss-Legendre panels in t = -log10(1 - theta/pi) up to pi(1 - 1e-8). The hi/lo-order
  difference is 1.3e-9 and the analytic tail bound is 4.2e-7.
- Full grid (61 f_a, xi = 1):

  | chi model | g* model | f_a* (GeV) |
  |---|---|---|
  | w48 | w48_table | 1.9016e11 (m_a = 30.05 ueV) |
  | w48 | smooth_fit | 1.9070e11 |
  | borsanyi_powerlaw | w48_table | 1.9016e11 |
  | borsanyi_powerlaw | smooth_fit | 1.9070e11 |

  At xi = 2 and 3 the w48/w48_table values are 1.0500e11 and 7.426e10.
- The cause is W48's average: it is the trapezoid over [0.03, 3.05] divided by 3.02. Near the root, the exact [0, pi]
  average is 1.187 times W48's because 19% of the integral lies above 3.05.
- W48 replica: the naive estimator at m/H = 120 with W48's truncated average reproduces 2.22181e11 (ratio 1.000001).
  On W48's own 48 x 45 grid it reproduces the archived Omega grid to 2.4e-4 and the pre-inflation window maximum to
  2.1544e7. That maximum is a grid artifact: with a +-2% Omega window and Delta theta = 0.069, no node lands in the
  window at small theta. The corrected estimator gives 1e8 by the same method.
- A8(i): |1.9016e11/2.22e11 - 1| = 0.144 > 0.05, so it fires.
- A8(ii): the frozen grid gives H_max = 6.31e7 GeV (factor 2.93; continuous 7.11e7, factor 3.31), so it fires. The
  argmax is at the f_a = 1e13 grid edge, and extending to 1e14 gives 1.84e8.

## P2d: singlet width and Z_2 walls (`singlet.py`, `results/singlet.json`)

- Gamma_S = lambda_HS^2 v_S^2/(8 pi M_S) = Delta lambda_H M_S/(4 pi) = 39788.74 GeV, independent of lambda_S.
  tau_S = 1.6543e-29 s. The identity is exact in `Fraction` arithmetic and in Lean.
- Thermal mass: Pi_S/T^2 = lambda_HS/6 + lambda_S/4, from V = lH|H|^4 + (1/2)lHS|H|^2 S^2 + (1/4)lS S^4.
  `tests/test_probe2.py` checks this exactly from the trace of the Hessian.
- At lambda_S = 5e-7: T_c = 9.7285e8 GeV < T_reh = 1.6829e11 GeV (g_* = 106.75). The ratio is 173, the same for C1a_N1 and C1a_N2.
  At lambda_S = 0.04: T_c = 4.48e7 GeV.
- No S-odd term appears in W48 or W47. No W48 line combines Z_2 with walls: its Z_2 lines concern the unbroken-Z_2
  relic, and report.md:164 lists reheating as open work. A9 fires.

## Lean (`lean/PQSelection.lean`)

17 theorems in pure Init, with 0 sorry, 0 warnings and 34/34 mutants killed. The per-theorem axioms are none, except
that the Gamma_S identity (grind) uses propext, Classical.choice and Quot.sound.

## Doubts

- A6(ii) rests on reading W48's row-E text as fixing chirality ("right-handed neutral"). A different
  splitting with the same anomaly removes the clash.
- A8(ii) scales with the upper end of the f_a range, so the "maximum" is a grid-edge value.
- T_c is the one-loop high-T leading term only; daisy and two-loop corrections are not included.
