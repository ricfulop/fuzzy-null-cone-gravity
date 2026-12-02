# Wave 7B: Smooth-Ceiling Finite-Trace Lorentz Covariance and Bounded GSL Pareto Frontier

We investigate whether replacing the sharp Nariai energy ceiling `E <= E_Nariai = 16*pi` with a smooth spectral amplitude filter `W(Q_hat)` in `[0, 1]` resolves the `O(1)` near-ceiling Gel'fand-Naimark boost anomaly surfaced in our audit of Bridge A, while preserving a normalized Type II_1 trace (`Tr_{II_1, W}(1) = 1`) and the Generalized Second Law (GSL). Using `10` pure-`Init` Lean 4.36.0 theorems and sparse CPU calculations up to `j_max = 10` (`13,689` two-body spin-2 states), we establish both a tight discrete Cauchy-Schwarz obstruction and an explicit wide-ramp Pareto regime.

## Executive verdict

1. **Exact commutator identity and discrete Cauchy-Schwarz bound (`wave7_smooth_ceiling.lean`).** Any smooth filter `W` obeys an exact associative-ring factorization of `D_{xy}^{(W)} = [W K_x W, W K_y W] - W^2 [K_x, K_y] W^2` into linear and bilinear `[W, K_x]`, `[W, K_y]` channels. Across `M` boost-coupled shells dropping by `D = w_0 - w_M`, step weights satisfy `M * sum((w_n - w_{n+1})^2) >= D^2` with equality iff every step equals `D / M`. Thus smooth finite ceilings cannot eliminate near-ceiling boost transitions (`sum > 0` whenever `w_0 != w_M`), though spreading a unit step over `M >= 2` shells reduces peak squared jump by `M^2` and summed squared jump by `M`.
2. **Global Frobenius optimality of the linear ramp and boost-step threshold.** Across `j_max = 8` (`5,929` states) and `j_max = 10` (`13,689` states), the linear ramp `W(E) = 1 - t` strictly minimizes global commutator energy `||[W, K]||_F` among all tested regulators at equal width `Delta >= 8`, cutting `||[W, K]||_F` from `302.01` (`sharp`) to `114.18` at `Delta = 24` on `j_max = 10` (empirical log-log slope `-0.633`). However, spin-2 boost steps satisfy `d_omega = j + 1 ~ 7 to 9` near `E_Nariai = 16*pi`: ramps narrower than one boost step (`Delta = 2, 4`) increase near-ceiling wavepacket defects (`45.38 -> 55.69` at `Delta = 4`) before wide ramps (`Delta >= 12`) reduce `j_max = 10` wavepacket defects by `24x` (`linear`: `1.87`) to `47x` (`C^inf`: `0.96`).
3. **Persistent tail caveat (`w_0 -> 0`).** For fixed-energy states sitting inside the deep tail of a ramp (`w_0 <= 0.16`), dividing `||D^{(W)} psi_hat||_2` by `w_0^4` grows with `1 / w_0` because adjacent lower-energy states remain at weight `w_0 + dw`. Suppressing tail-edge transitions requires `W`-weighted superpositions or smooth clock shaping rather than isolating single shell states at `w_0 << 1`.
4. **Bounded Type II_1 GSL Pareto frontier.** All `10` smooth and sharp ceiling configurations preserve `Delta S_II1 > 0` across `k_clock in [0, 60]` on the cooled `Delta A < 0` pulse (`Delta S_gen = 0.120652`). At Goldilocks `k_clock = 28`, a `Delta = 16` `C^inf` bump lowers GSL discrepancy `4.9x` (`6.70e-4` vs `3.30e-3` sharp, surviving trace `0.9954`) while reducing `||[W, K]||_F` from `219.27` to `154.75`.

![Wave 7B smooth-ceiling Frobenius optimality, boost-step threshold, and Cauchy-Schwarz bound](artifacts/wave7-smooth-ceiling-covariance-2026-12-01/figures/fig1_wave7_smooth_ramp_scaling.png)

---

## Formal Lean 4.36.0 theorems (`wave7_smooth_ceiling.lean`)

Both the repository file and artifact copy compile cleanly under `/Users/ricfulop/.elan/bin/lean` with exit code `0`, `0 sorry`, `0 warnings`, and standard axioms only.

| Theorem | Mathematical statement | Axiom dependencies |
| --- | --- | --- |
| `surviving_weighted_defect_lower_bound` | Non-negative fiber weights satisfy `sum(w_i) * a_min <= sum(w_i * a_i)` | `[propext, Classical.choice, Quot.sound]` |
| `conditional_renorm_unmasking` | If `p_surv > 0` and `p_surv * d_norm^2 = d_raw^2 >= p_surv * a_min`, then `d_norm^2 >= a_min` | `[propext, Quot.sound]` |
| `smooth_filter_commutator_factorization` | Exact associative-ring decomposition of `D^{(W)}_{xy}` into `[W, x]` and `[W, y]` channels | `[propext]` |
| `smooth_defect_eq_proj_defect` | When `W^2 = W`, `D^{(W)}_{xy}` equals `-W x (1-W) y W + W y (1-W) x W` | `[propext]` |
| `smooth_defect_zero_of_comm` | `[W, x] = 0` and `[W, y] = 0` implies `D^{(W)}_{xy} = 0` | `[propext]` |
| `discrete_cauchy_schwarz_ramp_bound` | For `ds : List Int`, `(sum ds)^2 <= length(ds) * sumSq(ds)` | `[propext, Classical.choice, Quot.sound]` |
| `cauchy_schwarz_saturation_iff_uniform` | Bound is saturated iff pairwise step differences vanish (`pairSqDiff ds = 0`) | `[propext, Classical.choice, Quot.sound]` |
| `smooth_ceiling_telescoping_lower_bound` | Profile drop `w_0 != w_M` over `M` steps forces `(w_0 - w_M)^2 <= M * sumSq(diffs)` and `sumSq > 0` | `[propext, Classical.choice, Quot.sound]` |
| `quartic_ramp_lower_bound` | Quartic step energy obeys `(sum ds)^4 <= M^3 * sumPow4(ds)` | `[propext, Classical.choice, Quot.sound]` |
| `sharp_vs_smooth_step_improvement` | For `M >= 2` and `D != 0`, `D^2 < M^2 D^2` and `M D^2 < M^2 D^2` | `[propext, Classical.choice, Quot.sound]` |

---

## Numerical results across `j_max = 8` and `j_max = 10`

Source: `exploratory/wave7_smooth_ceiling_covariance/wave7_smooth_ceiling_lab.py` and <file path="artifacts/wave7-smooth-ceiling-covariance-2026-12-01/results_wave7_smooth_ceiling.json" /> (`elapsed = 11.10s`).

### Controls and matrix identities (`j_max = 4`, `dim = 441`)

- Sparse sharp-projector vector action vs `observer_dressed_covariance.exact_discrete_defect`: error `3.153e-16`.
- Sparse smooth-ceiling action (`cosine_hann`, `Delta = 8`) vs dense matrix formula: error `4.093e-16`.
- Dense matrix check of Lean theorem `smooth_filter_commutator_factorization`: error `4.987e-15`.
- Constant scalar filter `W = I` positive control: `0.0`.
- Sharp bounded GSL vs `unified_cavity_ii1_lab._bounded_grouped_crossed_product_entropy`: error `1.918e-13`.
- Negative controls: non-monotone overshoot tamper inflates `sum(dw^2)` by `1.959x` (`0.6165` vs `0.3147` for `linear` at `Delta = 8`); removing observer shifts in `(2, 3)` at `B = 9` gives `7.457`.

### Global Frobenius commutators, wavepackets, and discrete Cauchy-Schwarz ratios

Interior algebra `[K_x, K_y] + i L_z` residuals measure `3.534e-14` (`j_max = 8`, `5,929` states) and `1.390e-13` (`j_max = 10`, `13,689` states). Across all `25` `(kind, width)` rows on `j_max = 8`, `cs_ratio = M * sum(dw^2) / D^2 >= 1.000`. Selected configurations:

| Regulator | Width `Delta` | `j_max = 8` `||[W, K]||_F` | `j_max = 8` CS ratio | `j_max = 10` `||[W, K]||_F` | `j_max = 10` wavepacket defect | `j_max = 10` wavepacket `||[W, K]||_2` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `sharp` | `0.0` | `219.27` | `1.000` | `302.01` | `45.38` | `6.36` |
| `linear` | `4.0` | `174.53` | `1.135` | `257.13` | `55.69` | `6.68` |
| `linear` | `8.0` | `169.87` | `1.259` | `228.81` | `48.49` | `6.39` |
| `linear` | `12.0` | `142.91` | `1.256` | `185.32` | `20.68` | `5.03` |
| `linear` | `16.0` | `126.61` | `1.175` | `154.46` | `9.35` | `4.27` |
| `linear` | `24.0` | `97.76` | `1.211` | `114.18` | `1.87` | `2.86` |
| `cosine_hann` | `8.0` | `184.23` | `1.713` | `241.96` | `53.23` | `6.97` |
| `cosine_hann` | `16.0` | `142.33` | `1.536` | `171.84` | `10.95` | `4.76` |
| `cosine_hann` | `24.0` | `114.72` | `1.442` | `126.03` | `1.35` | `3.27` |
| `cinf_bump` | `8.0` | `191.22` | `2.009` | `249.75` | `54.77` | `7.26` |
| `cinf_bump` | `16.0` | `154.75` | `2.029` | `186.54` | `11.67` | `4.89` |
| `cinf_bump` | `24.0` | `131.25` | `1.835` | `139.76` | `0.96` | `3.67` |
| `fermi_dirac` | `8.0` | `180.52` | `1.742` | — | — | — |
| `fermi_dirac` | `16.0` | `142.37` | `1.710` | — | — | — |

On `j_max = 10` for `Delta in {8, 12, 16, 24}`, log-log regression on `linear` gives `-0.633` for `||[W, K]||_F` and `-0.721` for near-ceiling wavepacket commutator norm `||[W, K] psi_hat||_2`.

---

## Bounded Type II_1 GSL Pareto frontier (`E_Nariai = 16*pi`)

Evaluating Paper II Wave 5's `cooled_negative_energy_dA_lt_0` horizon pulse (`Delta S_gen = 0.120652`) under weighted crossed-product entropy `_smooth_grouped_crossed_product_entropy` yields:

![Wave 7B bounded Type II_1 GSL sweep and covariance-versus-GSL Pareto frontier](artifacts/wave7-smooth-ceiling-covariance-2026-12-01/figures/fig2_wave7_gsl_covariance_pareto.png)

| Regulator (`width`) | `j_max = 8` `||[W, K]||_F` | GSL error (`k = 28`) | Trace (`k = 28`) | GSL error (`k = 36`) | Trace (`k = 36`) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `sharp` (`0`) | `219.27` | `3.305e-3` | `0.99999` | `9.318e-4` | `0.99870` |
| `linear` (`4`) | `174.53` | `3.174e-3` | `0.99992` | `2.188e-3` | `0.99500` |
| `linear` (`8`) | `169.87` | `2.602e-3` | `0.99949` | `8.473e-3` | `0.98249` |
| `linear` (`16`) | `126.61` | `4.185e-3` | `0.98701` | `2.276e-2` | `0.86635` |
| `cosine_hann` (`8`) | `184.23` | `2.769e-3` | `0.99963` | `7.215e-3` | `0.98577` |
| `cosine_hann` (`16`) | `142.33` | `2.020e-3` | `0.99246` | `2.243e-2` | `0.90189` |
| `cinf_bump` (`8`) | `191.22` | `2.871e-3` | `0.99971` | `6.360e-3` | `0.98781` |
| `cinf_bump` (`16`) | `154.75` | `6.700e-4` | `0.99536` | `2.171e-2` | `0.92365` |
| `fermi_dirac` (`8`) | `180.52` | `2.732e-3` | `0.99958` | `7.214e-3` | `0.98521` |
| `fermi_dirac` (`16`) | `142.37` | `1.943e-3` | `0.98964` | `2.097e-2` | `0.89788` |

Smooth ceilings trade high-`k_clock` headroom (`k = 36` error rises from `9.32e-4` to `2.28e-2` at `Delta = 16`) for lower Lorentz boost commutator energy (`||[W, K]||_F` down `2.24x` by `Delta = 24`), while improving GSL accuracy inside the `k_clock = 28` Goldilocks band (`C^inf` `Delta = 16`: `6.70e-4`, `surv_trace = 0.9954`).

---

## Verification checklist and deliverables

- `/Users/ricfulop/.elan/bin/lean exploratory/wave7_smooth_ceiling_covariance/wave7_smooth_ceiling.lean` (and artifact copy): exit `0`, `0 sorry`, `0 warnings`, standard axioms only.
- `PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v exploratory/wave7_smooth_ceiling_covariance/test_wave7_smooth_ceiling.py`: `4 passed in 11.87s` (`0` failed, `0` skipped).
- `/opt/homebrew/bin/pdffonts` on both PDFs: `ArialMT` and `Arial-BoldMT` only; PNG visual check confirmed zero label overlaps.
- Deliverables: `exploratory/wave7_smooth_ceiling_covariance/{wave7_smooth_ceiling.lean,wave7_smooth_ceiling_lab.py,test_wave7_smooth_ceiling.py,make_wave7_figures.py,report.md}`, <file path="artifacts/wave7-smooth-ceiling-covariance-2026-12-01/results_wave7_smooth_ceiling.json" />, <file path="artifacts/wave7-smooth-ceiling-covariance-2026-12-01/report.md" />, and both figures in <file path="artifacts/wave7-smooth-ceiling-covariance-2026-12-01/figures/" />.
