# D1a: W48 report-number audit (A5, probe P3c)

Script: `report_audit.py` (stdlib only; reads W48 at audit commit `4d4348c9` via `git show`).
Output: `results/report_audit.json` (`--check` reproduces it byte for byte).

## Outcome

- 540 claim records (313 declared rows plus generated table cells) from the 192-line W48 `report.md`.
- MATCH 525, MISMATCH 3, CONTRADICTS_CODE 2, UNSUPPORTED 10. **A5 fires.**
- A5 still fires if the 4 process claims (superseded-run metadata) and the 1 upstream W47 citation are set aside.

## Non-MATCH claims

| Line | Printed | Class | Support | Reason |
|---:|---|---|---|---|
| 10 | `1.30 MB` gzip | UNSUPPORTED (process) | none | no archive size in results/ or code |
| 10 | `119.481 s` | UNSUPPORTED (process) | none | superseded baseline run, not recorded |
| 10 | `69.97 MB` | UNSUPPORTED (process) | none | superseded baseline run, not recorded |
| 10 | doubled xi resolution (2x) | UNSUPPORTED (process) | none | no pre-fix grid recorded; the W48 lane has a single commit |
| 18 | eta_B = 6.12e-10 | UNSUPPORTED (upstream) | none | Wave 47 value, absent from W48 results/ and code |
| 24 | 172x (fixed lambda_S = 0.04) | MISMATCH | m2 `singlet_w47_lS0p04` ceiling / Lambda_uni = 165.4 | the sentence applies 172x to both cases; 172.4 is the Higgs-only factor |
| 24, 29, 103, 117, 164 | lambda_S <~ 1.55e-6 | UNSUPPORTED | none | corridor ceiling not stored in results/ or code (see below) |
| 56 | DOP853 `rtol=1e-10` | CONTRADICTS_CODE | `pillar_m1.py:260` default rtol = 1e-9 | the reference call at `pillar_m1.py:404` passes no rtol |
| 57 | `<theta_i^2>` averaged | CONTRADICTS_CODE | `pillar_m1.py:419-421`, grid at `:973` | code averages the nonlinear Omega_a(theta_i) by trapezoid over linspace(0.03, 3.05, 45) divided by 3.02, omitting [0, 0.03] and [3.05, pi] |
| 90 | lambda_S in [1e-8, 1.55e-6] | MISMATCH | max passing lambda_S = 1.587e-6 | the 6th passing grid point (N* = 50) lies above 1.55e-6 |
| 147 | 220x | MISMATCH | 7.546e11 / 3.402e9 = 221.8 | strict last-digit rule on the printed integer |

## Special-attention items

- **25 values of H_inf**: confirmed (`pillar_m1.py:988` geomspace(1e6, 1e14, 25); m1 `grid_counts/H_inf_points` = 25; 25 rows in `pre_inflationary_by_H_inf`).
- **theta_i averaging**: the description does not match the code. The trapezoid rule replays the archived `post_inf_omega_misalignment` to 6.3e-6. Harmonic proxy: the grid mean of theta^2 is 3.132, against pi^2/3 = 3.290 (ratio 0.952). Anharmonic proxy (theta^2 [ln(e/(1 - theta^2/pi^2))]^(7/6), computed here, not a W48 value): ratio 0.832. If Omega scales as f_a^(7/6), the corrected f_a would be about 0.85 x 2.22e11 GeV. This is an illustrative estimate only.
- **Corridor ceiling 1.55e-6**: not stored anywhere. The N* = 55 curve passes at 5.76e-7 (Lambda_uni/Lambda_sp = 1.646 for N1, 1.634 for N2) and fails at 1.587e-6 (0.991, 0.984). The N* = 50 point at 1.587e-6 passes. Log-log interpolation done here puts the crossing at 1.559e-6 (N1) and 1.536e-6 (N2), so 1.55e-6 looks interpolated.
- **lambda_S(mu_inf) = 5.34e-7**: confirmed (quartics_at_exit lS = 5.3442e-7 for N1, 5.3436e-7 for N2).
- **6 corridor points**: confirmed as a count per architecture. The points span lambda_S 1e-8 to 1.587e-6 at N* in {50, 55, 60}.
- **7,632 + 4,360 = 11,992**: confirmed. Per architecture, 16 x 72 x 3 + 120 x 3 = 3816; the dark-matter grid is 48 x 45 + 50 x 44 = 4360.
- **Staircases, Str(M^2), Str(M^4) and tuning digits**: all match.
- **Jordan-frame shifts**: +1.46 % matches. dn_s = 1.75e-4 matches only through C1a-N2 (1.759e-4); C1a-N1 gives 1.763e-4. dr = -3.5e-5 matches.

## Outside A5 (not counted)

Line 145 says that W = 540 "erases C1a-N2's unification headroom". The ceiling at W = 540 is 3.480e16 GeV, which is still above the C1a-N2 M_U of 3.311e16 GeV (ratio 1.051). The Lean theorem only bounds the ceiling below 3.49e16 GeV.
