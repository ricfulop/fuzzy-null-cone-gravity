# Provenance

Every external input is a byte-identical copy taken with `git show <commit>:<path>`. No file is imported from, copied from or executed from the quarantined commit `c3c4dca` or its descendants `a0a5f68` and `417c8be`. For each source commit below, `git merge-base --is-ancestor c3c4dca <commit>` exits 1.

## Paper II (read-only; main `35f67a9beda43ede9f3e26620517ffbb4a975e1b`)

| Copy in this folder | Source path at 35f67a9 | sha256 |
|---|---|---|
| `paper2_copy/projection_and_constraint_defects.py` | `paper2/verification/projection_and_constraint_defects.py` | `4cf44e41162895cf7cfb631ada0179efb670cd1d007eadadf372ee2dfa4478f5` |
| `paper2_copy/fuzzy_scaling_resolution.py` | `paper2/verification/fuzzy_scaling_resolution.py` | `2d05f4b80491c41b9a7caa8cddfe5da72e575d8d191118bb65ee6264b5bf56ea` |
| `paper2_copy/paper2_tex_excerpt_lines_63-88_166-192.tex` | `paper2/paper2_einstein_gravity.tex`, lines 63–88 and 166–192 (via `sed -n`) | `f52021d592210315800196d03fed21658ec9dbd5ce73a3e92c186ea6f30b6251` |

The full tex at 35f67a9 has sha256 `45496ddd746cd5574f5e7738cc639db5181c5376810465934421c2a6eb97174a`. Lines cited in the report are 65 (scales), 67 (area entropy), 74–78 (cost operator, projector, B = s Q_*), 85–87 (cubic vertex), 143 (Bondi–Sachs monomial count), 149–162 (Proposition 1, constraint reduction), 170–177 (Proposition 2, resolvent comparison) and 189 (interacting Wigner-6j sector). Only `evaluate_prop2_occupation_budget_resolvent` is called from the copied script; its `main()` is never run.

## Waves 16 and 17 (clean commits)

| Copy in this folder | Source | sha256 |
|---|---|---|
| `inputs/bh_grid_a0p69_7ae8031.json` | `7ae8031:exploratory/wave16_track16e_kerr_wall_response/data/bh_grid_a0p69.json` | `c3701e11fecb063577b269ff3c365b171d882b476abd0216857da6ab75f66ad8` |
| `inputs/bh_grid_a0p79_7ae8031.json` | `7ae8031:exploratory/wave16_track16e_kerr_wall_response/data/bh_grid_a0p79.json` | `545b426d3fa4d485356d1b39cb3de073d852e3e202b81273a71e6dff6cdf6d21` |
| `inputs/echo_template_7ae8031.json` | `7ae8031:exploratory/wave16_track16e_kerr_wall_response/echo_template.json` | `d0c157a7792198c396bb3cea40b6a88bf7b0060c05975bb5816a9f54a2c3bf4f` |
| `inputs/principle_results_582dc8e.json` | `582dc8e:exploratory/wave17_track17e_wall_principle/principle_results.json` | `4a59dcca8132ecaae3c3b0a052ff7baca7033a1a99e8de7070456e3b6bec3a29` |
| `inputs/wall_principle_handoff_37eb226.json` | `37eb226:exploratory/wave17_track17e_wall_principle/wall_principle_handoff.json` | `2443ada822132b108a3803e7ab4d14d82b50769725b62737cc7f9589a958cc44` |
| `inputs/wave18_handoff_7ad0669.json` | `7ad0669:exploratory/wave17_audit_x17e_wall_principle/wave18_handoff.json` | `201da1e8bdbb419820ba80bc61fd65658dce8453b013ae87e143853ae2b5776b` |
| `inputs/x17e_spin_scan_results_7ad0669.json` | `7ad0669:exploratory/wave17_audit_x17e_wall_principle/spin_scan_results.json` | `e5ee89484b2da968707be8d1c277f2e2edcf81b6b222ea6f49048b94ee68c3c2` |

These are data only. No Kerr or Teukolsky code is run, copied or rewritten in this track (erratum 7). The 16E grids carry validated s = −2 Teukolsky reflection coefficients; 17E's `principle_results.json` carries the barrier gains of the 2,1 and 3,3 channels.

## Code written for this track

`wigner_exact.py` (independent Racah 3j/6j), `model.py` (builders A and C), `sigma_impls.py` (implementations A, B, C), `paper2_reproduce.py`, `dissipative_density.py`, `kerr_port.py`, `go_nogo.py`, `lean/Track18E.lean`, `lean_check.py`, `make_figures.py`, `reproduce.py` and `test_track18e.py`. Builder A uses Paper II's copied Wigner helpers; builder C and `wigner_exact.py` share no code with Paper II.

## Constants

G M_sun / c² = 1476.625 m (IAU 2015 nominal), l_P = 1.616255e-35 m (CODATA 2018). Remnant spins and source-frame masses are those in 16E's `echo_template.json` (GWTC-1 Table III; GWTC-2 Table VI).
