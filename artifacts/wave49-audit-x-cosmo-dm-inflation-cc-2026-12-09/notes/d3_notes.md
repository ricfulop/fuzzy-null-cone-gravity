# D3 notes: probes P3a (supertrace recount) and P1d (W26-1R2 scoring audit)

Files: `supertrace.py` -> `results/supertrace.json`; `w261r2_audit.py` -> `results/w261r2_audit.json`;
`lean/SupertraceAudit.lean` (+ `.mutations.json`); `tests/test_probe3.py`.
Both scripts expose `run_all(repo_root)`; W48 code and the W43 gate run only in isolated child processes.

## Commands

```
python3 -I -B supertrace.py && python3 -I -B supertrace.py --check
python3 -I -B w261r2_audit.py && python3 -I -B w261r2_audit.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -W error -p no:cacheprovider tests/test_probe3.py
uv run --python 3.12 --no-project --isolated --with numpy==1.26.4 --with scipy==1.11.4 python -I -B <driver calling run_all>
ELAN_OFFLINE=1 lean --stdin < lean/SupertraceAudit.lean     # Lean 4.36.0, pure Init
```

## Findings

- A3(i) True: `pillar_m2.py:742` passes `M_eff_GeV` as every field's mass (confirmed by wrapping the
  helper in the W48 child); every field (S 1e7, 2(Q+D) at M_VL, axion 2.57e-14, Phi_1/2, N_i, sigma) is
  below M_eff / 10 at both rungs.
- A3(ii) True: W48 g2/f2/beta over literature: Dirac 4, 4, -1; complex scalar 11/2, 2, -1
  (`pillar_m2.py:665-667, 674-676`).
- A3(iii) True only through the SMG rung: repaired 279.972 vs W48 391.426 (N1, 28.5 %) and 363.534
  (N2, 23.0 %). At the M_U rung (the design gate's pinned values) the change is 2.0 % (N1) and 0.29 % (N2).
  Status stays ADMISSIBLE everywhere.
- F1 W26-1R2 clause: repaired scoring ADMISSIBLE and dual-unit consistent (rel diff 0) for both
  baselines, both architectures, both rungs. No field reaches M_eff, so the repaired margins equal the
  bare UV-baseline margins (279.97212987 mech_b, 279.97212366 mech_c).
- A12(i) False: w48_content reproduces the m3_spark.json record (max rel 4.0e-11, digits 4.7e-9) and
  W48's own child replay (rel 2e-16); printed 4-digit values round correctly.
- A12(ii) True: dof-complete UV Str(M^0) = -129 (N1) / -135 (N2); digit shifts at most 0.0076.
- W: 410 -> 411 (N1), 404 -> 405 (N2); Lambda_sp 3.98903e16 / 4.01847e16 GeV (A7(ii) input).
- F3: no structural cancellation (either lambda_S); obstruction components all True.

## Doubts / modelling choices

1. A12(i) compares Str(M^2), Str(M^4) at 1e-6 against the 11-digit results record; the report's 4-digit
   prints cannot meet 1e-6 (4.100e25 vs 4.09992e25 is 2e-5), so rounding consistency is used for them.
2. dof_complete keeps W48's formulas: the axion adds 0 to Str(M^2), Str(M^4) and the 2-loop term
   (massless, J = 0); the saxion gets W48's n = 1 figure-eight; the PQ tree jump sits at the saxion rung.
   M_U and M_VL stay at W47 values (gauge-singlet PQ field; Yukawa back-reaction belongs to A7(iii)).
3. W48's M3 PQ rung uses f = 1e12 GeV (`pillar_m3.py:160`; the comment on line 159 says 1e11) while M1's
   dark-matter f_a is 2.22e11 GeV: an A7(i) input.
4. The QCD RG check confirms only the log cancellation: a2 = 3 is fixed; a1 = -8 sets B = 32, and W48's
   "expected" 32 comes from the same a1; a0 = 9 and c = 3/2 are scheme-dependent. The absolute
   normalization (8 per triplet) is not checked against the literature here.
5. Negative controls are not replayed here (`negative_controls.py` owns A11).
