# Wave 16 Track 16D: D = 4 type-I IKKT pre-flight (CPU only)

The verdict and all findings are in `report.md`.

| File | Role |
|---|---|
| `d4_model.py` | Own Gamma matrices, SU(N) structure constants, Majorana fermion matrix, H, Pfaffian (Parlett–Reid and exact Gaussian-integer) |
| `p1_sign.py` | P1 Pfaffian-phase test, imaginary-mass control and exact SU(2) witnesses |
| `su2_reduction.py` | P2 SU(2) spectral reduction and nested Gauss–Laguerre quadrature |
| `sdp_tools.py`, `su2_bootstrap.py` | P3 loop-equation and positivity SDP with the fermion-insertion hierarchy (Clarabel) |
| `certify.py` | Exact rational certification of SDP bounds (rounded dual, exact projection, Bareiss minors) |
| `p3_certified.py` | P3 certified brackets (levels, Ω scan, ablations) and the P4 bracket attempts |
| `sun_invariant_bootstrap.py` | General-N invariant relaxation used for P4 |
| `mc_hmc.py` | Batched positive-weight HMC with τ_int, ESS and split R̂ |
| `scaling_forecast.py` | N = 8–64 cost forecast (no GPU spec) |
| `pikkt_n2_localization.py` | Polarized-IKKT N = 2 reproduction (KMPVZ-II) |
| `gen_lean.py`, `lean/D4Preflight.lean` | Lean 4.36 exact-arithmetic certificate, generated from the results |
| `make_figures.py`, `figures/` | Figures 1–3 (Arial, 300-dpi PNG and PDF) |
| `reproduce.py` | Regenerates every result (`python3 reproduce.py [mc]`) |
| `test_wave16_track16d.py` | Hygiene, headline numbers, Lean build and mutations |
| `localization_survey.md`, `bridge_note.md`, `decisions.tsv` | Survey, bridge note, decisions |
| `results/`, `logs/` | Strict JSON outputs and run logs |
