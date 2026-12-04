# Wave 18 Track 18D: polarized IKKT SU(3) Monte Carlo of the unprotected traces

This folder computes ⟨Tr X3²⟩ and ⟨Tr X10²⟩ in the SU(3) polarized IKKT matrix model, by Monte Carlo at
Ω = 2, 4.2 and 8. The work is gated on reproducing X17D's audited localization values of
⟨Tr φ²⟩ = ⟨Tr X3²⟩ − ⟨Tr X10²⟩. The verdicts, numbers and limits are in `report.md`; the machine-readable
headline is in `track18d_handoff.json`.

Scope: this is the polarized (mass-deformed) model, studied as a cross-check of localization. It is not
full-phase IKKT, and it is not evidence of full gravitational consistency.

## Layout

| Path | Contents |
| --- | --- |
| `decisions.tsv` | Pre-registered conventions, gate, settings and amendments D01–D41. All were committed before the data they govern; see the git history. |
| `sources.tsv`, `inputs/` | Papers (sha256) and X17D's audited sector table and localization core, byte-identical to commit 8cdf148. |
| `ikkt_a.py`, `run_a.py` | Sampler A: phase-quenched HMC (Omelyan 2MN), Householder Pfaffian. |
| `ikkt_b.py`, `run_b.py` | Sampler B: Metropolis-within-Gibbs with exact bosonic conditionals plus a dilatation move, Parlett–Reid Pfaffian. Separate su(3) basis and gamma transcription. |
| `oneloop.py`, `Track18D.lean` | Large-Ω one-loop check of the Tr φ² map (exact SUSY cancellation) and its Lean bookkeeping. |
| `analysis.py`, `summarize.py` | Γ-method τ_int, pooled-block jackknife, phase reweighting, estimators. |
| `sectors.py` | Gradient-flow basin classifier used for sector occupations. |
| `pilots/`, `logs/pilot*_log.txt` | Tuning runs. They are excluded from every estimate. |
| `make_manifest.py`, `runs/manifest.json`, `run_manifest.py` | Frozen production plan, plus the sequential runner (load ≤ 24, one process at a time, 48 core-hour cap). |
| `runs/` | Production, sector-start and SU(2)-validation chains (`.npz`). `runs/superseded/` holds the one SU(2) run made before the D31 fix. |
| `progress.py` | Error-only progress report used for the extension rule (D27, D34, D40). |
| `report_tables.py` | Prints the Markdown tables quoted in `report.md` from `results/results.json` and the handoff. |
| `reproduce.py` | Rebuilds every derived output; `--rerun` also re-runs missing chains. |
| `logs/` | Production runner log (every launch, exit and re-encoding) and the analysis log. |
| `analyze.py` → `results/results.json` | Every quoted number: estimates, gate, Ward identities, occupations, error scaling, CPU ledger. |
| `make_figures.py` → `figures/` | Figures, 300-dpi PNG plus PDF, Arial. |
| `build_handoff.py` → `track18d_handoff.json` | Headline fields and the D29 recommendation rule. |
| `lean_checks.py` → `results/lean_checks.json` | Lean compile, axioms and live mutations. |
| `digitize_fig8.py` → `results/fig8_digitized.json` | 2611.03807 Fig. 8, digitized from its embedded raster. |
| `npzclean.py` | Lossless re-encoding of `.npz` files for the byte-scan hygiene rule. |
| `test_track18d.py` | Tests. |

## Reproduce

```
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python reproduce.py                 # Lean checks, analysis, figures, handoff (about 20 min, mostly basin flows)
python -m pytest -p no:cacheprovider -W error -v test_track18d.py
python reproduce.py --rerun         # also re-runs any missing chain from runs/manifest.json (hours of local CPU)
```

All computation is local CPU. There is no GPU, cloud or Complex Langevin anywhere.
