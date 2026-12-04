# Wave 21 Audit X21B — rank-two gauge-charge parity

This is an independent audit of Track 21B:
- branch `research/wave21-track21b-rank-two-gauge-charge-parity-2026-12-03`;
- design gate `1679075`, results `254adb9`;
- run under the frozen brief `audit_x21b.md` (sha256 `bed8a7dc…`).

Start with `report.md`. `handoff.json` carries the machine-checked headline fields.

**Verdict.** Tier A (strict C4) is STOP, scoped to the generic minimal $F_5$ rank-two tops. Recommendation: KILL (scoped). The frozen brief's "both Higgs curves" criterion binds over gate rule D08, and no charge survivor has distinct Higgs curves. The auditor's Probe 6 computation also excludes vertical integral flux on every tested $I\times A$ row, including all 34 equality rows of the $\tau_*$ hit base Sage 410 T2. On 12 massive (Stückelberg) rows there, that exclusion needs the D3 tadpole window as well as the lattice conditions. Fluxes with non-vertical glue stay open.

## Files

| File | Role |
|---|---|
| `report.md` | Verdicts (a)–(f), 16 labelled findings, per-claim tally of 21B, landscape, Honest Open Limits |
| `handoff.json` | Headline fields for other tracks; every field is checked by `test_audit.py` |
| `evidence.json` | Everything `reproduce.py` computes or folds in |
| `decisions.tsv`, `provenance.tsv`, `literature.tsv`, `downloads.tsv` | Methodological choices X01–X22, sources with commits or sha256, papers with locations |
| `lw_data.py` | Lin–Weigand (1406.6071) tops, coefficient classes and charges, transcribed from the LaTeX source |
| `charges.py` | Hypercharge embeddings, height pairings, exact equality LP (vertices, rays, forced classes) |
| `scan.py` | Exhaustive assignment and remnant-order screen (continuous, $\mathbb Z_N$, Higgsing gcds) |
| `anomalies.py`, `discrete.py` | Survivor anomalies and $B-L$ fits; $\mathbb Z_3$ remnant in the Dreiner–Luhn–Thormeier basis |
| `splitting.py`, `nonminimal.py` | C04 splitting and off-stack saturation, survivor Higgs loci; codimension-three $(f,g,\Delta)$ orders |
| `chow.py`, `toric.py`, `lattice.py`, `probe6.py` | Relative Chow ring of the resolved $I\times A$ fourfold; Sage 410 T2 fan; the Probe 6 lattice test and vertical screen |
| `ks410_rows.py` (+`.json`) | Equality rows on Sage 410 T2 with exact sign-change certificates |
| `probe6_run.py`, `sweep_check.py`, `ks410_all.py`, `controls.py` | Probe 6 drivers and positive controls (outputs `probe6_results.json`, `sweep_check.json`, `ks410_all.json`, `controls.json`) |
| `candidates.py` (+`.json`) | Extra necessary filters on the 12 Sage 410 T2 rows whose massive branch passes the lattice screen: $\Theta\neq0$, the D3 tadpole window $0\le G_4^2\le\chi/12$ (exact Fincke–Pohst enumeration), the Stückelberg remnant, and the glue window |
| `iiib_points.py` (+`.json`) | $III\times B$ $(4,6,12)$-point screen on Sage 410 T2 |
| `replay_21b.py` (+`.json`) | 21B's pytest rerun in a clean clone, with handoff and sweep mutations |
| `ancestry.py` (+`.json`) | Ancestry, quarantine and gate-timing checks |
| `lean/X21B.lean`, `lean_mutations.py`, `lean/mutations.json` | Pure-`Init` Lean 4.36.0 arithmetic certificate (17 theorems) and 6 live mutations |
| `reproduce.py`, `test_audit.py` | Rebuild `evidence.json`; the test suite |

## Reproduce

Set this environment first:

```
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
```

Then run:

```
python3 reproduce.py                          # light: about 30 s, rebuilds evidence.json
python3 reproduce.py --full <clone_of_254adb9> # heavy jobs one at a time, about 3-4 CPU hours
pytest -p no:cacheprovider -W error -v test_audit.py
```

Python 3.13 with sympy is required. The Lean check uses the toolchain at `/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean` when it is present. All computation is local CPU; no remote compute was used.
