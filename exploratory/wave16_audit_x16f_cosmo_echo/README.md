# Wave 16 Audit X16F — Track 16F cross-family audit

Independent audit of Track 16F (commit `39e51fae62d53faf9dab2fea2c41ace140b1a04e`): the phantom-crossing
preference with a spectral Planck likelihood, the near-merger GW echo calibration, and falsifier dossier v1.
The findings, verdicts and binding errata are in `report.md`.

**Headline (HOLD; 0 CRITICAL, 4 MAJOR, 5 MINOR).**

- **Phantom preference.** It reproduces: Q = 12.88 for DES-SN5YR and 7.22 for Pantheon+. It calibrates at 3.14σ and 2.19σ against an exact-in-dark-energy null.
- **Lensing amplitude.** The preference assumes A_L = 1. Freeing A_L drops Q to 5.39 and 2.06.
- **GW150914 echo.** The rank 0.0032 is a gate artefact. With a gate-matched background p = 0.27.

## Files

| File | Role |
|---|---|
| `audit_common.py` | thread caps, hash-pinned inputs, strict JSON |
| `data_manifest.json` | URL, sha256 and size of every input (no raw strain is committed) |
| `long_strain_attempts.json` | every 4,096 s GWOSC/OSDF request and its HTTP outcome |
| `echo_core.py`, `echo_audit.py` | independent echo filter; replication, gate-matched backgrounds, domains, gate widths, ringdown subtraction, trials |
| `imr_waveforms.py`, `imr_waveforms.json` | IMRPhenomXPHM merger-ringdown templates (lalsuite 7.26.1) |
| `cosmo_like.py`, `cosmo_fit.py` | independent plik-lite + low-l + DESI DR2 + SN likelihood and profile fits |
| `cosmo_grid.py` | null calibration of Q, nonlinear in (w0, wa) |
| `cosmo_compressed.py` | BAO+SN refits with no CMB, with a Fisher-compressed CMB block, and with its diagonal |
| `dossier_check.py` | dossier v1 consistency checks |
| `hygiene_replay.py` | 16F's pytest and Lean from a clean archive, plus input and proof mutations |
| `relay_16e_delay.py` | optional comparison with Track 16E's Planck-wall delays |
| `lean/EchoCounting.lean`, `lean/verify_lean.py` | exact counting statements and live mutations |
| `make_figures.py`, `figures/` | Arial 300-dpi PNG + PDF figures |
| `test_x16f.py` | hygiene contract, headline numbers, mutation tests |
| `*_results.json` | strict-JSON outputs of each stage |

## Reproduce

```
python reproduce.py            # echo, cosmo, dossier, hygiene, lean, figures, tests
```

Each stage runs in an isolated `uv` environment with pinned versions (numpy 2.5.5, scipy 1.18.1,
h5py 3.16.0, camb 2.0.5, matplotlib 3.11.2, pytest 9.2.0). The cosmology grid cache (about 80 MB) is
written outside the repository (`X16F_CACHE`). Inputs resolve from the shared observational cache or
`X16F_DOWNLOADS`; each is checked against its sha256 before use. Lean uses the pure-Init 4.36.0
toolchain. No stage uses remote compute.
