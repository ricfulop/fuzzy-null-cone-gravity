# Provenance: Audit X19E

## Audited commits

| Role | Commit | Contents |
|---|---|---|
| Base (clean main) | `35f67a9beda43ede9f3e26620517ffbb4a975e1b` | Merge of PR #45 |
| 19E freeze | `2baf373254d51c4958e98fa063d7e77756984d1b` | `Freeze.lean`, `posterior.py`, `posterior_summary.json`, `prereg_19e.json` |
| 19E results | `42eb74a65db0345f8bb5551a34200c0c7987fd15` | 21 added files, no frozen file modified |
| 19E hygiene follow-up | `84b24aca74345bd61456e142de537f4b0aa74459` | `report.md` (one line), `test_track19e.py` (+13 lines) |

The audit branch `research/wave19-audit-x19e-kerr-port-lehmann-response-2026-12-03` starts at clean main. It does not merge any 19E commit. 19E files are read through `git show` and are never checked out into this worktree.

## Inputs copied from 19E (byte copies of git blobs)

| File in `inputs/` | Source blob | sha256 |
|---|---|---|
| `prereg_19e_2baf373.json` | `2baf373:prereg_19e.json` | `4e64df40c5680e8e5849ea3293fe2b76bcc931da05a6dddc473732b5460b9142` |
| `posterior_summary_2baf373.json` | `2baf373:posterior_summary.json` | `5c8b215802d3958878dc03a38389f52b233623f638114e9b4bc4ee28790ac4db` |
| `calibration_42eb74a.json` | `42eb74a:calibration.json` | `9dd5bb1b04e4c977b7c9c0b6ebe9d14776b2e53d5f3e3d05284dbd29ed4557db` |
| `edge_and_uv_42eb74a.json` | `42eb74a:edge_and_uv.json` | `03f474d0d86fbf23229567e1b349fa964275d2705ab18e0ad67f6b36cac15c8d` |
| `independent_response_42eb74a.json` | `42eb74a:independent_response.json` | `fd85d6d3424ffb72bd49c44a4c2fa2c6dee9f9a00e8d52655fc1c40d5b3becca` |
| `kerr_and_gain_42eb74a.json` | `42eb74a:kerr_and_gain.json` | `1d5a7e4fd38a9a489e88042b0fd5e269625d13e213b6b6b472074a87894cd789` |
| `wave20_handoff_42eb74a.json` | `42eb74a:wave20_handoff.json` | `eb7a76f9d0d54a75f99e8cf4325abbb62ef9ddc466120854657bc41104bd1aae` |

19E's `response.csv` (sha256 `60895e58a4e186c7631c886fe93dbec0c59decec5d89feee789ad9ea67e54c80`) is read through `git show 42eb74a:...` with its digest checked. It is not copied.

## Download (probe 6)

| Field | Value |
|---|---|
| URL | `https://zenodo.org/api/records/20348006/files/IGWN-GWTC5p0-29ebe06b7_25-GW250114_082203-combined_PEDataRelease.hdf5/content` |
| Bytes | 1,735,932,504 |
| md5 | `c19521744221e3117e799739b672f9b0` (equals the Zenodo listing) |
| sha256 | `006b2a36c22d45ce41fe038072d6eb286747e3bf5ffb8f76c2865394850e3453` |
| Location | A new empty scratch directory outside this folder and outside the commit |
| Read | `python3 -I posterior_audit.py <file>`, which reads only `final_mass_source`, `final_mass` and `final_spin` from the `C00:*/posterior_samples` tables |

No strain file was requested, downloaded or opened. The ten byte-range digests that 19E froze all match the full file.

## Software

- Python 3.13.7, NumPy 2.3.3, SciPy 1.16.2, mpmath 1.3.0, SymPy 1.14.0, h5py 3.15.1, Matplotlib 3.10.6, Pillow 11.3.0 and pytest 8.4.2.
- Lean 4.36.0 at `/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean`, using pure `Init`.
- pdffonts 25.08.0.

## Methods and literature

- **Kerr gains.** The Mano–Suzuki–Takasugi series follows Sasaki and Tagoshi, Living Reviews in Relativity 6 (2003) 6, §4: renormalized angular momentum $\nu$, the joining factor $K_\nu$ and the Teukolsky–Starobinsky constant. Spheroidal eigenvalues come from a 30-term spherical-harmonic matrix.
- **Timelike-boundary well-posedness** (probe 5 remark). An and Anderson, [arXiv:2505.07128](https://www.alphaxiv.org/abs/2505.07128), Introduction and §8, were read for the Dirichlet IBVP convexity assumption and its failure on Rindler and near-horizon surfaces.

## Compute

All work ran on the local CPU only, with no remote GPU or cloud spend. Thread caps were OMP, OPENBLAS and MKL = 2 and torch = 4. Heavy stages wait, or are paused with SIGSTOP, while the 1-minute load average is above 24. Logs are in `logs/`; the repository `.gitignore` excludes them from the commit, but they reach the mirror.
