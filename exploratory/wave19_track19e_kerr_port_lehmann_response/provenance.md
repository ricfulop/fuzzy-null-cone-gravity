# Provenance and replay

Clean base `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. The dispatch brief has SHA-256 `7c3612a68d278ed36cdc51feb2feec754143b71e7308da1cb06a11df0da712b4`. The first new commit `2baf373254d51c4958e98fa063d7e77756984d1b` freezes the response protocol, its arithmetic check, the preferred-remnant values, and the extraction code. The protocol SHA-256 is `4e64df40c5680e8e5849ea3293fe2b76bcc931da05a6dddc473732b5460b9142`.

All three quarantine ancestor checks for the track history exited 1. Each pinned input history excludes the quarantine. No tracked source outside this folder was changed. The calculation uses local CPU with no billed compute, no push and no pull request.

## Pinned input paths

| Pin | Path relative to that commit | Use |
|---|---|---|
| `35f67a9` | `paper2/paper2_einstein_gravity.tex` | Eq. (cost), Eq. (cubic_vertex), Proposition 1 constraint reduction and Proposition 2 Feshbach comparison. Read only. |
| `d6ece4de5daa5fe5f34958994807037531c39089` | `exploratory/wave18_audit_x18e_paper2_sigma_p_kerr_bridge/spectrum.py` | Byte-identical copy as `x18_spectrum.py`. Calibration, extents and direct spectral cross-check. |
| `785bef6b5a4b20c64f9773b7b5ee844b41353261` | `exploratory/wave18_track18e_paper2_sigma_p_kerr_bridge/wigner_exact.py` | Byte-identical copy as `racah.py`. Independent exact Racah route. |
| `582dc8e8c4a9710f978e8d54160fccd67a3a412c` | `exploratory/wave17_track17e_wall_principle/exterior.py` | Byte-identical copy as `kerr_exterior.py`, descended from X16E's independent Teukolsky solver `439c56b386cac8e243faf05dff00c105a54b7914`. |
| `439c56b`, `7ad0669f31c4bb0caedfdbadf9b29d97019dde0d` | X16E `wave17_handoff.md`, X17E `wave18_handoff.md` | Signed port conventions, uniform gain screen and bank policy. |
| `7ae8031a5e100f925038c4944a8cf8ba3e92a8ed` | `exploratory/wave16_track16e_kerr_wall_response/echo_template.json` | GW150914 and GW190519_153544 inherited mass, detector mass and spin. |
| `7623682c05750d4c246947bbdcd9064ef79a4e57`, `ef743686f73231bf7115827b00390a32133bb4b3` | 17F `echo_injections.json`, X17F `echo_audit.json` | Inherited historical injection amplitudes and measured recovery. Results read only. |
| `567343196e6643a46c98015ede4d27d5ce97ee2d`, `4f1a30f15163406338815d9cf0b960fda8639a32` | 19F `echo_preregistration.json`, X19F `echo_audit.json` | Binding search preflight, preferred PE correction and inventory disposition. |
| Zenodo 20348006 | `C00:IMRPhenomXPHM-SpinTaylor/posterior_samples` in GW250114_082203 v2 combined release | Remnant columns only. [Exact URL, ranges and SHA-256](posterior_summary.json). The local range cache was removed after the extraction. |

Copied file SHA-256 values

| Copy | SHA-256 |
|---|---|
| `x18_spectrum.py` | `c235d51d4ccf68077d3d2e2165d87d618d48824b4cefe53aaa1ee88f95f51386` |
| `racah.py` | `371f6a4d7f4b2bf4812764795155d05a1f9d0660b748b0f4bb1b4861d8abb09a` |
| `kerr_exterior.py` | `6d6221e1880418877ad455a3e854e3a4f81b9a7739d3182d3cb613160b1ad462` |

## Reproduction

Python 3.13.7 with NumPy 2.3.3, SciPy 1.16.2, SymPy 1.14.0, mpmath 1.3.0, pytest 8.4.2, h5py 3.15.1, matplotlib 3.10.6 and Pillow 11.3.0. The frozen posterior summary supplies all observational input for the response calculation.

Run these commands from this folder.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
export TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 -B -W error reproduce.py
python3 -B -W error figures.py
python3 -B -m pytest -p no:cacheprovider -W error -v
```

The driver waits if one-minute load is above 24 before the calibration, each extended-cutoff spectral construction, the independent response check and each new spin-channel batch. It accounts for process user and system CPU and checks the 40-core-hour cap. The script uses a single process and capped library threads. The completed sweep used 783.48 process CPU seconds (0.218 CPU core-hours). A load supervisor also paused active computation above the cap. [Execution record](execution.txt). The visually checked PNG is 300 dpi. PDF font inspection accepts ArialMT and Arial-BoldMT.

For independent posterior extraction in a disposable copy, run `python3 -I posterior.py` and compare the generated summary, field-array digest and per-range digest with the freeze. The source is accessed through HTTP partial-content ranges, and the program never executes data obtained from the download. Remove the disposable downloads before the hygiene tests. The posterior field `final_mass` is the detector-frame mass in the PE release.

Lean 4.36.0 with pure Init checks channel order, exact half-width and coupling-square ratios, budget and bare-edge order, posterior integer order, numerical guard order, and the rank-floor window count. They depend on no axioms. The four live mutations change a benchmark budget, a window ratio, a rank-floor coefficient or a posterior inequality. Each must fail to compile. The spectral theorems, the Kerr exterior solve, and the asymptotic estimate are outside this formalization.

Panel (a) in the cutoff figure shows deterministic excluded-spectrum edges at fixed $N=32,B=6,g=0.08$. Panel (b) shows the separate bare vacuum-pair control evaluated at $\nu=-1$ after scaling each observable by its magnitude at cutoff 26. There is no statistical seed or sampling uncertainty. The edge cross-check quantifies finite numerical accuracy at small cutoff.
