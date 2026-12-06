# W27-2A · On-shell IKKT gravity and the higher-spin gap

**`HOLD_EXACT_OPEN_GAP`.** Two Lorentzian classical product constructions satisfy all ten bosonic matrix equations exactly. On the signed soft-mass saddle, the compact-singlet tree-level frame operator retains the four-dimensional higher-spin towers. The one-loop shifted saddle, the full reduced stress-source exchange and the physical spin-3 and spin-4 gaps remain open. `fabricated_proxy_spectrum_used = false`.

![W27-2A audit results](summary.png)

The figure reports exact algebraic checks and open quantities. [Vector PDF](summary.pdf) · [Machine-readable results](result.json) · [Derivations and source audit](methods.md)

| Background | Classical normalized EOM residual | Quantum stationarity |
| --- | ---: | --- |
| Signed soft mass, momentum projection × fuzzy $S^2\times S^2$ | $0$ for all ten equations | One-loop shift and residual undetermined |
| Lorentzian bosonic polarization, position projection × fuzzy $S^2$ | $0$ for all ten equations at the $3\Omega/8$ and $\Omega/8$ radii | Quantum contour, fermions on that contour and loop residual undetermined. The position-projected effective metric has a late Lorentzian region. |
| Rigid noncommuting compact factor in classical undeformed IKKT | Impossible within the commuting tensor-product ansatz by the finite compact trace identity | A rotating compact factor or a one-loop force can evade the trace argument |

| Physical check | Soft-mass tree-level result | Result needed at one loop |
| --- | --- | --- |
| Newton sign | The classical matrix action gives the Yang–Mills kernel | The induced coefficient on the deformed saddle is undetermined. The positive supersymmetric mixed-term result cannot be carried over. |
| Helicity-$\pm2$ and extra poles | The compact-singlet four-dimensional kernel contains two Ricci-flat wave modes. The published physical metric sector also contains an extra scalar and further modes. Six compact-trace scalars have an exact tree operator with a negative bare mass term. | Sourced pole count and TT residues undetermined |
| Ghosts | The positive-norm result for the gauge-quotiented four-dimensional tree block carries over to the compact-singlet spacetime block under the same mode and norm assumptions. | Full sourced negative residues and stability undetermined |
| Ward identity | Exact matrix conjugation Ward identity. The leading metric gauge transformations on the tree background have a volume-preserving restriction. | Full diffeomorphism Ward identity and Fierz–Pauli trace coefficient undetermined |

| Soft-mass sector | Added compact Laplacian and flux terms | Tree frame modes | Physical one-loop $m_s/H$ | Physical stress-source residue |
| --- | ---: | --- | --- | --- |
| $s=3$, compact singlet | $0,0$ | Four-dimensional light tower survives | Undetermined | Undetermined |
| $s=4$, compact singlet | $0,0$ | Four-dimensional light tower survives | Undetermined | Undetermined |
| Higher-spin tail | $0,0$ on every compact singlet | Same restriction at every admitted fiber spin | No quantum bound established | No uniform decoupling established |

The tree result rules out a compact-scale mass gap generated solely by the compact Laplacian and flux terms in this block. A leading semiclassical neutral scalar probe projects its direct linear source onto fiber degree one. This restricted vertex does not fix the residues of the interacting physical spin multiplets. W26-1 assumes a flat-space weak-coupling graviton exchange sector for its dispersive constraints. Its matching conditions cannot yet be checked against the IKKT response.

The Task-0 gate was committed at `456ce7f69a6f4d280f16bb528849d04a6a1e7251`. The [frozen design](design_gate.json) and [frozen classifier](verdict.py) hashes are recorded in the [results](result.json). [Lean certificate](Certificate.lean) · [Kernel verification and live mutations](lean_status.json)

All calculations and verification used single-threaded local CPU. Remote spend was $0 and tracked cloud runs were zero. Use a Python environment with the dependencies in [requirements.txt](requirements.txt), an installed Arial font, and Lean 4.36.0. From this directory, run:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
nice -n 19 pytest -p no:cacheprovider -W error
nice -n 19 python3 -W error reproduce.py --check
```

The replay checks the four generated outputs byte for byte, verifies both frozen hashes and recompiles the certificate and its live negative mutations. Rebuilding across hosts with a different Arial font binary or rendering stack can change the image bytes.
