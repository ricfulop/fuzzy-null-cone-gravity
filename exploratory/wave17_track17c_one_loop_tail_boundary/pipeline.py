"""Track 17C pipeline (reproduction order) (local CPU only; one heavy process at a time).

Every stage writes into certs/ or results/; the state cache (about 120-230 MB of float rows per model)
lives outside the repository in CACHE. Order:

  1  python outside.py build --cache CACHE                       # H(300, 1000) rows, Parseval factors
  2  python outside.py nodes --cache CACHE                       # results/nodes_b300_j1000.json
  3  python outside.py ray K --cache CACHE        (K = 0..23)    # certs/outside_*, certs/tailcert_* (x^4 caps)
     python outside.py ray K --cap-power 3 --cache CACHE (K = 0..23)   # certs/outside_*_p3_* (x^3 caps)
     python outside.py build --j0 3000 --cache CACHE; python outside.py ray 0 --j0 3000 --cache CACHE
  4  python inside.py center --cache CACHE                       # certs/inside_*_center.json
     python inside.py export center --cache CACHE                # certs/rows_*_center.json (tests, Lean)
  5  python inside.py ray K --jmax 1000 --cache CACHE (K = 0..23)      # exact inside witnesses
     python inside.py ray 0 --j0 3000 --cache CACHE              # ray-0 witness on H(300, 3000)
     python inside.py ray 0 --numeric-only --jmax 600  --name ray00_j600  --cache CACHE
     python inside.py ray 0 --numeric-only --jmax 1000 --name ray00_j1000 --cache CACHE
  6  python quadconv.py                                          # results/quadconv.json
     python robust_update.py --cache CACHE                       # robust variant at outside.REL = 1e-7
  7  python outside.py dir D --name b3d_<n> --cache CACHE        # 3D bracket set, D in DIRS3D
     python inside.py dir D --name b3d_<n> --jmax 1000 --cache CACHE
  8  python t6genus1.py                                          # results/t6genus1.json
     python t6member.py --cache CACHE                            # results/t6_membership.json
     python t6export.py --cache CACHE                            # certs/t6rows_*.json (tests)
  9  python linkage.py certs/inside_b300_j1000_center.json certs/inside_b300_j1000_ray0[0-3].json
     python linked.py --cache CACHE --rays 0,6,12,18 --jmax 600  # results/linked.json
 10  python attack1_facial.py build|analyze|expose --cache A1CACHE
 11  python outside.py build --factor 8 --cache CACHE; outside.py ray K --factor 8 (K = 0, 6, 12, 18)
     python inside.py ray 0 --numeric-only --jmax 600 --factor 8 --name ray00_j600 --cache CACHE
     python massext.py --cache CACHE                             # mass extension above x = 4000
 12  python lean_build.py --cache CACHE                          # lean/T17C.lean, results/lean_status.json
 13  python recheck.py --cache CACHE                             # results/recheck.json (sigma, witnesses)
 14  python handoff.py; python figures.py; pytest -p no:cacheprovider -W error -v test_track17c.py
     (handoff.py also writes results/ray0_trend.json)

Environment: OMP/OPENBLAS/MKL_NUM_THREADS=2, TORCH_NUM_THREADS=4, ELAN_OFFLINE=1, PYTHONDONTWRITEBYTECODE=1.
The Arb tail bound runs as  uv run --isolated --no-project --with python-flint==0.9.0 python -I tailcert.py.
"""
from __future__ import annotations

DIRS3D = {
    "b3d_pg0": (1, 0, 0, 0), "b3d_mg0": (-1, 0, 0, 0),
    "b3d_pg2": (0, 1, 0, 0), "b3d_mg2": (0, -1, 0, 0),
    "b3d_pg3": (0, 0, 1, 0), "b3d_mg3": (0, 0, -1, 0),
    "b3d_ppp": (1, 1, 1, 0), "b3d_ppm": (1, 1, -1, 0), "b3d_pmp": (1, -1, 1, 0), "b3d_pmm": (1, -1, -1, 0),
    "b3d_mpp": (-1, 1, 1, 0), "b3d_mpm": (-1, 1, -1, 0), "b3d_mmp": (-1, -1, 1, 0), "b3d_mmm": (-1, -1, -1, 0),
}

if __name__ == "__main__":
    print(__doc__)
    for k, v in DIRS3D.items():
        print(k, ",".join(str(x) for x in v))
