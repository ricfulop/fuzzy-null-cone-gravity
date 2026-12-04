#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export VECLIB_MAXIMUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1

tip=7623682c05750d4c246947bbdcd9064ef79a4e57
track=exploratory/wave17_track17f_calibrated_echo_cosmo
snapshot="$PWD/.snapshot"
py_cmd='import runpy,sys; sys.path.insert(0,"."); runpy.run_path(sys.argv.pop(1),run_name="__main__")'
camb=(uv run --isolated --no-project --python 3.12 --with numpy==2.5.5 --with scipy==1.18.1 --with camb==2.0.5)

check_load() {
    while ! python3 -I -c 'import os,sys; sys.exit(os.getloadavg()[0] > 24)'; do
        sleep 30
    done
}

archive_source() {
    for commit in c3c4dca a0a5f68 417c8be; do
        if git merge-base --is-ancestor "$commit" "$tip"; then
            return 1
        fi
    done
    mkdir -p "$snapshot"
    git -C "$(git rev-parse --show-toplevel)" archive "$tip" "$track" | tar -xf - -C "$snapshot"
}

stage() {
    check_load
    case "$1" in
        source)
            python3 -I -c "$py_cmd" verify_source.py --pristine
            (
                cd "$snapshot/$track"
                python3 -s -m pytest -p no:cacheprovider -W error -v test_track17f.py
                python3 -s verify_lean.py
            )
            ;;
        echo) python3 -I -c "$py_cmd" echo_replay.py ;;
        fit) "${camb[@]}" python -I -c "$py_cmd" c4_fit.py ;;
        bootstrap) python3 -I -c "$py_cmd" cosmo_sim.py --tail-draw "$snapshot/selected_tail.npz" ;;
        profile) "${camb[@]}" python -I -c "$py_cmd" c4_profile_check.py ;;
        handoff) python3 -I -c "$py_cmd" audit_handoff.py ;;
        test) python3 -s -m pytest -p no:cacheprovider -W error -v test_audit.py ;;
        *) printf 'Unknown stage %s\n' "$1" >&2; return 2 ;;
    esac
}

archive_source
if [ "${1:-all}" = all ]; then
    for name in source echo fit bootstrap profile handoff test; do
        stage "$name"
    done
else
    for name in "$@"; do
        stage "$name"
    done
fi
