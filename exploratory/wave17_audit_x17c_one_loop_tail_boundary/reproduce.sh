#!/bin/zsh
set -eu
set -o pipefail

audit=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$audit" rev-parse --show-toplevel)
cd "$repo"
work="$audit/.work"
target=exploratory/wave17_track17c_one_loop_tail_boundary
archive="$work/exploratory/wave17_track17c_one_loop_tail_boundary"
states="$work/states"
mkdir -p "$work"
git archive 3b8bac93a5666a33164644b461675fd84a2941f1 -- "$target" | tar -x -C "$work"

export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1
pyrun=(uv run --isolated --no-project --python 3.12
    --with numpy==2.5.5 --with scipy==1.18.1 --with sympy==1.14.0 --with mpmath==1.3.0
    --with python-flint==0.9.0 --with pytest==9.2.0 --with clarabel==0.11.1 --with pillow==13.0.0)

check_load() {
    until uptime | awk -F'load averages?: ' '{split($2,a," "); exit !(a[1]+0<=24)}'; do
        sleep 30 & wait $!
    done
}
py() { "$pyrun[@]" python "$@" ; }

cd "$archive"
check_load
py outside.py build --cache "$states"
check_load
py outside.py build --cache "$states" --j0 3000
check_load
py outside.py build --cache "$states" --factor 8
check_load
py "$audit/reproduce.py" "$archive" "$states" "$work/numerics.json"
py "$audit/checks.py" tail "$archive" > "$work/tail_audit.json"
py "$audit/cancelled_rows.py" "$archive" "$states" > "$work/cancelled_rows.json"
py "$audit/modular.py" > "$work/modular.json"
py "$audit/large_x.py" "$archive" > "$work/large_x.json"
py "$audit/checks.py" attack "$archive" > "$work/attack.json"
py "$audit/checks.py" linkage "$archive" > "$work/linkage.json"
check_load
py "$audit/reach.py" "$archive" "$states" > "$work/reach.json"
py "$audit/exit_scale.py" "$archive" "$work/reach.json" > "$work/exit_scale.json"

archived_recheck="$work/recheck_pinned.json"
if [[ ! -e "$archived_recheck" ]]; then
    mv results/recheck.json "$archived_recheck"
fi
[[ ! -e results/recheck.json ]] || unlink results/recheck.json
py recheck.py --cache "$states" > "$work/recheck.log"
echo $? > "$work/recheck.exit"
mv results/recheck.json "$work/recheck_rebuilt.json"
cp "$archived_recheck" results/recheck.json

set +e
py -m pytest -p no:cacheprovider -W error -v test_track17c.py > "$work/pytest_complete.log" 2>&1
echo $? > "$work/pytest.exit"
set -e
py "$audit/checks.py" mutations "$archive" > "$work/mutations.json"
py "$audit/checks.py" lean "$archive" > "$work/lean_mutations.json"
lean="$HOME/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
"$lean" lean/T17C.lean > "$work/lean_audit.log" 2>&1
echo $? > "$work/lean_audit.exit"
cd "$repo"
py "$audit/verification.py" "$work" > "$work/verification.json"
