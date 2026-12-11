#!/bin/sh
# Run both original copies and a branch-only portable squash on this host.
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
base=e153e24d756cf4c0594e5ebaf7e10e8735536bc1
freeze=53a5c7889afcf7e073bcb0fcfa6d24450c70b098
lane=exploratory/wave59_audit_x_ab_bridge
mirror=artifacts/wave59-audit-x-ab-bridge-2026-12-10
target=exploratory/wave59_ab_bridge_codressed_scattering
repo=$(git rev-parse --show-toplevel)
branch=$(git symbolic-ref --short HEAD)
audit_python=${AUDIT_PYTHON:-python3}
root=$(mktemp -d)
trap 'rm -rf "$root"' EXIT
logs=${1:?Provide an existing output directory for replay logs}
logs=$(cd "$logs" && pwd)

sparse_checkout() {
    git -C "$1" sparse-checkout set --cone "$lane" "$mirror" "$target" paper5
}

git clone --no-local --single-branch --no-tags --no-checkout --branch "$branch" "$repo" "$root/original"
sparse_checkout "$root/original"
git -C "$root/original" checkout "$branch"

git clone --shared --single-branch --no-tags --no-checkout --branch "$branch" "$repo" "$root/squash-source"
sparse_checkout "$root/squash-source"
git -C "$root/squash-source" checkout -b portable-fixture "$base"
git -C "$root/squash-source" config user.name 'Audit fixture'
git -C "$root/squash-source" config user.email 'fixture@example.invalid'
printf 'Unrelated predecessor.\n' > "$root/squash-source/fixture-before.txt"
git -C "$root/squash-source" add fixture-before.txt
git -C "$root/squash-source" commit -m 'Fixture predecessor'
git -C "$root/squash-source" merge --squash "$branch"
git -C "$root/squash-source" commit -m 'Squashed bridge audit'
printf 'Unrelated successor.\n' > "$root/squash-source/fixture-after.txt"
git -C "$root/squash-source" add fixture-after.txt
git -C "$root/squash-source" commit -m 'Fixture successor'
git clone --no-local --single-branch --no-tags --no-checkout --branch portable-fixture "$root/squash-source" "$root/portable"
sparse_checkout "$root/portable"
git -C "$root/portable" checkout portable-fixture
if git -C "$root/portable" cat-file -e "$freeze^{commit}" 2>/dev/null; then
    echo 'Unexpected Task-0 commit object in portable clone' >&2
    exit 1
fi
git -C "$root/portable" log -3 --format='%h %s' > "$logs/portable-history.log"

"$audit_python" -B "$root/original/$lane/reproduce.py" --check > "$logs/original-lane.log" 2>&1 &
lane_pid=$!
"$audit_python" -B "$root/original/$mirror/reproduce.py" --check > "$logs/original-mirror.log" 2>&1 &
mirror_pid=$!
"$audit_python" -B "$root/portable/$lane/reproduce.py" --check > "$logs/post-squash.log" 2>&1 &
squash_pid=$!
result=0
wait "$lane_pid" || result=1
wait "$mirror_pid" || result=1
wait "$squash_pid" || result=1
tail -n 8 "$logs/original-lane.log" "$logs/original-mirror.log" "$logs/post-squash.log"
exit "$result"
