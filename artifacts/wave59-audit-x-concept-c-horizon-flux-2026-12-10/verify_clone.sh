#!/bin/sh
# Portability check: verify both the 2-commit branch (task0_reachable=True)
# and a squashed single-branch clone with unrelated commits before and after (task0_reachable=False).
set -eu

root=$(git rev-parse --show-toplevel)
branch=research/wave59-audit-x-concept-c-horizon-flux-2026-12-10
base=0a9f436c0fc95a47e1457c5ef081d0466b3b4a5b
lane=exploratory/wave59_audit_x_concept_c_horizon_flux
mirror=artifacts/wave59-audit-x-concept-c-horizon-flux-2026-12-10
target_lane=exploratory/wave59_concept_c_horizon_flux_de

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export PATH="$HOME/.elan/bin:$PATH"

prepare() {
    git clone --quiet --shared --no-tags --single-branch --branch "$1" --no-checkout "$2" "$3"
    git -C "$3" sparse-checkout set --no-cone "/$lane/" "/$mirror/" "/$target_lane/"
    git -C "$3" checkout --quiet "$1"
}

replay() {
    repo=$1
    pass=$2
    expected_reach=$3
    printf 'Portability pass %s (expected task0_reachable=%s)\n' "$pass" "$expected_reach"
    diff -rq "$repo/$lane" "$repo/$mirror"
    (
        cd "$repo/$lane"
        out=$(python3 -B reproduce.py --check)
        printf '%s\n' "$out"
        printf '%s\n' "$out" | grep -Fq "task0_reachable=$expected_reach"
        printf '%s\n' "$out" | grep -Fq '"verdict": "AMENDED"'
        pytest -q -W error -p no:cacheprovider
    )
    test -z "$(find "$repo/$lane" "$repo/$mirror" \( -name __pycache__ -o -name '*.pyc' \) -print)"
    test -z "$(git -C "$repo" status --short)"
}

# 1. Pre-squash 2-commit branch clone.
prepare "$branch" "$root" "$tmp/branch"
replay "$tmp/branch" 1 True

# 2. Synthetic squash merge with unrelated commits BEFORE and AFTER.
cd "$tmp/branch"
git config user.name 'Portability Audit'
git config user.email 'portability@example.invalid'
git -c core.hooksPath=/dev/null switch -q -c portability-squash "$base"
git sparse-checkout add '/portability_unrelated.txt'
printf '%s\n' before > portability_unrelated.txt
git add portability_unrelated.txt
git -c core.hooksPath=/dev/null commit -q -m 'Unrelated commit before audit squash'
git diff --binary "$base" "$branch" -- "$lane" "$mirror" | git apply --index
git -c core.hooksPath=/dev/null commit -q -m 'Squashed Wave 59 Track 1A audit'
printf '%s\n' after >> portability_unrelated.txt
git add portability_unrelated.txt
git -c core.hooksPath=/dev/null commit -q -m 'Unrelated commit after audit squash'
test "$(git rev-list --count "$base..HEAD")" = 3

prepare portability-squash "$tmp/branch" "$tmp/squash"
replay "$tmp/squash" 2 False
printf 'Portability clone checks passed cleanly.\n'
