#!/bin/sh
# Check the local branch and the squashed integration topology in disposable clones.
set -eu
root=$(git rev-parse --show-toplevel)
branch=research/wave59-concept-c-horizon-flux-de-2026-12-10
base=dcb589b52578da2f167aea38dc118fdf794c2d74
lane=exploratory/wave59_concept_c_horizon_flux_de
mirror=artifacts/wave59-concept-c-horizon-flux-de-2026-12-10
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM

prepare() {
    git clone --quiet --shared --no-tags --single-branch --branch "$1" --no-checkout "$2" "$3"
    git -C "$3" sparse-checkout set --no-cone "/$lane/" "/$mirror/"
    git -C "$3" checkout --quiet "$1"
}

replay() {
    repo=$1
    printf 'Fresh-clone pass %s (%s)\n' "$2" "$3"
    diff -rq "$repo/$lane" "$repo/$mirror"
    (
        cd "$repo/$lane"
        . ./compute_env.sh
        result=$(python3 reproduce.py --check)
        printf '%s\n' "$result"
        printf '%s\n' "$result" | grep -Fq "task0_reachable=$3"
        PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider
    )
    test -z "$(find "$repo/$lane" "$repo/$mirror" \( -name __pycache__ -o -name '*.pyc' \) -print)"
    test -z "$(git -C "$repo" status --short)"
}

prepare "$branch" "$root" "$tmp/branch"
replay "$tmp/branch" 1 True
cd "$tmp/branch"
git config user.name 'Portability fixture'
git config user.email portability@example.invalid
git -c core.hooksPath=/dev/null switch -q -c portability-squash "$base"
git sparse-checkout add '/portability-fixture.txt'
printf '%s\n' preflight > portability-fixture.txt
git add portability-fixture.txt
git -c core.hooksPath=/dev/null commit -q -m 'Unrelated preflight history'
git diff --binary "$base" "$branch" -- "$lane" "$mirror" | git apply --index
git -c core.hooksPath=/dev/null commit -q -m 'Squashed Wave 59 synthetic integration'
printf '%s\n' postflight >> portability-fixture.txt
git add portability-fixture.txt
git -c core.hooksPath=/dev/null commit -q -m 'Unrelated postflight history'
test "$(git rev-list --count "$base..HEAD")" = 3
prepare portability-squash "$tmp/branch" "$tmp/squash"
replay "$tmp/squash" 2 False
replay "$tmp/squash" 3 False
