#!/usr/bin/env bash
# Exercise the exact check commands after a squash bracketed by unrelated commits.
set -euo pipefail
lane=exploratory/wave56_b3_1loop_crossed_inelastic_cuts
mirror=artifacts/wave56-b3-1loop-crossed-inelastic-cuts-2026-12-10
base=7cadd47d194db240cd3fbf5269311d3fa31ad5a0
root=$(git rev-parse --show-toplevel)
branch=$(git -C "$root" branch --show-current)
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
git clone --no-local --single-branch --branch "$branch" --no-checkout "$root" "$scratch/clone"
cd "$scratch/clone"
git switch -c wave56-squash-check "$base"
git config user.name "Wave 56 verifier"
git config user.email "wave56-verifier@example.invalid"
printf 'Unrelated sibling before the lane squash.\n' > sibling-before.txt
git add sibling-before.txt
git commit -m 'Simulate unrelated sibling before lane squash'
git checkout "origin/$branch" -- "$lane" "$mirror"
git commit -m 'Simulate squashed Wave 56 lane'
printf 'Unrelated sibling after the lane squash.\n' > sibling-after.txt
git add sibling-after.txt
git commit -m 'Simulate unrelated sibling after lane squash'
test -z "$(git status --short)"
diff -rq "$lane" "$mirror"
for folder in "$lane" "$mirror"; do
  (
    cd "$folder"
    PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider
    python3 -B reproduce.py --check
  )
done
