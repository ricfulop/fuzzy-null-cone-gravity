#!/bin/bash
# paper2_only_cherry_pick_recipe.sh
#
# Isolated Paper II v0.5.3 pick: takes ONLY the three paper2/ files of audited commit d0e2d6f
# and records them as one commit on a new paper-specific branch cut from main 35f67a9.
#
#   usage: paper2_only_cherry_pick_recipe.sh <repo-path> [--override-hold] [--index-only]
#
# AUDIT VERDICT AT TIME OF WRITING: HOLD (findings_revphys_paper2.md, section
# "Cherry-pick recipe verdict"). The script stops before changing anything unless
# --override-hold is given. It has been exercised only inside throwaway clones.
#
# Two equivalent modes (both produce the same tree):
#   default (archive form, needs a non-bare clone with a clean working tree):
#       git switch -c <branch> <base>
#       git archive <src> <three files> | tar -x -C <repo>
#       git add <three files> && git commit
#     No path-restore (`git checkout <commit> -- <paths>`) is used anywhere.
#   --index-only (works on bare clones; never touches a working tree, HEAD or the stash):
#       read the base tree into a private temporary index, swap in the three blobs recorded
#       in the audited commit, write the tree, wrap it in a commit whose only parent is the
#       base, and create the branch ref (the branch is NOT checked out).
#
# Safety properties
#   * refuses the shared audit worktree, anything under the worktrees directory, and any
#     linked git worktree (those share refs and the stash with other sessions);
#   * refuses a missing commit, an existing target branch, a dirty tree (archive form), or a
#     base whose paper2/ differs from the stale base the audited commit was cut from;
#   * never pushes, never fetches, never touches quarantined commit c3c4dca;
#   * verifies afterwards that the new commit differs from the base in paper2/ only and that
#     its paper2/ tree is byte-identical to the audited commit's.
set -euo pipefail

BASE="35f67a9beda43ede9f3e26620517ffbb4a975e1b"       # main at audit time
SRC="d0e2d6f80f3b083569a599cc073305abb3bbe3de"        # audited Wave 12 commit
OLD_BASE="9bc6a7fbeddc79f34b3a7485dac3d85b8dbda5e8"   # stale base d0e2d6f was cut from
QUARANTINED="c3c4dca468a3024c2850e16d0cb2809dc2bc34e9"
BRANCH="paper2/v0.5.3-reverse-physics-framing"
FILES=(paper2/README.md paper2/paper2_einstein_gravity.tex paper2/paper2_einstein_gravity.pdf)
SHARED_WORKTREE="/Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_1ca6ffb7-0065-4285-9d81-8bc5cfc6236b"
WORKTREES_ROOT="/Users/ricfulop/.local/share/openresearch/worktrees"
WAVE12_LEAN="exploratory/wave12_reverse_physics_postulate_lattice/wave12_reverse_physics_lattice.lean"

die() { echo "REFUSED: $*" >&2; exit 2; }

REPO="${1:-}"
[ -n "$REPO" ] || die "usage: $0 <repo-path> [--override-hold] [--index-only]"
shift
OVERRIDE_HOLD=0
INDEX_ONLY=0
for arg in "$@"; do
  case "$arg" in
    --override-hold) OVERRIDE_HOLD=1 ;;
    --index-only) INDEX_ONLY=1 ;;
    *) die "unknown argument: $arg" ;;
  esac
done

[ -d "$REPO" ] || die "not a directory: $REPO"
REPO_REAL="$(cd "$REPO" && pwd -P)"
SHARED_REAL="$(cd "$SHARED_WORKTREE" 2>/dev/null && pwd -P || echo "$SHARED_WORKTREE")"
ROOT_REAL="$(cd "$WORKTREES_ROOT" 2>/dev/null && pwd -P || echo "$WORKTREES_ROOT")"

# --- guard 1 (pure path comparison, before any git command):
#     never the shared audit worktree, nor anything inside the worktrees directory
[ "$REPO_REAL" != "$SHARED_REAL" ] || die "target is the shared audit worktree"
case "$REPO_REAL/" in
  "$SHARED_REAL"/*) die "target is inside the shared audit worktree" ;;
  "$ROOT_REAL"/*) die "target is inside the shared worktrees directory" ;;
esac

G() { git -C "$REPO_REAL" "$@"; }
G rev-parse --git-dir >/dev/null 2>&1 || die "not a git repository: $REPO_REAL"

# --- guard 2: never a linked worktree (its git-dir differs from the common dir)
GIT_DIR_ABS="$(cd "$REPO_REAL" && cd "$(git rev-parse --git-dir)" && pwd -P)"
GIT_COMMON_ABS="$(cd "$REPO_REAL" && cd "$(git rev-parse --git-common-dir)" && pwd -P)"
[ "$GIT_DIR_ABS" = "$GIT_COMMON_ABS" ] || die "target is a linked git worktree; use a standalone clone"
case "$GIT_COMMON_ABS/" in
  "$ROOT_REAL"/*) die "target git directory lives inside the shared worktrees directory" ;;
esac

# --- guard 3: commits present, branch free, mode fits the repository kind
for c in "$BASE" "$SRC" "$OLD_BASE"; do
  G cat-file -e "$c^{commit}" 2>/dev/null || die "commit $c not present in target"
done
if G show-ref --verify --quiet "refs/heads/$BRANCH"; then
  die "branch $BRANCH already exists"
fi
IS_BARE="$(G rev-parse --is-bare-repository)"
if [ "$INDEX_ONLY" -ne 1 ]; then
  [ "$IS_BARE" = "false" ] || die "bare repository: the archive form needs a working tree (pass --index-only)"
  TOP="$(cd "$(G rev-parse --show-toplevel)" && pwd -P)"
  [ "$TOP" = "$REPO_REAL" ] || die "pass the repository top level ($TOP), not a subdirectory"
  [ -z "$(G status --porcelain)" ] || die "working tree is not clean"
fi

# --- guard 4: the pick is only valid while paper2/ is unchanged between the stale base and BASE
G diff --quiet "$OLD_BASE" "$BASE" -- paper2 \
  || die "paper2/ differs between ${OLD_BASE:0:7} and ${BASE:0:7}; a whole-file pick would discard main's edits"

# --- guard 5: quarantined commit must not be in the ancestry we build on
if G cat-file -e "$QUARANTINED^{commit}" 2>/dev/null; then
  if G merge-base --is-ancestor "$QUARANTINED" "$BASE"; then die "quarantined commit is an ancestor of the base"; fi
  if G merge-base --is-ancestor "$QUARANTINED" "$SRC"; then die "quarantined commit is an ancestor of the source"; fi
fi

echo "pre-flight OK: target=$REPO_REAL base=${BASE:0:7} src=${SRC:0:7} branch=$BRANCH"
if ! G cat-file -e "$BASE:$WAVE12_LEAN" 2>/dev/null; then
  echo "WARNING: the v0.5.3 TeX cites $WAVE12_LEAN, which does not exist at ${BASE:0:7}."
  echo "WARNING: a paper2-only pick leaves that path and the '452 theorems / 31 files' count dangling."
fi

if [ "$OVERRIDE_HOLD" -ne 1 ]; then
  echo "AUDIT VERDICT: HOLD. Nothing was changed. Re-run with --override-hold only after the"
  echo "CRITICAL Paper II findings (P2V-C1, P2V-C2; lead-auditor CIT-1, CIT-2) are resolved."
  exit 3
fi

MSG="paper2: v0.5.3 Reverse-Physics framing (paper2-only pick of ${SRC:0:7})

Takes paper2/README.md, paper2/paper2_einstein_gravity.tex and
paper2/paper2_einstein_gravity.pdf from ${SRC:0:7} onto main ${BASE:0:7}.
No file outside paper2/ is touched. The TeX cites the exploratory Wave 12
Lean lattice, which must land on main separately before this branch merges."

if [ "$INDEX_ONLY" -eq 1 ]; then
  # ---- index-only form: private index, nothing in any working tree is read or written
  TMPDIR_RECIPE="$(mktemp -d)"
  trap 'rm -f "$TMPDIR_RECIPE/index" "$TMPDIR_RECIPE/index.lock"; rmdir "$TMPDIR_RECIPE" 2>/dev/null || true' EXIT
  export GIT_INDEX_FILE="$TMPDIR_RECIPE/index"
  G read-tree "$BASE"
  ENTRIES="$(G ls-tree "$SRC" -- "${FILES[@]}")"
  [ "$(printf '%s\n' "$ENTRIES" | grep -c .)" -eq "${#FILES[@]}" ] || die "a paper2 file is missing in the source commit"
  printf '%s\n' "$ENTRIES" | G update-index --index-info
  TREE="$(G write-tree)"
  unset GIT_INDEX_FILE
  COMMIT="$(printf '%s\n' "$MSG" | G commit-tree "$TREE" -p "$BASE")"
else
  # ---- archive form: new branch from the base, files streamed out of the audited commit
  G switch --quiet -c "$BRANCH" "$BASE"
  G archive "$SRC" -- "${FILES[@]}" | tar -x -C "$REPO_REAL"
  G add -- "${FILES[@]}"
  STAGED="$(G diff --cached --name-only | sort)"
  [ "$STAGED" = "$(printf '%s\n' "${FILES[@]}" | sort)" ] || die "staged set differs from the three paper2 files: $STAGED"
  [ -z "$(G status --porcelain | grep -v '^M  paper2/' || true)" ] || die "unexpected working-tree state"
  G commit --quiet -m "$MSG"
  COMMIT="$(G rev-parse HEAD)"
fi

# --- post-conditions (index-only form: checked BEFORE the branch ref is created)
CHANGED="$(G diff --name-only "$BASE" "$COMMIT" | sort)"
EXPECTED="$(printf '%s\n' "${FILES[@]}" | sort)"
[ "$CHANGED" = "$EXPECTED" ] || die "changed set differs from the three paper2 files: $CHANGED"
OUTSIDE="$(printf '%s\n' "$CHANGED" | grep -v '^paper2/' || true)"
[ -z "$OUTSIDE" ] || die "a path outside paper2/ would be touched: $OUTSIDE"
G diff --quiet "$SRC" "$COMMIT" -- paper2 || die "paper2/ tree differs from the audited commit"
[ "$(G rev-parse "$COMMIT^")" = "$BASE" ] || die "new commit is not a direct child of the base"

if [ "$INDEX_ONLY" -eq 1 ]; then
  G branch "$BRANCH" "$COMMIT"
  echo "DONE: branch $BRANCH -> ${COMMIT:0:12} (index-only form; not checked out, not pushed)"
else
  echo "DONE: branch $BRANCH -> ${COMMIT:0:12} (archive form; checked out, not pushed)"
fi
G diff --stat "$BASE" "$BRANCH"
