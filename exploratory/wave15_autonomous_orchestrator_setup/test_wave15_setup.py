"""Verification suite for Wave 15-22 Autonomous Multi-Wave Orchestrator Setup Kit."""

from __future__ import annotations

import pathlib
import re
import subprocess

BASE_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = BASE_DIR.parent.parent
BRIEFS_DIR = BASE_DIR / "wave15_briefs"

BANNED_TOKEN = chr(111) + chr(114) + chr(120)
FORBIDDEN_LINK_PREFIX = "side" + "car://"

REQUIRED_DOCS = [
    BASE_DIR / "WAVE14_SYNTHESIS_AND_TOE_STATUS.md",
    BASE_DIR / "AUTONOMOUS_ORCHESTRATOR_PLAYBOOK.md",
    BASE_DIR / "COPY_PASTE_LAUNCH_PROMPT.md",
    BASE_DIR / "decisions.tsv",
    BRIEFS_DIR / "track15a_wave14_cross_family_audit.md",
    BRIEFS_DIR / "track15b_ir_matched_1loop_graviton_and_genus1.md",
    BRIEFS_DIR / "track15c_heterotic_z12_moduli_stabilization_and_yukawas.md",
    BRIEFS_DIR / "track15d_ftheory_h0_chi1_stabilized_benchmark.md",
    BRIEFS_DIR / "track15e_ikkt_matrix_bootstrap_and_gate3_cosmology_horizon.md",
]

PINNED_COMMITS = [
    "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
    "2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd",
    "285d3e7a674d27415b352fa88989df91f90cade2",
    "89cf71b102ab93445035fc9917d84d5a8a8e188f",
    "4d63c022111e30aba61ed7f966c549e4509c4330",
    "90ccf207dba76260721ac9f98326e2b9e073a5d5",
]

SCRATCH_ROOT = pathlib.Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4"
)
REQUIRED_MIRRORS = [
    "wave14-gate0-hardening-and-dispatch-2026-12-02",
    "wave14-gate2-1loop-dispersion-2026-12-02",
    "wave14-gate3-nonlinear-corner-2026-12-02",
    "wave14-gate4-heterotic-ftheory-2026-12-02",
    "wave14-gate5-6-ikkt-cosmology-2026-12-02",
]


def _all_setup_files() -> list[pathlib.Path]:
    return sorted(
        p
        for p in BASE_DIR.rglob("*")
        if p.is_file() and "__pycache__" not in p.parts
    )


def test_required_files_exist_and_nonempty() -> None:
    for path in REQUIRED_DOCS:
        assert path.is_file(), f"Missing required file: {path}"
        assert path.stat().st_size > 200, f"Unexpectedly small file: {path}"


def test_pinned_wave14_commits_resolve() -> None:
    for sha in PINNED_COMMITS:
        res = subprocess.run(
            ["git", "cat-file", "-e", f"{sha}^{{commit}}"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, f"Commit does not resolve: {sha} ({res.stderr})"


def test_referenced_wave14_scratch_mirrors_exist() -> None:
    for dirname in REQUIRED_MIRRORS:
        mirror = SCRATCH_ROOT / dirname
        assert mirror.is_dir(), f"Missing scratch mirror dir: {mirror}"
        assert (mirror / "report.md").is_file(), f"Missing report.md in {mirror}"


def test_wave15_briefs_enforce_mandatory_hygiene_and_constraints() -> None:
    required_fragments = [
        "$0",
        "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "c3c4dca",
        "Paper I",
        "Paper II",
        "OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1",
        "pytest -p no:cacheprovider",
        "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/",
    ]
    briefs = sorted(BRIEFS_DIR.glob("track15*.md"))
    assert len(briefs) == 5, f"Expected 5 Wave 15 briefs, found {len(briefs)}"
    for brief in briefs:
        text = brief.read_text(encoding="utf-8")
        for frag in required_fragments:
            assert frag in text, f"Missing required constraint {frag!r} in {brief.name}"


def test_track15a_enforces_cross_family_gate3_audit() -> None:
    t15a = (BRIEFS_DIR / "track15a_wave14_cross_family_audit.md").read_text(
        encoding="utf-8"
    )
    assert "claude-opus-5.5" in t15a
    assert "gpt-6.2-sol" in t15a
    assert "canDelegate: true" in t15a
    assert "Gate 3" in t15a
    assert "89cf71b102ab93445035fc9917d84d5a8a8e188f" in t15a


def test_no_banned_tokens_or_forbidden_links() -> None:
    pattern = re.compile(re.escape(BANNED_TOKEN), re.IGNORECASE)
    for path in _all_setup_files():
        text = path.read_text(encoding="utf-8")
        if path.name == "test_wave15_setup.py":
            assert pattern.search(text) is None, f"Unexpected token in {path.name}"
        else:
            assert pattern.search(text) is None, (
                f"Forbidden 3-letter token found in {path.relative_to(BASE_DIR)}"
            )
            assert FORBIDDEN_LINK_PREFIX not in text, (
                f"Forbidden link scheme found in {path.relative_to(BASE_DIR)}"
            )


def test_launch_prompt_references_scratch_kit_and_escalation_gates() -> None:
    prompt_text = (BASE_DIR / "COPY_PASTE_LAUNCH_PROMPT.md").read_text(
        encoding="utf-8"
    )
    expected_items = [
        "claude-opus-5.5",
        "gpt-6.2-sol",
        "xhigh",
        "wave15-autonomous-orchestrator-setup-2026-12-02",
        "chat_1ca6ffb7-0065-4285-9d81-8bc5cfc6236b",
        "track15a",
        "track15b",
        "track15c",
        "track15d",
        "track15e",
        "/goal",
    ]
    for item in expected_items:
        assert item in prompt_text, f"Launch prompt missing {item!r}"
