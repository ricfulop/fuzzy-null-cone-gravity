"""Pre-registration integrity, ancestry, mirror identity and report scan for 20E (Probes 1 and 7)."""

import hashlib
import json
import re
from pathlib import Path

from common import BASE, F20E, PRE_20E, QUARANTINE, RES_20E, blob, git, strict_loads

THEIR_MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                    "wave20-track20e-kerr-port-contact-impedance-2026-12-03")
BRIEF_20E = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                 "wave20-briefs-2026-12-03/dispatched/task_20e.md")
FROZEN_FILES = ("prereg_20e.json", "Freeze20E.lean", "freeze_inputs.py")
DISPATCH_20E = "2026-12-03 17:50 -0500"  # orchestrator ledger, Wave 20 dispatch row for 20E


def is_ancestor(a, b):
    return git("merge-base", "--is-ancestor", a, b, check=False).returncode == 0


def commit_time(sha):
    return git("log", "-1", "--format=%ad", "--date=iso", sha).stdout.decode().strip()


def prereg_integrity():
    pre = strict_loads(blob(PRE_20E, F20E + "prereg_20e.json").decode())
    unchanged = {name: blob(PRE_20E, F20E + name) == blob(RES_20E, F20E + name) for name in FROZEN_FILES}
    changed = git("diff", "--name-only", PRE_20E, RES_20E).stdout.decode().split()
    first = git("diff", "--name-only", BASE, PRE_20E).stdout.decode().split()
    brief = BRIEF_20E.read_bytes()
    brief_text = brief.decode()
    return {
        "prereg_commit_time": commit_time(PRE_20E),
        "results_commit_time": commit_time(RES_20E),
        "dispatch_time_from_ledger": DISPATCH_20E,
        "prereg_parent_is_base": git("rev-parse", PRE_20E + "^").stdout.decode().strip() == BASE,
        "results_parent_is_prereg": git("rev-parse", RES_20E + "^").stdout.decode().strip() == PRE_20E,
        "frozen_files_unchanged": unchanged,
        "prereg_commit_files": first,
        "results_commit_files_all_in_folder": all(p.startswith(F20E) for p in changed),
        "results_commit_file_count": len(changed),
        "sections_present": {k: k in pre for k in ("selection", "floor", "scan", "decision", "D_need")},
        "scan_ReZ0": pre["scan"]["ReZ0"], "scan_Lambda": pre["scan"]["Lambda"], "scan_c_g": pre["scan"]["c_g"],
        "scan_has_0.003": 0.003 in pre["scan"]["ReZ0"],
        "scan_has_Lambda_1_and_1e66": 1 in pre["scan"]["Lambda"] and 1e66 in pre["scan"]["Lambda"],
        "mirror_Lambda_strict_upper": pre["decision"]["mirror_Lambda_strict_upper"],
        "D_need_rows": len(pre["D_need"]["rows"]),
        "largest_band_D_need": pre["D_need"]["largest_band_estimate"],
        "brief_sha256": hashlib.sha256(brief).hexdigest(),
        "brief_sha256_matches_prereg": hashlib.sha256(brief).hexdigest() == pre["dispatch_sha256"],
        "mirror_clause_in_brief": "below 10⁶⁰" in brief_text,
        "three_regimes_in_brief": all(s in brief_text for s in ("**Mirror**", "**Weak absorber**",
                                                                 "**Total absorber**")),
        "Dirichlet_label": pre["selection"]["Dirichlet"][:24],
    }


def literal_outcome():
    """Apply the frozen 12bc495 decision rules literally to the facts 20E and this audit establish."""
    facts = {
        "ReZ0_derived": False,            # every BC class is POSTULATED in the frozen selection section
        "Lambda_derived": False,          # no canonical source map J in Paper II
        "R_derived": False,
        "matched_floor_exists": False,    # floor.alpha50_GW250114 is null
        "admissible_law_fails_guarded_witness": True,   # Re Z0 = 0, every Lambda in the scan
        "admissible_law_clears_every_D_need": True,     # Re Z0 = 0.003 > 2.652e-3, |R| = 0.994018
    }
    mirror = facts["ReZ0_derived"] and facts["Lambda_derived"]
    weak = facts["ReZ0_derived"] and facts["matched_floor_exists"]
    total = facts["R_derived"] and facts["matched_floor_exists"]
    under = (not (mirror or weak or total) and facts["admissible_law_fails_guarded_witness"]
             and facts["admissible_law_clears_every_D_need"])
    outcome = ("MIRROR" if mirror else "WEAK-ABSORBER-PASS" if weak else
               "TOTAL-ABSORBER" if total else "UNDERDETERMINED" if under else "NONE")
    return {"facts": facts, "outcome": outcome}


def ancestry(head="HEAD"):
    return {
        "base_ancestor_of_prereg": is_ancestor(BASE, PRE_20E),
        "base_ancestor_of_results": is_ancestor(BASE, RES_20E),
        "prereg_ancestor_of_results": is_ancestor(PRE_20E, RES_20E),
        "quarantine_not_ancestor_of_results": {q: not is_ancestor(q, RES_20E) for q in QUARANTINE},
        "base_ancestor_of_audit_head": is_ancestor(BASE, head),
        "quarantine_not_ancestor_of_audit_head": {q: not is_ancestor(q, head) for q in QUARANTINE},
        "results_not_ancestor_of_audit_head": not is_ancestor(RES_20E, head),
    }


def mirror_identity():
    names = git("ls-tree", "-r", "--name-only", "--full-tree", RES_20E).stdout.decode().split()
    files = sorted(Path(n).name for n in names if n.startswith(F20E))
    present = sorted(p.name for p in THEIR_MIRROR.iterdir())
    same = all((THEIR_MIRROR / f).read_bytes() == blob(RES_20E, F20E + f) for f in files)
    return {"files_in_commit": len(files), "files_in_mirror": len(present),
            "same_names": files == present, "byte_identical": same}


TEX_ESCAPES = {"\x08": "\\b (beta, bar, ...)", "\x0c": "\\f (frac)", "\x0b": "\\v (vec, varphi)",
               "\x07": "\\a (alpha)", "\x0d": "\\r (rho, right)", "\x09": "\\t (theta, tau, times)"}


def scan_report(text):
    """Return markdown/LaTeX corruption findings with 1-based line numbers."""
    findings = []
    control = [(i + 1, hex(ord(ch))) for i, line in enumerate(text.split("\n"))
               for ch in line if (ord(ch) < 32 and ch != "\t") or ord(ch) == 127]
    for i, line in enumerate(text.split("\n"), start=1):
        if "\t" in line:
            findings.append({"line": i, "kind": "tab (possible \\t escape)", "text": line[:80]})
        # A code span opened with a backtick and closed by a dollar sign.
        for m in re.finditer(r"`([0-9a-f]{6,40})\$", line):
            findings.append({"line": i, "kind": "code span closed by $", "text": m.group(0)})
        outside = re.sub(r"`[^`]*`", "", line)
        if outside.count("`") % 2:
            findings.append({"line": i, "kind": "unbalanced backtick", "text": line[:120]})
        math = re.sub(r"\$\$", "", outside)
        if math.count("$") % 2 and not line.strip().startswith("$$"):
            findings.append({"line": i, "kind": "odd inline $ count", "text": line[:120]})
    return {"control_bytes": control, "findings": findings,
            "double_dollar_blocks_balanced": text.count("$$") % 2 == 0}


def run():
    report = blob(RES_20E, F20E + "report.md").decode()
    return {"prereg": prereg_integrity(), "literal_outcome": literal_outcome(),
            "ancestry": ancestry(), "their_mirror": mirror_identity(), "report_scan": scan_report(report)}


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, ensure_ascii=False))
