"""Copy every reused input from its pinned commit (git show only) and write inputs/manifest.tsv.

Each row records the local path, the full commit, the repository path at that commit and the
sha256 of the copied bytes. No branch is merged; nothing is executed from the copies except the
two verbatim 24E/24H algorithm files that G3 replays (see decisions.tsv D07).
"""
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
C24E = "1c9930b47caa776eb90327209adfadf55d5d1a83"
C24H = "76e0353ab1bd88a52c881b0d0e2150e3997af03d"
CXE = "ebd577c5579168e6c66bfb5fcd17f14403fc872f"
CXH = "77f7b57f1c6ca262bd46a13b1e564e9f2733cd3b"
E = "exploratory/wave24_track24e_link1_one_loop_inclusion_island"
H = "exploratory/wave24_track24h_link1_l1g_pilot_and_c5_contract"
XE = "exploratory/wave24_audit_x24e_link1_one_loop_inclusion_island"
XH = "exploratory/wave24_audit_x24h_link1_l1g_pilot_and_c5_contract"

SPECS = [
    (C24E, f"{E}/certificates/one_loop_ab.json", "inputs/24e/one_loop_ab.json"),
    (C24E, f"{E}/certificates/support.json", "inputs/24e/support.json"),
    (C24E, f"{E}/certificates/inner_box.json", "inputs/24e/inner_box.json"),
    (C24E, f"{E}/certificates/bounding_boxes.json", "inputs/24e/bounding_boxes.json"),
    (C24E, f"{E}/results/c5_runs.json", "inputs/24e/c5_runs.json"),
    (C24E, f"{E}/island24e.py", "inputs/24e/island24e.py.txt"),
    (C24E, f"{E}/common24e.py", "inputs/24e/common24e.py.txt"),
    (C24H, f"{H}/wilson_box_widths.json", "inputs/24h/wilson_box_widths.json"),
    (C24H, f"{H}/wilson.py", "inputs/24h/wilson.py.txt"),
    (C24H, f"{H}/exact.py", "inputs/24h/exact.py.txt"),
    (C24H, f"{H}/c5_interface_v2.py", "inputs/24h/c5_interface_v2.py.txt"),
    (C24H, f"{H}/replay.py", "inputs/24h/replay.py.txt"),
    (C24H, f"{H}/verdict.py", "inputs/24h/verdict.py.txt"),
    (C24H, f"{H}/replay_results.json", "inputs/24h/replay_results.json"),
    (C24H, f"{H}/link1_pass_definition_v2.json", "inputs/24h/link1_pass_definition_v2.json"),
    (C24H, f"{H}/fixtures/common_certificate.json", "inputs/24h/fixtures/common_certificate.json"),
    (C24H, f"{H}/fixtures/mixed_wilson_boxes.json", "inputs/24h/fixtures/mixed_wilson_boxes.json"),
    (C24H, f"{H}/fixtures/normalization.json", "inputs/24h/fixtures/normalization.json"),
    (C24H, f"{H}/fixtures/rigorous_l1d.json", "inputs/24h/fixtures/rigorous_l1d.json"),
    (C24H, f"{H}/fixtures/sm_positive_control.json", "inputs/24h/fixtures/sm_positive_control.json"),
    (C24H, f"{H}/fixtures/spectrum.json", "inputs/24h/fixtures/spectrum.json"),
    (CXE, f"{XE}/adversarial_records.json", "inputs/x24e/adversarial_records.json"),
    (CXE, f"{XE}/adversarial_comparison.json", "inputs/x24e/adversarial_comparison.json"),
    (CXH, f"{XH}/c5_audit.py", "inputs/x24h/c5_audit.py.txt"),
    (CXH, f"{XH}/results/c5_own.json", "inputs/x24h/c5_own.json"),
    (CXH, f"{XH}/results/h10_numeric.json", "inputs/x24h/h10_numeric.json"),
    (CXH, f"{XH}/h10_numeric.py", "inputs/x24h/h10_numeric.py.txt"),
    (CXH, f"{XH}/rank_lemma.py", "inputs/x24h/rank_lemma.py.txt"),
    (CXH, f"{XH}/results/rank_lemma.json", "inputs/x24h/rank_lemma.json"),
    (CXH, f"{XH}/results/transcription.json", "inputs/x24h/transcription.json"),
]


def main():
    rows = ["local_path\tcommit\trepo_path\tsha256"]
    for commit, repo_path, local in SPECS:
        data = subprocess.run(["git", "show", f"{commit}:{repo_path}"], cwd=REPO,
                              capture_output=True, check=True).stdout
        target = ROOT / local
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        rows.append(f"{local}\t{commit}\t{repo_path}\t{hashlib.sha256(data).hexdigest()}")
    (ROOT / "inputs/manifest.tsv").write_text("\n".join(rows) + "\n")
    print(len(SPECS), "inputs copied", file=sys.stderr)


if __name__ == "__main__":
    main()
