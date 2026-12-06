"""Single entry point to reproduce or check the X25-A-HMRV cross-family audit."""
from __future__ import annotations

import argparse
import json
import pathlib
import sys

from audit_verify import HANDOFF_PATH, derive_verdict, run_full_audit
from lean_verify import OUT_JSON as LEAN_JSON, run_lean_verification
from make_figures import check_pdf_fonts_arial_only, generate_figures

HERE = pathlib.Path(__file__).resolve().parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
TEXT_EXTS = {".py", ".json", ".md", ".tsv", ".lean", ".txt"}


def check_hygiene(folder: pathlib.Path) -> None:
    for path in sorted(folder.rglob("*")):
        if path.is_dir() or "__pycache__" in path.parts:
            continue
        if path.suffix in TEXT_EXTS:
            raw = path.read_bytes()
            for idx, byte in enumerate(raw):
                if (byte < 0x20 and byte not in (0x09, 0x0A)) or byte == 0x7F:
                    raise RuntimeError(
                        f"Forbidden control byte 0x{byte:02x} in {path.name} at offset {idx}"
                    )
            text = raw.decode("utf-8")
            if BANNED_TOKEN in text.lower():
                raise RuntimeError(f"Banned 3-letter token found in {path.name}")
            if path.suffix == ".json":
                json.loads(
                    text,
                    parse_constant=lambda c: (_ for _ in ()).throw(
                        ValueError(f"Non-RFC-8259 JSON constant {c} in {path.name}")
                    ),
                )


def run_check_mode() -> int:
    check_hygiene(HERE)
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    lean_st = json.loads(LEAN_JSON.read_text(encoding="utf-8"))
    assert lean_st["status"] == "PASS"
    assert lean_st["theorem_count"] == 12
    assert lean_st["mutations_rejected"] == lean_st["mutations_tested"] == 4
    recomputed = derive_verdict(handoff["findings"])
    assert recomputed["verdict"] == handoff["verdict"]
    assert recomputed["counts"] == handoff["severity_counts"]
    assert handoff["verdict"] == "AMENDED-WITH-CRITICAL-CORRECTIONS"
    assert handoff["interval_certifications"]["negative_witness_28_0033"]["certified_strictly_negative"] is True
    assert handoff["interval_certifications"]["negative_witness_28_00331446"]["certified_strictly_negative"] is True
    assert all(
        row["certified_positive_all_b"]
        for row in handoff["interval_certifications"]["global_positive_certifications"]
    )
    pdf_path = HERE / "figures" / "hmrv_cinf_aliasing_and_threshold.pdf"
    png_path = HERE / "figures" / "hmrv_cinf_aliasing_and_threshold.png"
    assert pdf_path.exists() and png_path.exists()
    fonts = check_pdf_fonts_arial_only(pdf_path)
    print(
        f"CHECK PASS: verdict={handoff['verdict']}, Lean={lean_st['theorem_count']} thms "
        f"({lean_st['mutations_rejected']}/{lean_st['mutations_tested']} muts), fonts={fonts}"
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Reproduce or check X25-A-HMRV audit.")
    parser.add_argument("--check", action="store_true", help="Verify existing artifacts without regenerating.")
    args = parser.parse_args(argv)
    if args.check:
        return run_check_mode()
    run_lean_verification()
    run_full_audit()
    generate_figures()
    return run_check_mode()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
