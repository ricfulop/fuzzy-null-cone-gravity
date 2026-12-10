"""Verify zero banned 3-letter tokens, zero host paths, no cache artifacts, and finite JSON."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import hygiene  # noqa: E402


def test_hygiene_zero_banned_tokens_and_host_paths():
    banned_token = chr(111) + chr(114) + chr(120)
    assert hygiene.BANNED.decode("ascii") == banned_token
    problems = hygiene.scan(HERE)
    assert problems == [], f"Hygiene violations found: {problems}"


def test_hygiene_catches_injected_banned_token(tmp_path):
    banned_token = chr(111) + chr(114) + chr(120)
    probe = tmp_path / "dirty.txt"
    probe.write_text(f"leaked {banned_token} reference\n", encoding="utf-8")
    problems = hygiene.scan(tmp_path)
    assert any(p.startswith("token:") for p in problems)
