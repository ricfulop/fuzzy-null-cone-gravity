"""Check that the JSON loader rejects malformed values before schema validation."""
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import load


@pytest.mark.parametrize("raw", [
    '{"x":1,"x":2}',
    '{"x":{"a":1,"a":2}}',
    '{"x":NaN}',
    '{"x":Infinity}',
    '{"x":-Infinity}',
    '{"x":1e400}',
])
def test_json_parser_rejects_before_schema_validation(tmp_path, raw):
    path = tmp_path/"tamper.json"
    path.write_text(raw)
    with pytest.raises(ValueError):
        load(path)
