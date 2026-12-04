"""Export only exact spectrum data using the audited upstream reconstruction."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(next(Path(".source_tmp/exploratory").iterdir()).resolve()))
import audit_core as audit
import labels

m = audit.model()
data = {
    "source_commit": "52a50bacafa5a1bae514d8255b01a3b78533d9c1",
    "source_paths": ["labels.py", "audit_core.py", "model_input.py", "spec_engine.py", "data/table_e2.tsv"],
    "roots": m["factors"],
    "trace": m["T"],
    "Y": m["gens"]["q_Y"],
    "fields": {},
}
for name, field in sorted(m["fields"].items()):
    data["fields"][name] = {
        "pab": field["pab"], "geo": labels.discrete(field), "rep": field["rep"],
        "weights": audit.axes(name) if audit.block_of(name) else field["weights"],
    }
Path("inputs/spectrum.json").write_text(json.dumps(data, default=str, allow_nan=False, indent=2) + "\n")
