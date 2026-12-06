"""Print the frozen proton-decay corridor handoff as strict JSON."""

from __future__ import annotations

import json

from proton_corridor import build_handoff, load_gate


def main() -> None:
    print(json.dumps(build_handoff(load_gate()), indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
