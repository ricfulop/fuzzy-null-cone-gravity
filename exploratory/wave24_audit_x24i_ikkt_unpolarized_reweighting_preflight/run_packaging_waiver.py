"""Run lean_verify.py once without the in-process load back-off (decision D20).

The parent chat authorized a packaging-only waiver: the scientific compute (kernel, SU(3), SU(4), analysis)
had already run under the frozen 1-minute load <= 16 guard, and only sub-minute packaging and verification
remained. This wrapper replaces x24i.wait_for_load for this one process with a function that returns the
observed 1-minute load and zero wait, so lean_verify.py books its ledger line with the load it actually ran
at. x24i.py, audit_design.json and verdict.py are not modified. One process, thread caps from the environment.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import x24i  # noqa: E402


def observed_load(log=print, pause=30.0):
    load = os.getloadavg()[0]
    log(f"D20 packaging waiver: running at observed load1 {load:.2f} (guard {x24i.LOAD_MAX} not applied)")
    return load, 0.0


x24i.wait_for_load = observed_load
import lean_verify  # noqa: E402

if __name__ == "__main__":
    lean_verify.main()
