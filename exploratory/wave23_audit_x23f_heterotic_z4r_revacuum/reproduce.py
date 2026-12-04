"""Reproduce every audit output from this folder (local CPU only).

  python3 -B reproduce.py            # fast stages (about 2 CPU-minutes) + Lean
  python3 -B reproduce.py --search   # also the four component campaigns (about 40 CPU-minutes)

Stages: frozen witness extraction, S1 phases with the full-group scan, D1 spot
checks and the F05 deletion control, the published-support controls, optional
component campaigns, the Lean export and check, and the handoff.
"""
import json
import os
import subprocess
import sys

sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs")


def dump(name, obj):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True, allow_nan=False, default=str)
        fh.write("\n")


def main(search=False):
    import frozen_extract
    fz = frozen_extract.extract()
    with open(os.path.join(HERE, "frozen_witnesses.json"), "w", encoding="utf-8") as fh:
        json.dump(fz, fh, indent=1, allow_nan=False)
        fh.write("\n")
    import s1_phases
    dump("s1_phases.json", s1_phases.analyse(full_scan=True))
    import d1_check
    d1 = d1_check.check_all()
    d1["f05_deletion_control_z4r8_minus_n1"] = d1_check.deletion_control()
    dump("d1_check.json", d1)
    import couplings
    dump("controls.json", couplings.control_report(5))
    import g_screen
    dump("g_screen.json", {k: g_screen.Screen(k).run() for k in ("z4r", "parity")})
    if search:
        for kind, n, tag in (("z4r", 3000, None), ("parity", 1500, None), ("z4r", 1500, "T1"), ("z4r", 1500, "T2")):
            name = "outputs/component_search_%s%s.json" % (kind, "_" + tag if tag else "")
            cmd = [sys.executable, "-B", "search.py", kind, "0", str(n), name] + ([tag] if tag else [])
            subprocess.run(cmd, cwd=HERE, check=True)
    import lean_export
    src, thms, info = lean_export.build()
    with open(lean_export.LEAN_FILE, "w", encoding="utf-8") as fh:
        fh.write(src)
    dump("lean_export_info.json", info)
    import lean_check
    dump("lean_status.json", lean_check.check())
    import verdict
    dump("verdict.json", verdict.compute())
    import handoff
    handoff.write()


if __name__ == "__main__":
    main(search="--search" in sys.argv)
