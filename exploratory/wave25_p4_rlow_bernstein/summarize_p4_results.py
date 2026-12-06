"""Summarise the P4 run output (p4_results.json) against the frozen gate. Stdlib only, read-only."""
import json
import pathlib
import sys

RES = pathlib.Path(sys.argv[1])
d = json.loads(RES.read_text(encoding="utf-8"))

print("schema:", d.get("schema"), "| gate:", d.get("gate"))
print("overall:", d.get("overall"), "| ladder_all_certified:", d.get("ladder_all_certified"),
      "| controls_all_match:", d.get("controls_all_match"), "| elapsed_seconds:", d.get("elapsed_seconds"))
print("top-level keys:", sorted(d.keys()))
print("partial flag present:", "partial" in d)

print("\n== LADDER ==")
total_recs = 0
total_non_cert = 0
for c1, v in d["ladder"].items():
    recs = v["records"]
    total_recs += len(recs)
    q1 = [r for r in recs if r["functional"] == "Q1"]
    q2 = [r for r in recs if r["functional"] == "Q2"]
    non = [r for r in recs if r["verdict"] != "CERTIFIED"]
    total_non_cert += len(non)
    l1 = sorted(r["l"] for r in q1)
    l2 = sorted(r["l"] for r in q2)
    cert_q1 = sum(1 for r in q1 if r["verdict"] == "CERTIFIED")
    cert_q2 = sum(1 for r in q2 if r["verdict"] == "CERTIFIED")
    depth_max = max((r.get("depth") or 0) for r in recs)
    pieces_max = max((r.get("pieces") or 0) for r in recs)
    secs = sum((r.get("seconds") or 0.0) for r in recs)
    print(f"c1={c1:>12}: counts={v['counts']} all_certified={v['all_certified']} "
          f"Q1 n={len(q1)} cert={cert_q1} l={l1[0]}..{l1[-1]} | "
          f"Q2 n={len(q2)} cert={cert_q2} l={l2[0]}..{l2[-1]} | "
          f"depth_max={depth_max} pieces_max={pieces_max} ladder_seconds={secs:.1f}")
    for r in non:
        print("   NON-CERTIFIED:", json.dumps(r, sort_keys=True))
print("ladder records:", total_recs, "non-certified:", total_non_cert)

sample = d["ladder"][next(iter(d["ladder"]))]["records"][0]
print("\nrecord keys:", sorted(sample.keys()))
print("sample record:", json.dumps(sample, sort_keys=True)[:600])

print("\n== CONTROLS ==")
ctrl = d["controls"]
c1r = ctrl["C1"]
print("C1:", {k: c1r[k] for k in ("c1", "expect", "counts", "match")})
for key in ("C2", "C3", "C4"):
    c = ctrl[key]
    print(f"{key}: c1={c['c1']} l={c['l']} match={c['match']}")
    print("   Q1:", json.dumps(c["Q1"], sort_keys=True)[:700])
    print("   Q2:", json.dumps(c["Q2"], sort_keys=True)[:700])
    if key == "C2":
        print("   value_Q1_at_13_512:", c["value_Q1_at_13_512"])
        print("   value_Q2_upper_at_13_512:", c["value_Q2_upper_at_13_512"])
c5 = ctrl["C5"]
print("C5:", json.dumps(c5, sort_keys=True))
