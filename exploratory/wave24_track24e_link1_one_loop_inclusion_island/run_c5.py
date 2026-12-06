"""Run the frozen C5 interface on every frozen control and probe (design_gate.json)."""
import common24e as c
from c5_interface import Interface, box_record, make_record

Q = c.Q


def frozen_records():
    gate = c.read_json("design_gate.json")["controls"]
    recs, expected = {}, {}
    for name, v in gate["positive"].items():
        if "point" in v:
            recs[name] = make_record([Q(x) for x in v["point"]], Q(v["lambda"]))
        else:
            recs[name] = box_record([Q(x) for x in v["center"]], Q(v["half_width"]), Q(v["lambda"]))
        expected[name] = v["expected"]
    for name, v in gate["negative"].items():
        recs[name] = make_record([Q(x) for x in v["point"]], Q(v["lambda"]))
        expected[name] = v["expected"]
    near = gate["nearby_sign_points_not_controls"]
    for name in ("reverse_T6", "negative_g0_eighth", "negative_g2_only"):
        recs["nearby_" + name] = make_record([Q(x) for x in near[name]], Q(near["lambda"]))
        expected["nearby_" + name] = "PASS"
    u1 = gate["undecided_probe"]["U1"]
    recs["U1"] = make_record([Q(x) for x in u1["point"]], Q(u1["lambda"]))
    expected["U1"] = u1["expected"]
    t6 = [Q(x) for x in gate["positive"]["PC1_T6"]["point"]]
    lam = Q(gate["positive"]["PC1_T6"]["lambda"])
    recs["I1_E_above_W1"] = make_record(t6, lam, L=["-3", "-3"])
    recs["I2_lambda_outside"] = make_record(t6, Q(1, 50))
    recs["I3_cap_x4"] = make_record(t6, lam, cap_normalization="x^-4")
    recs["I4_light_SM"] = make_record(t6, lam, light_content={"label": "SM", "gravitons": 1,
                                                              "gravitinos": 0, "vectors": 12,
                                                              "weyl": 45, "scalars": 4})
    recs["I5_off_slice"] = make_record(t6, lam, slice={"susy_slice": "maximal", "a3": "1/1000", "f0": "0"})
    for k in ("I1_E_above_W1", "I2_lambda_outside", "I3_cap_x4", "I4_light_SM", "I5_off_slice"):
        expected[k] = "INVALID"
    # extra: the same T6 point given as an E range instead of ln E (exercises the Arb log path)
    rec = make_record(t6, lam)
    rec.pop("lnE")
    rec["E"] = ["1/10000", "1/100"]
    recs["X1_T6_E_form"] = rec
    expected["X1_T6_E_form"] = "PASS"
    return recs, expected


def run():
    iface = Interface()
    recs, expected = frozen_records()
    out = {}
    for name, rec in recs.items():
        res = iface.classify(rec)
        out[name] = {"record": rec, "expected": expected[name], "got": res["class"], "result": res}
    reach = {cls: any(v["got"] == cls for v in out.values()) for cls in ("PASS", "REJECT", "UNDECIDED", "INVALID")}
    return {"runs": out, "reachable": reach,
            "all_as_expected": all(v["got"] == v["expected"] for v in out.values())}


if __name__ == "__main__":
    res = run()
    c.write_json("results/c5_runs.json", res)
    for k, v in res["runs"].items():
        print(f"{k:28s} expected {v['expected']:9s} got {v['got']}")
    print("reachable", res["reachable"], "all as expected", res["all_as_expected"])
