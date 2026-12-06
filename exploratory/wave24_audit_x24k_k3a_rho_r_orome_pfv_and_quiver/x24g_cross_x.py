"""Re-screen X24G's rho = r zero-deficit marks after the MMNS conifold-divisor deletion.

X24G (audit commit dfec09c) counted 368 marks with generalized deficit
(h11 - r) - d_pub = 0, where d_pub is the class rank of the published
pure-rigid support disjoint from S. That support still contains the
coni-deleted divisor D_cf, which MMNS section 4.3 and footnote 45 drop from
W_np. This module reads X24G's committed marks with git show (never imports
its code), recomputes d_pub on the same MMNS chambers with this folder's own
toric code, and recomputes it again with D_cf removed.

Ranks use the closed form neutral = (#active - 4) - u + rank(v_U), with U the
active rays outside the retained supply (stencil_x proves it and checks it
against row reduction); here it is re-checked against exact row reduction on
the first marks of every chamber. Disjointness on X is the set-theoretic test
of stencil_x.meets_on_x; X24G used a Gram-row test, so agreement of d_pub is
reported mark by mark rather than assumed.
"""

import json
import subprocess
import sys
import time

import guard_x
import src_x
import stencil_x
import toric_x as T

X24G_COMMIT = "dfec09c1"
X24G_MARKS = "exploratory/wave24_audit_x24g_k3a_collapse_restriction_pilot/outputs/generalized_stencil.json"
ROW_REDUCTION_CHECKS = 3   # per chamber


def x24g_marks():
    raw = subprocess.run(["git", "show", f"{X24G_COMMIT}:{X24G_MARKS}"], capture_output=True, check=True,
                         cwd=str(guard_x.HERE)).stdout
    return json.loads(raw)


def closed_rank(poly, retained):
    keep = set(retained)
    outside = [i for i in poly.active if i not in keep]
    rank_vu = T.rank_q([poly.pts[i] for i in outside]) if outside else 0
    return (len(poly.active) - 4) - len(outside) + rank_vu


def rescreen(limit_checks=ROW_REDUCTION_CHECKS):
    marks = [m for m in x24g_marks() if m["deficit_generalized"] <= 0]
    by_label = {}
    for m in marks:
        by_label.setdefault(m["label"], []).append(m)
    rows, skipped, checks = [], {}, 0
    for label in sorted(by_label):
        name, chamber = label.split("/")
        if chamber not in stencil_x.CHAMBERS:
            skipped[label] = len(by_label[label])    # DKMMR records: no conifold-divisor deletion in MMNS sense
            continue
        rec, poly, fan = stencil_x.build(name, chamber)
        support = sorted(int(i) for i in rec[f"pure rigids {chamber}"])
        cf = int(rec["coni-deleted divisor"])
        h11 = int(rec["h11"])
        nonrigid = sorted(set(poly.active) - set(support))
        for k, m in enumerate(sorted(by_label[label], key=lambda x: x["ray"])):
            s = m["ray"]
            meet = {j for j in poly.active if j != s and stencil_x.meets_on_x(poly, fan, j, s)}
            retained = [j for j in support if j not in meet and j != s]
            retained_cf = [j for j in retained if j != cf]
            d_pub = closed_rank(poly, retained)
            d_cf = closed_rank(poly, retained_cf)
            outside_cf = [i for i in poly.active if i not in set(retained_cf)]
            e = sum(1 for i in outside_cf if i != s and i not in meet)
            rank_vu = T.rank_q([poly.pts[i] for i in outside_cf])
            if k < limit_checks:
                if d_pub != T.class_rank(poly, retained) or d_cf != T.class_rank(poly, retained_cf):
                    raise AssertionError(f"closed-form rank disagrees with row reduction at {label} ray {s}")
                checks += 1
            r = int(m["rank"])
            two_face = poly.face_dim[s] == 2 and r == len(meet) - 2
            rows.append({
                "label": label, "ray": s, "r": r, "h11": h11, "cf": cf, "x24g_d_pub": int(m["d_pub"]),
                "d_pub": d_pub, "d_pub_agrees_with_x24g": d_pub == int(m["d_pub"]),
                "cf_meets_S": cf in meet or cf == s, "nonrigid": nonrigid,
                "nonrigid_meets_S": any(j in meet or j == s for j in nonrigid),
                "deficit_published": (h11 - r) - d_pub, "d_pub_cf_deleted": d_cf, "deficit_cf_deleted": (h11 - r) - d_cf,
                "survives": (h11 - r) - d_cf <= 0, "weak_dP": bool(m["weak_dP"]), "contraction": m["contraction"],
                "face_dim": poly.face_dim[s], "k": len(meet), "e_cf_deleted": e, "rank_vU_cf_deleted": rank_vu,
                "saturation_identity_applies": two_face,
                "saturation_identity_holds": (not two_face) or d_cf + r == h11 - 3 - e + rank_vu,
            })
    return rows, skipped, checks


def summary(rows, skipped, checks):
    surv = [r for r in rows if r["survives"]]
    by = {}
    for r in rows:
        b = by.setdefault(r["label"], {"marks": 0, "survive": 0, "survive_weak_dP": 0, "certified_lost": []})
        b["marks"] += 1
        b["survive"] += r["survives"]
        b["survive_weak_dP"] += r["survives"] and r["weak_dP"]
        if r["contraction"] == "CERTIFIED" and not r["survives"]:
            b["certified_lost"].append(r["ray"])
    # saturation identity (S interior to a 2-face, r = k - 2): neutral + r = h11 - 3 - e + rank(v_U), with
    # rank(v_U) <= 4; so rho = r needs e <= 1, i.e. D_cf or the non-rigid divisor meets S. When e = 1 the
    # leftover ray must also lift rank(v_U) from the 2-face's 3 to 4. Edge and vertex marks (X24G's r is
    # then not k - 2) are only tested against the necessary condition.
    necessary = all(r["cf_meets_S"] or r["nonrigid_meets_S"] for r in surv)
    two_face = [r for r in rows if r["saturation_identity_applies"]]
    pattern = {}
    for r in two_face:
        c = pattern.setdefault(f"e={r['e_cf_deleted']},rank_vU={r['rank_vU_cf_deleted']}", {"marks": 0, "survive": 0})
        c["marks"] += 1
        c["survive"] += r["survives"]
    classes = {}
    for r in rows:
        key = ("cf_and_nonrigid" if r["cf_meets_S"] and r["nonrigid_meets_S"] else "cf_only" if r["cf_meets_S"]
               else "nonrigid_only" if r["nonrigid_meets_S"] else "neither")
        c = classes.setdefault(key, {"marks": 0, "survive": 0})
        c["marks"] += 1
        c["survive"] += r["survives"]
    return {
        "x24g_commit": X24G_COMMIT, "x24g_zero_deficit_marks": len(rows) + sum(skipped.values()),
        "mmns_marks_rescreened": len(rows), "skipped_non_mmns": skipped,
        "d_pub_agreement": sum(r["d_pub_agrees_with_x24g"] for r in rows),
        "row_reduction_checks": checks,
        "survivors": len(surv), "survivors_weak_dP": sum(r["weak_dP"] for r in surv),
        "survivors_certified_contraction": sum(r["contraction"] == "CERTIFIED" for r in surv),
        "survivors_meet_cf_or_nonrigid": necessary, "meet_classes": classes,
        "two_face_interior_marks": len(two_face),
        "saturation_identity_holds": all(r["saturation_identity_holds"] for r in rows),
        "saturation_rule_predicts_survival": all(r["survives"] == (r["rank_vU_cf_deleted"] - r["e_cf_deleted"] >= 3)
                                                 for r in two_face),
        "two_face_pattern": pattern,
        "non_two_face_survivors": sorted({(r["label"], r["ray"], r["face_dim"]) for r in surv
                                          if not r["saturation_identity_applies"]}),
        "published_slack_marks": sum(r["deficit_published"] < 0 for r in rows), "by_label": by,
        "survivor_rays": {lab: [r["ray"] for r in surv if r["label"] == lab] for lab in sorted(by)},
    }


def main(out_path="outputs/x24g_cf_rescreen.json"):
    gate = guard_x.gate()
    cpu0, wall0 = guard_x.cpu_seconds(), time.time()
    rows, skipped, checks = rescreen()
    result = {"gate": gate, "summary": summary(rows, skipped, checks), "rows": rows}
    with open(out_path, "w") as handle:
        json.dump(result, handle, indent=1, sort_keys=True, allow_nan=False)
        handle.write("\n")
    guard_x.ledger("x24g_cross_x", cpu0, wall0, "X24G zero-deficit marks re-screened with D_cf deleted")
    return result


if __name__ == "__main__":
    res = main(*(sys.argv[1:2]))
    print(json.dumps(res["summary"], indent=1))
