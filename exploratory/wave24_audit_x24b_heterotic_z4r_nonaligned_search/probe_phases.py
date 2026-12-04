"""Probes 2-3: the exact parity and the auxiliary odd-theta lift, recomputed in this audit's engine.

An element is (t, e): Cartan vector t (16) and exponents e on (R'_1, R'_2, R'_3 mod 4; six Z2).
Its phase on a state of weight w and discrete charges d is t.w + sum e_j d_j / m_j (mod 1).
The superpotential has R' = (2,2,2), so W carries phase 2 * theta_phase where
theta_phase = (e1 + e2 + e3)/4 is the gaugino (theta) phase.
"""
from fractions import Fraction as F
from math import lcm

import audit_core as A
import model_input as MI
import spec_engine as E

MATTER_KIND = {n: k for k, v in A.MATTER.items() for n in v}


def element(key):
    w, _ = A.load_witness()
    rec = w[key]
    return tuple(F(x) for x in rec["cartan_lift"]), tuple(int(x) for x in rec["e"])


def all_weight_phases(t, e):
    out = []
    for n, f in A.fields().items():
        d = A.disc(n)
        for wt in f["weights"]:
            out.append((n, wt, d, A.weight_phase(t, e, wt, d)))
    return out


def vev_phases(t, e, pts):
    res = {}
    for n, (_, dirs) in pts.items():
        f = A.fields()[n]
        d = A.disc(n)
        ws = [f["weights"][0]] if A.block_of(n) is None else list(A.axes(n))
        res[n] = [str(A.weight_phase(t, e, w, d)) for w, c in zip(ws, dirs) if c != 0]
    return res


def commutes_with(t, factor):
    return all(E.dot(t, r).denominator == 1 for r in A.model()["factors"][factor])


def field_phase_sets(t, e):
    out = {}
    for n in A.fields():
        out[n] = sorted({str(p) for p in A.field_phases(t, e, n)})
    return out


def sg_reduction_kernel(r_of_d):
    """Is the R' phase r(d) (mod 4) a character of (gauge weight, six Z2) on the 178 states?
    Row-HNF of [den*w | Z2 | r mod 4] with torsion rows; the rows with zero gauge and Z2 part
    generate the obstruction.  Returns their last entries: [4] or [] means reducible, [2] means
    an integer relation with zero gauge and Z2 charge has r = 2 mod 4 (not reducible)."""
    den = A.denom()
    rows = []
    for n, f in A.fields().items():
        d = A.disc(n)
        for w in f["weights"]:
            rows.append([int(x * den) for x in w] + list(d[3:]) + [r_of_d(d) % 4])
    for j in range(6):
        r = [0] * 23
        r[16 + j] = 2
        rows.append(r)
    r = [0] * 23
    r[22] = 4
    rows.append(r)
    H = A.hnf(rows)
    return [h[22] for h in H if all(x == 0 for x in h[:22])]


def projection_identity_holds():
    """Direct check of the theta-projection identity used above: for every massless state,
    R'_2 + 3 R'_3 = 4 (p_sh.V1) - 2 (n3 + n2+n4+n6)  (mod 4)."""
    bad = 0
    for n, f in A.fields().items():
        d = A.disc(n)
        for wt in f["weights"]:
            lhs = (d[1] + 3 * d[2]) % 4
            rhs = (4 * E.dot(wt, MI.V1) - 2 * d[6] - 2 * d[8]) % 4
            if lhs != rhs:
                bad += 1
    return bad


def operator_phase(t, e, names):
    tot = F(0)
    for n in names:
        tot += E.dot(t, A.fields()[n]["pab"]) + A.disc_phase(e, A.disc(n))
    return tot % 1


def gen_phase(t, e, kind):
    """Phase of one representative of a matter species; checks it is family universal."""
    ph = {operator_phase(t, e, [n]) for n in A.MATTER[kind]}
    assert len(ph) == 1, (kind, ph)
    return ph.pop()


def operators(t, e):
    th = A.theta_phase(e)
    wph = (2 * th) % 1
    q, u, d, l, eb = (gen_phase(t, e, k) for k in ("q", "ub", "db", "l", "eb"))
    hb1 = operator_phase(t, e, ["hb1"])
    h1 = operator_phase(t, e, ["h1"])
    ops = {"QQQL": 3 * q + l, "UUDE": 2 * u + d + eb, "LQD": l + q + d, "LLE": 2 * l + eb,
           "UDD": u + 2 * d, "L_Hu": l + hb1, "mu_Hu_Hd": hb1 + h1,
           "Yuk_u": q + u + hb1, "Yuk_d": q + d + h1, "Yuk_e": l + eb + h1,
           "QQQH_d": 3 * q + h1, "N_L_Hu": None}
    out = {}
    for k, v in ops.items():
        if v is None:
            continue
        v = v % 1
        out[k] = {"phase": str(v), "allowed_vs_W": v == wph}
    return {"theta_phase": str(th), "W_phase": str(wph), "operators": out,
            "species": {"q": str(q), "ub": str(u), "db": str(d), "l": str(l), "eb": str(eb),
                        "hb1": str(hb1), "h1": str(h1)}}


def analyse(key):
    w, pts = A.load_witness()
    t, e = element(key)
    allp = all_weight_phases(t, e)
    order = 1
    for *_, p in allp:
        order = lcm(order, p.denominator)
    vp = vev_phases(t, e, pts)
    fixes = all(all(x == "0" for x in v) for v in vp.values())
    fps = field_phase_sets(t, e)
    res = {
        "t": [str(x) for x in t], "e": list(e), "theta_phase": str(A.theta_phase(e)),
        "order_on_178_weights": order,
        "fixes_every_vev_component": fixes,
        "vev_component_phases": vp,
        "commutes_with": {g: commutes_with(t, g) for g in ("SU3c", "SU2L", "SLOT4")},
        "anomaly_phases": {g: str(v) for g, v in A.anomaly_phases(t, e).items()},
        "ops": operators(t, e),
        "field_phases": fps,
    }
    return res


def parity_report():
    r = analyse("parity")
    t, e = element("parity")
    fps = r["field_phases"]
    matter_odd = all(fps[n] == ["1/2"] for n in A.MATTER15)
    higgs_even = all(fps[n] == ["0"] for n in A.HB + A.H + A.DB + A.DL)
    sq = all((2 * p) % 1 == 0 for *_, p in all_weight_phases(t, e))
    singlets = [n for n, f in A.fields().items() if f["rep"] == ["1"] * 5]
    odd_singlets = sorted(n for n in singlets if fps[n] == ["1/2"])
    exotic_sm = {n: fps[n] for n, f in A.fields().items()
                 if f["rep"][:2] != ["1", "1"] and n not in A.MATTER15 + A.HB + A.H + A.DB + A.DL}
    r.update({"squares_to_one": sq, "matter_odd": matter_odd, "higgs_and_triplets_even": higgs_even,
              "odd_sm_singlet_hidden_singlets": odd_singlets,
              "other_sm_charged_fields": exotic_sm,
              "naive_theta_identity_mismatches": projection_identity_holds(),
              "sg_reduction_kernel_R2_3R3": sg_reduction_kernel(lambda d: d[1] + 3 * d[2]),
              "sg_reduction_kernel_R3": sg_reduction_kernel(lambda d: d[2])})
    return r


def odd_report():
    r = analyse("odd")
    return r


def run():
    return {"parity": parity_report(), "odd": odd_report()}


if __name__ == "__main__":
    import json
    out = run()
    for k in ("parity", "odd"):
        o = dict(out[k])
        o.pop("field_phases")
        print(k, json.dumps(o, indent=1, default=str))
