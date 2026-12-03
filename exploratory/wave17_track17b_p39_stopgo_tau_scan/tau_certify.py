"""Exact certificates for the headline tau_* claims, re-derived from the stored fans.

Selected FRSTs: the pinned P39 fan, and every scanned FRST with tau_* <= THRESH
(the brief's target tau_* <= 24).  For each one this script rebuilds the fan from
its stored points and cones, recomputes the Mori generators and the quadratic
form, re-solves tau_* (exact vertex + exact Handelman certificate), and records:
  * the certificate (mu_i, p_ij) and the minimiser J_* (Pic basis and divisor form),
  * binding curves, Kbar^3, h11, c1.c2, and the divisor volumes 1/2 J_*^2 D_a,
  * the stack volumes: the SU(3) and SU(2) stacks V(s9), V(s3) are both in |Kbar|,
    so vol = 1/2 Kbar J_*^2 = tau_*,
  * the NECESSARY three-family flux conditions on the F11 fourfold over that base
    (chiralities, D3 tadpole, transversality, x in L^#, Wu parity) from fourfold.py.
Writes results/tau_certificates.json and results/hit_bases.json.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction as Fr

import p39_data as P
import taustar as ts
from fourfold import Fourfold
from toric3d import SmoothFan

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "results", "tau_scan_raw.jsonl")
THRESH = Fr(24)


def fs(x):
    return str(Fr(x))


def certify(name, points, cones):
    fan = SmoothFan(points, cones)
    pr = ts.problem_from_fan(fan)
    mori = [list(c) for c in pr["mori"]]
    r = ts.solve_tau(pr["Q"], mori)
    assert r["certified_exact"], name
    cert = r["certificate"]
    J = r["J_ub"]
    basis, T = pr["basis"], pr["T"]
    # divisor volumes 1/2 J^2 D_a (J = sum_b J_b D_basis_b)
    Jdiv = [Fr(0)] * fan.n
    for b, val in zip(basis, J):
        Jdiv[b] = val
    vols = []
    for a in range(fan.n):
        e = [0] * fan.n
        e[a] = 1
        # integrate_cubic needs integer vectors: scale
        den = 1
        for x in Jdiv:
            den = den * x.denominator // __import__("math").gcd(den, x.denominator)
        Ji = [int(x * den) for x in Jdiv]
        vols.append(Fr(fan.integrate_cubic([Ji, Ji, e]), 2 * den * den))
    K = fan.kbar_vec()
    den = 1
    for x in Jdiv:
        den = den * x.denominator // __import__("math").gcd(den, x.denominator)
    Ji = [int(x * den) for x in Jdiv]
    tauK = Fr(fan.integrate_cubic([K, Ji, Ji]), 2 * den * den)
    assert tauK == r["tau_ub"]
    walls = [list(c) for c in pr["wall_classes"]]
    wall_ok = all(sum(Fr(a) * b for a, b in zip(c, J)) >= 1 for c in walls)
    out = {
        "name": name, "points": [list(p) for p in points], "cones": [list(c) for c in cones],
        "h11": fan.n - 3, "Kbar3": fan.kbar3(), "c1c2": fan.c1c2(),
        "basis_rays": basis, "Q": pr["Q"], "mori": mori, "n_mori": len(mori),
        "n_wall_classes": len(walls), "tau_star": fs(r["tau_ub"]), "tau_lb": fs(r["tau_lb"]),
        "J_basis": [fs(x) for x in J], "J_divisor": [fs(x) for x in Jdiv],
        "binding": r["binding"], "binding_curves_2cones": [[list(t) for t in pr["wall_taus"][tuple(mori[i])]]
                                                         for i in r["binding"]],
        "mu": [fs(x) for x in cert["mu"]],
        "p": [[i, j, fs(v)] for (i, j), v in sorted(cert["p"].items())],
        "divisor_volumes": [fs(v) for v in vols],
        "stack_volume_SU3_SU2": fs(tauK),
        "tau_walls_equal": wall_ok,
    }
    return out


def main():
    certs = [certify("P39_pinned", P.P39_RAYS, P.p39_cones())]
    hits = []
    with open(RAW) as fh:
        rows = [json.loads(line) for line in fh]
    for row in rows:
        for k, f in enumerate(row["frsts"]):
            if f["projective"] and Fr(f["tau_mori"]) <= THRESH:
                name = f"KS{row['index']}_T{k}"
                c = certify(name, [tuple(p) for p in row["points"]], [tuple(x) for x in f["cones"]])
                c["polytope_index_sage"] = row["index"]
                c["frst_mode"] = row["mode"]
                ff = Fourfold(c["points"], [tuple(x) for x in c["cones"]])
                c["flux_necessary_conditions"] = ff.qsm_necessary()
                certs.append(c)
                hits.append(c)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "tau_certificates.json"), "w") as fh:
        json.dump(certs, fh, indent=1, allow_nan=False)
    with open(os.path.join(HERE, "results", "hit_bases.json"), "w") as fh:
        json.dump(hits, fh, indent=1, allow_nan=False)
    for c in certs:
        print(c["name"], "tau", c["tau_star"], "K3", c["Kbar3"], "h11", c["h11"], "mori", c["n_mori"],
              "walls_equal", c["tau_walls_equal"],
              {k: c.get("flux_necessary_conditions", {}).get(k) for k in
               ("three_families", "N_D3", "transversality", "x_in_Ldual", "order_x_mod_L", "wu_parity_ok")})


if __name__ == "__main__":
    main()
