"""Audit X24F probe A: the joint fixed space of (parity P, odd lift O) and its counts.

Written for this audit.  It imports only this audit's copy of the X24B engine (engine/, copied
from commit 52a50ba with sha256 in engine/PROVENANCE.md) and no code of Track 24F.

Definitions (exact):
* R0 = components of Y = 0, SM-singlet, SU(2)_z-singlet fields with (P, O) phases (0, 0).
* R2 = the same with phases (0, 1/2).  W has O-phase 1/2, so on the fixed space (R2 = 0, all
  other non-R0 components = 0) W and every F-term of a phase-0 component vanish; only the 18 R2
  F-terms can be nonzero.
* Ward identities: for each complex gauge generator A, sum_i (A phi)_i F_i = 0.  On the fixed space
  only R2 components carry F, so an identity is nontrivial iff (A phi) has an R2 entry.  We scan
  every Cartan direction and every root of the full 4d gauge algebra.
"""
import os
import sys
from fractions import Fraction as F

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.join(HERE, "engine") not in sys.path:
    sys.path.insert(0, os.path.join(HERE, "engine"))

import audit_core as A  # noqa: E402
import probe_phases as PP  # noqa: E402
import probe_vacuum as PV  # noqa: E402
import spec_engine as E  # noqa: E402

SECTOR_PLANES = {(0, 0): (), (1, 0): (2, 3), (0, 1): (1, 3), (1, 1): (1, 2)}
SECTOR_NAME = {(0, 0): "U", (1, 0): "T(1,0)", (0, 1): "T(0,1)", (1, 1): "T(1,1)"}


def elements():
    return PP.element("parity"), PP.element("odd")


def comp_weights(name):
    f = A.fields()[name]
    return [f["weights"][0]] if A.block_of(name) is None else list(A.axes(name))


def classify():
    """All components of fields with SU(2)_L x SU(3)_c singlet or not, with their (P, O) phases."""
    (tP, eP), (tO, eO) = elements()
    Y = A.model()["gens"]["q_Y"]
    out = []
    for n, f in sorted(A.fields().items()):
        d = A.disc(n)
        b = A.block_of(n)
        ws = list(f["weights"]) if b is None else list(A.axes(n))
        for i, w in enumerate(ws):
            out.append({"field": n, "axis": i, "weight": w, "rep": f["rep"], "sector": f["sector"],
                        "fp": f["n"], "R": f["R"], "osc": f["osc"],
                        "Y": E.dot(f["pab"], Y),
                        "P": A.weight_phase(tP, eP, w, d), "O": A.weight_phase(tO, eO, w, d),
                        "block": None if b is None else b[0]})
    return out


def r_lists():
    r0, r2 = [], []
    for c in classify():
        if c["rep"][:2] != ["1", "1"] or c["Y"] != 0 or c["block"] == "z":
            continue
        if A.block_of(c["field"]) is None and c["axis"] > 0:
            continue
        if c["P"] == 0 and c["O"] == 0:
            r0.append((c["field"], c["axis"]))
        elif c["P"] == 0 and c["O"] == F(1, 2):
            r2.append((c["field"], c["axis"]))
    return r0, r2


def other_fixed_components():
    """Components in the joint fixed space or its R2 partner space that are SM-charged or
    SU(2)_z-charged (they are outside the SM x SU(2)_z preserving stratum)."""
    out = {"R0": set(), "R2": set()}
    for c in classify():
        sm_or_z = c["rep"][:2] != ["1", "1"] or c["Y"] != 0 or c["block"] == "z"
        if not sm_or_z or c["P"] != 0:
            continue
        if c["O"] == 0:
            out["R0"].add(c["field"])
        elif c["O"] == F(1, 2):
            out["R2"].add(c["field"])
    return {k: sorted(v) for k, v in out.items()}


def generator_list():
    """All complex generators of the 4d gauge algebra: ('cartan', i) and ('root', alpha)."""
    m = A.model()
    gens = [("cartan", i) for i in range(16)]
    gens += [("root", r) for r in m["roots"]]
    return gens


def root_phase(t, alpha):
    return E.dot(t, alpha) % 1


def centraliser():
    (tP, _), (tO, _) = elements()
    roots = A.model()["roots"]
    kept = [r for r in roots if root_phase(tP, r) == 0 and root_phase(tO, r) == 0]
    to_r2 = [r for r in roots if root_phase(tP, r) == 0 and root_phase(tO, r) == F(1, 2)]
    fac = A.model()["factors"]
    per = {g: sum(1 for r in fac[g] if r in kept) for g in fac}
    per_r2 = {g: sum(1 for r in fac[g] if r in to_r2) for g in fac}
    return {"dim": 16 + len(kept), "kept_roots_per_factor": per, "R0_to_R2_roots_per_factor": per_r2,
            "kept_roots": kept, "to_r2_roots": to_r2}


def action_vector(gen, point, comps):
    """(A phi) restricted to the component list `comps` (list of (field, axis)), for a point given
    as {(field, axis): complex value}.  Root action on a block field uses +1 (fundamental) or -1
    (antitriplet, dual basis), the convention of the engine's moment map."""
    kind, g = gen
    out = []
    for (n, i) in comps:
        w = comp_weights(n)[i]
        if kind == "cartan":
            out.append(w[g] * point.get((n, i), 0))
            continue
        src = tuple(a - c for a, c in zip(w, g))
        ws = comp_weights(n)
        val = 0
        if src in ws:
            j = ws.index(src)
            b = A.block_of(n)
            sg = 1 if b is None else b[1]
            val = sg * point.get((n, j), 0)
        out.append(val)
    return out


def random_point(rng, r0):
    """Random all-nonzero point of the R0 space (complex Gaussian entries)."""
    return {c: complex(rng.normal(), rng.normal()) for c in r0}


def numeric_rank(rows, tol=1e-9):
    import numpy as np
    M = np.array(rows, dtype=complex)
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * max(1.0, s.max())).sum())


def counts(seed=24060):
    import numpy as np
    rng = np.random.default_rng(seed)
    r0, r2 = r_lists()
    _, pts = A.load_witness()
    cen = centraliser()
    st = PV.stabiliser(pts)
    gens = generator_list()
    # Ward identities: span of (A phi)|_R2 over all generators, at three random points
    ward_ranks, orbit_ranks, nontrivial = [], [], set()
    for _ in range(3):
        p = random_point(rng, r0)
        rows2 = []
        rows0 = []
        for gname in gens:
            v2 = action_vector(gname, p, r2)
            if any(abs(x) > 0 for x in v2):
                rows2.append(v2)
                nontrivial.add(gname[0] if gname[0] == "cartan" else "root")
            rows0.append(action_vector(gname, p, r0))
        ward_ranks.append(numeric_rank(rows2))
        orbit_ranks.append(numeric_rank(rows0))
    # which generator classes give R2 entries (exact, structural): roots that map an R0 weight
    # of some field to an R2 weight of the same field
    r0set, r2set = set(r0), set(r2)
    struct = []
    for kind, g in gens:
        if kind != "root":
            continue
        hits = []
        for (n, i) in r2:
            w = comp_weights(n)[i]
            src = tuple(a - c for a, c in zip(w, g))
            ws = comp_weights(n)
            if src in ws and (n, ws.index(src)) in r0set:
                hits.append("%s[%d]" % (n, i))
        if hits:
            fac = next(k for k, rs in A.model()["factors"].items() if g in rs)
            struct.append({"factor": fac, "R2_hits": hits})
    v1 = len(r0) - (orbit_ranks[0])
    return {
        "R0_components": len(r0), "R2_components": len(r2),
        "R0": ["%s[%d]" % c for c in r0], "R2": ["%s[%d]" % c for c in r2],
        "R0_equals_vev_components": sorted({n for n, _ in r0}) == sorted(pts),
        "centraliser_dim": cen["dim"],
        "centraliser_kept_roots_per_factor": cen["kept_roots_per_factor"],
        "R0_to_R2_roots_per_factor": cen["R0_to_R2_roots_per_factor"],
        "stabiliser_dim_at_witness": st["dim"],
        "orbit_dim_at_witness": cen["dim"] - st["dim"],
        "orbit_rank_random_points": orbit_ranks,
        "ward_rank_random_points": ward_ranks,
        "ward_generators_structural": struct,
        "generator_classes_with_R2_entries": sorted(nontrivial),
        "n_generators_scanned": len(gens),
        "equations": len(r2) - ward_ranks[0],
        "moduli_V1": v1,
        "untwisted_T_U": 6,
        "moduli_V2": v1 + 6,
        "other_fixed_components": other_fixed_components(),
        "r2_sectors": {"%s[%d]" % c: SECTOR_NAME[A.fields()[c[0]]["sector"]] for c in r2},
        "r0_sectors": {"%s[%d]" % c: SECTOR_NAME[A.fields()[c[0]]["sector"]] for c in r0},
    }


if __name__ == "__main__":
    import json
    res = counts()
    os.makedirs(os.path.join(HERE, "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "outputs", "counts.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, allow_nan=False, default=str)
    print(json.dumps(res, indent=1, default=str))
