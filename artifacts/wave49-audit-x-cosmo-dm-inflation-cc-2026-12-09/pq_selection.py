"""W49-XCOSMO probe P2a: exact PQ anomaly recomputation and renormalizable selection rules (A6).

Writes results/pq_selection.json.  Run: python -I -B pq_selection.py

Conventions.
  * Every fermion is a left-handed Weyl field; a right-handed field f_R enters as its conjugate
    fc with PQ charge -q(f_R), conjugate gauge representation and opposite B, L.
  * 2N = sum over Weyl fields of q * 2T(SU(3) rep) * dim(SU(2) rep), 2T(3) = 2T(3bar) = 1.
    E  = sum over Weyl fields of q * sum over SU(2) components of dim(SU(3) rep) * Q_em^2.
    For a Dirac fermion this is the axial charge q(f_L) - q(f_R) times 2T d (or d Q^2), the
    Di Luzio et al. (2003.01100) convention W48 quotes at pillar_m1.py:107-112.  N_DW = |2N|
    for a PQ-charge-1 gauge-singlet Phi_a (W48 pillar_m1.py:208).
  * Renormalizable operators with at least one fermion are psi_i psi_j (dimension 3) and
    psi_i psi_j S (dimension 4), S in {H, H*, Phi_a, Phi_a*} (plus H_u, H_d for DFSZ rows).
    Gauge invariance: SU(3) singlet (3 x 3bar or 1 x 1), SU(2) doublet count 0 or 2, sum Y = 0.
  * Decay path: an accidental U(1) or Z_n acting only on vector-like Weyl fields survives iff
    the vector-like multiplet's connected component in the graph of allowed bilinears contains
    no SM fermion.  A multiplet decays at the renormalizable level iff its component reaches an
    SM fermion.
"""
from __future__ import annotations

import itertools
import json
import math
import os
from fractions import Fraction as F
from typing import Any

LANE_DIR = os.path.dirname(os.path.abspath(__file__))
MP_GEV = 2.43536e18            # W48 cosmo_rge.py:23; W49 design_gate inputs.MP_GeV
CHI0_GEV4 = 0.0756 ** 4        # W48 pillar_m1.py:58

# ---------------------------------------------------------------------------
# W48 catalog, transcribed from pillar_m1.py compute_ndw_catalog (lines 113-188)
# ---------------------------------------------------------------------------
W48_ROWS = [
    {"id": "PQ_A_KSVZ_1D_left", "lines": "117-123",
     "description": "1 copy D_{1L} has q_PQ=+1 (D_{1R}, D_2, 2Q, SM neutral)",
     "two_N": F(1), "E": F(1, 3), "w48_N1": True, "w48_N2": True},
    {"id": "PQ_E_KSVZ_Q1_minus_D1", "lines": "126-132",
     "description": "Q_{1L} has q_PQ=+1, D_{1L} has q_PQ=-1 (right-handed neutral)",
     "two_N": F(2) - F(1), "E": F(5, 3) - F(1, 3), "w48_N1": True, "w48_N2": True},
    {"id": "PQ_B_KSVZ_2D_sym", "lines": "135-141",
     "description": "Both D_1, D_2 have q_PQ=+1 (2Q and SM neutral)",
     "two_N": F(2), "E": F(2, 3), "w48_N1": True, "w48_N2": True},
    {"id": "PQ_C_KSVZ_1Q", "lines": "144-150",
     "description": "1 copy Q_1=(3,2,1/6) has q_PQ=+1",
     "two_N": F(2), "E": F(5, 3), "w48_N1": True, "w48_N2": True},
    {"id": "PQ_D_KSVZ_all_2Q2D", "lines": "153-159",
     "description": "Universal q_PQ=+1 on all 2(Q+D) (6 color-triplet Dirac fermions)",
     "two_N": F(6), "E": F(4), "w48_N1": True, "w48_N2": True},
    {"id": "PQ_F_DFSZ_I_SM", "lines": "162-168",
     "description": "DFSZ-I (Phi_a^2 H_u H_d, 3 SM gens, 2(Q+D) PQ-neutral)",
     "two_N": F(6), "E": F(8), "w48_N1": False, "w48_N2": True},
    {"id": "PQ_G_DFSZ_II_SM", "lines": "171-177",
     "description": "DFSZ-II (Phi_a^2 H_u H_d, flipped lepton PQ charge)",
     "two_N": F(6), "E": F(2), "w48_N1": False, "w48_N2": True},
    {"id": "PQ_H_DFSZ_cubic_SM", "lines": "180-186",
     "description": "DFSZ cubic (Phi_a H_u H_d, 3 SM gens)",
     "two_N": F(3), "E": F(4), "w48_N1": False, "w48_N2": True},
]
W48_NDW1_VIABLE = ["PQ_A_KSVZ_1D_left", "PQ_E_KSVZ_Q1_minus_D1"]   # results/m1_spark.json ndw1_viable_ids

# ---------------------------------------------------------------------------
# Field content (one SM generation suffices: SM PQ charges are family-universal in every row)
# ---------------------------------------------------------------------------
def _fermion(name: str, col: str, su2: int, y: F, b: F, lep: F, kind: str, mult: str | None) -> dict[str, Any]:
    return {"name": name, "col": col, "su2": su2, "Y": y, "B": b, "L": lep, "kind": kind, "mult": mult}


SM_FERMIONS = [
    _fermion("q", "3", 2, F(1, 6), F(1, 3), F(0), "SM", None),
    _fermion("uc", "3b", 1, F(-2, 3), F(-1, 3), F(0), "SM", None),
    _fermion("dc", "3b", 1, F(1, 3), F(-1, 3), F(0), "SM", None),
    _fermion("l", "1", 2, F(-1, 2), F(0), F(1), "SM", None),
    _fermion("ec", "1", 1, F(1), F(0), F(-1), "SM", None),
    _fermion("nc", "1", 1, F(0), F(0), F(-1), "SM", None),
]
VL_MULTS = {"Q1": "Q", "Q2": "Q", "D1": "D", "D2": "D"}


def vl_fermions() -> list[dict[str, Any]]:
    out = []
    for m, t in VL_MULTS.items():
        if t == "Q":
            out.append(_fermion(m, "3", 2, F(1, 6), F(1, 3), F(0), "VL", m))
            out.append(_fermion(m + "c", "3b", 2, F(-1, 6), F(-1, 3), F(0), "VL", m))
        else:
            out.append(_fermion(m, "3", 1, F(-1, 3), F(1, 3), F(0), "VL", m))
            out.append(_fermion(m + "c", "3b", 1, F(1, 3), F(-1, 3), F(0), "VL", m))
    return out


def _qem_components(f: dict[str, Any]) -> list[F]:
    if f["su2"] == 2:
        return [f["Y"] + F(1, 2), f["Y"] - F(1, 2)]
    return [f["Y"]]


def anomalies(fermions: list[dict[str, Any]], pq: dict[str, F], n_gen: int = 3) -> tuple[F, F]:
    two_n = F(0)
    e_an = F(0)
    for f in fermions:
        q = pq.get(f["name"], F(0))
        if q == 0:
            continue
        mult = n_gen if f["kind"] == "SM" else 1
        dcol = 3 if f["col"] in ("3", "3b") else 1
        two_t = 1 if f["col"] in ("3", "3b") else 0
        two_n += mult * q * two_t * f["su2"]
        e_an += mult * q * sum(dcol * qq * qq for qq in _qem_components(f))
    return two_n, e_an


# ---------------------------------------------------------------------------
# PQ charge tables
# ---------------------------------------------------------------------------
def ksvz_table(dirac: dict[str, tuple[F, F]]) -> dict[str, F]:
    """dirac: multiplet -> (q(X_L), q(X_R)); Weyl conjugate carries -q(X_R)."""
    pq: dict[str, F] = {}
    for m in VL_MULTS:
        ql, qr = dirac.get(m, (F(0), F(0)))
        pq[m] = ql
        pq[m + "c"] = -qr
    return pq


def dfsz_table(x_u: F, x_d: F, lepton: str) -> tuple[dict[str, F], dict[str, F]]:
    """Type-II 2HDM, both doublets with Y = +1/2: q uc H_u, q dc H_d*, l ec H_d* (I) or l ec H_u* (II).
    PQ(H_u) = x_u, PQ(H_d) = x_d, q and l neutral.  Returns (fermion PQ, scalar PQ)."""
    pq = {"q": F(0), "uc": -x_u, "dc": x_d, "l": F(0), "ec": x_d if lepton == "I" else x_u}
    return pq, {"Hu": x_u, "Hd": x_d}


ROW_TABLES: dict[str, dict[str, Any]] = {
    "PQ_A_KSVZ_1D_left": {"kind": "KSVZ", "dirac": {"D1": (F(1), F(0))}, "chirality": "w48_specified",
                          "source": "pillar_m1.py:118 'D_{1L} has q_PQ=+1 (D_{1R}, D_2, 2Q, SM neutral)'"},
    "PQ_E_KSVZ_Q1_minus_D1": {"kind": "KSVZ", "dirac": {"Q1": (F(1), F(0)), "D1": (F(-1), F(0))},
                              "chirality": "w48_specified",
                              "source": "pillar_m1.py:127 'Q_{1L} +1, D_{1L} -1 (right-handed neutral)'"},
    "PQ_B_KSVZ_2D_sym": {"kind": "KSVZ", "dirac": {"D1": (F(1), F(0)), "D2": (F(1), F(0))},
                         "chirality": "unspecified_left_reading", "source": "pillar_m1.py:136"},
    "PQ_C_KSVZ_1Q": {"kind": "KSVZ", "dirac": {"Q1": (F(1), F(0))}, "chirality": "unspecified_left_reading",
                     "source": "pillar_m1.py:145"},
    "PQ_D_KSVZ_all_2Q2D": {"kind": "KSVZ", "dirac": {m: (F(1), F(0)) for m in VL_MULTS},
                           "chirality": "unspecified_left_reading", "source": "pillar_m1.py:154"},
    "PQ_F_DFSZ_I_SM": {"kind": "DFSZ", "x": (F(-1), F(1)), "lepton": "I", "phi_power": 2,
                       "source": "pillar_m1.py:163 (Phi_a*^2 H_u^dag H_d normalization: x_d - x_u = 2)"},
    "PQ_G_DFSZ_II_SM": {"kind": "DFSZ", "x": (F(-1), F(1)), "lepton": "II", "phi_power": 2,
                        "source": "pillar_m1.py:172"},
    "PQ_H_DFSZ_cubic_SM": {"kind": "DFSZ", "x": (F(0), F(1)), "lepton": "I", "phi_power": 1,
                           "source": "pillar_m1.py:181 (Phi_a* H_u^dag H_d: x_d - x_u = 1)"},
}


# ---------------------------------------------------------------------------
# Operator enumeration
# ---------------------------------------------------------------------------
def scalars(kind: str, sc_pq: dict[str, F] | None = None) -> list[dict[str, Any]]:
    base = [{"name": "1", "su2": 0, "Y": F(0), "pq": F(0)},
            {"name": "Phi", "su2": 0, "Y": F(0), "pq": F(1)},
            {"name": "Phic", "su2": 0, "Y": F(0), "pq": F(-1)}]
    if kind == "KSVZ":
        base += [{"name": "H", "su2": 1, "Y": F(1, 2), "pq": F(0)},
                 {"name": "Hc", "su2": 1, "Y": F(-1, 2), "pq": F(0)}]
    else:
        assert sc_pq is not None
        for h in ("Hu", "Hd"):
            base += [{"name": h, "su2": 1, "Y": F(1, 2), "pq": sc_pq[h]},
                     {"name": h + "c", "su2": 1, "Y": F(-1, 2), "pq": -sc_pq[h]}]
    return base


def _colour_singlet(a: str, b: str) -> bool:
    return {a, b} == {"3", "3b"} or (a == "1" and b == "1")


def enumerate_ops(fermions: list[dict[str, Any]], pq: dict[str, F], scal: list[dict[str, Any]]) -> list[dict[str, Any]]:
    ops = []
    for i, j in itertools.combinations_with_replacement(range(len(fermions)), 2):
        fi, fj = fermions[i], fermions[j]
        if not _colour_singlet(fi["col"], fj["col"]):
            continue
        for s in scal:
            n_dbl = (fi["su2"] == 2) + (fj["su2"] == 2) + s["su2"]
            if n_dbl not in (0, 2):
                continue
            if fi["Y"] + fj["Y"] + s["Y"] != 0:
                continue
            if i == j and not (fi["col"] == "1" and fi["su2"] == 1):
                continue
            pq_sum = pq.get(fi["name"], F(0)) + pq.get(fj["name"], F(0)) + s["pq"]
            ops.append({
                "weyl": f"{fi['name']} {fj['name']}" + ("" if s["name"] == "1" else f" {s['name']}"),
                "fields": (fi["name"], fj["name"]),
                "scalar": s["name"],
                "dim": 3 if s["name"] == "1" else 4,
                "pq_sum": pq_sum,
                "pq_allowed": pq_sum == 0,
                "B_sum": fi["B"] + fj["B"],
                "L_sum": fi["L"] + fj["L"],
                "n_vl": int(fi["kind"] == "VL") + int(fj["kind"] == "VL"),
                "mults": sorted({m for m in (fi["mult"], fj["mult"]) if m}),
            })
    return ops


def w48_width_ops(mult: str) -> list[str]:
    """W48 M1 width model (pillar_m1.py:890-896) in Weyl form.
    D: qbar_L H D_R = (q Dc H*)^dag; Q: Qbar_L H d_R = (Q dc H*)^dag, Qbar_L Htilde u_R = (Q uc H)^dag."""
    if VL_MULTS[mult] == "D":
        return [f"q {mult}c Hc"]
    return [f"{mult} dc Hc", f"{mult} uc H"]


def op_key(weyl: str) -> tuple[tuple[str, ...], str]:
    """Order-independent key of a Weyl operator string: (sorted fermion names, scalar name)."""
    parts = weyl.split()
    scal = parts[2] if len(parts) == 3 else "1"
    return tuple(sorted(parts[:2])), scal


def decay_paths(fermions: list[dict[str, Any]], ops: list[dict[str, Any]]) -> dict[str, Any]:
    names = [f["name"] for f in fermions]
    parent = {n: n for n in names}

    def find(a: str) -> str:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for op in ops:
        if op["pq_allowed"]:
            a, b = op["fields"]
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
    sm_roots = {find(f["name"]) for f in fermions if f["kind"] == "SM"}
    out = {}
    for m in VL_MULTS:
        direct = sorted(op["weyl"] for op in ops if op["pq_allowed"] and op["mults"] == [m] and op["n_vl"] == 1)
        via_vl = sorted(op["weyl"] for op in ops if op["pq_allowed"] and op["n_vl"] == 2 and m in op["mults"]
                        and len(op["mults"]) == 2)
        out[m] = {
            "renormalizable_decay_path": bool(find(m) in sm_roots and find(m + "c") in sm_roots),
            "direct_ops_with_SM": direct,
            "ops_linking_other_VL": via_vl,
            "w48_width_ops": {o: bool(any(op_key(op["weyl"]) == op_key(o) and op["pq_allowed"] for op in ops))
                              for o in w48_width_ops(m)},
        }
    return out


def _s(x: F) -> str:
    return str(x)


def analyse(table_pq: dict[str, F], kind: str, sc_pq: dict[str, F] | None = None) -> dict[str, Any]:
    ferms = SM_FERMIONS + vl_fermions()
    ops = enumerate_ops(ferms, table_pq, scalars(kind, sc_pq))
    allowed = [o for o in ops if o["pq_allowed"]]
    vl_allowed = [o for o in allowed if o["n_vl"] >= 1]
    b_viol = [o["weyl"] for o in allowed if o["B_sum"] != 0]
    paths = decay_paths(ferms, ops)
    return {
        "pq_charges_weyl": {k: _s(v) for k, v in sorted(table_pq.items()) if v != 0},
        "allowed_ops_with_vl": [{"weyl": o["weyl"], "dim": o["dim"], "mults": o["mults"]} for o in vl_allowed],
        "n_allowed_ops_total": len(allowed),
        "n_gauge_invariant_ops_total": len(ops),
        "baryon_violating_allowed_ops": b_viol,
        "decay": paths,
        "all_vl_have_decay_path": all(p["renormalizable_decay_path"] for p in paths.values()),
        "all_w48_width_ops_allowed": all(all(p["w48_width_ops"].values()) for p in paths.values()),
        "w48_ops_forbidden": sorted(o for p in paths.values() for o, ok in p["w48_width_ops"].items() if not ok),
    }


def splittings(axial: F) -> list[tuple[F, F]]:
    """(q_L, q_R) with q_L - q_R = axial, charges in {-1, -1/2, 0, 1/2, 1}."""
    vals = [F(k, 2) for k in range(-2, 3)]
    return [(ql, ql - axial) for ql in vals if (ql - axial) in vals]


# ---------------------------------------------------------------------------
# Axion quality diagnostic
# ---------------------------------------------------------------------------
def theta_shift(n: int, fa: float, phi_norm: float = 1.0 / math.sqrt(2.0), hc: float = 2.0) -> float:
    """|theta_bar| = hc g n (phi_norm f_a)^n / (M_P^(n-4) chi_0), g = 1, sin(delta) = 1.

    Delta V = (g / M_P^(n-4)) (Phi^n + h.c.), <|Phi|> = phi_norm f_a (N_DW = 1 so v_PQ = f_a), giving
    Delta V = hc g (phi_norm f_a)^n M_P^(4-n) cos(n a / f_a + delta); minimising chi_0 theta^2 / 2 + Delta V
    to first order gives theta_bar = hc g n (phi_norm f_a)^n sin(delta) / (M_P^(n-4) chi_0)."""
    lg = (math.log10(hc * n) + n * math.log10(phi_norm * fa) - (n - 4) * math.log10(MP_GEV) - math.log10(CHI0_GEV4))
    return 10.0 ** lg


def n_min(fa: float, phi_norm: float = 1.0 / math.sqrt(2.0), hc: float = 2.0, bound: float = 1.0e-10) -> int:
    for n in range(5, 200):
        if theta_shift(n, fa, phi_norm, hc) < bound:
            return n
    raise RuntimeError("n_min not found")


# ---------------------------------------------------------------------------
def run() -> dict[str, Any]:
    ferms = SM_FERMIONS + vl_fermions()
    rows = []
    a6_i = False
    for row in W48_ROWS:
        spec = ROW_TABLES[row["id"]]
        if spec["kind"] == "KSVZ":
            pq = ksvz_table(spec["dirac"])
            two_n, e_an = anomalies(ferms, pq)
            sc = None
        else:
            x_u, x_d = spec["x"]
            pq, sc = dfsz_table(x_u, x_d, spec["lepton"])
            two_n, e_an = anomalies(ferms, pq)
            assert x_d - x_u == spec["phi_power"]
        n_an = two_n / 2
        e_over_n = e_an / n_an
        ndw = abs(two_n)
        w_e_over_n = row["E"] / (row["two_N"] / 2)
        match = (two_n == row["two_N"] and e_an == row["E"] and e_over_n == w_e_over_n
                 and int(ndw) == abs(int(row["two_N"])) and ndw.denominator == 1)
        a6_i = a6_i or not match
        rec = {
            "id": row["id"], "w48_lines": f"pillar_m1.py:{row['lines']}", "w48_description": row["description"],
            "table_source": spec["source"], "chirality": spec.get("chirality", "dfsz_2hdm"),
            "w49_two_N": _s(two_n), "w49_E": _s(e_an), "w49_E_over_N": _s(e_over_n), "w49_N_DW": int(ndw),
            "w48_two_N": _s(row["two_N"]), "w48_E": _s(row["E"]), "w48_E_over_N": _s(w_e_over_n),
            "w48_N_DW": abs(int(row["two_N"])), "match": bool(match),
            "w48_compatible_C1a_N1": row["w48_N1"], "w48_compatible_C1a_N2": row["w48_N2"],
        }
        if spec["kind"] == "KSVZ":
            # Phi mass term for every PQ-charged multiplet must be present
            masses = {}
            for m, (ql, qr) in spec["dirac"].items():
                need = -(ql - qr)
                masses[m] = "Phi" if need == 1 else ("Phic" if need == -1 else f"none (axial {ql - qr})")
            rec["phi_mass_terms"] = masses
            # anomaly independence of the chirality split
            inv = True
            for combo in itertools.product(*[splittings(ql - qr) for (ql, qr) in spec["dirac"].values()]):
                d2 = dict(zip(spec["dirac"].keys(), combo))
                t2, e2 = anomalies(ferms, ksvz_table(d2))
                inv = inv and (t2 == two_n and e2 == e_an)
            rec["anomalies_independent_of_chirality_split"] = bool(inv)
            rec["selection_w48_or_left_reading"] = analyse(pq, "KSVZ")
        else:
            rec["dfsz_x_u_x_d"] = [_s(spec["x"][0]), _s(spec["x"][1])]
            rec["selection_w48_or_left_reading"] = analyse(pq, "DFSZ", sc)
        rows.append(rec)

    # ---- chirality enumeration for W48's N_DW = 1 rows ----
    readings: dict[str, Any] = {}
    for rid in W48_NDW1_VIABLE:
        spec = ROW_TABLES[rid]
        mults = list(spec["dirac"].keys())
        options = []
        for combo in itertools.product(*[splittings(ql - qr) for (ql, qr) in spec["dirac"].values()]):
            d2 = dict(zip(mults, combo))
            res = analyse(ksvz_table(d2), "KSVZ")
            options.append({
                "dirac_charges": {m: [_s(a), _s(b)] for m, (a, b) in d2.items()},
                "is_w48_chirality": d2 == spec["dirac"],
                "all_w48_width_ops_allowed": res["all_w48_width_ops_allowed"],
                "w48_ops_forbidden": res["w48_ops_forbidden"],
                "all_vl_have_decay_path": res["all_vl_have_decay_path"],
                "multiplets_without_path": [m for m, p in res["decay"].items() if not p["renormalizable_decay_path"]],
                "baryon_violating_allowed_ops": res["baryon_violating_allowed_ops"],
            })
        readings[rid] = {
            "w48_chirality": spec["source"],
            "options": options,
            "exists_chirality_allowing_all_w48_ops": any(o["all_w48_width_ops_allowed"] for o in options),
            "exists_chirality_with_all_paths": any(o["all_vl_have_decay_path"] for o in options),
        }

    by_id = {r["id"]: r for r in rows}
    ii_w48 = {rid: by_id[rid]["selection_w48_or_left_reading"]["w48_ops_forbidden"] for rid in W48_NDW1_VIABLE}
    iii_w48 = {rid: [m for m, p in by_id[rid]["selection_w48_or_left_reading"]["decay"].items()
                     if not p["renormalizable_decay_path"]] for rid in W48_NDW1_VIABLE}
    iv_all = {r["id"]: r["selection_w48_or_left_reading"]["baryon_violating_allowed_ops"] for r in rows}
    iv_readings = any(o["baryon_violating_allowed_ops"] for rd in readings.values() for o in rd["options"])
    a6 = {
        "i_row_mismatch": bool(a6_i),
        "ii_w48_chirality_forbidden_ops": ii_w48,
        "ii_fires_w48_chirality": bool(any(ii_w48.values())),
        "ii_fires_any_consistent_chirality_reading": bool(not all(readings[r]["exists_chirality_allowing_all_w48_ops"]
                                                                  for r in W48_NDW1_VIABLE)),
        "iii_w48_chirality_multiplets_without_path": iii_w48,
        "iii_fires_w48_chirality": bool(any(iii_w48.values())),
        "iii_fires_any_consistent_chirality_reading": bool(not all(readings[r]["exists_chirality_with_all_paths"]
                                                                   for r in W48_NDW1_VIABLE)),
        "iv_baryon_violating_ops_by_row": iv_all,
        "iv_fires": bool(any(iv_all.values()) or iv_readings),
    }
    a6["fires_w48_chirality"] = bool(a6["i_row_mismatch"] or a6["ii_fires_w48_chirality"]
                                     or a6["iii_fires_w48_chirality"] or a6["iv_fires"])
    a6["fires_any_consistent_chirality_reading"] = bool(
        a6["i_row_mismatch"] or a6["ii_fires_any_consistent_chirality_reading"]
        or a6["iii_fires_any_consistent_chirality_reading"] or a6["iv_fires"])
    a6["primary_reading"] = "w48_chirality (W48 specifies chirality for both N_DW = 1 rows)"
    a6["fires"] = a6["fires_w48_chirality"]

    # F2 helper: N_DW = 1 rows with full decay paths and no B violation (W48 chirality)
    f2_rows = [rid for rid in W48_NDW1_VIABLE
               if not iii_w48[rid] and not by_id[rid]["selection_w48_or_left_reading"]["baryon_violating_allowed_ops"]]
    w48_ops_allowed_rows = [rid for rid in W48_NDW1_VIABLE if not ii_w48[rid]]

    quality = []
    for fa in (8.68e10, 1.23e11, 2.22e11, 1.0e12):
        n1 = n_min(fa)
        quality.append({
            "f_a_GeV": fa,
            "n_min": n1,
            "theta_bar_at_n_min": float(f"{theta_shift(n1, fa):.6g}"),
            "theta_bar_at_n_min_minus_1": float(f"{theta_shift(n1 - 1, fa):.6g}"),
            "n_min_alt_convention_phi_eq_fa_no_hc": n_min(fa, phi_norm=1.0, hc=1.0),
        })

    return {
        "probe": "P2a_pq_anomaly_and_selection_rules",
        "conventions": {
            "two_N": "sum_Weyl q 2T(SU3) dim(SU2); E = sum_Weyl q sum_components dim(SU3) Q_em^2; N_DW = |2N|",
            "weyl_map": {"q Dkc Hc": "(qbar_L H Dk_R)^dag", "Qk dc Hc": "(Qkbar_L H d_R)^dag",
                         "Qk uc H": "(Qkbar_L Htilde u_R)^dag", "q Qkc": "(qbar_L Qk_R)^dag mass mixing",
                         "Dk dc": "(Dkbar_L d_R)^dag mass mixing", "Xk Xkc Phi(c)": "Phi-induced Dirac mass"},
            "operators": "psi psi (dim 3) and psi psi S (dim 4), S in {H, H*, Phi, Phi*} (+H_u, H_d for DFSZ)",
            "decay_path_rule": "VL multiplet decays iff its component in the graph of PQ-allowed bilinears contains an SM fermion",
            "non_listed_fields": "PQ-neutral, as W48 states (pillar_m1.py:118, 127)",
            "axion_quality": ("theta_bar = 2 g n (f_a/sqrt2)^n sin(delta) / (M_P^(n-4) chi_0), g = 1, sin(delta) = 1, "
                              "M_P = 2.43536e18 GeV, chi_0 = (0.0756 GeV)^4; n_min = least n >= 5 with theta_bar < 1e-10"),
        },
        "rows": rows,
        "ndw1_chirality_readings": readings,
        "A6": a6,
        "F2_inputs": {
            "ndw1_rows_with_all_paths_and_no_B_violation_w48_chirality": f2_rows,
            "ndw1_rows_where_all_w48_width_ops_allowed_w48_chirality": w48_ops_allowed_rows,
        },
        "axion_quality_diagnostic": quality,
    }


def dump(obj: Any) -> str:
    return json.dumps(obj, allow_nan=False, sort_keys=True, indent=1) + "\n"


def main() -> int:
    res = run()
    os.makedirs(os.path.join(LANE_DIR, "results"), exist_ok=True)
    with open(os.path.join(LANE_DIR, "results", "pq_selection.json"), "w", encoding="utf-8") as fh:
        fh.write(dump(res))
    print(dump({"A6": res["A6"], "F2_inputs": res["F2_inputs"], "axion_quality_diagnostic": res["axion_quality_diagnostic"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
