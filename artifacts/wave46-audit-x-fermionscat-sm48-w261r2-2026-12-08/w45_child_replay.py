"""Subprocess-only replay harness for the audited W45-FERMIONSCAT evaluators (W46-XFERMIONSCAT audit).

This file is never imported by an audit script. Audit scripts run it as a child process,

    python -I -B w45_child_replay.py <w45_lane_dir> <request.json> <response.json>

and read the JSON response. Only the child interpreter puts the audited lane on sys.path, so the
audited code runs in its own process, as a replay. The request is a JSON list of operations; each
operation evaluates one audited function at the given points and returns its values unchanged
(complex numbers as [re, im] pairs). Nothing is written except the response file.
"""
from __future__ import annotations

import json
import sys

import numpy as np


def _c(arr):
    a = np.asarray(arr)
    if np.iscomplexobj(a):
        return [[float(x.real), float(x.imag)] for x in a.ravel()]
    return [[float(x), 0.0] for x in a.ravel()]


def main() -> int:
    lane, req_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
    sys.path.insert(0, lane)
    import p1_chiral_5channel_smatrix as P1  # noqa: E402  (child process only)

    with open(req_path, "r", encoding="utf-8") as fh:
        ops = json.load(fh)
    out = []
    for op in ops:
        kind = op["op"]
        if kind == "i_thr":
            val = P1.i_thr_complex(np.array(op["w"], dtype=float), float(op["a"]))
            out.append({"op": kind, "values": _c(val)})
        elif kind == "s_box":
            val = P1.s_box_kernel(np.array(op["w"], dtype=float), float(op["a"]), float(op["mb2"]))
            out.append({"op": kind, "values": _c(val)})
        elif kind == "smeared_uv":
            z = np.array(op["z"], dtype=float)
            f, v = P1.smeared_uv_reg_eval(float(op["alpha"]), z, op["kind"])
            out.append({"op": kind, "f_uv": _c(f), "v_smear": _c(v)})
        elif kind == "het_delta":
            z = np.array(op["z"], dtype=float)
            d_pp, d_pm = P1.smeared_heterotic_compton_delta(float(op["alpha"]), z, op["kind"], float(op["beta0"]))
            out.append({"op": kind, "d_pp": _c(d_pp), "d_pm": _c(d_pm)})
        elif kind == "amps":
            cfg = P1.mechanism_config(op["mech"])
            z = np.array(op["z"], dtype=float)
            omz = np.array(op["omz"], dtype=float) if "omz" in op else None
            opz = np.array(op["opz"], dtype=float) if "opz" in op else None
            amp = P1.evaluate_5channel_amplitudes(
                float(op["s"]), z, float(op["m2"]), float(op["mu2"]), cfg,
                include_ir_pole_shift=bool(op["ir_shift"]), omz=omz, opz=opz,
            )
            out.append({"op": kind, "values": {k: _c(np.broadcast_to(v, z.shape)) for k, v in amp.items()}})
        elif kind == "p2_tau2":
            import p2_species_scale_unitarity as P2  # noqa: E402  (child process only)
            vals = [P2.tau2_ann_per_unit_cW(float(a)) for a in op["alphas"]]
            out.append({"op": kind, "values": _c(np.array(vals, dtype=complex))})
        elif kind == "p2_c2":
            import p2_species_scale_unitarity as P2  # noqa: E402
            out.append({"op": kind, "values": [float(x) for x in P2.precompute_klt_c2_coeffs(250)]})
        elif kind == "p2_diag":
            import p2_species_scale_unitarity as P2  # noqa: E402
            tab = P2.precompute_diag_j2_scale_invariant(tuple(float(a) for a in op["alphas"]))
            out.append({"op": kind, "values": {repr(a): {k: _c(np.array(v, dtype=complex)) for k, v in row.items()}
                                               for a, row in tab.items()}})
        elif kind == "p2_coupled":
            import p2_species_scale_unitarity as P2  # noqa: E402
            r = P2.coupled_j2_min_unitarity_eig(float(op["m"]), int(op["n_v"]), int(op["n_f"]), int(op["n_s"]),
                                                tuple(float(a) for a in op["alphas"]),
                                                include_flavor_diagonal=bool(op["diag"]))
            out.append({"op": kind, "values": {k: (v if not isinstance(v, (bool, np.bool_)) else bool(v))
                                               for k, v in r.items()}})
        elif kind == "residue":
            th = np.array(op["theta"], dtype=float)
            out.append({"op": kind,
                        "V": _c(P1.vs_v_residue_at_n(int(op["n"]), th)),
                        "V_over_stu": _c(P1.vs_v_over_stu_residue_at_n(int(op["n"]), th))})
        else:
            raise ValueError(f"unknown op {kind}")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, allow_nan=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
