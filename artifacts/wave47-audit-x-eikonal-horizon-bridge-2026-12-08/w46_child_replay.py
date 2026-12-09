"""Subprocess-only replay harness for the audited W46-EIKONAL-BRIDGE E1 evaluator (W47-XEIKONAL audit).

This file is never imported by an audit script. Audit scripts run it as a child process,

    python -I -B w46_child_replay.py <w46_lane_dir> <request.json> <response.json>

and read the JSON response. Only the child interpreter puts the audited lane on sys.path, so the audited code
runs in its own process, as a replay. Operations:
  points   evaluate_eikonal_channels at the given (sqrt_s, b, m_uv[, force_mode, include_3pm]) points
  metrics  the per-point W46 sweep rule (central difference in sqrt(s) with step 1e-4 sqrt(s), forced mode
           except in the large-b tail) returning max S^dagger S, min Im delta, min delay and max Born over the
           twelve channels and the 3x3 block, exactly as the W46 production loop computes them
  contact  the W46 contact phase pieces at (b, s, m_uv, c): the S_UV(s) + S_UV(-s) pair as W46 forms it, the
           Hankel transform value and the contact phase
  v_regge  the W46 float Regge kernel v_regge_single_u(x, tau) at full double precision (the value under test in
           the W46 50-digit certification rows, which the committed JSON stores to 15 significant digits)
Nothing is written except the response file.
"""
from __future__ import annotations

import json
import math
import sys

import numpy as np


def _cplx(z: complex) -> list[float]:
    return [float(z.real), float(z.imag)]


def _point(E1, row: dict) -> dict:
    ev = E1.evaluate_eikonal_channels(float(row["sqs"]), float(row["b"]), float(row["m_uv"]),
                                      force_mode=row.get("force_mode"), include_3pm=bool(row.get("include_3pm", True)))
    return {
        "mode": ev["mode"],
        "channels": {k: _cplx(v) for k, v in ev["channels"].items()},
        "matrix_3x3": [[_cplx(x) for x in r] for r in ev["matrix_3x3"]],
    }


def _metrics(E1, row: dict) -> dict:
    sqs, b, m_uv = float(row["sqs"]), float(row["b"]), float(row["m_uv"])
    ev = E1.evaluate_eikonal_channels(sqs, b, m_uv, include_3pm=True)
    eps = 1e-4 * sqs
    fm = ev["mode"] if ev["mode"] != "acv_regge_large_b_tail" else None
    ev_p = E1.evaluate_eikonal_channels(sqs + eps, b, m_uv, force_mode=fm, include_3pm=True)
    ev_m = E1.evaluate_eikonal_channels(sqs - eps, b, m_uv, force_mode=fm, include_3pm=True)
    m3 = E1._s_eik_metrics(ev["matrix_3x3"])
    d3 = (ev_p["matrix_3x3"].real - ev_m["matrix_3x3"].real) / (2.0 * eps)
    d3 = 0.5 * (d3 + d3.T)
    min_del_3 = float(np.linalg.eigvalsh(d3)[0])
    out = {"mode": ev["mode"], "max_sds": m3["max_s_eik_dag_s"], "min_im": m3["min_im_delta_eig"],
           "min_delay": min_del_3, "max_born": m3["max_born_dag_s"], "min_im_3x3": m3["min_im_delta_eig"],
           "min_delay_3x3": min_del_3, "worst_channel_im": "3x3", "worst_channel_delay": "3x3"}
    for ch in E1.CHANNEL_SPECS:
        dc = ev["channels"][ch]
        dl = (ev_p["channels"][ch].real - ev_m["channels"][ch].real) / (2.0 * eps)
        out["max_sds"] = max(out["max_sds"], math.exp(-4.0 * dc.imag))
        if dc.imag < out["min_im"]:
            out["min_im"], out["worst_channel_im"] = float(dc.imag), ch
        if dl < out["min_delay"]:
            out["min_delay"], out["worst_channel_delay"] = float(dl), ch
        out["max_born"] = max(out["max_born"], abs(1.0 + 2.0j * dc) ** 2)
    out["hh_pm"] = _cplx(ev["channels"]["hh_pm"])
    return out


def _contact(E1, row: dict) -> dict:
    b, s, m_uv, c = float(row["b"]), float(row["s"]), float(row["m_uv"]), float(row["c"])
    m2 = m_uv * m_uv
    su_s = complex(E1.W45_P1.s_uv_ds_kernel(np.array([s]), m2)[0])
    su_u = complex(E1.W45_P1.s_uv_ds_kernel(np.array([-s]), m2)[0])
    return {"pair": _cplx(su_s + su_u), "hankel": float(E1.hankel_stieltjes_s_uv(b, m_uv)),
            "delta": _cplx(E1.delta_contact_stieltjes(b, s, m_uv, c))}


def _v_regge(E1, row: dict) -> list[float]:
    return _cplx(complex(E1.v_regge_single_u(float(row["x"]), np.array([float(row["tau"])]))[0]))


def main() -> int:
    lane, req_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
    sys.path.insert(0, lane)
    import e1_acv_eikonal_resummation as E1  # noqa: E402  (child process only)

    with open(req_path, "r", encoding="utf-8") as fh:
        ops = json.load(fh)
    out = []
    for op in ops:
        kind = op["op"]
        if kind == "points":
            out.append({"op": kind, "values": [_point(E1, r) for r in op["rows"]]})
        elif kind == "metrics":
            out.append({"op": kind, "values": [_metrics(E1, r) for r in op["rows"]]})
        elif kind == "contact":
            out.append({"op": kind, "values": [_contact(E1, r) for r in op["rows"]]})
        elif kind == "v_regge":
            out.append({"op": kind, "values": [_v_regge(E1, r) for r in op["rows"]]})
        else:
            raise ValueError(f"unknown op {kind!r}")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, allow_nan=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
