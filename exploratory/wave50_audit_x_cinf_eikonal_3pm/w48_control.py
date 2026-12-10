"""W48 replication control for the W50 box harness (local CPU).

The two W48 anchors of the frozen gate (alpha=1, b=10 R_s and alpha=1000, b=R_s, both at
M=0.6324555320336759) carry archived W48 delays at Gauss-Legendre orders 128/256/384
(exploratory/wave48_unified_eikonal_horizon_bridge/results/local_replay.json, "resolution").

Two child processes (python -I -B through the pinned local.sh) keep the W48 and W49 module trees apart:
  child "w48"   imports the unchanged W48 eikonal module, replays the archived anchor delays with W48's
                own phases(), checks a node-general replica of W48's kernel against W48's kernel(),
                and writes W48-model integrands (W48 rules and the W50 composite rules) to a scratch .npz;
  child "probe" imports the W50 probe harness (spark_probe.py, W49 lane) and pushes those integrands
                through the same Hankel, iteration-subtraction and finite-difference code as task_box.
The parent process only orchestrates and writes results/w48_control.json.

Usage: local.sh w48_control.py [--check]   (parent; writes or byte-checks results/w48_control.json)
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
W48_LANE = REPO / "exploratory" / "wave48_unified_eikonal_horizon_bridge"
LOCAL_SH = REPO / "exploratory" / "wave47_fermionscat_r2_clean_sm48_w261r2" / "local.sh"
OUT = HERE / "results" / "w48_control.json"

MASS = 0.6324555320336759
ANCHORS = ((1.0, 10.0), (1000.0, 1.0))  # (alpha, b/R_s) as in design_gate.json p2.box.w48_anchors
W48_RULES = ((128, 16), (256, 32), (384, 48))
COMPOSITE = ((1, 32), (2, 48))  # (composite resolution, W48 smear spectral order)
W48_FD_STEP = 1e-4


def composite_rule_leggauss(resolution):
    """Same construction as spark_probe.composite_rule (checked node-for-node in the probe child)."""
    if resolution == 1:
        n_gl, decades, n_lin, r_lo = 24, 8, 48, 1e-10
    else:
        n_gl, decades, n_lin, r_lo = 48, 10, 96, 1e-12
    gx, gw = np.polynomial.legendre.leggauss(n_gl)
    r_nodes, r_w = [], []
    edges = np.linspace(math.log(r_lo), math.log(1e-2), decades + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        r = np.exp(0.5 * (b - a) * gx + 0.5 * (b + a))
        r_nodes.append(r)
        r_w.append(0.5 * (b - a) * gw * r)
    edges = np.linspace(1e-2, 1.0 / math.sqrt(2.0), n_lin + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        r_nodes.append(0.5 * (b - a) * gx + 0.5 * (b + a))
        r_w.append(0.5 * (b - a) * gw)
    return np.concatenate(r_nodes), np.concatenate(r_w)


# ---------------------------------------------------------------- child: W48 module tree only
def _w48_kernel_at(E, alpha, r, dr_w, spectral_order):
    """Replica of W48 eikonal.kernel at arbitrary r nodes (identity-checked against kernel())."""
    W = E.W
    theta = r * r
    w = dr_w * r * np.exp(1.0 - 1.0 / (1.0 - 2.0 * theta))
    at, au = alpha * theta, alpha * (1.0 - theta)
    s, t, u = alpha, -at, -au
    dv = E.smear(alpha, theta, spectral_order)
    fuv = dv / (s * at * au)
    pole, box, contact, _ = W.kernel_parts(s, t, u, {"v_smear": 1 + dv}, W.B)
    names = list(E.CHANNELS) + list(E.PAIRS)
    nch = len(E.CHANNELS)
    p = np.array([W.polynomial(name, s, at, au) for name in names])
    diagonal = s * s / (at + W.MU2)
    high = p[:nch] / s ** 4
    correction = (high - 1) + (1 / (1 - W.MU2 / s) - 1) * high
    correction += high / (1 - W.MU2 / s) * (at - W.MU2) / (s + W.MU2 - at)
    a = p * fuv
    a[:nch] += diagonal * correction
    a[nch:] += p[nch:] * pole
    for ch in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
        inv = s if ch.endswith("pp") else u
        a[E.CHANNELS.index(ch)] += inv ** 2 * (75 / (8 if ch.startswith("gg") else 16)) * contact
    return r * math.sqrt(alpha), a * w / (8 * math.pi), p * box * w / (8 * math.pi)


def _w48_replay_delay(E, alpha, b_over_rs, order, spectral, h=W48_FD_STEP):
    """Replica of W48 replay_local.delays restricted to one impact ratio (unchanged E.phases)."""
    e = MASS * math.sqrt(alpha)
    b = E.radius(e) * np.array([b_over_rs])
    lo, center, hi = [E.phases(alpha * f * f, MASS, b, order=order, spectral_order=spectral)
                      for f in (1 - h, 1.0, 1 + h)]
    left, right = (center.real - lo.real) / (e * h), (hi.real - center.real) / (e * h)
    return float(np.min(E.margin((left + right) / 2)))


def child_w48(out_npz, factors):
    sys.path.insert(0, str(W48_LANE))
    import eikonal as E  # unchanged W48 module

    archived = json.loads((W48_LANE / "results" / "local_replay.json").read_text())["resolution"]
    report = {"replay": [], "kernel_replica_rel": {}}
    arrays = {}
    for alpha, bor in ANCHORS:
        for order, spectral in W48_RULES:
            arch = [r for r in archived if r["alpha"] == alpha and r["b_over_rs"] == bor and r["order"] == order
                    and r["fd_step"] == W48_FD_STEP and abs(r["mass"] - MASS) < 1e-15]
            value = _w48_replay_delay(E, alpha, bor, order, spectral)
            report["replay"].append({
                "alpha": alpha, "b_over_rs": bor, "order": order, "spectral_order": spectral,
                "w48_phases_replay": value,
                "archived": arch[0]["minimum"] if len(arch) == 1 else None,
            })
            gx, gw = np.polynomial.legendre.leggauss(order)
            rmax = 1.0 / math.sqrt(2.0)
            r, dr_w = rmax * (gx + 1.0) / 2.0, rmax * gw / 2.0
            q_ref, a_ref, bb_ref = E.kernel(alpha, order, spectral)
            q_rep, a_rep, bb_rep = _w48_kernel_at(E, alpha, r, dr_w, spectral)
            rel = max(float(np.max(np.abs(a_ref - a_rep)) / np.max(np.abs(a_ref))),
                      float(np.max(np.abs(bb_ref - bb_rep)) / np.max(np.abs(bb_ref))),
                      float(np.max(np.abs(q_ref - q_rep))))
            report["kernel_replica_rel"][f"{alpha:g}_gl{order}"] = rel
            for i, f in enumerate(factors):
                q, a, bb = E.kernel(alpha * f * f, order, spectral)
                tag = f"a{alpha:g}_gl{order}_f{i}"
                arrays[tag + "_q"], arrays[tag + "_a"], arrays[tag + "_bb"] = q, a, bb
        for res, spectral in COMPOSITE:
            r, dr_w = composite_rule_leggauss(res)
            for i, f in enumerate(factors):
                q, a, bb = _w48_kernel_at(E, alpha * f * f, r, dr_w, spectral)
                tag = f"a{alpha:g}_res{res}_f{i}"
                arrays[tag + "_q"], arrays[tag + "_a"], arrays[tag + "_bb"] = q, a, bb
    np.savez(out_npz, **arrays)
    print(json.dumps(report))


# ---------------------------------------------------------------- child: W50 probe harness (W49 lane)
def child_probe(in_npz):
    sys.path.insert(0, str(HERE))
    import spark_probe as P

    P.init_worker()
    _, _, E2, _ = P._mods()
    data = np.load(in_npz)
    factors = P._factors()
    nch = len(E2.CHANNELS)
    out = {"composite_nodes_identical": {}, "rows": []}
    for res, _ in COMPOSITE:
        r1, w1 = P.composite_rule(res)
        r2, w2 = composite_rule_leggauss(res)
        out["composite_nodes_identical"][str(res)] = bool(np.array_equal(r1, r2) and np.array_equal(w1, w2))
    x = MASS * MASS
    for alpha, bor in ANCHORS:
        e = MASS * math.sqrt(alpha)
        b = E2.radius(e) * np.array([bor])
        tags = [f"gl{o}" for o, _ in W48_RULES] + [f"res{r}" for r, _ in COMPOSITE]
        for tag in tags:
            d0s, boxes = [], []
            for i, f in enumerate(factors):
                key = f"a{alpha:g}_{tag}_f{i}"
                q, a, bb = data[key + "_q"], data[key + "_a"], data[key + "_bb"]
                lin = x * P._hankel(q, a, MASS, b)
                d1, _, _ = P._analytic_terms(alpha * f * f, MASS, b)
                lin[:, :nch] += d1[:, None]
                d0s.append(lin)
                boxes.append(x * x * P._hankel(q, bb, MASS, b))
            unsub = [d0 + db for d0, db in zip(d0s, boxes)]
            itsub = [d0 + db - P._iteration(d0) for d0, db in zip(d0s, boxes)]
            du, eu, mu, _ = P.delays_from(unsub, e)
            di, ei, mi, _ = P.delays_from(itsub, e)
            d0 = d0s[0][0]
            out["rows"].append({
                "alpha": alpha, "b_over_rs": bor, "rule": tag,
                "min_delay_unsubtracted": float(np.min(du)),
                "min_delay_unsubtracted_plus_err": float(np.min(du + eu)),
                "min_delay_iter_sub": float(np.min(di)),
                "min_delay_iter_sub_plus_err": float(np.min(di + ei)),
                "delta0_im_abs_max": float(np.max(np.abs(d0.imag))),
                "delta0_abs_max": float(np.max(np.abs(d0))),
                "delta_box_abs_max": float(np.max(np.abs(boxes[0][0]))),
            })
    print(json.dumps(out))


# ---------------------------------------------------------------- parent: orchestration only
def _child(args):
    cmd = ["nice", "-n", "10", str(LOCAL_SH), "-I", "-W", "error", str(Path(__file__).resolve()), *args]
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=str(REPO))
    if proc.returncode != 0:
        raise SystemExit(f"child {args[0]} failed ({proc.returncode}):\n{proc.stderr[-4000:]}")
    return json.loads(proc.stdout.strip().splitlines()[-1])


def main(check=False):
    h, fh = json.loads((REPO / "exploratory" / "wave49_cinf_eikonal_3pm_bridge" / "design_gate.json")
                       .read_text())["e2"]["relative_difference_steps"]
    factors = [1.0, 1.0 - h, 1.0 + h, 1.0 - fh, 1.0 + fh]
    with tempfile.TemporaryDirectory(prefix="w50_w48_control_") as tmp:
        npz = str(Path(tmp) / "w48_integrands.npz")
        w48 = _child(["w48", npz, json.dumps(factors)])
        probe = _child(["probe", npz])
    rows = probe["rows"]
    replay = w48["replay"]
    checks = []
    for rp in replay:
        tag = f"gl{rp['order']}"
        hr = [r for r in rows if r["alpha"] == rp["alpha"] and r["b_over_rs"] == rp["b_over_rs"] and r["rule"] == tag][0]
        checks.append({
            "alpha": rp["alpha"], "b_over_rs": rp["b_over_rs"], "order": rp["order"],
            "archived": rp["archived"], "w48_phases_replay": rp["w48_phases_replay"],
            "harness_unsubtracted": hr["min_delay_unsubtracted"],
            "replay_vs_archived_rel": abs(rp["w48_phases_replay"] - rp["archived"]) / abs(rp["archived"]),
            "harness_vs_replay_rel": abs(hr["min_delay_unsubtracted"] - rp["w48_phases_replay"])
            / abs(rp["w48_phases_replay"]),
        })
    tol = 1e-9
    result = {
        "purpose": "validate the W50 box harness against archived W48 anchor delays on W48's own rules, "
                   "then evaluate the W48 model on the W50 composite rules",
        "mass": MASS,
        "anchors": [list(a) for a in ANCHORS],
        "w48_rules": [list(r) for r in W48_RULES],
        "composite_rules": [list(r) for r in COMPOSITE],
        "fd_steps_w49": [h, fh],
        "kernel_replica_rel": w48["kernel_replica_rel"],
        "composite_nodes_identical": probe["composite_nodes_identical"],
        "checks": checks,
        "rows": rows,
        "tolerance_rel": tol,
        "replay_matches_archived": all(c["replay_vs_archived_rel"] <= tol for c in checks),
        "harness_matches_w48": all(c["harness_vs_replay_rel"] <= tol for c in checks),
    }
    text = json.dumps(result, indent=1, sort_keys=True, allow_nan=False) + "\n"
    if check:
        if not OUT.is_file() or OUT.read_text() != text:
            raise SystemExit("w48_control --check: differs from committed results/w48_control.json")
        print("w48_control --check ok")
        return
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(text)
    print(json.dumps({k: result[k] for k in ("replay_matches_archived", "harness_matches_w48",
                                              "composite_nodes_identical", "kernel_replica_rel")}, indent=1))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "w48":
        child_w48(sys.argv[2], json.loads(sys.argv[3]))
    elif len(sys.argv) > 1 and sys.argv[1] == "probe":
        child_probe(sys.argv[2])
    else:
        main(check="--check" in sys.argv[1:])
