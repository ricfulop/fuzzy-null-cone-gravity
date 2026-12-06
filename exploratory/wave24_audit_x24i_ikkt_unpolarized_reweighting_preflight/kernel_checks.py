"""Probe A: fixed-configuration kernel checks against 24I, reflection identity, SU(3) reality,
and the winding/reversibility monitor. Writes results/kernel_checks.json.

24I's kernel is executed only here, from a git-archive extraction of eefeaf0 in a temporary
directory, to read its outputs on the same configurations. Audit code never imports it elsewhere.
"""
from __future__ import annotations

import glob
import io
import json
import math
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import x24i  # noqa: E402
from x24i import ikkt_a, ikkt_b  # noqa: E402

AUDITED = "eefeaf0b054e809864cac72757271c0107540127"
FOLDER = "exploratory/wave24_track24i_ikkt_unpolarized_reweighting_preflight"
OUT = HERE / "results" / "kernel_checks.json"


def repo_root():
    return Path(subprocess.check_output(["git", "-C", str(HERE), "rev-parse", "--show-toplevel"],
                                        text=True).strip())


def extract_24i(dest):
    data = subprocess.check_output(["git", "-C", str(repo_root()), "archive", AUDITED, "--", FOLDER])
    with tarfile.open(fileobj=io.BytesIO(data)) as tf:
        tf.extractall(dest, filter="data")
    return Path(dest) / FOLDER


def basis_from_24i_text(n):
    """24I design text: upper pairs (real, imaginary) then diagonal; Tr(TaTb) = delta."""
    out = []
    for r in range(n):
        for c in range(r + 1, n):
            e = np.zeros((n, n), complex)
            e[r, c] = 1
            out += [(e + e.T) / math.sqrt(2), -1j * (e - e.T) / math.sqrt(2)]
    for k in range(1, n):
        out.append(np.diag([1] * k + [-k] + [0] * (n - k - 1)).astype(complex) / math.sqrt(k * (k + 1)))
    return np.array(out)


def regenerate_24i_configs(kernels):
    """Replay 24I's frozen draw order (kernel seed 24000) to rebuild its nine fixed matrices."""
    rng = np.random.default_rng(24000)
    configs = {}
    for n in (2, 3, 4):
        k = kernels[n]
        d = k.d
        for index in range(3):
            x = rng.normal(0, .45, (10, d))
            if index == 1:
                x *= .35
                x[:, -(n - 1):] += rng.normal(0, .8, (10, n - 1))
            if index == 2:
                x = k.anchor + x * .23
            rng.standard_normal(x.shape)          # 24I's momentum draw for the case
            configs[(n, index)] = x
        for _ in range(20):                        # 24I's timing loop draws
            rng.standard_normal((10, d))
    return configs


def leapfrog(k, x, p, h, steps, node_phase=True):
    S, g = k.seff_grad(x)
    H0 = 0.5 * float(np.sum(p * p)) + S
    phases = [k.phase(x)[0]] if node_phase else []
    nodes = [x.copy()]
    p = p - 0.5 * h * g
    for s in range(steps):
        x = x + h * p
        S, g = k.seff_grad(x)
        nodes.append(x.copy())
        if node_phase:
            phases.append(k.phase(x)[0])
        p = p - (0.5 if s == steps - 1 else 1.0) * h * g
    return x, p, 0.5 * float(np.sum(p * p)) + S - H0, phases, nodes


def main():
    t0, w0 = time.process_time(), time.time()
    load, waited = x24i.wait_for_load()
    out = {"load1": load, "load_wait_s": waited}
    kernels = {n: x24i.KernelA(n) for n in (2, 3, 4)}
    # --- basis identity and anchor
    out["basis_max_diff_vs_24I_text"] = {str(n): float(np.max(np.abs(basis_from_24i_text(n) - kernels[n].m.T)))
                                         for n in (2, 3, 4)}
    out["anchor"] = {str(n): {"logabs_householder": kernels[n].anchor_hh[1],
                              "logabs_parlett_reid": kernels[n].anchor_pr[1],
                              "phase_raw_pr": [kernels[n].anchor_pr[0].real, kernels[n].anchor_pr[0].imag]}
                     for n in (2, 3, 4)}
    with tempfile.TemporaryDirectory() as tmp:
        root = extract_24i(tmp)
        sys.path.insert(0, str(root))
        from kernel.model import Model as Model24  # 24I code, evaluated for comparison only
        from kernel.reference import DenseReference as Ref24
        configs = regenerate_24i_configs(kernels)
        fixed = []
        for (n, index), x in configs.items():
            k = kernels[n]
            m24 = Model24(n)
            ref24 = Ref24(m24.basis, m24.reference)
            st = m24.evaluate(x)
            ph24 = m24.phase(st[2])
            a_ref, lg_ref, ph_ref, g_ref = ref24.evaluate(x)
            S_mine, g_mine = k.seff_grad(x)
            sb = k.SB(x)
            lg = k.logabs_pf(x)
            ph_pr, lg_pr = k.phase(x, "pr")
            ph_hh, lg_hh = k.phase(x, "hh")
            fixed.append({
                "N": n, "index": index,
                "sb_mine": sb, "sb_24I": float(st[3]), "logabs_mine": lg, "logabs_24I": float(st[4]),
                "phase_mine_pr": [ph_pr.real, ph_pr.imag], "phase_24I": [ph24.real, ph24.imag],
                "force_rel_vs_24I_model": float(np.linalg.norm(g_mine - st[1]) / max(1, np.linalg.norm(st[1]))),
                "force_rel_vs_24I_reference": float(np.linalg.norm(g_mine - g_ref) / max(1, np.linalg.norm(g_ref))),
                "logabs_abs_vs_24I": abs(lg - float(st[4])), "logabs_abs_pr_vs_lu": abs(lg_pr - lg),
                "logabs_abs_hh_vs_lu": abs(lg_hh - lg),
                "phase_abs_vs_24I_model": abs(ph_pr - ph24), "phase_abs_vs_24I_reference": abs(ph_pr - ph_ref),
                "phase_abs_pr_vs_hh": abs(ph_pr - ph_hh), "sb_rel_vs_24I": abs(sb - float(st[3])) / sb,
                "anchor_logabs_24I": float(m24.anchor_logabs),
            })
        out["fixed_configs"] = fixed
        # --- stored chain endpoints (last row of each chunk is post-refresh at final_position)
        ends = []
        for path in sorted(glob.glob(str(root / "chains" / "su*_[0-9][0-9][0-9][0-9].npz"))):
            name = Path(path).stem.rsplit("_", 1)[0]
            with np.load(path, allow_pickle=False) as z:
                meta = json.loads(str(z["metadata"]))
                last = z["rows"][-1]
                x = z["final_position"]
            n = meta["config"]["N"]
            k = kernels[n]
            ph, lg = k.phase(x, "pr")
            sb = k.SB(x)
            r2 = float(np.sum(x * x)) / n
            sb_24 = float(last[9]) * (n * float(last[8])) ** 2
            ends.append({"chain": name, "file": Path(path).name, "N": n, "end": meta["end"],
                         "refresh_row": meta["end"] % 8 == 0,
                         "phase_abs_vs_stored": abs(ph - complex(last[0], last[1])),
                         "sb_rel_vs_stored": abs(sb - sb_24) / sb,
                         "radius_abs_vs_stored": abs(math.sqrt(r2) - float(last[7])),
                         "phase_mine": [ph.real, ph.imag]})
        out["chain_endpoints"] = ends
        sys.path.remove(str(root))
    # --- reflection identity and SO(10) invariance
    rng = np.random.default_rng(91001)
    refl = []
    for n in (2, 3, 4):
        k = kernels[n]
        for trial in range(4):
            x = rng.normal(0, .5, (10, k.d))
            ph, lg = k.phase(x, "hh")
            pf = ph * math.exp(0)  # unit phase; modulus compared through log
            xP = x.copy()
            xP[9] *= -1
            phP, lgP = k.phase(xP, "hh")
            v = rng.normal(size=10)
            v /= np.linalg.norm(v)
            R = np.eye(10) - 2 * np.outer(v, v)
            phR, lgR = k.phase(R @ x, "hh")
            Q, _ = np.linalg.qr(rng.normal(size=(10, 10)))
            if np.linalg.det(Q) < 0:
                Q[:, 0] *= -1
            phQ, lgQ = k.phase(Q @ x, "hh")
            refl.append({"N": n, "x10_flip": abs(phP - np.conj(pf)) + abs(lgP - lg),
                         "random_reflection": abs(phR - np.conj(pf)) + abs(lgR - lg),
                         "so10_rotation": abs(phQ - pf) + abs(lgQ - lg)})
    out["reflection"] = refl
    # --- SU(3) reality: proof check (null direction) and numerics on four kinds of configurations
    k3 = kernels[3]
    im3, null_res = [], []
    kinds = {"gauss_0.5": lambda: rng.normal(0, .5, (10, 8)),
             "gauss_aniso": lambda: rng.normal(0, 1, (10, 8)) * rng.uniform(.05, 1.5, (10, 1)),
             "near_commuting": lambda: np.c_[rng.normal(0, .1, (10, 6)), rng.normal(0, 1, (10, 2))],
             "near_anchor": lambda: k3.anchor + rng.normal(0, .3, (10, 8))}
    signs = {kd: [0, 0] for kd in kinds}
    for kd, gen in kinds.items():
        for _ in range(80):
            x = gen()
            ph, _ = k3.phase(x, "pr")
            im3.append(abs(ph.imag))
            signs[kd][0 if ph.real > 0 else 1] += 1
            u, s, vt = np.linalg.svd(x)              # x is 10 x 8: a left null vector exists
            nvec = u[:, -1]
            Rn = np.eye(10) - 2 * np.outer(nvec, nvec)
            null_res.append(float(np.max(np.abs(Rn @ x - x))))
    im4 = []
    for _ in range(60):
        im4.append(abs(kernels[4].phase(rng.normal(0, .5, (10, 15)), "pr")[0].imag))
    im2_neg = [kernels[2].phase(rng.normal(0, .5, (10, 3)), "pr")[0] for _ in range(100)]
    out["su3_reality"] = {"n_configs": len(im3), "max_abs_imag": float(max(im3)),
                          "null_reflection_max_residual": float(max(null_res)),
                          "sign_counts_plus_minus": signs,
                          "su4_median_abs_imag": float(np.median(im4)), "su4_max_abs_imag": float(max(im4)),
                          "su2_min_real": float(min(p.real for p in im2_neg)),
                          "su2_max_abs_imag": float(max(abs(p.imag) for p in im2_neg))}
    # --- winding / reversibility monitor at 24I's integrator settings, from 24I endpoints
    traj = []
    with tempfile.TemporaryDirectory() as tmp:
        root = extract_24i(tmp)
        for path in sorted(glob.glob(str(root / "chains" / "su[34]_*[0-9].npz"))):
            with np.load(path, allow_pickle=False) as z:
                meta = json.loads(str(z["metadata"]))
                x0 = z["final_position"]
            n = meta["config"]["N"]
            if n not in (3, 4):
                continue
            k = kernels[n]
            reps = 8 if n == 3 else 5
            for _ in range(reps):
                h = meta["h"] * rng.uniform(.9, 1.1)
                L = int(rng.integers(7, 16))
                p0 = rng.standard_normal(x0.shape)
                x1, p1, dH, phases, nodes = leapfrog(k, x0, p0, h, L)
                xb, pb, dHb, _, _ = leapfrog(k, x1, -p1, h, L, node_phase=False)
                inc = np.angle(np.array(phases[1:]) * np.conj(phases[:-1]))
                rec = {"N": n, "h": h, "L": L, "dH": dH, "dH_back": dHb,
                       "max_node_step": float(np.max(np.abs(inc))),
                       "rev_x": float(np.linalg.norm(xb - x0) / np.linalg.norm(x0)),
                       "rev_p": float(np.linalg.norm(pb + p0) / np.linalg.norm(p0)),
                       "sign_change": bool(n == 3 and np.sign(phases[0].real) != np.sign(phases[-1].real))}
                if rec["max_node_step"] >= math.pi / 2:
                    j = int(np.argmax(np.abs(inc)))
                    a, b = nodes[j], nodes[j + 1]
                    sub = [k.phase(a + t * (b - a))[0] for t in np.linspace(0, 1, 33)]
                    lgs = [k.logabs_pf(a + t * (b - a)) for t in np.linspace(0, 1, 33)]
                    sinc = np.angle(np.array(sub[1:]) * np.conj(sub[:-1]))
                    rec["substep_max_step"] = float(np.max(np.abs(sinc)))
                    rec["substep_logabs_dip"] = float(min(lgs) - max(lgs[0], lgs[-1]))
                traj.append(rec)
    out["trajectories"] = traj
    out["cpu_seconds"] = time.process_time() - t0
    out["wall_seconds"] = time.time() - w0
    x24i.dump_json(OUT, json.loads(json.dumps(out, default=lambda o: o.item() if hasattr(o, "item") else str(o))))
    with (HERE / "results" / "cpu_ledger.jsonl").open("a") as fh:
        fh.write(json.dumps({"stage": "kernel", "job": "kernel_checks", "cpu_s": out["cpu_seconds"],
                             "wall_s": out["wall_seconds"], "load1": load, "unix_time": time.time()}) + "\n")
    print("kernel checks cpu", out["cpu_seconds"])


if __name__ == "__main__":
    main()
