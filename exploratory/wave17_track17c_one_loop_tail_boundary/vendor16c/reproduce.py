"""Build finite moment systems and verify rational certificates.

Usage: python reproduce.py gate2 | scan | boundary | matching | verify
The scan writes one checkpoint per configuration. Zero spectral entries are implicit.
Set the thread and bytecode limits in env.sh before invoking this entry point.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
from scipy.linalg import qr

import exact as ex
import ircore as ic
import solver

HERE = Path(__file__).resolve().parent
Q_VALUES = (0.000025, 0.00005, 0.0001, 0.00015, 0.0002, 0.0003, 0.0004, 0.0008)
RATIOS = (2, 3, 4, 6, 8, 12, 16)
WAVE = ic.wave_rows(channels=("equal",))[0]


def write(name, obj):
    path = HERE / name
    path.parent.mkdir(exist_ok=True)
    local = path.with_suffix(".tmp")
    local.write_text(json.dumps(obj, indent=1, allow_nan=False) + "\n")
    local.replace(path)


def read(name):
    return json.loads((HERE / name).read_text())


def make(case, rays=None):
    config = {k: case[k] for k in ("r", "q0", "E", "p_min", "factor")}
    model = ic.build(**config, spins=ic.complete_spins(case["J"]),
                     gate2=case.get("gate2", False), rays=rays,
                     modes=("none",) if case.get("gate2") else ("cut_matched",))
    if case.get("gate2"):
        # 15A's printed coefficients are variables of A x + V g = b.
        # A positive g in that convention moves the physical coefficient down.
        model["C"] = -model["cols"]["none"][:, :2]
    else:
        model["C"] = model["cols"]["cut_matched"]
    return model


def active(model, stride, jstep, jmax):
    rays = model["rays"]
    masses, _ = ic.mass_nodes(model["config"]["factor"])
    selected = set(masses[::stride]) | {masses[-1]}
    js = set(range(0, jmax + 1, jstep)) | set(range(1, jmax + 1, jstep)) | set(range(16))
    def choose(meta):
        return np.array([i for i, (kind, j, x) in enumerate(meta)
                         if kind == "tail" or (x in selected and j in js)], dtype=int)
    return choose(rays.meta_n), choose(rays.meta_b)


def subset(model, ids, free):
    rays = model["rays"]
    ns, nb = ids
    return (rays.nn[ns], rays.psd[nb], rays.cn[ns], rays.cp[nb],
            model["C"][:, free])


def target(model, fixed):
    return [ex.to_frac(b) + sum((ex.to_frac(c[i]) * q for i, q in fixed.items()), F(0))
            for b, c in zip(model["source"], model["C"])]


def repair(A, cn, cp, rhs, x, nw):
    ns, nb = len(cn), len(cp)
    a, b, w = x[ns:ns+nb], x[ns+nb:ns+2*nb], x[ns+2*nb:ns+3*nb]
    t, h = (a + b) / 2, np.hypot((a - b) / 2, w)
    room = np.minimum(t - h, cp - t - h)
    # Restrict pivoting to entries with slack in both cones.
    room = np.r_[np.minimum(x[:ns], cn - x[:ns]), room, room, room / 2.,
                 np.full(nw, max(1., np.max(np.abs(x))))]
    row_norm = np.linalg.norm(A, axis=1)
    scaled = A / row_norm[:, None]
    piv = qr(scaled * np.maximum(room, 0)[None, :], pivoting=True, mode="r")[1][:len(rhs)]
    dyadics = ex.dyadic_vector(x)
    residual = [b - ex.exact_dot(row, dyadics) for row, b in zip(A, rhs)]
    correction = ex.solve_exact([[ex.to_frac(v) for v in row] for row in A[:, piv]], residual)
    q = [ex.to_frac(v) for v in x]
    for i, v in zip(piv, correction):
        q[i] += v
    return q


def check(model, record):
    N, B = (np.array(v, dtype=int) for v in record["ids"])
    rays = model["rays"]
    assert len(set(N)) == len(N) and len(set(B)) == len(B)
    assert np.all((N >= 0) & (N < len(rays.nn))) and np.all((B >= 0) & (B < len(rays.psd)))
    free = record["free"]
    fixed = {int(i): F(v) for i, v in record["fixed"].items()}
    assert sorted([*fixed, *free]) == list(range(model["C"].shape[1]))
    nn, psd, cn, cp, C = subset(model, (N, B), free)
    q = [F(v) for v in record["weights"]]
    ns, nb = len(cn), len(cp)
    assert len(q) == ns + 3 * nb + len(free)
    A = ex.physical_matrix(nn, psd, C)
    rhs = target(model, fixed)
    for z, cap in zip(q[:ns], cn):
        assert 0 <= z <= ex.to_frac(cap), "scalar cap"
    for k, cap in enumerate(cp):
        a, b, w = (q[ns + j * nb + k] for j in range(3))
        assert 0 <= a and 0 <= b and w*w <= a*b, "lower PSD"
        if np.isfinite(cap):
            c = ex.to_frac(cap)
            assert a <= c and b <= c and w*w <= (c-a)*(c-b), "upper PSD"
    if record.get("screen"):
        g = fixed | dict(zip(free, q[ns+3*nb:]))
        assert sum(ex.exact_dot(row, [g[i] for i in range(4)]) ** 2 for row in WAVE) <= F(1, 16)
    assert all(ex.exact_dot(row, q) == v for row, v in zip(A, rhs)), "moment residual"
    return True


def find(model, free=None, fixed=None, screen=True, tries=None):
    fixed = fixed or {}
    free = list(free if free is not None else (i for i in range(model["C"].shape[1]) if i not in fixed))
    rhs = target(model, fixed)
    rhsf = np.array(list(map(float, rhs)))
    rays = model["rays"]
    attempts = []
    if not tries:
        tries = [(5, 8, 600), (3, 4, 600), (2, 2, 600), (1, 2, 600)]
    waveoff = WAVE @ np.array([float(fixed.get(i, 0)) for i in range(4)]) if screen else None
    for spec in tries:
        ids = active(model, *spec) if spec is not None else (np.arange(len(rays.nn)), np.arange(len(rays.psd)))
        nn, psd, cn, cp, C = subset(model, ids, free)
        info, x = solver.joint(nn, psd, cn, cp, rhsf, C, phase=True, max_iter=120,
                               wave=WAVE[:, free] if screen else None, wave_limit=.25, wave_offset=waveoff)
        attempts.append({k: info[k] for k in ("status", "phase", "iterations")})
        if info["phase"] > 3e-6 or not np.all(np.isfinite(x)):
            continue
        A = ex.physical_matrix(nn, psd, C)
        try:
            q = repair(A, cn, cp, rhs, x, len(free))
            ns, nb = len(cn), len(cp)
            g = fixed | dict(zip(free, q[ns+3*nb:]))
            record = dict(ids=[v.tolist() for v in ids], free=free,
                          fixed={str(i): str(v) for i, v in fixed.items()}, weights=list(map(str, q)),
                          screen=screen, wilson=[float(g[i]) for i in sorted(g)],
                          attempts=attempts, phase1_distance=0.0)
            check(model, record)
            return record
        except (AssertionError, ZeroDivisionError) as err:
            attempts[-1]["repair_error"] = str(err)
    return dict(attempts=attempts, phase1_distance=None)


def gate2():
    for factor, J, fixed in [(1, 150, {}), (16, 192, {0: F("75.85")})]:
        case = dict(r=8, q0=1e-4, E=.01, p_min=.01, factor=factor, J=J, gate2=True)
        model = make(case)
        record = find(model, fixed=fixed, screen=False,
                      tries=[(2, 2, J), (1, 2, J), None])
        write(f"certificates/gate2_{factor}.json", dict(case=case, **record))
        print("Gate 2", factor, record.get("wilson"), record["attempts"], flush=True)


def witness8x():
    case = dict(r=10, q0=.0004, E=.01, p_min=.01, factor=8, J=600)
    model = make(case)
    record = find(model, fixed={0:F(10)})
    write("certificates/witness8x.json", dict(case=case, **record))
    print("8x witness", record.get("wilson"), record["attempts"], flush=True)


def scan():
    order = [.0004, .0001, .00015, .0002, .0003, .0008, .00005, .000025]
    for q0 in order:
        for r in (10, 8):
            cached = {}
            for ratio in (4, 2, 3, 6, 8, 12, 16):
                E = np.sqrt(q0 / ratio)
                p_min = max(.01, E)
                case = dict(r=r, q0=q0, ratio=ratio, E=float(E), p_min=float(p_min), factor=4, J=600)
                path = f"certificates/scan_{r}_{q0:g}_{ratio}.json"
                if (HERE / path).exists() and "weights" in read(path):
                    continue
                model = make(case, cached.get(p_min))
                cached[p_min] = model["rays"]
                record = find(model)
                write(path, dict(case=case, **record))
                print("Scan", r, q0, ratio, record.get("wilson"), record["attempts"], flush=True)


def summary():
    rows = []
    for path in sorted((HERE/"certificates").glob("scan_*.json")):
        rec = read(path)
        rows.append(rec["case"] | dict(exact_phase1=rec["phase1_distance"],
                                      numerical_phase1=rec["attempts"][-1]["phase"],
                                      status="exact primal" if "weights" in rec else "unresolved",
                                      certificate=str(path.relative_to(HERE))))
    write("ir_scan.json",dict(reference_transfers=Q_VALUES,ratios=RATIOS,
                              r=[8,10],diamond_impact_cut=None,rows=rows))

def verify():
    cache = {}
    for path in sorted((HERE / "certificates").glob("*.json")):
        rec = read(path)
        if "weights" not in rec:
            continue
        case = rec["case"]
        key = tuple(case[k] for k in ("r", "q0", "p_min", "factor", "J")) + (case.get("gate2",False),)
        model = make(case, cache.get(key))
        cache = {key: model["rays"]}
        assert check(model, rec)
        print(path.name, "exact", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("gate2", "witness8x", "scan", "boundary", "matching", "summary", "verify"))
    stage = parser.parse_args().stage
    if stage in ("boundary", "matching"):
        __import__(stage).main()
    else:
        globals()[stage]()


if __name__ == "__main__":
    main()
