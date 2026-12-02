"""Prong 1: Exact 110-Digit Multi-Spin & Azimuthal 6-Point Type II VS Gram SDP.

Extends Wave 9 Wall 1's 4x4 scalar chain {|hh>, |h sigma_1^(0)>, |h sigma_2^(0)>, |h sigma_3^(0)>}
at n = 3, 4, 5 by adding:
  - Spinning lambda = 0 channels: |h sigma_2^(2,0)>, |h sigma_3^(2,0)>, |h sigma_3^(4,0)>,
    and at n=5: |h sigma_4^(0,0)>, |h sigma_4^(2,0)>, |h sigma_4^(4,0)>, |h sigma_4^(6,0)>;
  - Azimuthal |lambda| = 2, 4 channels: |h sigma_m^(S, -2)> (h=0), |h sigma_m^(S, +2)> (h=4),
    and |h sigma_m^(4, -4)> (h=-2), projecting with exact Wigner d^J_{h_a, h_b}(z);
  - Standalone odd-|lambda|=1 check at n=3 and 3-cluster |sigma_1^(0) sigma_1^(0)> -> |hh> at n=3,4,5.

Gate 0 mandatory positive controls verified to < 1e-95 / < 1e-100 across n=3,4,5.
"""

from __future__ import annotations

import concurrent.futures
import json
import math
import multiprocessing
import os
import shutil
import sys
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import clarabel
import mpmath as mp
import numpy as np
import scipy.sparse as sp_sparse
from scipy.optimize import linprog

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.abspath(os.path.join(_THIS_DIR, "..", ".."))
_SCRATCH_DIR = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave10-pillar1-6pt-multispin-uniqueness-2026-12-01"

for _rel in (
    os.path.join("exploratory", "nonstring_4d_graviton", "sprint2_nonklt_5pt"),
    os.path.join("exploratory", "nonstring_4d_graviton", "moonshot2_regime2_finitewidth"),
    os.path.join("exploratory", "wave8_wall1_nonmhv_5pt_bootstrap"),
    os.path.join("exploratory", "wave9_wall1_6pt_and_highlevel_bootstrap"),
):
    _p = os.path.join(_REPO_ROOT, _rel)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import core_5pt_mp as c5  # noqa: E402
import core_6pt_mp as c6  # noqa: E402

_WORK_DPS = 115
_EVAL_DPS = 110
_PRE_CACHE: Dict[Tuple[int, int, int], Any] = {}

# Channel specification: (name, m, S, lam, h_cm)
ALL_MASSIVE_CHANNELS: List[Tuple[str, int, int, int, int]] = [
    ("h_sigma1_0_0", 1, 0, 0, 2),
    ("h_sigma2_0_0", 2, 0, 0, 2),
    ("h_sigma3_0_0", 3, 0, 0, 2),
    ("h_sigma4_0_0", 4, 0, 0, 2),
    ("h_sigma2_2_0", 2, 2, 0, 2),
    ("h_sigma3_2_0", 3, 2, 0, 2),
    ("h_sigma3_4_0", 3, 4, 0, 2),
    ("h_sigma4_2_0", 4, 2, 0, 2),
    ("h_sigma4_4_0", 4, 4, 0, 2),
    ("h_sigma4_6_0", 4, 6, 0, 2),
    ("h_sigma2_2_m2", 2, 2, -2, 0),
    ("h_sigma3_2_m2", 3, 2, -2, 0),
    ("h_sigma3_4_m2", 3, 4, -2, 0),
    ("h_sigma4_2_m2", 4, 2, -2, 0),
    ("h_sigma4_4_m2", 4, 4, -2, 0),
    ("h_sigma4_6_m2", 4, 6, -2, 0),
    ("h_sigma2_2_p2", 2, 2, 2, 4),
    ("h_sigma3_2_p2", 3, 2, 2, 4),
    ("h_sigma3_4_p2", 3, 4, 2, 4),
    ("h_sigma4_2_p2", 4, 2, 2, 4),
    ("h_sigma4_4_p2", 4, 4, 2, 4),
    ("h_sigma3_4_m4", 3, 4, -4, -2),
    ("h_sigma4_4_m4", 4, 4, -4, -2),
    ("h_sigma4_6_m4", 4, 6, -4, -2),
]

_CH_INDEX = {c[0]: idx for idx, c in enumerate(ALL_MASSIVE_CHANNELS)}

# Quadrature order (nc, Nphi) per cluster level m (verified < 1e-110 in Gate 0)
_QUAD_SPEC: Dict[int, Tuple[int, int]] = {
    1: (1, 1),
    2: (4, 6),
    3: (6, 10),
    4: (8, 14),
}


def _get_pre(m1: int, n: int, m2: int) -> Any:
    key = (m1, n, m2)
    if key not in _PRE_CACHE:
        _PRE_CACHE[key] = c6.precompute_pt_basis_6pt(m1, n, m2)
    return _PRE_CACHE[key]


def _worker_6pt(args: Tuple[int, int, int, str, str, str, str, str, Any, int]) -> Tuple[Any, str, str]:
    n, m1, m2, z_s, c1_s, ph1_s, c2_s, ph2_s, key, dps = args
    with mp.workdps(dps):
        pre = _get_pre(m1, n, m2)
        val = c6.eval_6pt_vs_triple_point(
            n, m1, m2, mp.mpf(z_s), mp.mpf(c1_s), mp.mpf(ph1_s), mp.mpf(c2_s), mp.mpf(ph2_s), pre
        )
        return key, mp.nstr(mp.re(val), dps - 2), mp.nstr(mp.im(val), dps - 2)


def _worker_5pt(args: Tuple[int, int, str, str, str, Any, int]) -> Tuple[Any, str, str]:
    n, m, z_s, c_s, ph_s, key, dps = args
    with mp.workdps(dps):
        z = mp.mpf(z_s)
        ps = c6._make_5pt_ps_nm(n, m, z, mp.mpf(c_s), mp.mpf(ph_s))
        sp_ = [c6.spinor_mp(p) for p in ps]
        ls = [x[0] for x in sp_]
        tl = [x[1] for x in sp_]
        raw = c5.res_M5_VS_dp_s12_n_s45_m(ps, n, m)
        fac = (
            (c6.ang_mp(ls[0], ls[1]) ** 4)
            * (c6.sq_br(tl[3], tl[4]) ** 4)
            * ((c6.sq_br(tl[2], tl[0]) * c6.sq_br(tl[2], tl[1]) / c6.sq_br(tl[0], tl[1])) ** 2)
        )
        scale5 = (mp.mpf(n) / 4) * (mp.mpf(m) ** 2) * (mp.mpf(n - m) ** 2)
        val = (raw / fac) * scale5 * (1 - z * z)
        return key, mp.nstr(mp.re(val), dps - 2), mp.nstr(mp.im(val), dps - 2)


def _pleg_assoc(S: int, al: int, c: mp.mpf) -> mp.mpf:
    """Associated Legendre P_S^{al}(c) without Condon-Shortley phase for even al."""
    if S == 0 and al == 0:
        return mp.mpf(1)
    if S == 2 and al == 0:
        return (3 * c * c - 1) / 2
    if S == 2 and al == 1:
        return 3 * c * mp.sqrt(1 - c * c)
    if S == 2 and al == 2:
        return 3 * (1 - c * c)
    if S == 4 and al == 0:
        return (35 * c ** 4 - 30 * c * c + 3) / 8
    if S == 4 and al == 2:
        return (mp.mpf(15) / 2) * (7 * c * c - 1) * (1 - c * c)
    if S == 4 and al == 4:
        return 105 * ((1 - c * c) ** 2)
    if S == 6 and al == 0:
        return (231 * c ** 6 - 315 * c ** 4 + 105 * c * c - 5) / 16
    if S == 6 and al == 2:
        return (mp.mpf(105) / 8) * (33 * c ** 4 - 18 * c * c + 1) * (1 - c * c)
    if S == 6 and al == 4:
        return (mp.mpf(945) / 2) * (11 * c * c - 1) * ((1 - c * c) ** 2)
    if S == 6 and al == 6:
        return 10395 * ((1 - c * c) ** 3)
    raise ValueError(f"Unsupported (S={S}, al={al})")


def _y_norm(S: int, lam: int, c: mp.mpf) -> mp.mpf:
    al = abs(lam)
    return _pleg_assoc(S, al, c) * mp.sqrt(mp.mpf(2 * S + 1) * mp.factorial(S - al) / mp.factorial(S + al))


def _eval_6pt_pair_grid_mp(
    ex: concurrent.futures.ProcessPoolExecutor,
    n: int,
    pairs: Sequence[Tuple[int, int]],
    z_list: Sequence[mp.mpf],
    quad_override: Optional[Dict[int, Tuple[int, int]]] = None,
    dps: int = _WORK_DPS,
) -> Dict[Tuple[int, int], List[Dict[Tuple[int, int, int, int], mp.mpc]]]:
    """Evaluate raw 6-pt triple-pole grids across (m1, m2) pairs and z_list using Bose + conjugation symmetry."""
    qsp = quad_override or _QUAD_SPEC
    gl_data = {m: c5.get_gj_mp(nc, 0, 0, dps=dps) for m, (nc, _) in qsp.items() if m >= 2}
    pos_idx = {m: [i for i, x in enumerate(gl_data[m][0]) if x > 0] for m in gl_data}
    phis_map = {m: [2 * mp.pi * k / np_ for k in range(np_)] for m, (_, np_) in qsp.items() if m >= 2}

    tasks = []
    seen = {p: set() for p in pairs}
    for iz, z in enumerate(z_list):
        z_s = mp.nstr(z, dps - 2)
        for m1, m2 in pairs:
            nc1, np1 = qsp[m1]
            nc2, np2 = qsp[m2]
            i1s = [0] if m1 == 1 else pos_idx[m1]
            i2s = [0] if m2 == 1 else pos_idx[m2]
            k1s = [0] if m1 == 1 else range(np1)
            k2s = [0] if m2 == 1 else range(np2)
            for i1 in i1s:
                c1s = "0.2" if m1 == 1 else mp.nstr(gl_data[m1][0][i1], dps - 2)
                for k1 in k1s:
                    ph1s = "0.0" if m1 == 1 else mp.nstr(phis_map[m1][k1], dps - 2)
                    for i2 in i2s:
                        c2s = "0.2" if m2 == 1 else mp.nstr(gl_data[m2][0][i2], dps - 2)
                        for k2 in k2s:
                            if (iz, i1, k1, i2, k2) in seen[(m1, m2)]:
                                continue
                            ph2s = "0.0" if m2 == 1 else mp.nstr(phis_map[m2][k2], dps - 2)
                            tasks.append((n, m1, m2, z_s, c1s, ph1s, c2s, ph2s, (m1, m2, iz, i1, k1, i2, k2), dps))
                            k1c = 0 if m1 == 1 else (-k1) % np1
                            k2c = 0 if m2 == 1 else (-k2) % np2
                            seen[(m1, m2)].add((iz, i1, k1, i2, k2))
                            seen[(m1, m2)].add((iz, i1, k1c, i2, k2c))

    out = {p: [{} for _ in range(len(z_list))] for p in pairs}
    for (m1, m2, iz, i1, k1, i2, k2), r_s, i_s in ex.map(_worker_6pt, tasks, chunksize=28):
        val = mp.mpc(r_s, i_s)
        nc1, np1 = qsp[m1]
        nc2, np2 = qsp[m2]
        mp1, mp2 = np1 // 2, np2 // 2
        b1s = [(0, 0)] if m1 == 1 else [(i1, k1), (nc1 - 1 - i1, (k1 + mp1) % np1)]
        b2s = [(0, 0)] if m2 == 1 else [(i2, k2), (nc2 - 1 - i2, (k2 + mp2) % np2)]
        for bi1, dk1 in b1s:
            for bi2, dk2 in b2s:
                out[(m1, m2)][iz][(bi1, dk1, bi2, dk2)] = val
                d1c = 0 if m1 == 1 else (-dk1) % np1
                d2c = 0 if m2 == 1 else (-dk2) % np2
                out[(m1, m2)][iz][(bi1, d1c, bi2, d2c)] = mp.conj(val)
    return out


def _eval_5pt_grid_mp(
    ex: concurrent.futures.ProcessPoolExecutor,
    n: int,
    ms: Sequence[int],
    z_list: Sequence[mp.mpf],
    quad_override: Optional[Dict[int, Tuple[int, int]]] = None,
    dps: int = _WORK_DPS,
) -> Dict[int, List[Dict[Tuple[int, int], mp.mpc]]]:
    """Evaluate raw 5-pt double-pole grids across m in ms and z_list."""
    qsp = quad_override or _QUAD_SPEC
    gl_data = {m: c5.get_gj_mp(nc, 0, 0, dps=dps) for m, (nc, _) in qsp.items() if m >= 2}
    pos_idx = {m: [i for i, x in enumerate(gl_data[m][0]) if x > 0] for m in gl_data}
    phis_map = {m: [2 * mp.pi * k / np_ for k in range(np_)] for m, (_, np_) in qsp.items() if m >= 2}

    tasks = []
    seen = {m: set() for m in ms}
    for iz, z in enumerate(z_list):
        z_s = mp.nstr(z, dps - 2)
        for m in ms:
            nc, np_ = qsp[m]
            is_ = [0] if m == 1 else pos_idx[m]
            ks_ = [0] if m == 1 else range(np_)
            for i in is_:
                cs = "0.2" if m == 1 else mp.nstr(gl_data[m][0][i], dps - 2)
                for k in ks_:
                    if (iz, i, k) in seen[m]:
                        continue
                    phs = "0.0" if m == 1 else mp.nstr(phis_map[m][k], dps - 2)
                    tasks.append((n, m, z_s, cs, phs, (m, iz, i, k), dps))
                    seen[m].add((iz, i, k))
                    if m >= 2:
                        seen[m].add((iz, i, (-k) % np_))

    out = {m: [{} for _ in range(len(z_list))] for m in ms}
    for (m, iz, i, k), r_s, i_s in ex.map(_worker_5pt, tasks, chunksize=8):
        val = mp.mpc(r_s, i_s)
        nc, np_ = qsp[m]
        mp_ = np_ // 2
        bs = [(0, 0)] if m == 1 else [(i, k), (nc - 1 - i, (k + mp_) % np_)]
        for bi, dk in bs:
            out[m][iz][(bi, dk)] = val
            if m >= 2:
                out[m][iz][(bi, (-dk) % np_)] = mp.conj(val)
    return out


def _project_6pt_grid(
    tbls: Sequence[Dict[Tuple[int, int, int, int], mp.mpc]],
    m1: int, S1: int, lam1: int,
    m2: int, S2: int, lam2: int,
    gl_data: Dict[int, Tuple[List[mp.mpf], List[mp.mpf]]],
    phis_map: Dict[int, List[mp.mpf]],
    qsp: Dict[int, Tuple[int, int]],
) -> List[mp.mpc]:
    nc1, np1 = qsp[m1]
    nc2, np2 = qsp[m2]
    i1s = [(0, mp.mpf(1))] if m1 == 1 else [(i, gl_data[m1][1][i] / 2) for i in range(nc1)]
    i2s = [(0, mp.mpf(1))] if m2 == 1 else [(i, gl_data[m2][1][i] / 2) for i in range(nc2)]
    k1s = [(0, mp.mpf(1))] if m1 == 1 else [(k, mp.exp(1j * lam1 * phis_map[m1][k]) / np1) for k in range(np1)]
    k2s = [(0, mp.mpf(1))] if m2 == 1 else [(k, mp.exp(-1j * lam2 * phis_map[m2][k]) / np2) for k in range(np2)]
    y1s = [mp.mpf(1) if m1 == 1 else _y_norm(S1, lam1, gl_data[m1][0][i]) for i, _ in i1s]
    y2s = [mp.mpf(1) if m2 == 1 else _y_norm(S2, lam2, gl_data[m2][0][i]) for i, _ in i2s]

    res: List[mp.mpc] = []
    for tbl in tbls:
        tot = mp.mpc(0)
        for idx1, (i1, wi1) in enumerate(i1s):
            for k1, ek1 in k1s:
                w1 = wi1 * y1s[idx1] * ek1
                for idx2, (i2, wi2) in enumerate(i2s):
                    w12 = w1 * wi2 * y2s[idx2]
                    for k2, ek2 in k2s:
                        tot += w12 * ek2 * tbl[(i1, k1, i2, k2)]
        res.append(tot)
    return res


def _project_5pt_grid(
    tbls: Sequence[Dict[Tuple[int, int], mp.mpc]],
    m: int, S: int, lam: int,
    gl_data: Dict[int, Tuple[List[mp.mpf], List[mp.mpf]]],
    phis_map: Dict[int, List[mp.mpf]],
    qsp: Dict[int, Tuple[int, int]],
) -> List[mp.mpc]:
    nc, np_ = qsp[m]
    is_ = [(0, mp.mpf(1))] if m == 1 else [(i, gl_data[m][1][i] / 2) for i in range(nc)]
    ks_ = [(0, mp.mpf(1))] if m == 1 else [(k, mp.exp(-1j * lam * phis_map[m][k]) / np_) for k in range(np_)]
    ys_ = [mp.mpf(1) if m == 1 else _y_norm(S, lam, gl_data[m][0][i]) for i, _ in is_]

    res: List[mp.mpc] = []
    for tbl in tbls:
        tot = mp.mpc(0)
        for idx, (i, wi) in enumerate(is_):
            for k, ek in ks_:
                tot += wi * ys_[idx] * ek * tbl[(i, k)]
        res.append(tot)
    return res


def compute_or_load_multispin_cache(
    cache_path: Optional[str] = None,
    dps: int = _WORK_DPS,
) -> Dict[str, Any]:
    """Compute or load 115-digit multi-spin Chebyshev residue tables for n = 3, 4, 5."""
    if cache_path is None:
        cache_path = os.path.join(_THIS_DIR, "cache_vs_6pt_multispin_115dps.json")
    if os.path.exists(cache_path):
        with open(cache_path, "r") as f:
            data = json.load(f)
        if data.get("dps", 0) >= dps and "levels" in data and all(str(n) in data["levels"] for n in (3, 4, 5)):
            return data

    t0 = time.time()
    n_workers = min(12, max(1, (os.cpu_count() or 4) - 2))
    ctx = multiprocessing.get_context("fork")

    with mp.workdps(dps):
        c5.load_gj_cache_disk(110)
        gl_data = {m: c5.get_gj_mp(nc, 0, 0, dps=dps) for m, (nc, _) in _QUAD_SPEC.items() if m >= 2}
        phis_map = {m: [2 * mp.pi * k / np_ for k in range(np_)] for m, (_, np_) in _QUAD_SPEC.items() if m >= 2}

        partial_path = cache_path + ".partial.json"
        levels_out: Dict[str, Any] = {}
        quad_conv_out: Dict[str, Any] = {}
        if os.path.exists(partial_path):
            with open(partial_path, "r") as f:
                pdata = json.load(f)
            if pdata.get("dps", 0) >= dps:
                levels_out = pdata.get("levels", {})
                quad_conv_out = pdata.get("quad_convergence", {})

        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
            for n in (3, 4, 5):
                if str(n) in levels_out:
                    print(f"[Cache n={n}] Resuming from partial cache.", flush=True)
                    continue
                t_lvl = time.time()
                k_z = 2 * n - 1
                zs_c = c6._cheb_nodes_mp(k_z)
                z_oos = mp.mpf("0.37")
                z_all = list(zs_c) + [z_oos]

                # Active channels at level n (m <= n - 1)
                chs_n = [c for c in ALL_MASSIVE_CHANNELS if c[1] <= n - 1]
                ms_n = list(range(1, n))

                # For n=3,4 compute full swapped pairs too so we directly measure |G - G^T|;
                # for n=5 compute upper-triangular pairs across all z_all AND swapped pairs at z_oos = 0.37!
                if n <= 4:
                    pairs_n = [(m1, m2) for m1 in ms_n for m2 in ms_n]
                else:
                    pairs_n = [(m1, m2) for m1 in ms_n for m2 in range(m1, n)]

                print(f"[Cache n={n}] Computing 6-pt + 5-pt grids (k_z={k_z}, {len(chs_n)} channels)...", flush=True)
                gr6 = _eval_6pt_pair_grid_mp(ex, n, pairs_n, z_all, dps=dps)
                gr5 = _eval_5pt_grid_mp(ex, n, ms_n, z_all, dps=dps)

                if n == 5:
                    swap_pairs_5 = [(m1, m2) for m1 in ms_n for m2 in range(1, m1)]
                    gr6_swap_oos = _eval_6pt_pair_grid_mp(ex, 5, swap_pairs_5, [z_oos], dps=dps)
                else:
                    gr6_swap_oos = {}

                # Project all 5-pt channels
                ws_c = c6._barycentric_weights(zs_c)
                r5_cheb: Dict[str, List[str]] = {}
                r5_oos_err: Dict[str, float] = {}
                for cname, m, S, lam, _h in chs_n:
                    vals = _project_5pt_grid(gr5[m], m, S, lam, gl_data, phis_map, _QUAD_SPEC)
                    # Verify imaginary part is zero and OOS Chebyshev matches exact
                    im_err = max(float(abs(mp.im(v))) for v in vals)
                    assert im_err < 1e-100, f"5pt imag leak {cname} n={n}: {im_err}"
                    nodes_re = [mp.re(v) for v in vals[:-1]]
                    oos_ex = mp.re(vals[-1])
                    oos_it = c6.barycentric_eval_mp(zs_c, nodes_re, ws_c, z_oos)
                    oos_err = float(abs(oos_ex - oos_it) / max(mp.mpf(1), abs(oos_ex)))
                    assert oos_err < 1e-95, f"5pt OOS err={oos_err} on {cname} n={n}"
                    r5_cheb[cname] = [mp.nstr(v, dps - 2) for v in nodes_re]
                    r5_oos_err[cname] = oos_err

                # Project all 6-pt channel pairs (upper-tri AND swapped where available)
                r6_cheb: Dict[str, List[str]] = {}
                r6_swap_cheb: Dict[str, List[str]] = {}
                r6_oos_err: Dict[str, float] = {}
                r6_swap_oos_diff: Dict[str, float] = {}

                for i, (cn1, m1, S1, l1, _h1) in enumerate(chs_n):
                    for j in range(i, len(chs_n)):
                        cn2, m2, S2, l2, _h2 = chs_n[j]
                        key = f"{cn1}|{cn2}"
                        if (m1, m2) in gr6:
                            vals = _project_6pt_grid(gr6[(m1, m2)], m1, S1, l1, m2, S2, l2, gl_data, phis_map, _QUAD_SPEC)
                        else:
                            # n=5 has upper-tri (m2 < m1) in gr6; transpose conjugate gives (cn1|cn2)
                            vals_c = _project_6pt_grid(gr6[(m2, m1)], m2, S2, l2, m1, S1, l1, gl_data, phis_map, _QUAD_SPEC)
                            vals = [mp.conj(v) for v in vals_c]
                        im_err = max(float(abs(mp.im(v))) for v in vals)
                        assert im_err < 1e-98, f"6pt imag leak {key} n={n}: {im_err}"
                        nodes_re = [mp.re(v) for v in vals[:-1]]
                        oos_ex = mp.re(vals[-1])
                        oos_it = c6.barycentric_eval_mp(zs_c, nodes_re, ws_c, z_oos)
                        oos_err = float(abs(oos_ex - oos_it) / max(mp.mpf(1), abs(oos_ex)))
                        assert oos_err < 1e-95, f"6pt OOS err={oos_err} on {key} n={n}"
                        r6_cheb[key] = [mp.nstr(v, dps - 2) for v in nodes_re]
                        r6_oos_err[key] = oos_err

                        # Explicit swapped check (cn2 | cn1) vs raw opposite-ordering (m2, m1) or (m1, m2)
                        if n <= 4:
                            vals_sw = _project_6pt_grid(gr6[(m2, m1)], m2, S2, l2, m1, S1, l1, gl_data, phis_map, _QUAD_SPEC)
                            nodes_sw = [mp.re(v) for v in vals_sw[:-1]]
                            r6_swap_cheb[f"{cn2}|{cn1}"] = [mp.nstr(v, dps - 2) for v in nodes_sw]
                            sw_diff = max(float(abs(a - b) / max(mp.mpf(1), abs(a))) for a, b in zip(nodes_re, nodes_sw))
                        else:
                            if m2 == m1:
                                vals_sw = _project_6pt_grid(gr6[(m2, m1)][-1:], m2, S2, l2, m1, S1, l1, gl_data, phis_map, _QUAD_SPEC)
                            elif (m2, m1) in gr6_swap_oos:
                                vals_sw = _project_6pt_grid(gr6_swap_oos[(m2, m1)], m2, S2, l2, m1, S1, l1, gl_data, phis_map, _QUAD_SPEC)
                            else:
                                vals_sw = _project_6pt_grid(gr6_swap_oos[(m1, m2)], m1, S1, l1, m2, S2, l2, gl_data, phis_map, _QUAD_SPEC)
                            sw_diff = float(abs(oos_ex - mp.re(vals_sw[0])) / max(mp.mpf(1), abs(oos_ex)))
                        assert sw_diff < 1e-98, f"6pt swap asymmetry {key} n={n}: {sw_diff}"
                        r6_swap_oos_diff[key] = sw_diff

                levels_out[str(n)] = {
                    "k_z": k_z,
                    "zs_c": [mp.nstr(z, dps - 2) for z in zs_c],
                    "channels": [c[0] for c in chs_n],
                    "r5": r5_cheb,
                    "r6": r6_cheb,
                    "r6_swap": r6_swap_cheb,
                    "max_5pt_oos_err": max(r5_oos_err.values()),
                    "max_6pt_oos_err": max(r6_oos_err.values()),
                    "max_6pt_swap_rel_diff": max(r6_swap_oos_diff.values()),
                }
                with open(partial_path, "w") as pf:
                    json.dump({"dps": dps, "levels": levels_out, "quad_convergence": quad_conv_out}, pf, allow_nan=False)
                print(
                    f"[Cache n={n}] Done in {time.time() - t_lvl:.2f}s | "
                    f"OOS_5={levels_out[str(n)]['max_5pt_oos_err']:.2e}, "
                    f"OOS_6={levels_out[str(n)]['max_6pt_oos_err']:.2e}, "
                    f"swap={levels_out[str(n)]['max_6pt_swap_rel_diff']:.2e}",
                    flush=True,
                )

            # Gate 0 quadrature convergence checks at z = 0.37 across m=2,3,4 (6-pt and 5-pt)
            z_q = mp.mpf("0.37")
            fine_specs = {
                "n3_m1_2_m2_2": (3, 2, 2, {2: (6, 10)}),
                "n4_m1_3_m2_3": (4, 3, 3, {3: (8, 12)}),
                "n5_m1_4_m2_4": (5, 4, 4, {4: (10, 16)}),
            }
            for tag, (nq_n, mq1, mq2, q_fine) in fine_specs.items():
                gr_f = _eval_6pt_pair_grid_mp(ex, nq_n, [(mq1, mq2)], [z_q], quad_override=q_fine, dps=dps)
                gl_f = {mq1: c5.get_gj_mp(q_fine[mq1][0], 0, 0, dps=dps)}
                ph_f = {mq1: [2 * mp.pi * k / q_fine[mq1][1] for k in range(q_fine[mq1][1])]}

                # Compare against cached Chebyshev interpolation evaluated at z_q = 0.37
                lvl_entry = levels_out[str(nq_n)]
                zs_tmp = [mp.mpf(s) for s in lvl_entry["zs_c"]]
                ws_tmp = c6._barycentric_weights(zs_tmp)
                max_q_err = 0.0
                for S1, l1 in [(0, 0), (2, 0), (2, -2), (2 * mq1 - 2, 0)]:
                    if S1 > 2 * mq1 - 2:
                        continue
                    c1n = f"h_sigma{mq1}_{S1}_{'m2' if l1 == -2 else l1}"
                    for S2, l2 in [(0, 0), (2, 0), (2, -2), (2 * mq2 - 2, 0)]:
                        if S2 > 2 * mq2 - 2:
                            continue
                        c2n = f"h_sigma{mq2}_{S2}_{'m2' if l2 == -2 else l2}"
                        key = f"{c1n}|{c2n}" if _CH_INDEX[c1n] <= _CH_INDEX[c2n] else f"{c2n}|{c1n}"
                        if key not in lvl_entry["r6"]:
                            continue
                        fine_v = mp.re(_project_6pt_grid(gr_f[(mq1, mq2)], mq1, S1, l1, mq2, S2, l2, gl_f, ph_f, q_fine)[0])
                        base_v = c6.barycentric_eval_mp(zs_tmp, [mp.mpf(s) for s in lvl_entry["r6"][key]], ws_tmp, z_q)
                        rel = float(abs(fine_v - base_v) / max(mp.mpf(1), abs(fine_v)))
                        if rel > max_q_err:
                            max_q_err = rel
                assert max_q_err < 1e-100, f"Gate 0 6pt quad convergence failed on {tag}: {max_q_err}"
                quad_conv_out[tag] = max_q_err

            # 5pt quadrature convergence at n=5, m=4 ((8,14) vs (10,18))
            q5_fine = {4: (10, 18)}
            gr5_f = _eval_5pt_grid_mp(ex, 5, [4], [z_q], quad_override=q5_fine, dps=dps)
            gl5_f = {4: c5.get_gj_mp(10, 0, 0, dps=dps)}
            ph5_f = {4: [2 * mp.pi * k / 18 for k in range(18)]}
            zs_5 = [mp.mpf(s) for s in levels_out["5"]["zs_c"]]
            ws_5 = c6._barycentric_weights(zs_5)
            max_q5_err = 0.0
            for S in (0, 2, 4, 6):
                for l in (0, -2):
                    if abs(l) > S:
                        continue
                    cn = f"h_sigma4_{S}_{'m2' if l == -2 else l}"
                    if cn not in levels_out["5"]["r5"]:
                        continue
                    fv = mp.re(_project_5pt_grid(gr5_f[4], 4, S, l, gl5_f, ph5_f, q5_fine)[0])
                    bv = c6.barycentric_eval_mp(zs_5, [mp.mpf(s) for s in levels_out["5"]["r5"][cn]], ws_5, z_q)
                    rel = float(abs(fv - bv) / max(mp.mpf(1), abs(fv)))
                    if rel > max_q5_err:
                        max_q5_err = rel
            assert max_q5_err < 1e-100, f"Gate 0 5pt quad convergence failed: {max_q5_err}"
            quad_conv_out["n5_m4_5pt"] = max_q5_err

        data = {
            "dps": dps,
            "quad_spec": {str(k): list(v) for k, v in _QUAD_SPEC.items()},
            "quad_convergence_rel_err": quad_conv_out,
            "levels": levels_out,
            "build_elapsed_sec": round(time.time() - t0, 2),
        }
        os.makedirs(os.path.dirname(cache_path), exist_ok=True)
        with open(cache_path, "w") as f:
            f.write(json.dumps(data, indent=2, allow_nan=False))
        if os.path.exists(partial_path):
            os.remove(partial_path)
    return data


def _proj_wigner_from_nodes(
    zs_c: Sequence[mp.mpf],
    ws_c: Sequence[mp.mpf],
    nodes_F: Sequence[mp.mpf],
    h1: int,
    h2: int,
    J: int,
    dps: int,
) -> mp.mpf:
    """Exact 110-digit projection of polynomial residue F(z) onto Wigner d^J_{h1, h2}(z)."""
    mu = abs(h1 - h2)
    nu = abs(h1 + h2)
    s = max(abs(h1), abs(h2))
    if J < s:
        return mp.mpf(0)
    k = J - s
    xi = mp.mpf(1) if (h2 >= h1 or (h2 - h1) % 2 == 0) else mp.mpf(-1)
    nq_z = 24
    xs, ws = c5.get_gj_mp(nq_z, mu, nu, dps)
    jac = c5.jacobi_table_mp(k, mu, nu, xs, dps)
    nrm = sum(ws[i] * (jac[k][i] ** 2) for i in range(nq_z))
    vals = [
        c6.barycentric_eval_mp(zs_c, nodes_F, ws_c, x)
        / (((1 - x) ** (mp.mpf(mu) / 2)) * ((1 + x) ** (mp.mpf(nu) / 2)))
        for x in xs
    ]
    raw = sum(ws[i] * jac[k][i] * vals[i] for i in range(nq_z))
    return xi * mp.sqrt(mp.mpf(2 * J + 1) / (2 * nrm)) * raw


def _analyze_gram_block_mp(M: mp.matrix, eig_tol: mp.mpf = mp.mpf("1e-50")) -> Dict[str, Any]:
    """Compute 110-digit spectrum, rank, null-vector |v0|, exact Schur g11_eff, and reduced PSD submatrix."""
    dim = M.rows
    E, Q = mp.eigsy(M)
    eigs_sorted = sorted(mp.re(x) for x in E)
    rank = sum(1 for x in eigs_sorted if x > eig_tol)
    null_modes = [
        {"eig": mp.nstr(E[k], 6), "v0_abs": float(abs(Q[0, k]))}
        for k in range(dim)
        if abs(E[k]) < eig_tol
    ]

    if dim == 1:
        g11_eff = M[0, 0]
        null_locked = bool(abs(g11_eff) < eig_tol)
        if null_locked:
            g11_eff = mp.mpf(0)
        return {
            "dim": 1,
            "rank": rank,
            "eigs_mp": eigs_sorted,
            "null_modes": null_modes,
            "max_v0_null": 1.0 if null_locked else 0.0,
            "g11_eff_mp": g11_eff,
            "null_locked": null_locked,
            "sub_pos_eigs": [],
            "M_reduced_np": np.array([[float(M[0, 0])]], dtype=float),
        }

    null_hit = any(abs(E[k]) < eig_tol and abs(Q[0, k]) > mp.mpf("1e-10") for k in range(dim))
    max_v0_null = max((abs(Q[0, k]) for k in range(dim) if abs(E[k]) < eig_tol), default=mp.mpf(0))

    sub = mp.matrix([[M[a, b] for b in range(1, dim)] for a in range(1, dim)])
    bvec = mp.matrix([[M[a, 0]] for a in range(1, dim)])
    Es, Qs = mp.eigsy(sub)
    pos_idx = [k for k in range(dim - 1) if Es[k] > eig_tol]
    valid = True
    proj_sum = mp.mpf(0)
    b_proj_pos: List[mp.mpf] = []
    for k in range(dim - 1):
        dot_k = sum(Qs[a, k] * bvec[a, 0] for a in range(dim - 1))
        if abs(Es[k]) < eig_tol:
            if abs(dot_k) > mp.mpf("1e-35"):
                valid = False
        elif Es[k] > eig_tol:
            proj_sum += (dot_k ** 2) / Es[k]
            b_proj_pos.append(dot_k)

    if null_hit or not valid:
        g11_eff = mp.mpf(0)
        null_locked = True
    else:
        g11_eff = M[0, 0] - proj_sum
        if g11_eff < 0 and abs(g11_eff) < eig_tol:
            g11_eff = mp.mpf(0)
        null_locked = bool(g11_eff == 0)

    # Reduced strictly-positive sub-basis matrix (preserves exact Schur complement g11_eff & E_00!)
    r_sub = len(pos_idx)
    M_red = np.zeros((1 + r_sub, 1 + r_sub), dtype=float)
    M_red[0, 0] = float(M[0, 0])
    for idx_k, k in enumerate(pos_idx):
        M_red[0, 1 + idx_k] = M_red[1 + idx_k, 0] = float(b_proj_pos[idx_k])
        M_red[1 + idx_k, 1 + idx_k] = float(Es[k])

    return {
        "dim": dim,
        "rank": rank,
        "eigs_mp": eigs_sorted,
        "null_modes": null_modes,
        "max_v0_null": float(max_v0_null),
        "g11_eff_mp": g11_eff,
        "null_locked": null_locked,
        "sub_pos_eigs": [float(Es[k]) for k in pos_idx],
        "M_reduced_np": M_red,
    }


def _solve_schur_1d(blocks: Sequence[Dict[str, Any]], d_map: Dict[Tuple[int, int], float]) -> Dict[str, Any]:
    c_min = mp.mpf("-inf")
    c_max = mp.mpf("+inf")
    w_min = None
    w_max = None
    for b in blocks:
        n, J = b["n"], b["J"]
        d = mp.mpf(str(d_map.get((n, J), 0.0)))
        if abs(d) < mp.mpf("1e-50"):
            continue
        g_eff = b["g11_eff_mp"]
        bnd = -g_eff / d
        if d > 0 and bnd > c_min:
            c_min = bnd
            w_min = {"n": n, "J": J, "dim": b["dim"], "rank": b["rank"], "bound": float(bnd), "g11_eff": float(g_eff), "d": float(d)}
        elif d < 0 and bnd < c_max:
            c_max = bnd
            w_max = {"n": n, "J": J, "dim": b["dim"], "rank": b["rank"], "bound": float(bnd), "g11_eff": float(g_eff), "d": float(d)}
    return {
        "c_min": float(c_min) if mp.isfinite(c_min) else None,
        "c_max": float(c_max) if mp.isfinite(c_max) else None,
        "min_witness": w_min,
        "max_witness": w_max,
    }


def _solve_highs_lp(
    blocks: Sequence[Dict[str, Any]],
    basis_vecs: Sequence[Tuple[str, Dict[Tuple[int, int], float]]],
    direction: Sequence[float],
) -> Tuple[Optional[List[float]], str]:
    m = len(basis_vecs)
    c_obj = np.array([-float(x) for x in direction], dtype=float)
    A_rows, b_vals = [], []
    for b in blocks:
        n, J = b["n"], b["J"]
        d_vals = [vec[1].get((n, J), 0.0) for vec in basis_vecs]
        if not any(abs(v) > 0.0 for v in d_vals):
            continue
        A_rows.append([-v for v in d_vals])
        b_vals.append(float(b["g11_eff_mp"]))
    res = linprog(
        c=c_obj,
        A_ub=np.array(A_rows, dtype=float),
        b_ub=np.array(b_vals, dtype=float),
        bounds=[(-100.0, 100.0)] * m,
        method="highs",
    )
    if res.status == 0 and res.x is not None:
        return [float(x) for x in res.x], "Optimal"
    return None, f"HiGHS_{res.status}_{res.message}"


def _solve_clarabel_sdp(
    blocks: Sequence[Dict[str, Any]],
    basis_vecs: Sequence[Tuple[str, Dict[Tuple[int, int], float]]],
    direction: Sequence[float],
) -> Tuple[Optional[List[float]], str]:
    """Solve preconditioned Clarabel SDP over reduced strictly-PSD sub-blocks + null-lock inequalities."""
    m = len(basis_vecs)
    q = np.array([-float(x) for x in direction], dtype=float)
    P = sp_sparse.csc_matrix((m, m))
    rows, cols, vals, b_list, cones = [], [], [], [], []
    r_idx = 0
    S2 = math.sqrt(2.0)

    for b in blocks:
        n, J = b["n"], b["J"]
        d_vals = [vec[1].get((n, J), 0.0) for vec in basis_vecs]
        if not any(abs(v) > 0.0 for v in d_vals):
            continue
        if b["null_locked"] or b["M_reduced_np"].shape[0] == 1:
            g_eff = float(b["g11_eff_mp"])
            row_sc = 1.0 / max(1e-12, max(abs(g_eff), max(abs(v) for v in d_vals)))
            for k in range(m):
                if d_vals[k] != 0.0:
                    rows.append(r_idx); cols.append(k); vals.append(-d_vals[k] * row_sc)
            b_list.append(g_eff * row_sc)
            cones.append(clarabel.NonnegativeConeT(1))
            r_idx += 1
        else:
            Mr = b["M_reduced_np"]
            d_red = Mr.shape[0]
            sc = [1.0 / math.sqrt(max(1e-30, abs(Mr[i, i]))) for i in range(d_red)]
            M_sc = np.array([[Mr[i, j] * sc[i] * sc[j] for j in range(d_red)] for i in range(d_red)], dtype=float)
            s00 = sc[0] * sc[0]
            for k in range(m):
                if d_vals[k] != 0.0:
                    rows.append(r_idx); cols.append(k); vals.append(-d_vals[k] * s00)
            for c_i in range(d_red):
                for r_i in range(c_i + 1):
                    v = M_sc[r_i, c_i] if r_i == c_i else S2 * M_sc[r_i, c_i]
                    b_list.append(v)
            cones.append(clarabel.PSDTriangleConeT(d_red))
            r_idx += (d_red * (d_red + 1)) // 2

    # Safety box |c_k| <= 100 matching LP
    for k in range(m):
        rows.append(r_idx); cols.append(k); vals.append(-1.0); b_list.append(100.0); cones.append(clarabel.NonnegativeConeT(1)); r_idx += 1
        rows.append(r_idx); cols.append(k); vals.append(+1.0); b_list.append(100.0); cones.append(clarabel.NonnegativeConeT(1)); r_idx += 1

    A = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(r_idx, m))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    settings.reduced_tol_gap_abs = 1e-9
    settings.reduced_tol_gap_rel = 1e-9
    settings.reduced_tol_feas = 1e-9
    sol = clarabel.DefaultSolver(P, q, A, np.array(b_list, dtype=float), cones, settings).solve()
    if sol.x is None:
        return None, str(sol.status)
    return [float(x) for x in sol.x], str(sol.status)


def _check_odd_lam_n3_and_3cluster(dps: int = 65) -> Dict[str, Any]:
    """Verify standalone odd-|lambda|=1 n=3 symmetry/PSD and 3-cluster |sigma_1^(0) sigma_1^(0)> -> |hh>."""
    with mp.workdps(dps):
        c5.load_gj_cache_disk(110)
        # 1. 3-cluster |sigma_1^(0) sigma_1^(0)> -> |hh> partial-wave couplings at n = 3, 4, 5
        xs8, ws8 = c5.get_gj_mp(8, 0, 0, dps=dps)
        t00 = c5.jacobi_table_mp(4, 0, 0, xs8, dps=dps)
        phis9 = [2 * mp.pi * k / 9 for k in range(9)]
        three_cl: Dict[str, Any] = {}
        for n in (3, 4, 5):
            vals_z = []
            for c45 in xs8:
                row = [
                    c6.eval_3cluster_6pt_vs_point(
                        1, 1, n, mp.mpf("0.2"), mp.mpf("0.4"), mp.mpf("-0.3"), mp.mpf("0.7"), c45, p45
                    )
                    for p45 in phis9
                ]
                vals_z.append(sum(row) / 9)
            pws = {}
            for J in (0, 2, 4):
                v = (mp.mpf(2 * J + 1) / 2) * sum(ws8[i] * t00[J][i] * vals_z[i] for i in range(8))
                pws[str(J)] = {"re": float(mp.re(v)), "im_err": float(abs(mp.im(v)))}
            three_cl[str(n)] = {
                "kinematic_regime": "sub_threshold" if n == 3 else ("threshold_lam0" if n == 4 else "above_threshold"),
                "lam_kallen": n * n - 4 * n,
                "G_hh_s1s1_partial_waves": pws,
                "diagonal_requires": "8pt_factorization",
            }

        # 2. Odd-|lambda|=1 check at n=3, m=2 (|h sigma_2^(2, -1)> h=1 and |h sigma_2^(2, +1)> h=3)
        zs_c = c6._cheb_nodes_mp(7)
        ws_c = c6._barycentric_weights(zs_c)
        xs6, ws6 = c5.get_gj_mp(6, 0, 0, dps=dps)
        pos_idx = [i for i, x in enumerate(xs6) if x > 0]
        Nphi = 6
        Mphi = 3
        phis = [2 * mp.pi * k / Nphi for k in range(Nphi)]
        pre22 = c6.precompute_pt_basis_6pt(2, 3, 2)

        def y2_1(c: mp.mpf) -> mp.mpf:
            return 3 * c * mp.sqrt(1 - c * c) * mp.sqrt(mp.mpf(5) / 6)

        gr22 = []
        for z in zs_c:
            tbl = {}
            for i1 in pos_idx:
                for k1 in range(Nphi):
                    for i2 in pos_idx:
                        for k2 in range(Nphi):
                            if (i1, k1, i2, k2) in tbl:
                                continue
                            val = c6.eval_6pt_vs_triple_point(3, 2, 2, z, xs6[i1], phis[k1], xs6[i2], phis[k2], pre22)
                            for b1, dk1 in ((i1, k1), (5 - i1, (k1 + Mphi) % Nphi)):
                                for b2, dk2 in ((i2, k2), (5 - i2, (k2 + Mphi) % Nphi)):
                                    tbl[(b1, dk1, b2, dk2)] = val
                                    tbl[(b1, (-dk1) % Nphi, b2, (-dk2) % Nphi)] = mp.conj(val)
            gr22.append(tbl)

        odd_proj: Dict[Tuple[int, int, int], mp.mpf] = {}
        for l1, l2 in [(-1, -1), (1, 1), (-1, 1), (1, -1)]:
            h1, h2 = 2 + l1, 2 + l2
            mu, nu = abs(h1 - h2), abs(h1 + h2)
            nd = []
            for idx_z, z in enumerate(zs_c):
                tbl = gr22[idx_z]
                tot = sum(
                    (ws6[i1] / 2) * y2_1(xs6[i1]) * mp.exp(1j * l1 * phis[k1]) / Nphi
                    * (ws6[i2] / 2) * y2_1(xs6[i2]) * mp.exp(-1j * l2 * phis[k2]) / Nphi
                    * tbl[(i1, k1, i2, k2)]
                    for i1 in range(6) for k1 in range(Nphi) for i2 in range(6) for k2 in range(Nphi)
                )
                nd.append(mp.re(tot) / (((1 - z) ** (mp.mpf(mu) / 2)) * ((1 + z) ** (mp.mpf(nu) / 2))))
            for J in (2, 4):
                s = max(abs(h1), abs(h2))
                if J < s:
                    odd_proj[(l1, l2, J)] = mp.mpf(0)
                    continue
                k = J - s
                xs_j, ws_j = c5.get_gj_mp(16, mu, nu, dps)
                jac = c5.jacobi_table_mp(k, mu, nu, xs_j, dps)
                nrm = sum(ws_j[i] * (jac[k][i] ** 2) for i in range(16))
                vals = [c6.barycentric_eval_mp(zs_c, nd, ws_c, x) for x in xs_j]
                xi = mp.mpf(1) if (h2 >= h1 or (h2 - h1) % 2 == 0) else mp.mpf(-1)
                odd_proj[(l1, l2, J)] = xi * mp.sqrt(mp.mpf(2 * J + 1) / (2 * nrm)) * sum(ws_j[i] * jac[k][i] * vals[i] for i in range(16))

        M_odd_J4 = mp.matrix([
            [odd_proj[(-1, -1, 4)], odd_proj[(-1, 1, 4)]],
            [odd_proj[(1, -1, 4)], odd_proj[(1, 1, 4)]],
        ])
        odd_eigs_J4 = sorted(float(mp.re(x)) for x in mp.eigsy(M_odd_J4)[0])
        return {
            "three_cluster_s1s1_to_hh": three_cl,
            "odd_lam_n3_J2_h11": float(odd_proj[(-1, -1, 2)]),
            "odd_lam_n3_J4_sym_err": float(abs(odd_proj[(-1, 1, 4)] - odd_proj[(1, -1, 4)])),
            "odd_lam_n3_J4_matrix": [[float(M_odd_J4[r, c]) for c in range(2)] for r in range(2)],
            "odd_lam_n3_J4_eigs": odd_eigs_J4,
        }


def run_prong1() -> Dict[str, Any]:
    t0 = time.time()
    print("[Prong 1] Loading or computing 115-digit multi-spin 6-pt + 5-pt Chebyshev cache...")
    cache = compute_or_load_multispin_cache(dps=_WORK_DPS)

    # Load Wave 9 3x3/2x2 n=1..16 blocks for upper-level coupling
    w9_cache_path = os.path.join(_REPO_ROOT, "exploratory", "wave9_wall1_6pt_and_highlevel_bootstrap", "cache_vs_6pt_110dps.json")
    w9_gram = c6.build_vs_3x3_4x4_gram_matrices_mp(n_max_3x3=16, n_max_4x4=5, dps=_EVAL_DPS, cache_path=w9_cache_path)

    # Define nested channel tiers (channel indices in ALL_MASSIVE_CHANNELS)
    tier_defs: List[Tuple[str, List[str]]] = [
        ("wave9_4x4_scalar", ["h_sigma1_0_0", "h_sigma2_0_0", "h_sigma3_0_0"]),
        ("scalar_5x5", ["h_sigma1_0_0", "h_sigma2_0_0", "h_sigma3_0_0", "h_sigma4_0_0"]),
        (
            "lam0_multispin",
            [
                "h_sigma1_0_0", "h_sigma2_0_0", "h_sigma3_0_0", "h_sigma4_0_0",
                "h_sigma2_2_0", "h_sigma3_2_0", "h_sigma3_4_0",
                "h_sigma4_2_0", "h_sigma4_4_0", "h_sigma4_6_0",
            ],
        ),
        (
            "lam0_plus_s2m2",
            [
                "h_sigma1_0_0", "h_sigma2_0_0", "h_sigma3_0_0", "h_sigma4_0_0",
                "h_sigma2_2_0", "h_sigma3_2_0", "h_sigma3_4_0",
                "h_sigma4_2_0", "h_sigma4_4_0", "h_sigma4_6_0",
                "h_sigma2_2_m2",
            ],
        ),
        ("full_even_lam_multispin", [c[0] for c in ALL_MASSIVE_CHANNELS]),
    ]

    tier_blocks: Dict[str, List[Dict[str, Any]]] = {tname: [] for tname, _ in tier_defs}
    gate0_sym_err_max = 0.0
    gate0_min_eig_all = mp.mpf("1e99")
    spectra_by_tier: Dict[str, List[Dict[str, Any]]] = {tname: [] for tname, _ in tier_defs}
    witness_matrices_110dps: Dict[str, Any] = {}

    with mp.workdps(_EVAL_DPS):
        c5.load_gj_cache_disk(110)
        g2x2_all = c5.compute_vs_2x2_gram_table_mp(16, dps=_EVAL_DPS)
        g2_map = {(r["n"], r["J"]): r for r in g2x2_all}
        b3_map = {(b["n"], b["J"]): b for b in w9_gram["blocks_3x3"]}

        # Build n = 1, 2 and n = 6..16 background blocks from 2x2 / 3x3
        bg_blocks: List[Dict[str, Any]] = []
        # n = 1, J = 0: pure massless pole G11 = 1
        bg_blocks.append({"n": 1, "J": 0, **_analyze_gram_block_mp(mp.matrix([[mp.mpf(1)]]))})
        for r in g2x2_all:
            n, J = r["n"], r["J"]
            if n in (3, 4, 5):
                continue
            if J == 0:
                M_bg = mp.matrix([[r["G11"]]])
            elif (n, J) in b3_map:
                M_bg = b3_map[(n, J)]["G"]
            else:
                M_bg = mp.matrix([[r["G11"], r["G12"]], [r["G12"], r["G22"]]])
            bg_blocks.append({"n": n, "J": J, **_analyze_gram_block_mp(M_bg)})

        for tn in tier_blocks:
            tier_blocks[tn].extend(bg_blocks)

        # Build exact 110-digit multi-spin Gram matrices at n = 3, 4, 5
        for n in (3, 4, 5):
            lvl = cache["levels"][str(n)]
            zs_c = [mp.mpf(s) for s in lvl["zs_c"]]
            ws_c = c6._barycentric_weights(zs_c)
            chs_n = [c for c in ALL_MASSIVE_CHANNELS if c[1] <= n - 1]
            r5_mp = {cn: [mp.mpf(s) for s in lvl["r5"][cn]] for cn, *_ in chs_n}
            r6_mp = {k: [mp.mpf(s) for s in vs] for k, vs in lvl["r6"].items()}
            r6_sw_mp = {k: [mp.mpf(s) for s in vs] for k, vs in lvl["r6_swap"].items()}

            # Sign convention sgn12 matching core_5pt_mp G12 at J = 2
            g12_ref = g2_map[(n, 2)]["G12"]
            sgn12 = mp.sign(g12_ref / _proj_wigner_from_nodes(zs_c, ws_c, r5_mp["h_sigma1_0_0"], 0, 2, 2, _EVAL_DPS))

            for J in range(0, 2 * n - 1, 2):
                # Compute full un-symmetrized Gram matrix over active channels in chs_n
                active_n = [c for c in chs_n if J >= abs(c[4])]
                dim_all = 1 + len(active_n)
                M_full = mp.zeros(dim_all, dim_all)
                M_full[0, 0] = g2_map[(n, J)]["G11"]
                for ai, (cn, _m, _S, _l, h_cm) in enumerate(active_n):
                    v5 = sgn12 * _proj_wigner_from_nodes(zs_c, ws_c, r5_mp[cn], 0, h_cm, J, _EVAL_DPS)
                    M_full[0, ai + 1] = M_full[ai + 1, 0] = v5
                for ai, (cn1, _m1, _S1, _l1, h1) in enumerate(active_n):
                    for aj, (cn2, _m2, _S2, _l2, h2) in enumerate(active_n):
                        if ai <= aj:
                            key = f"{cn1}|{cn2}" if _CH_INDEX[cn1] <= _CH_INDEX[cn2] else f"{cn2}|{cn1}"
                            M_full[ai + 1, aj + 1] = _proj_wigner_from_nodes(zs_c, ws_c, r6_mp[key], h1, h2, J, _EVAL_DPS)
                        else:
                            sw_key = f"{cn1}|{cn2}"
                            if sw_key in r6_sw_mp:
                                M_full[ai + 1, aj + 1] = _proj_wigner_from_nodes(zs_c, ws_c, r6_sw_mp[sw_key], h1, h2, J, _EVAL_DPS)
                            else:
                                M_full[ai + 1, aj + 1] = M_full[aj + 1, ai + 1]

                # Gate 0: direct symmetry check |G - G^T| < 1e-95 and PSD check >= -1e-90
                max_g_abs = max(mp.mpf(1), max(abs(M_full[r_i, c_i]) for r_i in range(dim_all) for c_i in range(dim_all)))
                sym_err = max(abs(M_full[r_i, c_i] - M_full[c_i, r_i]) / max_g_abs for r_i in range(dim_all) for c_i in range(dim_all))
                assert sym_err < mp.mpf("1e-95"), f"Gram asymmetry at (n={n}, J={J}): {sym_err}"
                gate0_sym_err_max = max(gate0_sym_err_max, float(sym_err))

                # Symmetrize at 110 digits (sub-1e-100 roundoff) before sub-block extraction
                M_sym = mp.matrix([[mp.mpf("0.5") * (M_full[r_i, c_i] + M_full[c_i, r_i]) for c_i in range(dim_all)] for r_i in range(dim_all)])
                name_to_pos = {c[0]: 1 + idx for idx, c in enumerate(active_n)}

                for tname, t_ch_names in tier_defs:
                    sub_pos = [0] + [name_to_pos[cn] for cn in t_ch_names if cn in name_to_pos]
                    d_sub = len(sub_pos)
                    M_sub = mp.matrix([[M_sym[r_i, c_i] for c_i in sub_pos] for r_i in sub_pos])
                    info = _analyze_gram_block_mp(M_sub)
                    lmin = info["eigs_mp"][0]
                    assert lmin >= mp.mpf("-1e-90"), f"PSD failed on {tname} (n={n}, J={J}): {lmin}"
                    if lmin < gate0_min_eig_all:
                        gate0_min_eig_all = lmin

                    tier_blocks[tname].append({"n": n, "J": J, **info})
                    spectra_by_tier[tname].append({
                        "n": n,
                        "J": J,
                        "dim": info["dim"],
                        "rank": info["rank"],
                        "channels": ["hh"] + [cn for cn in t_ch_names if cn in name_to_pos],
                        "min_eig": float(lmin),
                        "min_eig_mp_str": mp.nstr(lmin, 8),
                        "min_eig_rel_G11": float(lmin / M_sub[0, 0]),
                        "max_pos_eig": float(info["eigs_mp"][-1]),
                        "g11": float(M_sub[0, 0]),
                        "g11_eff": float(info["g11_eff_mp"]),
                        "g11_eff_rel": float(info["g11_eff_mp"] / M_sub[0, 0]),
                        "null_locked": info["null_locked"],
                        "max_v0_null": info["max_v0_null"],
                        "null_modes": info["null_modes"],
                    })

                    # Store exact 110-digit witness matrices & null vectors for (3,2), (4,2), (4,4), (5,2), (5,4), (5,6)
                    if tname == "full_even_lam_multispin" and (n, J) in ((3, 2), (4, 2), (4, 4), (5, 2), (5, 4), (5, 6)):
                        E_w, Q_w = mp.eigsy(M_sub)
                        best_k = max((k for k in range(d_sub) if abs(E_w[k]) < mp.mpf("1e-50")), key=lambda k: abs(Q_w[0, k]))
                        v_null = [Q_w[r_i, best_k] / Q_w[0, best_k] for r_i in range(d_sub)]
                        Mv = [sum(M_sub[r_i, c_i] * v_null[c_i] for c_i in range(d_sub)) for r_i in range(d_sub)]
                        mv_res = max(abs(x) for x in Mv)
                        # Store minimal null-lock submatrix too (for Lean 4 rational witness at (4,2) and (5,2))!
                        witness_matrices_110dps[f"n{n}_J{J}"] = {
                            "n": n,
                            "J": J,
                            "dim": d_sub,
                            "rank": info["rank"],
                            "channels": ["hh"] + [cn for cn in t_ch_names if cn in name_to_pos],
                            "G_mp_str": [[mp.nstr(M_sub[r_i, c_i], 50) for c_i in range(d_sub)] for r_i in range(d_sub)],
                            "null_vec_v0_1_str": [mp.nstr(x, 50) for x in v_null],
                            "Mv_max_residual": float(mv_res),
                        }

        # Extract minimal exact null-lock submatrix at (n=4, J=2) (dim=7, rank=6) and (n=5, J=2) (dim=15, rank=12)
        minimal_witnesses: Dict[str, Any] = {}
        for mn, mJ, min_chs in [
            (4, 2, ["h_sigma1_0_0", "h_sigma2_0_0", "h_sigma3_0_0", "h_sigma2_2_0", "h_sigma3_2_0", "h_sigma2_2_m2"]),
            (
                5, 2,
                [
                    "h_sigma1_0_0", "h_sigma2_0_0", "h_sigma3_0_0", "h_sigma4_0_0",
                    "h_sigma2_2_0", "h_sigma3_2_0", "h_sigma3_4_0",
                    "h_sigma4_2_0", "h_sigma4_4_0", "h_sigma4_6_0",
                    "h_sigma2_2_m2", "h_sigma3_2_m2", "h_sigma3_4_m2", "h_sigma4_2_m2",
                ],
            ),
        ]:
            lvl_m = cache["levels"][str(mn)]
            zs_m = [mp.mpf(s) for s in lvl_m["zs_c"]]
            ws_m = c6._barycentric_weights(zs_m)
            r5_m = {cn: [mp.mpf(s) for s in lvl_m["r5"][cn]] for cn in min_chs}
            r6_m = {k: [mp.mpf(s) for s in vs] for k, vs in lvl_m["r6"].items()}
            sgn_m = mp.sign(g2_map[(mn, 2)]["G12"] / _proj_wigner_from_nodes(zs_m, ws_m, r5_m["h_sigma1_0_0"], 0, 2, 2, _EVAL_DPS))
            dm = 1 + len(min_chs)
            Mm = mp.zeros(dm, dm)
            Mm[0, 0] = g2_map[(mn, mJ)]["G11"]
            h_map = {c[0]: c[4] for c in ALL_MASSIVE_CHANNELS}
            for ai, cn in enumerate(min_chs):
                v5 = sgn_m * _proj_wigner_from_nodes(zs_m, ws_m, r5_m[cn], 0, h_map[cn], mJ, _EVAL_DPS)
                Mm[0, ai + 1] = Mm[ai + 1, 0] = v5
            for ai, cn1 in enumerate(min_chs):
                for aj in range(ai, len(min_chs)):
                    cn2 = min_chs[aj]
                    key = f"{cn1}|{cn2}" if _CH_INDEX[cn1] <= _CH_INDEX[cn2] else f"{cn2}|{cn1}"
                    v6 = _proj_wigner_from_nodes(zs_m, ws_m, r6_m[key], h_map[cn1], h_map[cn2], mJ, _EVAL_DPS)
                    Mm[ai + 1, aj + 1] = Mm[aj + 1, ai + 1] = v6
            info_m = _analyze_gram_block_mp(Mm)
            Em, Qm = mp.eigsy(Mm)
            bk = max((k for k in range(dm) if abs(Em[k]) < mp.mpf("1e-50")), key=lambda k: abs(Qm[0, k]))
            vn = [Qm[r_i, bk] / Qm[0, bk] for r_i in range(dm)]
            mv_r = max(abs(sum(Mm[r_i, c_i] * vn[c_i] for c_i in range(dm))) for r_i in range(dm))
            minimal_witnesses[f"n{mn}_J{mJ}_minimal"] = {
                "n": mn,
                "J": mJ,
                "dim": dm,
                "rank": info_m["rank"],
                "g11_eff": float(info_m["g11_eff_mp"]),
                "null_locked": info_m["null_locked"],
                "v0_abs": float(abs(Qm[0, bk])),
                "Mv_max_residual": float(mv_r),
                "channels": ["hh"] + min_chs,
                "G_mp_str": [[mp.nstr(Mm[r_i, c_i], 45) for c_i in range(dm)] for r_i in range(dm)],
                "null_vec_v0_1_str": [mp.nstr(x, 45) for x in vn],
            }

        # Basis perturbation D4_s vectors (S24, H1^(2) [g=1], H2^(2) [g=2], H3^(2) [g=3]) across n=1..16
        d_s24: Dict[Tuple[int, int], float] = {}
        d_h1: Dict[Tuple[int, int], float] = {}
        d_h2: Dict[Tuple[int, int], float] = {}
        d_h3: Dict[Tuple[int, int], float] = {}
        for n in range(1, 17):
            deg = max(0, 2 * n - 2)
            p_s24 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_Skm_fast(nn, t, 2, 2), n, deg, "D4_s", dps=60))
            p_h1 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, "1.0", m=2), n, deg, "D4_s", dps=60))
            p_h2 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, "2.0", m=2), n, deg, "D4_s", dps=60))
            p_h3 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, "3.0", m=2), n, deg, "D4_s", dps=60))
            for J in range(0, deg + 1, 2):
                d_s24[(n, J)] = float(p_s24.get(J, 0.0))
                d_h1[(n, J)] = float(p_h1.get(J, 0.0))
                d_h2[(n, J)] = float(p_h2.get(J, 0.0))
                d_h3[(n, J)] = float(p_h3.get(J, 0.0))

        # Solve 1D, 2D, and 4D bounds across all tiers & J>=0 vs J>=2 (both LP and Clarabel SDP!)
        fam_maps = [("S24", d_s24), ("H1_m2", d_h1), ("H2_m2", d_h2), ("H3_m2", d_h3)]
        bounds_table: Dict[str, Any] = {}
        max_lp_clarabel_diff = 0.0

        for tname, _ in tier_defs:
            for j_tag, j_filter in [("Jge0", 0), ("Jge2", 2)]:
                key = f"{tname}__{j_tag}"
                blks = [b for b in tier_blocks[tname] if b["J"] >= j_filter]
                entry: Dict[str, Any] = {}
                for fname, dmap in fam_maps:
                    sch = _solve_schur_1d(blks, dmap)
                    lp_min, lps1 = _solve_highs_lp(blks, [(fname, dmap)], [-1.0])
                    lp_max, lps2 = _solve_highs_lp(blks, [(fname, dmap)], [+1.0])
                    cl_min, cls1 = _solve_clarabel_sdp(blks, [(fname, dmap)], [-1.0])
                    cl_max, cls2 = _solve_clarabel_sdp(blks, [(fname, dmap)], [+1.0])
                    assert lps1 == "Optimal" and lps2 == "Optimal", f"{key} {fname} LP failed: {lps1}, {lps2}"
                    assert cls1 in ("Solved", "AlmostSolved") and cls2 in ("Solved", "AlmostSolved"), f"{key} {fname} Clarabel failed: {cls1}, {cls2}"
                    d_lo = abs(lp_min[0] - cl_min[0])
                    d_hi = abs(lp_max[0] - cl_max[0])
                    max_lp_clarabel_diff = max(max_lp_clarabel_diff, d_lo, d_hi)
                    assert d_lo < 1e-8 and d_hi < 1e-8, f"LP vs Clarabel diff on {key} {fname}: {d_lo}, {d_hi}"
                    entry[fname] = {
                        "exact_schur": sch,
                        "lp": [lp_min[0], lp_max[0], lps1, lps2],
                        "clarabel": [cl_min[0], cl_max[0], cls1, cls2],
                        "max_lp_clarabel_diff": max(d_lo, d_hi),
                    }

                # 2D (S24, H3_m2) [gamma=3] AND (S24, H2_m2) [gamma=2, Wave 9 label audit] across 8 directions
                dirs8 = [
                    ("++", [+1.0, +1.0]), ("--", [-1.0, -1.0]), ("+-", [+1.0, -1.0]), ("-+", [-1.0, +1.0]),
                    ("+0", [+1.0, 0.0]), ("-0", [-1.0, 0.0]), ("0+", [0.0, +1.0]), ("0-", [0.0, -1.0]),
                ]
                for poly_name, d_second in [("2D_S24_H3_gamma3", d_h3), ("2D_S24_H2_gamma2", d_h2)]:
                    poly_lp, poly_cl = {}, {}
                    max_poly_diff = 0.0
                    for dlbl, dvec in dirs8:
                        lx, ls = _solve_highs_lp(blks, [("S24", d_s24), (poly_name, d_second)], dvec)
                        cx, cs = _solve_clarabel_sdp(blks, [("S24", d_s24), (poly_name, d_second)], dvec)
                        assert ls == "Optimal" and cs in ("Solved", "AlmostSolved"), f"{key} {poly_name} {dlbl}: {ls}, {cs}"
                        lobj = float(np.dot(dvec, lx))
                        cobj = float(np.dot(dvec, cx))
                        odiff = abs(lobj - cobj)
                        rel_odiff = odiff / max(1.0, abs(lobj))
                        max_poly_diff = max(max_poly_diff, rel_odiff)
                        max_lp_clarabel_diff = max(max_lp_clarabel_diff, rel_odiff)
                        assert rel_odiff < 1e-8, f"2D rel obj mismatch {key} {poly_name} {dlbl}: {lobj} vs {cobj} (rel={rel_odiff})"
                        poly_lp[dlbl] = {"x": lx, "obj": lobj, "status": ls}
                        poly_cl[dlbl] = {"x": cx, "obj": cobj, "status": cs}
                    entry[poly_name] = {"lp": poly_lp, "clarabel": poly_cl, "max_rel_obj_diff": max_poly_diff}

                # 4D (S24, H1, H2, H3) extreme bounds (min/max of each coordinate)
                poly4: Dict[str, Any] = {}
                for ki, (fn_k, _) in enumerate(fam_maps):
                    d_lo = [-1.0 if i == ki else 0.0 for i in range(4)]
                    d_hi = [+1.0 if i == ki else 0.0 for i in range(4)]
                    lx_lo, ls_lo = _solve_highs_lp(blks, fam_maps, d_lo)
                    lx_hi, ls_hi = _solve_highs_lp(blks, fam_maps, d_hi)
                    cx_lo, cs_lo = _solve_clarabel_sdp(blks, fam_maps, d_lo)
                    cx_hi, cs_hi = _solve_clarabel_sdp(blks, fam_maps, d_hi)
                    assert ls_lo == "Optimal" and ls_hi == "Optimal"
                    assert cs_lo in ("Solved", "AlmostSolved") and cs_hi in ("Solved", "AlmostSolved")
                    rel_lo = abs(lx_lo[ki] - cx_lo[ki]) / max(1.0, abs(lx_lo[ki]))
                    rel_hi = abs(lx_hi[ki] - cx_hi[ki]) / max(1.0, abs(lx_hi[ki]))
                    max_lp_clarabel_diff = max(max_lp_clarabel_diff, rel_lo, rel_hi)
                    assert rel_lo < 1e-8 and rel_hi < 1e-8, f"4D rel diff {key} {fn_k}: {rel_lo}, {rel_hi}"
                    poly4[fn_k] = {
                        "lp_range": [lx_lo[ki], lx_hi[ki]],
                        "clarabel_range": [cx_lo[ki], cx_hi[ki]],
                    }
                entry["4D_S24_H1_H2_H3_coordinate_ranges"] = poly4
                bounds_table[key] = entry

        # Standalone odd-lam and 3-cluster checks
        standalone = _check_odd_lam_n3_and_3cluster(dps=65)

        out = {
            "elapsed_sec": round(time.time() - t0, 2),
            "dps": _EVAL_DPS,
            "gate0_positive_control": {
                "quadrature_convergence_max_rel_err": max(cache["quad_convergence_rel_err"].values()),
                "quadrature_convergence_details": cache["quad_convergence_rel_err"],
                "chebyshev_oos_5pt_max_rel_err": max(cache["levels"][str(n)]["max_5pt_oos_err"] for n in (3, 4, 5)),
                "chebyshev_oos_6pt_max_rel_err": max(cache["levels"][str(n)]["max_6pt_oos_err"] for n in (3, 4, 5)),
                "swap_residue_max_rel_diff": max(cache["levels"][str(n)]["max_6pt_swap_rel_diff"] for n in (3, 4, 5)),
                "gram_symmetry_max_rel_err": gate0_sym_err_max,
                "gram_psd_min_eig_all_tiers": float(gate0_min_eig_all),
                "gram_psd_min_eig_all_tiers_mp_str": mp.nstr(gate0_min_eig_all, 6),
                "all_gate0_passed": bool(
                    max(cache["quad_convergence_rel_err"].values()) < 1e-100
                    and max(cache["levels"][str(n)]["max_6pt_oos_err"] for n in (3, 4, 5)) < 1e-95
                    and gate0_sym_err_max < 1e-95
                    and gate0_min_eig_all >= mp.mpf("-1e-90")
                ),
            },
            "max_lp_vs_clarabel_diff": max_lp_clarabel_diff,
            "wave9_gamma_audit": {
                "finding": (
                    "Wave 9 Wall 1 prong1/prong2 passed gamma=0,1,2 to res_H_gam_fast for (H1,H2,H3), "
                    "so Wave 9's [0, 1.883052] window was H2^(2) (gamma=2), while true H3^(2) (gamma=3) "
                    "had positive d(4,2)=+0.023381 and negative d(5,2)=-0.058269 (1x1/4x4 bound 11.1875 at n=6,J=0)."
                ),
                "d_n4_J2_gamma2_H2": d_h2[(4, 2)],
                "d_n4_J2_gamma3_H3": d_h3[(4, 2)],
                "d_n5_J2_gamma3_H3": d_h3[(5, 2)],
                "wave9_4x4_true_H3_gamma3_Jge0": bounds_table["wave9_4x4_scalar__Jge0"]["H3_m2"]["exact_schur"],
                "wave9_4x4_gamma2_H2_Jge0": bounds_table["wave9_4x4_scalar__Jge0"]["H2_m2"]["exact_schur"],
            },
            "spectra_by_tier": spectra_by_tier,
            "bounds_by_tier": bounds_table,
            "d4s_basis_samples_n3_to_5": {
                f"n{n}_J{J}": {
                    "S24": d_s24[(n, J)],
                    "H1_m2": d_h1[(n, J)],
                    "H2_m2": d_h2[(n, J)],
                    "H3_m2": d_h3[(n, J)],
                }
                for n in (3, 4, 5)
                for J in range(0, 2 * n - 1, 2)
            },
            "witness_matrices_110dps": witness_matrices_110dps,
            "minimal_null_witnesses_110dps": minimal_witnesses,
            "standalone_odd_lam_and_3cluster": standalone,
        }

    payload = json.dumps(out, indent=2, allow_nan=False)
    for path in (
        os.path.join(_THIS_DIR, "prong1_multispin_results.json"),
        os.path.join(_SCRATCH_DIR, "prong1_multispin_results.json"),
    ):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as f:
            f.write(payload)

    # Also mirror cache to scratch for parity/reproducibility
    shutil.copy2(
        os.path.join(_THIS_DIR, "cache_vs_6pt_multispin_115dps.json"),
        os.path.join(_SCRATCH_DIR, "cache_vs_6pt_multispin_115dps.json"),
    )

    print("\n=== Prong 1 Multi-Spin Summary ===", flush=True)
    for tn, _ in tier_defs:
        b = bounds_table[f"{tn}__Jge0"]
        print(
            f"  {tn:<24s}: S24=[{b['S24']['lp'][0]:.6f}, {b['S24']['lp'][1]:.6f}] | "
            f"H2(g=2)=[{b['H2_m2']['lp'][0]:.6f}, {b['H2_m2']['lp'][1]:.6f}] | "
            f"H3(g=3)=[{b['H3_m2']['lp'][0]:.6f}, {b['H3_m2']['lp'][1]:.6f}]",
            flush=True,
        )
    print(f"[Prong 1] Completed in {out['elapsed_sec']:.2f}s. Gate0 passed={out['gate0_positive_control']['all_gate0_passed']}", flush=True)
    return out


if __name__ == "__main__":
    run_prong1()
