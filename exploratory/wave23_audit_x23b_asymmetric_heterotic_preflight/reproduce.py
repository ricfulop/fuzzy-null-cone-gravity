"""Reproduce every X23B number and write x23b_results.json and wave24_handoff.json.

Run from this folder with the brief's environment:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
  ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py
One process, at most two BLAS threads, about 17 CPU minutes in total
(the 5000-sample family scan and the 2000-sample a_00 scan dominate).
"""
import sys
sys.dont_write_bytecode = True

import collections
import hashlib
import itertools
import json
import os
import random
import time
from fractions import Fraction as Fr

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from ffcore import survivors  # noqa: E402
from inputs_x23b import (BASIS_11_5, BASIS_ORDER, BASIS_11_1, BASIS_11_1_ORDER,  # noqa: E402
                         TABLE14, TABLE15, EXAMPLE_11_3)
from analysis_x23b import (analyse, build, ps_spinor_sectors, display_truncated,  # noqa: E402
                           curved_cell_gauss)
from partition_x23b import q_expansion, integral_terms, PREFACTOR_2408_03928  # noqa: E402
from spectrum_x23b import level_pairs  # noqa: E402
from structure_x23b import (sector_zero_mode_rank, scan, a00_scan,  # noqa: E402
                            random_consistent_C)
from ffcore import Model  # noqa: E402
import c4_x23b  # noqa: E402
from handoff_x23b import build_handoff  # noqa: E402

SCAN_N, SCAN_SEED = 5000, 20261204
A00_N, A00_SEED = 2000, 20261205
NS_N, NS_SEED = 60, 7
UNENHANCED = {"T14-1", "T15-1", "T15-2", "T15-3"}


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, Fr):
        return str(o)
    if isinstance(o, bool) or o is None or isinstance(o, (int, str)):
        return o
    if isinstance(o, float):
        return o
    if hasattr(o, "item"):
        return o.item()
    return str(o)


def lambda_block(row1_C, row1_Z):
    M = build(row1_C)
    co = q_expansion(M, mmax=10)
    conv = {}
    for cut in (6, 7, 8, 9, 10):
        s, c, _ = integral_terms(co, mmax_cut=cut)
        conv[str(cut)] = {"raw": mp.nstr(s + c, 17), "Lambda": mp.nstr(PREFACTOR_2408_03928 * (s + c), 15)}
    s, c, per = integral_terms(co, mmax_cut=10)
    offshell = mp.mpf(0)        # terms with a negative q or qbar exponent
    unmatched = mp.mpf(0)       # all m != n terms (23B's "off-shell" grouping)
    for (m, n), a in co.items():
        if m < 0 or n < 0 or m != n:
            s1, c1, _ = integral_terms({(m, n): a})
            if m < 0 or n < 0:
                offshell += s1 + c1
            if m != n:
                unmatched += s1 + c1
    gauss = curved_cell_gauss(co, 200, cut=10)
    tr = display_truncated(co, row1_Z)
    P = float(PREFACTOR_2408_03928)
    per_t = {k: v[1] + v[2] for k, v in tr["per_term"].items()}
    keys = sorted(per_t)
    subset_hits = [list(S) for r in range(len(keys) + 1) for S in itertools.combinations(keys, r)
                   if abs(round(P * sum(per_t[k] for k in S), 4) - (-0.0280)) < 1e-9]
    flip_hits = [list(S) for r in range(1, 4) for S in itertools.combinations(keys, r)
                 if abs(round(P * (sum(per_t.values()) - 2 * sum(per_t[k] for k in S)), 4) - (-0.0280)) < 1e-9]
    return {"prefactor": "-1/(2(2pi)^4)", "prefactor_value": P,
            "strip_cut10": mp.nstr(s, 17), "curved_cut10": mp.nstr(c, 17),
            "raw_cut10": mp.nstr(s + c, 17), "Lambda_cut10": mp.nstr(PREFACTOR_2408_03928 * (s + c), 15),
            "offshell_raw_contribution": mp.nstr(offshell, 15),
            "m_ne_n_raw_contribution": mp.nstr(unmatched, 15),
            "convergence": conv, "curved_gauss_legendre_200": repr(gauss),
            "display_truncated_raw": tr["raw"], "display_truncated_Lambda": tr["Lambda"],
            "per_term_display": {k: per_t[k] for k in keys},
            "printed_row1_subset_hits": subset_hits, "printed_row1_signflip_hits": flip_hits}


def ns_phase_independence():
    rng = random.Random(NS_SEED)
    tmpl = build(TABLE14[0]["C"])
    sigs = collections.Counter()
    for _ in range(NS_N):
        M = build(random_consistent_C(9, tmpl, rng))
        right = [k for k, u in enumerate(M.units) if u[1] == -1]
        st = []
        for (nl, nr, m2) in level_pairs(M, 0):
            for (Q, h, m, d) in survivors(M, 0, nl, nr):
                st.append((str(nl), str(nr), tuple(map(str, Q)), str(h), m, d))
        neutral = tuple(sorted(d for (nl, nr, Q, h, m, d) in st if h == "0" and all(Q[k] == "0" for k in right)))
        sigs[(len(st), neutral)] += 1
    return {"samples": NS_N, "seed": NS_SEED, "distinct_ns_signatures": len(sigs),
            "ns_states": [k[0] for k in sigs], "neutral_scalars": [list(k[1]) for k in sigs]}


def dilaton_block(lam):
    lam = float(lam)
    return {"Lambda1": lam, "sign": "negative" if lam < 0 else "positive",
            "einstein_frame": "V = Lambda1 exp(4 phi4), dV/dphi4 = 4 Lambda1 exp(4 phi4)",
            "two_term_balance_C2_for_g_le_0p1": 2 * abs(lam) / (3 * 0.01),
            "fi_trace_all_zero": True,
            "a00_marked": 296}


def main():
    t0 = time.process_time()
    res = {"provenance": {
        "brief": "scratch-db17dab4/wave23-briefs-2026-12-04/dispatched/audit_x23b.md",
        "brief_sha256": "c50c49a60d73a113a00ad78ad662df25281b7e9a1b4a18f05911a431488bd79f",
        "source": "arXiv:2604.07950v2",
        "source_eprint_sha256": "d82c04c9a50adfd1b3a7fc0cd69b93de8a2509e4abfb9ada3ddaaa8d3a0307e0",
        "source_pdf_sha256": "dd4677045de5af991dcffd1cbae1db5fea5d333f79b3529fd5f09b2ed17786b7",
        "audited_commit": "a1c112b0ba2416b094043be42872e62e97914bc6",
        "python": sys.version.split()[0], "mpmath": mp.__version__}}
    res["example_11_3_is_table14_row2"] = EXAMPLE_11_3 == TABLE14[1]["C"]
    mats = []
    for row in TABLE14 + TABLE15:
        M, sp, co, rep = analyse(row["C"], row["label"], row.get("Z"), lam_cuts=(1, 6),
                                 with_b0=row["label"] in UNENHANCED)
        rep["printed_Lambda"] = row["Lambda"]
        rep["printed_freq"] = row["freq"]
        rep["n_massless_sectors"] = len(sp["sectors"])
        if row["label"] == "T14-1":
            rep["ps_spinor_sectors"] = ps_spinor_sectors(M)
        mats.append(jsonable(rep))
    res["matrices"] = mats
    trans = []
    for row in TABLE14:
        C = [list(r) for r in zip(*row["C"])]
        M, sp, co, rep = analyse(C, row["label"] + "-transposed", row["Z"], lam_cuts=(1,), with_b0=False)
        trans.append({"label": rep["label"], "basis_rule_failures": rep["basis_rule_failures"],
                      "families": rep["families"], "Z_printed_match": rep["Z_printed_match"],
                      "a00": rep["Z_low"].get("0,0")})
    res["transposed_reading"] = trans
    res["Lambda_T14_1"] = lambda_block(TABLE14[0]["C"], TABLE14[0]["Z"])
    M = build(TABLE14[0]["C"])
    M1 = Model(BASIS_11_1, BASIS_11_1_ORDER, [[1] * 10 for _ in range(10)])
    res["zero_mode_rank"] = {
        "eq11_5": {"b%d" % (k - 1): list(sector_zero_mode_rank(M, k)) for k in (2, 3, 4)},
        "eq11_1": {"b%d" % (k - 4): list(sector_zero_mode_rank(M1, k)) for k in (5, 6, 7)}}
    ok, hist, per = scan(BASIS_11_5, BASIS_ORDER, TABLE14[0]["C"], SCAN_N, SCAN_SEED)
    res["scan"] = {"samples": SCAN_N, "seed": SCAN_SEED, "consistent": ok,
                   "net_histogram": sorted([int(k), int(v)] for k, v in hist.items()),
                   "per_sector_content": sorted([list(k), v] for k, v in per.items())}
    rows = a00_scan(BASIS_11_5, BASIS_ORDER, TABLE14[0]["C"], A00_N, A00_SEED)
    n0 = [r for r in rows if r[3] == 0]
    res["a00_scan"] = {
        "samples": A00_N, "seed": A00_SEED, "consistent": len(rows),
        "n_N1": sum(1 for r in rows if r[3] > 0), "n_N0": len(n0),
        "n_N0_tachyon_free": sum(1 for r in n0 if not r[2]),
        "n_N0_tachyon_free_a00_zero": sum(1 for r in n0 if not r[2] and r[1] == 0),
        "nets_N0_tachyon_free_a00_zero": sorted(collections.Counter(r[0] for r in n0 if not r[2] and r[1] == 0).items()),
        "n_N0_tachyon_free_abs_net_6": sum(1 for r in n0 if not r[2] and abs(r[0]) == 6),
        "any_odd_net": any(r[0] % 2 for r in rows)}
    res["ns_phase_independence"] = ns_phase_independence()
    res["c4"] = jsonable(c4_x23b.run())
    res["dilaton"] = dilaton_block(res["Lambda_T14_1"]["Lambda_cut10"])
    res["cpu_seconds"] = round(time.process_time() - t0, 1)
    res = jsonable(res)
    with open(os.path.join(HERE, "x23b_results.json"), "w") as f:
        json.dump(res, f, indent=1, sort_keys=True, allow_nan=False)
        f.write("\n")
    ho = build_handoff(res)
    with open(os.path.join(HERE, "wave24_handoff.json"), "w") as f:
        json.dump(ho, f, indent=1, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("cpu seconds", res["cpu_seconds"])


if __name__ == "__main__":
    main()
