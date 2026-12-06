"""One-loop (Gaussian + tadpole) traces around the irreducible fuzzy sphere for SU(3) and SU(4), using 18D's
oneloop.py unchanged (byte-identical copy, sha256 in sources.tsv), at Omega = 4.2 and 8.

Checks the closed forms used in Task 4 (build_results.py, Track23H.lean): X10 = c_N/Omega^2 with
c_3 = 536/35, c_4 = 7464/385, and X3 - X10 = (3 Omega/8)^2 N (N^2 - 1)/12 (the per-sector gate is classical).
Writes results/oneloop.json and logs its CPU in the ledger (label 4:oneloop).
"""
from __future__ import annotations

import json
import os
import sys

sys.dont_write_bytecode = True

import common as CM
import oneloop as OL

C_N = {3: 536 / 35, 4: 7464 / 385}


def main():
    c0 = CM.cpu()
    out = {}
    for N in (3, 4):
        for Om in (4.2, 8.0):
            r = OL.oneloop(N, Om)
            x3, x10 = r['TrX3sq']['total'], r['TrX10sq']['total']
            cl = (3 * Om / 8) ** 2 * N * (N * N - 1) / 12
            out[f'{N}@{Om:g}'] = {
                'X3': x3, 'X10': x10, 'X3_tadpole': r['TrX3sq']['tadpole'], 'X3_fluct': r['TrX3sq']['fluct'],
                'diff_X3_X10': r['diff_X3_X10'], 'classical': cl, 'X10_closed_form': C_N[N] / Om ** 2,
                'X10_rel_dev': abs(x10 - C_N[N] / Om ** 2) / (C_N[N] / Om ** 2),
                'diff_rel_dev': abs(r['diff_X3_X10'] - cl) / cl,
                'hess_min_eig': r['hess_min_eig'], 'gauge_rank': r['gauge_rank'], 'xmean_imag_max': r['xmean_imag_max'],
            }
    out['max_X10_rel_dev'] = max(v['X10_rel_dev'] for v in out.values() if isinstance(v, dict))
    out['max_diff_rel_dev'] = max(v['diff_rel_dev'] for v in out.values() if isinstance(v, dict) and 'diff_rel_dev' in v)
    out['cpu_seconds'] = CM.cpu() - c0
    CM.write_json(os.path.join(CM.HERE, 'results', 'oneloop.json'), out)
    CM.ledger('4:oneloop', out['cpu_seconds'], 'oneloop_su4')
    print(json.dumps(CM.clean(out), indent=1))


if __name__ == '__main__':
    main()
