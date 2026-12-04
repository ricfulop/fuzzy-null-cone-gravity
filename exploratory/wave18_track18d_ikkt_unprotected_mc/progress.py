"""Error-only progress report for the extension rule (decision D27).

Prints, per sampler and Omega (SU(3) production chains that are complete), the number of chains,
measurements, CPU cost, tau_max and the relative errors of the symmetrized <Tr X3^2> and <Tr X10^2>.
It deliberately prints no targets, no gate z-scores and no A-B comparison.
"""
from __future__ import annotations

import json
import os

import numpy as np

import summarize as sm

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    with open(os.path.join(HERE, 'runs', 'manifest.json')) as fh:
        man = json.load(fh)
    groups = {}
    for r in man['runs']:
        if r['role'] != 'production' or r['N'] != 3:
            continue
        p = os.path.join(HERE, r['file'])
        if not os.path.exists(p):
            continue
        meta, rec = sm.load(p)
        if meta['nmeas_done'] != meta['nmeas_target']:
            continue
        groups.setdefault((r['sampler'], r['Omega']), []).append((meta, rec))
    for (samp, Om), lst in sorted(groups.items(), key=lambda kv: (-kv[0][1], kv[0][0])):
        recs = [x[1] for x in lst]
        est = sm.estimate(recs, Om, names=['TrX3sq_sym', 'TrX10sq_sym'])
        cpu = sum(x[0]['cpu_s'] for x in lst)
        rel = {k: est[k]['error'] / abs(est[k]['value']) for k in ('TrX3sq_sym', 'TrX10sq_sym')}
        flag = 'EXTEND' if max(rel.values()) > 0.02 else 'ok'
        print(f'{samp} Omega={Om:g} chains={len(lst)} n={est["_n_meas"]} cpu_h={cpu / 3600:.2f} '
              f'tau_max={est["_tau_max"]:.1f} block={est["_block"]}{"(capped)" if est["_block_capped"] else ""} '
              f'rel_err X3={rel["TrX3sq_sym"]:.4f} X10={rel["TrX10sq_sym"]:.4f} '
              f'proj_cpu_h_for_2pct={cpu / 3600 * (max(rel.values()) / 0.02) ** 2:.2f} {flag}')


if __name__ == '__main__':
    np.seterr(all='raise')
    main()
