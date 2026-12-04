"""SU(4) Ward-identity diagnostics on the Stage 1b pilot chains (diagnostic only, no verdict depends on them).

Same estimator as Stage 1a (common.ward): W1 = <S_B> + (3 Omega^2/128) <Tr phi^2> - 4.5 D and
W2 = Re<(4 S4 + 3 S3 + 2 S2 + t_m) e^{i theta}>/<cos> - 18 D, D = N^2 - 1 = 15, phase-reweighted, blocked
jackknife with block min(200, n/10) measurements. At Omega 4.2 that block is shorter than three per-walker
round-trip times (the same caveat as the pilot estimates), so the quoted errors there are likely underestimates.
Writes results/ward_pilot.json and logs its CPU to the ledger as '1b:ward_pilot'.
"""
from __future__ import annotations

import json
import os
import sys
import time

sys.dont_write_bytecode = True

import common as CM


def main():
    t0 = time.process_time()
    with open(os.path.join(CM.HERE, 'pilot.json')) as f:
        pl = json.load(f)
    burn = int(pl['burn_sweeps'])
    out = {'N': 4, 'burn_sweeps': burn, 'estimator': 'common.ward (as Stage 1a)', 'ladders': {}}
    for lad in ('P_A', 'P_C'):
        info = CM.ladder_info(lad)
        K, om = info['K'], info['omegas']
        out['ladders'][lad] = {'4.2': CM.ward(info, 0, burn, 4, om[0]), '8': CM.ward(info, K - 1, burn, 4, om[-1])}
    cpu = time.process_time() - t0
    out['cpu_seconds'] = cpu
    CM.write_json(os.path.join(CM.HERE, 'results', 'ward_pilot.json'), out)
    CM.ledger('1b:ward_pilot', cpu, 'results/ward_pilot.json')
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
