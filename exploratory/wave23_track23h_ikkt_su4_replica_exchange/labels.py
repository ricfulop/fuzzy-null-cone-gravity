"""Gradient-flow basin labels for the stored configurations of one ladder phase (resumable per chunk file).

python labels.py RUN_DIR PHASE [LEDGER]   ->   RUN_DIR/labels_<PHASE>_cNNN.json, one per chunk file

Each output holds, for every stored-configuration time of that chunk, the K slot labels (basins.flow_label),
and the CPU seconds used. Configurations of ladder 2 (kind C) are converted to sampler-A coordinates through
N x N matrices first. Already labelled chunks are skipped.
"""
from __future__ import annotations

import glob
import json
import os
import resource
import sys
import time

sys.dont_write_bytecode = True
for _k, _v in (('OMP_NUM_THREADS', '2'), ('OPENBLAS_NUM_THREADS', '2'), ('MKL_NUM_THREADS', '2')):
    os.environ.setdefault(_k, _v)

import numpy as np

import basins


def cpu():
    r = resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime + r.ru_stime


def label_file(fn):
    with np.load(fn) as z:
        meta = json.loads(str(z['meta']))
        cX = z['c_X']
        cs = z['c_sweep']
    N, om, kind = meta['N'], meta['omegas'], meta['kind']
    labs = []
    for i in range(cX.shape[0]):
        row = []
        for k in range(cX.shape[1]):
            while os.getloadavg()[0] > 16.0:
                time.sleep(30)
            X = basins.to_a_coords(kind, N, om[k], cX[i, k].astype(float))
            row.append(basins.flow_label(N, om[k], X))
        labs.append(row)
    return {'chunk_file': os.path.basename(fn), 'c_sweep': [int(x) for x in cs], 'labels': labs}


def main(argv):
    run_dir, phase = argv[1], argv[2]
    ledger = argv[3] if len(argv) > 3 else None
    tag = argv[4] if len(argv) > 4 else 'labels:' + os.path.basename(run_dir)
    for fn in sorted(glob.glob(os.path.join(run_dir, f'{phase}_c*.npz'))):
        out = os.path.join(run_dir, 'labels_' + os.path.basename(fn).replace('.npz', '.json'))
        if os.path.exists(out):
            continue
        c0 = cpu()
        res = label_file(fn)
        res['cpu_seconds'] = cpu() - c0
        tmp = out + '.tmp'
        with open(tmp, 'w') as f:
            json.dump(res, f, allow_nan=False)
        os.replace(tmp, out)
        if ledger:
            with open(ledger, 'a') as f:
                f.write(json.dumps({'file': os.path.basename(out), 'cpu': round(res['cpu_seconds'], 1),
                                    'label': tag}) + '\n')


if __name__ == '__main__':
    main(sys.argv)
