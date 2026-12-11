"""Stream checksummed public CPL chains and retain only weighted moments."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess

import numpy as np

ROOT = Path(__file__).resolve().parent
RELEASE = "https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/"


def run():
    index = (ROOT/"inputs/cpl/chain-index.txt").read_text().splitlines()
    def read(item):
        digest, name = item.split()
        content = subprocess.check_output(["curl","-fsSL","--retry","2","--max-time","45",RELEASE+name])
        assert sha256(content).hexdigest() == digest
        stream = io.BytesIO(content)
        fields = stream.readline().decode().removeprefix("#").split()
        points = np.loadtxt(stream,usecols=[0,fields.index("w"),fields.index("wa")])
        return name.split("desi-bao-all_")[1].split("_")[0], points
    blocks = {}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for name, points in pool.map(read,index):
            blocks.setdefault(name,[]).append(points)
    out = {}
    for name, arrays in blocks.items():
        assert len(arrays) == 4
        rows = np.concatenate(arrays)
        weights = rows[:,0]
        mean = np.average(rows[:,1:],axis=0,weights=weights)
        centered = rows[:,1:]-mean
        cov = (centered.T*weights)@centered/weights.sum()
        out[name] = {"mean":mean.tolist(),"cov":cov.tolist(),"rows":len(rows),
                     "sum_weights":float(weights.sum()),"chains":len(arrays)}
    return out


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
