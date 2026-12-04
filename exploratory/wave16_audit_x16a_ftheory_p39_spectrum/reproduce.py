"""Reproduce numerical artifacts from pinned, data-only input and local exact arithmetic."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

from flux import reconstruct

HERE = Path(__file__).resolve().parent
SOURCE = 'ddc1b73085242adaef76e4e8292da461108a4515'
BASE_COMMIT = '35f67a9beda43ede9f3e26620517ffbb4a975e1b'
FOLDER = 'exploratory/wave16_track16a_ftheory_p39_spectrum'


def seed_bytes():
    return subprocess.check_output(['git','show',f'{SOURCE}:{FOLDER}/data/instance_coefficients.json'],
                                   cwd=HERE)


def write(path, data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--geometry',action='store_true',help='Run exact Groebner probes over both finite fields.')
    parser.add_argument('--all-charts',action='store_true',help='Check all 126 fourfold charts per prime.')
    parser.add_argument('--output',type=Path,default=HERE)
    args = parser.parse_args()
    data = seed_bytes()
    write(args.output/'flux_result.json',{'track_commit':SOURCE,'seed_sha256':hashlib.sha256(data).hexdigest(),
                                         **reconstruct()})
    if args.geometry:
        from geometry import cox_dimensions, normalization_maps, probe
        seed = json.loads(data)
        result = {'source':SOURCE,'cox':cox_dimensions(seed),'normalization_maps':normalization_maps()}
        for prime in (32003,1000003):
            result[str(prime)] = probe(seed,prime,args.all_charts)
            write(args.output/'geometry_result.json',result)
            print(f'Completed characteristic {prime}',flush=True)


if __name__=='__main__':
    main()
