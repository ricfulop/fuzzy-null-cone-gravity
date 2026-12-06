"""Rerun producer self-check entry points in a disposable pinned archive.

This is a black-box replay, separate from the independent candidate sampler
and raw-chain recomputation. No producer modules join either audit process.
"""
from pathlib import Path
import json
import re
import resource
import struct
import subprocess
import sys
import tempfile

from jobs import wait_for_load
from recompute import HERE, archive, dump


def run(cwd, args):
    wait_for_load()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    out = subprocess.run(args, cwd=cwd, capture_output=True, text=True)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = after.ru_utime-before.ru_utime+after.ru_stime-before.ru_stime
    return {'exit': out.returncode, 'cpu_seconds': cpu,
            'stdout': (out.stdout + out.stderr).replace(str(cwd), '<pinned producer archive>')}


def main():
    with tempfile.TemporaryDirectory(prefix='.producer_', dir=HERE) as path:
        path = Path(path)
        for name, data in archive().items():
            file = path/name
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_bytes(data)
        python = [sys.executable, '-B']
        pytest = run(path, python + ['-m', 'pytest', '-p', 'no:cacheprovider', '-W', 'error', '-v', 'test_track23h.py'])
        lean = run(path, python + ['lean_checks.py'])
        lean_results = json.loads((path/'results/lean_checks.json').read_text())
        check = run(path, python + ['reproduce.py', 'check'])
        kernels = run(path, python + ['kernel_checks.py'])
        kernel_results = json.loads((path/'results/kernel_checks.json').read_text())
        n4 = [r for r in kernel_results['cases'] if r['N'] == 4]
        maxima = {key: max(row[key] for row in n4) for key in kernel_results['max']}
        fonts, png_dpi = {}, {}
        for name in sorted((path/'figures').glob('*.pdf')):
            font = run(path, ['/opt/homebrew/bin/pdffonts', str(name)])
            fonts[name.name] = sorted({s.split()[0].split('+')[-1] for s in font['stdout'].splitlines()[2:] if s.strip()})
            assert font['exit'] == 0 and fonts[name.name]
            png = name.with_suffix('.png')
            data = png.read_bytes()
            start = data.index(b'pHYs') + 4
            assert struct.unpack('!IIB', data[start:start+9]) == (11811, 11811, 1)
            png_dpi[png.name] = 300
        # Match report and test counts against the actual command outputs.
        counts = {word: int(re.findall(rf'(\d+) {word}\b', pytest['stdout'])[-1])
                  if re.findall(rf'(\d+) {word}\b', pytest['stdout']) else 0
                  for word in ('passed', 'failed', 'skipped', 'warnings')}
        dump('producer_replay.json', {'pytest': counts, 'lean': lean_results, 'n4_max': maxima,
                                     'n4_cases': len(n4), 'fonts': fonts, 'png_dpi': png_dpi,
                                     'commands': {'pytest': pytest, 'lean': lean, 'check': check, 'kernels': kernels}})


if __name__ == '__main__':
    wait_for_load()
    main()
