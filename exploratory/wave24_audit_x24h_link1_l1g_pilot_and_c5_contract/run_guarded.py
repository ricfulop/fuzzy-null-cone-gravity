"""Run one command through the audit load guard: `python run_guarded.py <cmd...>`."""

import json
import sys

from common import HERE
from guard import run_job

if __name__ == '__main__':
    proc, entry = run_job(' '.join(sys.argv[1:])[:80], sys.argv[1:], HERE)
    sys.stdout.write(proc.stdout.decode()[-4000:])
    sys.stderr.write(proc.stderr.decode()[-4000:])
    print(json.dumps(entry))
    sys.exit(proc.returncode)
