"""Session teardown: remove any bytecode this folder gained during the test run."""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent


def pytest_sessionfinish(session, exitstatus):
    for pyc in sorted(HERE.rglob("*.pyc")):
        pyc.unlink()
    for cache in sorted(HERE.rglob("__pycache__"), reverse=True):
        if cache.is_dir() and not any(cache.iterdir()):
            cache.rmdir()
