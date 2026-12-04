import os
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
FOLDER = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_after_session():
    yield
    for root, dirs, files in os.walk(FOLDER, topdown=False):
        for name in files:
            if name.endswith(".pyc"):
                os.remove(os.path.join(root, name))
        if os.path.basename(root) == "__pycache__":
            os.rmdir(root)
