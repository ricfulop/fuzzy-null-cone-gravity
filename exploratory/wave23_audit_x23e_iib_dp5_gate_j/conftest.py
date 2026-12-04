"""Session teardown: delete this folder's bytecode (files one at a time, then empty directories)."""
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_after_session():
    yield
    for path in sorted(HERE.rglob("*.pyc")):
        path.unlink()
    for folder in sorted(HERE.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        if not any(folder.iterdir()):
            folder.rmdir()
