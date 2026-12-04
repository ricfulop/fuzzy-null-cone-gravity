from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def clean_tracked_folder_bytecode():
    yield
    here = Path(__file__).resolve().parent
    for file in here.rglob("*.pyc"):
        file.unlink()
    for directory in sorted(here.rglob("__pycache__"), key=lambda path: -len(path.parts)):
        directory.rmdir()
