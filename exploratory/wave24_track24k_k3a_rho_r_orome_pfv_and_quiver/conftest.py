from pathlib import Path
import pytest


@pytest.fixture(scope="session",autouse=True)
def purge_bytecode():
    yield
    root=Path(__file__).resolve().parent
    for path in root.rglob("*.pyc"):
        path.unlink()
    for path in sorted(root.rglob("__pycache__"),key=lambda p:len(p.parts),reverse=True):
        if not any(path.iterdir()):
            path.rmdir()
