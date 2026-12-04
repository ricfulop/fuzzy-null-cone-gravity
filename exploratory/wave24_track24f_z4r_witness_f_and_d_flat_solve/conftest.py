"""Remove folder-local Python cache files after tests."""
from pathlib import Path
import pytest


@pytest.fixture(scope="session", autouse=True)
def clean_python_caches():
    yield
    root = Path(__file__).resolve().parent
    for file in root.rglob("*.pyc"):
        file.unlink()
    for directory in sorted(root.rglob("__pycache__"), key=lambda d:-len(d.parts)):
        directory.rmdir()
