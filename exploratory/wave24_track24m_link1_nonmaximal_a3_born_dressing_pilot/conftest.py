"""Keep the standalone track free of Python caches."""
from pathlib import Path
import pytest


@pytest.fixture(scope="session", autouse=True)
def clean_python_cache():
    yield
    root = Path(__file__).resolve().parent
    for path in root.rglob("*.pyc"):
        path.unlink()
    for path in root.rglob("__pycache__"):
        path.rmdir()
