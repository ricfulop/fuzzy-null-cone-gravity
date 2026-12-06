import shutil
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache():
    yield
    for d in list(ROOT.rglob("__pycache__")):
        if d.is_dir():
            shutil.rmtree(d, ignore_errors=True)
    for f in list(ROOT.rglob("*.pyc")):
        if f.is_file():
            f.unlink(missing_ok=True)
