"""Delete folder-local Python cache files after the test session."""
import os

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))


@pytest.fixture(scope="session", autouse=True)
def clean_python_caches():
    yield
    for root, dirs, files in os.walk(HERE, topdown=False):
        for fn in files:
            if fn.endswith(".pyc"):
                os.unlink(os.path.join(root, fn))
        if os.path.basename(root) == "__pycache__" and not os.listdir(root):
            os.rmdir(root)
