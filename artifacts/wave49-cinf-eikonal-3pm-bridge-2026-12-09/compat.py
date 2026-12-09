"""Enable pinned W47/W48 read-only modules on Spark without mpmath."""
from functools import lru_cache
from importlib.util import find_spec, spec_from_file_location
from pathlib import Path
import sys
from types import ModuleType

HERE = Path(__file__).resolve().parent
EXPLORATORY = HERE.parents[1] / "exploratory"
W47_DIR = EXPLORATORY / "wave47_fermionscat_r2_clean_sm48_w261r2"
W48_INPUTS = EXPLORATORY / "wave48_unified_eikonal_horizon_bridge" / "inputs"


def setup_paths():
    desired = [str(HERE), str(W48_INPUTS), str(W47_DIR)]
    for entry in desired:
        while entry in sys.path:
            sys.path.remove(entry)
    sys.path[:0] = desired


def ensure_kernels_compat():
    setup_paths()
    if find_spec("mpmath") is not None:
        return
    if "kernels" in sys.modules:
        return
    path = W47_DIR / "kernels.py"
    module = ModuleType("kernels")
    module.__file__ = str(path)
    module.__spec__ = spec_from_file_location("kernels", path)
    source = path.read_text().replace("import mpmath as mp", "")
    exec(compile(source, str(path), "exec"), module.__dict__)

    @lru_cache
    def fixed_series(a, m):
        if (a, m) != (4e-12, 1.0):
            raise ValueError("Fallback implements only the pinned W47 box kernel (4e-12, 1.0)")
        return [
            24.631021116041072,
            24.131021116095333,
            23.797687782815597,
            23.547687782868692,
            23.347687782921387,
            23.181021116307083,
        ]

    module.box_series = fixed_series
    sys.modules["kernels"] = module
