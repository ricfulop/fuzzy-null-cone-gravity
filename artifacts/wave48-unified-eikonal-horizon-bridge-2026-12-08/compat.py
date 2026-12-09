"""Enable the fixed B kernel and numerical principal series with no mpmath install."""
from functools import lru_cache
from importlib.util import find_spec, spec_from_file_location
from pathlib import Path
import sys
from types import ModuleType

HERE = Path(__file__).resolve().parent.parent


def optional_mpmath():
    if find_spec("mpmath") is not None:
        return
    # The Principal3D numeric hot path uses no arbitrary-precision operation.
    # Only the fixed Wave 47 box removable-point series needs a fallback.
    paths = {
        "common": HERE/"wave45_principal3d_unitary_uq_so31"/"common.py",
        "kernels": HERE/"wave47_fermionscat_r2_clean_sm48_w261r2"/"kernels.py",
    }
    for name, path in paths.items():
        module = ModuleType(name)
        module.__file__ = str(path)
        module.__spec__ = spec_from_file_location(name, path)
        source = path.read_text().replace("import mpmath as mp", "")
        exec(compile(source, str(path), "exec"), module.__dict__)
        sys.modules[name] = module

    @lru_cache
    def fixed_series(a, m):
        if (a, m) != (4e-12, 1.0):
            raise ValueError("This fallback implements only the pinned W47 B kernel")
        # Binary64 values of the six 55-digit W47 box Taylor coefficients.
        return [24.631021116041072, 24.131021116095333, 23.797687782815597,
                23.547687782868692, 23.347687782921387, 23.181021116307083]
    sys.modules["kernels"].box_series = fixed_series
