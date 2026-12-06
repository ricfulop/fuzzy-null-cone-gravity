# Restricted reader from d0aa3378eabb349b8297217608cb8682d1051bb6, mmns.py, via X24G src_read.py.
import gzip
import io
import pickle
from pathlib import Path

_ALLOWED = {
    ("builtins", "complex"), ("builtins", "slice"),
    ("numpy", "dtype"), ("numpy", "ndarray"),
    ("numpy._core.multiarray", "_reconstruct"), ("numpy._core.multiarray", "scalar"),
    ("numpy._core.numeric", "_frombuffer"),
    ("pandas.core.frame", "DataFrame"),
    ("pandas.core.internals.managers", "BlockManager"),
    ("pandas._libs.internals", "_unpickle_block"),
    ("pandas.core.indexes.base", "_new_Index"), ("pandas.core.indexes.base", "Index"),
    ("pandas.core.indexes.range", "RangeIndex"),
}


class _Restricted(pickle.Unpickler):
    def find_class(self, module, name):
        module = module.replace("numpy.core.", "numpy._core.")
        if (module, name) not in _ALLOWED:
            raise pickle.UnpicklingError(f"refused constructor {module}.{name}")
        return super().find_class(module, name)


def mmns_table(path):
    return _Restricted(io.BytesIO(gzip.decompress(Path(path).read_bytes()))).load()


def mmns_row(table, name):
    return table.loc[table["name"] == name].iloc[0]
