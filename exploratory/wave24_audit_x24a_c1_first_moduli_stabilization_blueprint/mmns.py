"""Re-evaluate the public aule data with a pinned, restricted record reader."""

import gzip
import hashlib
import io
import json
import math
import pickle
import sys
from itertools import product
from pathlib import Path

MP = 2.435e18
EXPECTED = "2c1e8871bbcc6c2636599060b4ab11c1082b58a88d75db74633f1ea2c6632b84"
# Exact global names needed for the pinned dataframe serialization.
GLOBALS = {
    "builtins": {"complex", "slice"},
    "numpy": {"dtype", "ndarray"},
    "numpy._core.multiarray": {"_reconstruct", "scalar"},
    "numpy._core.numeric": {"_frombuffer"},
    "pandas.core.frame": {"DataFrame"},
    "pandas.core.internals.managers": {"BlockManager"},
    "pandas._libs.internals": {"_unpickle_block"},
    "pandas.core.indexes.base": {"_new_Index", "Index"},
    "pandas.core.indexes.range": {"RangeIndex"},
}


class DataFrameReader(pickle.Unpickler):
    def find_class(self, module, name):
        module = module.replace("numpy.core.", "numpy._core.")
        if name not in GLOBALS.get(module, set()):
            raise pickle.UnpicklingError(f"Unexpected record type {module}.{name}")
        return super().find_class(module, name)


def window(v, gs, omega):
    return [4*v*omega * (m/MP) / math.sqrt(gs) for m in (1e10, 1e12)]


def extract(path):
    contents = Path(path).read_bytes()
    if hashlib.sha256(contents).hexdigest() != EXPECTED:
        raise ValueError("public data checksum mismatch")
    table = DataFrameReader(io.BytesIO(gzip.decompress(contents))).load()
    match = table.loc[table["name"] == "aule"]
    assert len(match) == 1
    aule = match.iloc[0]
    g = float(aule["gs"])
    g_ads = float(aule["SUSY gs"])
    m = int(aule["M vector"][0])
    ve_ads = float(aule["corrected CY volume AdS"].iloc[0])
    ve_ds = float(aule["corrected CY volume dS"].iloc[0])
    v_ads = float(aule["V AdS"])
    w_ads = abs(complex(aule["SUSY W0"]))
    m_ads = math.sqrt(-v_ads/3)
    omega = math.sqrt(g_ads)*w_ads/(4*ve_ads*m_ads)
    flux = -sum(int(x)*int(y) for x, y in zip(aule["M vector"], aule["K vector"]))
    return {"cover_flux": flux, "cover_curvature": 100, "net_mobile": (100-flux)//2,
            "gs": g, "gs_ads": g_ads, "gsM": g*m, "sqrt_gs_M": math.sqrt(g)*m,
            "W0_ds": float(abs(aule["W0"])), "W0_ads": w_ads, "VE_ads": ve_ads,
            "VE_ds": ve_ds, "omega2_inferred_from_ads_energy": omega**2,
            "m32_ads": MP*m_ads, "window_ads": window(ve_ads, g_ads, omega),
            "bulk_warping_ds": 100*g/(ve_ds*g**1.5)**(2/3),
            "grid": [[v, gs, om2, *window(v, gs, math.sqrt(om2))]
                     for v, gs, om2 in product((1e3, 1e4, 1e5, 1e6), (.01, .04, .1, .3), (1, 40))]}


if __name__ == "__main__":
    print(json.dumps(extract(sys.argv[1]), allow_nan=False, indent=2))
