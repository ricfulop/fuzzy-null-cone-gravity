"""Quick local sanity tests for the independent IKKT dense kernel benchmark (N=2,3)."""
from __future__ import annotations

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import spark_pfaffian_bench as spb  # noqa: E402


def test_independent_kernel_n2_n3_identities():
    for n in (2, 3):
        v = spb.verify_kernel_identities(n, seed=2501)
        assert v["gen_ortho_err"] < 1e-13
        assert v["gamma_sym_err"] == 0.0
        assert v["clifford9_err"] == 0.0
        assert v["skew_err"] < 1e-14
        assert v["pf_det_rel_err"] < 1e-12
        assert v["radial_ward_rel_err"] < 1e-12
        assert v["max_grad_rel_err"] < 1e-7
