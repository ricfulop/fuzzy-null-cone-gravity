"""Regenerate or check the track's exact audit, numerical diagnostic and figures."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from geometry import report_geometry
from lvs import reduced_diagnostic
from make_figure import render
from quiver import local_checks
from verdict import DESIGN, grade
from verify_lean import verify_lean


ROOT = Path(__file__).resolve().parent
FROZEN = {
    "design_gate.json": "13b8f4677d74a211ac61c5272cb9407dee4e3bc5e362c46f2d8800f41dfd4133",
    "verdict.py": "72ea912d991a50f9c55876e1b0db3f52043536a7aca9b4007b430917c73c8bee",
    "test_gate.py": "350eef5e32fecc7fa61d2e94e77a1273665815a2fdd58a445d602f528f9de580",
}
OBSERVABLES = ("M_s", "M_KK", "m_3_2", "m_volume", "f_a", "m_a", "Delta_N_eff", "tau_p")
MATRIX_PIN = {
    "commit": "39abb3a6f2f3f3f3c8344b75a90c144048e48a0a",
    "design_gate_sha256": "fc02d1b13b16ce421238e4be30e71369c0a41eaf492120a357d6afb40935a587",
    "classifier_sha256": "9d4381cbd0d4a5c673e6f18b423dcc0d09a8edb9dad7d5b177210881ca80bc4d",
}


def result(lean):
    geometry = report_geometry()
    quiver = local_checks()
    diagnostic = reduced_diagnostic()
    for point in geometry["specialization"].values():
        assert point["rank"] == 1 and point["o7_jacobian_rank"] == 1
    assert quiver["cover_charge"][-1] == str(geometry["d3_cover_local_model_reported"])
    assert all(s["reduced_mass_squared_eigenvalues"].count("0") == 1 for s in diagnostic.values())
    checks = dict.fromkeys(DESIGN["required_checks"])
    checks["geometry_and_shrinkage"] = False
    checks["orientifold_and_d7"] = False
    checks["full_positive_physical_hessian"] = False
    exact_failures = ["geometry_and_shrinkage", "orientifold_and_d7",
                      "full_positive_physical_hessian"]
    verdict, allow_link4 = grade(checks, exact_failures)
    assert not allow_link4
    return {
        "candidate": "arXiv:2106.11964v2 Table 3, literal Eq. (4.11), larger Model I, SO(8) stack branch",
        "verdict": verdict,
        "checks": checks,
        "exact_failures": exact_failures,
        "geometry": geometry,
        "quiver": quiver,
        "reduced_lvs": diagnostic,
        "link4": {
            "status": "WITHHELD",
            "matrix_pin": MATRIX_PIN,
            "matrix_rows_scored": 0,
            "fabricated_proxy_spectrum_used": False,
            "observables": dict.fromkeys(OBSERVABLES),
        },
        "lean": lean,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    check = parser.parse_args().check
    for name, expected in FROZEN.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected, name
    document = result(verify_lean(ROOT))
    with TemporaryDirectory(dir=ROOT) as work:
        work = Path(work)
        (work / "results.json").write_text(json.dumps(document, indent=2, allow_nan=False) + "\n")
        render(work, document)
        for name in ("results.json", "summary.png", "summary.pdf"):
            payload = (work / name).read_bytes()
            assert bytes((111, 114, 120)) not in payload, name
            if check:
                assert (ROOT / name).read_bytes() == payload, name
            else:
                (ROOT / name).write_bytes(payload)
    print("3 frozen files, 3 deterministic outputs, "
          f"{document['lean']['theorems']} Lean theorems, "
          f"{len(document['lean']['mutations_rejected'])} failing Lean mutations")


if __name__ == "__main__":
    main()
