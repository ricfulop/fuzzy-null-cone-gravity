"""Small CPU replay of archived Spark anchors plus resolution diagnostics."""
import json
from pathlib import Path

import numpy as np

import eikonal as E
import eft
import horizon
from harvest import encode

HERE = Path(__file__).resolve().parent


def delays(alpha, mass, order, spectral, h=1e-4):
    e = mass*np.sqrt(alpha)
    ratios = E.impact_ladder()
    b = E.radius(e)*ratios
    lo, center, hi = [E.phases(alpha*f*f, mass, b, order=order, spectral_order=spectral)
                      for f in (1-h, 1., 1+h)]
    left, right = (center.real-lo.real)/(e*h), (hi.real-center.real)/(e*h)
    values = E.margin((left+right)/2)
    index, mode = np.unravel_index(np.argmin(values), values.shape)
    return dict(alpha=alpha, mass=mass, b_over_rs=ratios[index], mode=int(mode), order=order,
                spectral_order=spectral, fd_step=h, minimum=float(values[index,mode]),
                one_sided_slope_gap=float(np.max(np.abs(left-right)/
                     np.maximum(1, np.maximum(np.abs(left),np.abs(right))))))


def close_archives(report, phase, p3d, live):
    for test in report["resolution"]:
        if test["order"] == 128 and test["fd_step"] == 1e-4:
            row = next(r for r in phase["rows"]
                       if r[0] == test["alpha"] and np.isclose(r[1],test["mass"],rtol=1e-14,atol=0))
            np.testing.assert_allclose(test["minimum"], min(row[6]), atol=2e-8, rtol=2e-8)
    archived = next(r for r in p3d["compression"] if r["area"] == 2**21)
    np.testing.assert_allclose(report["horizon"]["single_ir"], archived["single_ir"],
                               atol=2e-13, rtol=1e-4)
    np.testing.assert_allclose(report["horizon"]["entropy"], p3d["counting"][-1]["entropy"],
                               atol=1e-8, rtol=1e-12)
    for o, a in zip(report["eft"],live["rungs"]):
        assert o["mass_gev"] == a["mass_gev"]
        for unit, r in o["units"].items():
            assert r["status"] == a["units"][unit]["status"]
            np.testing.assert_allclose(r["min_margin"], a["units"][unit]["min_margin"], rtol=1e-12)
    np.testing.assert_allclose(report["spin_anchor"]["born_min"], phase["spin_anchor"]["born_min"], atol=1e-19)
    np.testing.assert_allclose(report["spin_anchor"]["phase_matching_error"],
                               phase["spin_anchor"]["phase_matching_error"], rtol=1e-8)


def run():
    large = 20/np.sqrt(1000)
    resolution = [delays(alpha, mass, q, s)
                  for alpha, mass in ((1., E.SPECIES), (1., large), (1000., large))
                  for q,s in ((128,16),(256,32),(384,48))]
    resolution += [delays(1., E.SPECIES, 384, 48, h) for h in (2e-4, 5e-5, 2.5e-5)]
    p3d, _ = horizon.single_row(2**21)
    p3d_norm = max(d["ir"] for r in p3d.values() for d in r["pairs"].values())
    cell_area = 8*np.pi/E.SPECIES**2
    result = dict(resolution=resolution, spin_anchor=E.spin_anchor(), eft=eft.run()["rungs"],
                  horizon=dict(single_ir=p3d_norm, entropy=horizon.entropy(2**26,cell_area)["entropy"]))
    payloads = [json.loads((HERE/"results"/f"{name}.json").read_text()) for name in ("eikonal","horizon","eft")]
    close_archives(result, *payloads)
    return result


if __name__ == "__main__":
    print(encode(run()).decode(), end="")
