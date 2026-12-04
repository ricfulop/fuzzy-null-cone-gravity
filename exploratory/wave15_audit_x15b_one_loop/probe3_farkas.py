"""Probe 3: Farkas deficits at q0 = 1e-4, Track 15B separators on the audit rebuild, cap-power and
contact-basis sensitivity, and export of the audit's own Lean certificate data.

Parts (select on the command line):
  deficits   own LP + exact deficit (plain and 1e-9 ball), R in {8, 10}, refinements 1x/4x/8x,
             Gate 2 spin rule, both modes; side by side with 15B's certificates.json values.
  sep15b     15B's exact separators contracted with the audit rebuild (same refinement).
  cap3       cap power x^-3 (the audit's unitarity normalisation) versus Gate 2's x^-4.
  general    bare system with the 9-direction general contact basis (extras s1..s4, s2tu).
  lean       data for AuditX15B.lean: diamond-regulated complete-spin system, R = 8,
             q0 = 1e-4, E = 0.01, cut-matched, 1x masses, every J with 2J/sqrt(x) <= b_D.
"""

from __future__ import annotations

import hashlib
import json
import sys
from fractions import Fraction as F
from math import ceil, gcd
from pathlib import Path

import numpy as np

import exact as ex
import ircore as ic
import pipeline as pl

HERE = Path(__file__).resolve().parent
CERTS_15B = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                 "wave15-track15b-ir-matched-1loop-graviton-2026-12-02/certificates.json")
KEY_MODE = {"cut_matched": "Cutmatched", "none": "None"}


def deficits():
    certs = json.loads(CERTS_15B.read_text())
    out = []
    for r in (8, 10):
        for factor in (1, 4, 8):
            B = ic.build(r=r, q0=1e-4, E=0.01, factor=factor)
            for mode in ("cut_matched", "none"):
                y, far = pl.farkas(B, mode)
                key = f"r{r}q1x{factor}{KEY_MODE[mode]}"
                row = dict(R=r, refinement=factor, mode=mode, exact_deficit=far.get("exact_deficit"),
                           robust_deficit=far.get("robust_deficit"), rows=far.get("rows"),
                           adverse=far.get("adverse_rays"), worst_ray=far.get("worst_ray"),
                           deficit_15b=certs.get(key, {}).get("deficit"))
                out.append(row)
                print(row, flush=True)
    return out


def sep15b():
    certs = json.loads(CERTS_15B.read_text())
    out = []
    for r in (8, 10):
        for factor in (1, 4, 8):
            B = ic.build(r=r, q0=1e-4, E=0.01, factor=factor)
            for mode in ("cut_matched", "none"):
                key = f"r{r}q1x{factor}{KEY_MODE[mode]}"
                y = [F(v) for v in certs[key]["y"]]
                l1 = sum(abs(v) for v in y)
                y = [v / l1 for v in y]
                rr, caps, imp, meta, b, C = pl.restricted_system(B, mode)
                annihil = [float(ex.exact_dot(C[:, j], y)) for j in range(C.shape[1])]
                plain = ex.exact_deficit(rr, caps, b, y, ball=F(0))
                robust = ex.exact_deficit(rr, caps, b, y, ball=pl.BALL)
                row = dict(key=key, contact_residuals_on_rebuild=annihil,
                           deficit_on_rebuild=float(plain["deficit"]),
                           robust_deficit_on_rebuild=float(robust["deficit"]),
                           deficit_15b=certs[key]["deficit"])
                out.append(row)
                print(row, flush=True)
    return out


def cap3():
    out = []
    cases = [("gate2_rule", 8, None, None), ("gate2_rule", 4, None, None),
             ("complete_diamond", 4, 600, 200), ("complete_diamond", 4, 600, 100)]
    for label, factor, jmax, cut in cases:
        for power in (4, 3):
            B = ic.build(r=8, q0=1e-4, E=0.01, factor=factor, cap_power=power,
                         spins=None if jmax is None else ic.complete_spins(jmax), cut=cut)
            _, rec = pl.verdict(B, "cut_matched", do_phase=False)
            far = rec["farkas"]
            row = dict(system=label, refinement=factor, b_D=cut, cap_power=power, verdict=rec["verdict"],
                       exact_deficit=far.get("exact_deficit"), robust_deficit=far.get("robust_deficit"),
                       worst_ray=far.get("worst_ray"),
                       witness_wave_norm=rec.get("witness", {}).get("check", {}).get("wave_norm"))
            out.append(row)
            print(row, flush=True)
    return out


def general():
    out = []
    for factor in (4, 8):
        for q0 in (1e-4, 4e-4):
            B = ic.build(r=8, q0=q0, E=0.01, factor=factor, extra=tuple(ic.GENERAL_EXTRA))
            for extra in (False, True):
                _, rec = pl.verdict(B, "none", extra=extra, do_phase=False)
                far = rec["farkas"]
                row = dict(refinement=factor, q0=q0, mode="none", general_basis=extra, verdict=rec["verdict"],
                           exact_deficit=far.get("exact_deficit"), robust_deficit=far.get("robust_deficit"),
                           contacts=int(4 + (5 if extra else 0)))
                out.append(row)
                print(row, flush=True)
    return out


# ----------------------------------------------------------------------------
# Lean export
# ----------------------------------------------------------------------------

S_ROW = 10 ** 10      # rows and RHS rounded to nearest at this scale
S_CAP = 10 ** 9       # caps rounded up at this scale
BALL_UNITS = 11       # 1e-9 absolute ball at S_ROW (10 units) plus rounding (1/2), rounded up


def lean_data(factor=1, cut=100.0, jmax=600, q0=1e-4, E=0.01, mode="cut_matched"):
    B = ic.build(r=8, q0=q0, E=E, factor=factor, spins=ic.complete_spins(jmax), cut=cut)
    rr, caps, imp, meta, b, C = pl.restricted_system(B, mode)
    yf, info = __import__("solver").farkas_lp(rr, caps, b, C)
    y = ex.exact_separator(yf, C)
    den = 1
    for v in y:
        den = den * v.denominator // gcd(den, v.denominator)
    Y = [int(v * den) for v in y]
    # contact columns as exact dyadic integers on a common 2^K grid
    exps = [ex.dyadic(c)[1] for c in C.ravel() if c != 0.0]
    K = max(0, -min(exps))
    Cint = [[int(ex.to_frac(C[i, j]) * (1 << K)) for i in range(C.shape[0])] for j in range(C.shape[1])]
    assert all(sum(Y[i] * col[i] for i in range(len(Y))) == 0 for col in Cint)
    A = np.rint(rr * S_ROW).astype(object)
    Aint = [[int(v) for v in row] for row in A]
    Bint = [int(round(v * S_ROW)) for v in b]
    capint = [int(ceil(c * S_CAP)) for c in caps]
    absY = sum(abs(v) for v in Y)
    budget = 0
    adverse = 0
    for row, cap in zip(Aint, capint):
        m = sum(yv * av for yv, av in zip(Y, row)) - BALL_UNITS * absY
        if m < 0:
            budget += cap * m
            adverse += 1
    lhs = S_CAP * (sum(yv * bv for yv, bv in zip(Y, Bint)) + BALL_UNITS * absY)
    ok = lhs < budget
    # deficit in natural units (|y|_1 normalised): (budget - lhs) / (S_CAP * S_ROW * absY)
    margin = F(budget - lhs, S_CAP * S_ROW * absY)
    plain = ex.exact_deficit(rr, caps, b, y, ball=F(0))
    data = dict(R=8, q0=q0, E=E, refinement=factor, b_D=cut, jmax=jmax, mode=mode, rays=len(Aint), K=K,
                S_ROW=S_ROW, S_CAP=S_CAP, ball_units=BALL_UNITS, Y=[str(v) for v in Y], Cint=[[str(v) for v in c]
                                                                                          for c in Cint],
                B=[str(v) for v in Bint], A=[[str(v) for v in row] for row in Aint], cap=[str(v) for v in capint],
                integer_certificate_holds=ok, lean_margin=float(margin), adverse_in_lean=adverse,
                exact_deficit_float_data=float(plain["deficit"]))
    blob = json.dumps(data, sort_keys=True).encode()
    data["sha256"] = hashlib.sha256(blob).hexdigest()
    print({k: v for k, v in data.items() if k not in ("Y", "Cint", "B", "A", "cap")}, flush=True)
    return data


def main():
    what = sys.argv[1:] or ["deficits", "sep15b", "cap3", "general", "lean"]
    for key, fn in (("deficits", deficits), ("sep15b", sep15b), ("cap3", cap3), ("general", general)):
        if key in what:
            path = HERE / "results" / f"probe3_{key}.json"
            path.parent.mkdir(exist_ok=True)
            path.write_text(json.dumps(fn(), indent=1, allow_nan=False) + "\n")
    if "lean" in what:
        data = lean_data()
        (HERE / "lean").mkdir(exist_ok=True)
        (HERE / "lean" / "cert_data.json").write_text(json.dumps(data, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
