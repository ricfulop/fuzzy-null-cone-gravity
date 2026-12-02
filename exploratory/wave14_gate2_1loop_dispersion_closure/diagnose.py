"""Premise ablations for the finite-transfer one-loop matching equations."""

import argparse
import json
from pathlib import Path
from functools import lru_cache

import numpy as np

from dispersion import moments
from grid import Grid, contact, heavy, local, setup
from sdp import solve
from spectral import SPECTRA

HERE = Path(__file__).resolve().parent
LAM = .02173661619638152
TERMS = ("soft", "gr_remainder", "matter", "one_minus_rational")


def eliminate(nn, psd, source, free, row_mask):
    """Exact algebraic elimination of unconstrained Wilson coefficients in row space.

    Elimination uses a complete QR with no SVD cutoff. The original constraints
    are equivalent to their projection and the recovery of the free couplings.
    """
    dim = len(source)
    eye = np.eye(dim)[row_mask]
    if not free:
        return nn @ eye.T, psd @ eye.T, eye @ source, eye
    a = eye @ np.column_stack(free)
    if len(a) <= len(free) or np.linalg.matrix_rank(a) != len(free):
        raise ValueError("Free Wilson directions are dependent on the chosen rows")
    left, _ = np.linalg.qr(a, mode="complete")
    transform = left[:, len(free):].T @ eye
    return nn @ transform.T, psd @ transform.T, transform @ source, transform


def run(grid, cases):
    system = setup(grid)
    nn, psd, cap_scalar, cap_block, counts = heavy(grid, system)
    q = system["p"]**2
    pole = local(system, 1/q, 0*q, 0*q, 0*q)
    columns = {k: contact(system, k) for k in ("g0", "g2", "g3", "g4")}
    @lru_cache(maxsize=None)
    def arc(theory, lam, resolution, order):
        return moments(system, lam, SPECTRA[theory], resolution, order=order)

    cells = []
    for name, theory, lam, omit, free_keys, pin, mask, resolution, capped in cases:
        arcs = arc(theory, lam, resolution, 64)
        arcs_check = arc(theory, lam, resolution, 80)
        shift = sum(v for k,v in arcs.items() if k not in omit)
        source = pole + shift + sum(value*columns[k] for k,value in pin.items())
        free = [columns[k] for k in free_keys]
        mask = np.asarray(mask)
        an, ap, b, transform = eliminate(nn, psd, source, free, mask)
        try:
            result, y, _ = solve(an, ap, b, np.r_[cap_scalar,cap_block]/lam if capped else None)
        except ValueError as exc:
            print(name, exc, flush=True)
            continue
        yhat = y @ transform
        normal = np.linalg.norm(yhat, 1)
        if normal:
            yhat /= normal
        p, q, r = psd.transpose(1, 0, 2) @ yhat
        result.update(name=name, theory=theory, coupling=lam, omitted=omit, free=free_keys, pinned=pin,
                      rows=mask.tolist(), e_over_gap=resolution, capped=capped,
                      arc_difference=float(max(np.max(np.abs(arcs[k]-arcs_check[k])) for k in arcs)),
                      signed_rhs=float(yhat@source), min_dual_scalar=float(np.min(nn@yhat)),
                      min_dual_psd=float(np.min((p+q-np.hypot(p-q,r))/2)),
                      dual_terms={k:float(yhat@v) for k,v in dict(pole=pole, **arcs).items()},
                      projected_dim=len(b))
        print(grid.refinement, name, result["status"], f'{result["phase1"]:.4g}',
              f'{result["equality_error"]:.3g}', f'{result["signed_rhs"]:.4g}',
              f'{result["min_dual_psd"]:.2g}', flush=True)
        cells.append(result)
    return dict(grid=grid.__dict__, counts=counts, scalar=len(nn), psd=len(psd), cases=cells)


def cases(grid, quick=False):
    all_rows = np.arange(4*(grid.r+1)+2)
    def case(name, omit=(), free=("g0","g2"), pin=None, theory="SM", lam=LAM,
             mask=all_rows, resolution=.01, capped=True):
        return name, theory, lam, omit, free, pin or {}, mask, resolution, capped
    result = [case("tree", TERMS), case("matched"), case("higher_contact", free=("g0","g2","g3","g4")),
              case("without_soft", ("soft",)), case("without_rational", ("one_minus_rational",)),
              case("soft_only", tuple(k for k in TERMS if k != "soft"))]
    if quick:
        return result
    result += [case("smeared_log_g0_only", TERMS, pin={"g0":.22961817681951452}),
               case("resolution_0p03", resolution=.03), case("resolution_0p1", resolution=.1),
               case("pure_GR", theory="GR"), case("MSSM", theory="MSSM"),
               case("MSSM_SUGRA", theory="MSSM_SUGRA"),
               case("low_gap_SM", lam=LAM*(7.68e17/1.8e18)**2),
               case("tree_uncapped", TERMS, capped=False), case("matched_uncapped", capped=False)]
    for index,label in enumerate(("B2","F2","B3","mixed")):
        width = grid.r+1
        mask = np.delete(all_rows, slice(index*width,(index+1)*width))
        result.append(case("without_"+label, mask=mask))
    for name, g0, g2, theory in (("type_IIB_tree",2.4041138063191885,1.03692775514337,"MSSM_SUGRA"),
                                  ("heterotic_tree_projection",3.4041138063191885,3.,"MSSM"),
                                  ("type_I_tree_closed_proxy",2.4041138063191885,1.03692775514337,"MSSM")):
        point = {"g0": g0, "g2":g2}
        result += [case(name, TERMS, free=(), pin=point, theory=theory),
                   case(name+"_with_low_arc", free=(), pin=point, theory=theory)]
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--grid", type=int, nargs="+", default=[1,4,8])
    args = parser.parse_args()
    grids = []
    for factor in args.grid:
        for r in ([8] if args.quick or factor != 4 else [8,10]):
            grid = Grid(factor, r=r)
            selected = cases(grid, args.quick)
            if r == 10:
                selected = selected[:3]
            grids.append(run(grid, selected))
    target = "quick.json" if args.quick else "results.json"
    if not args.quick and args.grid == [1,4,8]:
        for grid in (Grid(4, q0=.0004), Grid(4, p_min=.02),
                     Grid(4, heavy_min=1.2), Grid(4, tail=False)):
            grids.append(run(grid, cases(grid, True)[:3]))
        grid = Grid(8, q0=.0004)
        grids.append(run(grid, cases(grid, True)[1:2]))
    (HERE/target).write_text(json.dumps(grids, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
