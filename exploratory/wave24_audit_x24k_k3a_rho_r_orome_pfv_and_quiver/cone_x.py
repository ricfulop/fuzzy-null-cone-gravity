"""Exact mirror Kahler-cone test for PFV vectors p (probe 3), written independently.

MMNS require every effective curve of the mirror other than multiples of the
conifold class q_cf = e0 to have q . p > 0, with q_cf . p = 0. Two tests:

* outer (necessary): wall curves V(tau) whose triangle lies in a 2-face of the
  mirror polytope lie on the mirror threefold, so q . p >= 0, with equality only
  on multiples of e0; the MMNS GV rows are tested the same way.
* inner (sufficient): the threefold's Kahler cone contains the ambient Kahler
  cone of every fine regular star triangulation with the published 2-face
  triangulations. Such chambers are found by perturbing the mirror heights.
  p is certified when the tangent cones at p of the chambers containing p
  cover the half-space e0 . x >= 0 (checked on every full-dimensional cell of
  the arrangement of walls active at p). Covering implies the MMNS condition:
  an effective q with q . p = 0 is then nonnegative on that half-space, hence a
  positive multiple of e0.
"""

from fractions import Fraction
from itertools import combinations
from math import gcd

import numpy as np
from scipy.optimize import linprog

import toric_x as T

MAX_ACTIVE = 64   # more active walls than this are reported OPEN, never PASS


def primitive(v):
    den = 1
    for x in v:
        x = Fraction(x)
        den = den * x.denominator // gcd(den, x.denominator)
    w = [int(Fraction(x) * den) for x in v]
    g = 0
    for x in w:
        g = gcd(g, x)
    return tuple(x // g for x in w) if g else tuple(w)


def in_two_face(poly, tri):
    common = poly.tight[tri[0]] & poly.tight[tri[1]] & poly.tight[tri[2]]
    return T.rank_q([poly.normals[f] for f in common]) >= 2


def two_face_signature(poly, cones):
    return frozenset(tri for c in cones for tri in combinations(c, 3) if in_two_face(poly, tri))


def wall_rows(poly, fan, basis, tmat):
    """Primitive frame classes of every interior wall curve of a simplicial fan."""
    pts = poly.pts
    rows = []
    for tau, cones in fan.walls().items():
        if len(cones) != 2:
            continue
        tau = sorted(tau)
        mult = 0
        for cols in combinations(range(4), 3):
            mult = gcd(mult, T.det_int([[pts[i][c] for c in cols] for i in tau]))
        q = primitive([mult * fan.quad(tuple(sorted(tau + [b]))) for b in basis])
        qf = tuple(sum(tmat[a][i] * q[i] for i in range(len(basis))) for a in range(len(basis)))
        rows.append({"wall": tuple(tau), "q": primitive(qf), "two_face": in_two_face(poly, tau)})
    return rows


def sample_chambers(poly, heights, published_cones, basis, tmat, samples=600, seed=20261204):
    """Distinct 2-face-equivalent fine regular star triangulations near the published one."""
    target_sig = two_face_signature(poly, published_cones)
    target_vol = sum(abs(T.det_int([poly.pts[i] for i in c])) for c in published_cones)
    active = set(poly.active)
    rng = np.random.default_rng(seed)
    base = [int(h) for h in heights]
    found = {}
    tried = 0
    for scale in (1, 3, 10, 30, 100, 300, 1000):
        for _ in range(samples // 7):
            tried += 1
            h = [1000 * b + int(x) for b, x in zip(base, rng.integers(-scale, scale + 1, len(base)))]
            try:
                fan = T.Fan(poly, h)
            except (ValueError, ArithmeticError, ZeroDivisionError):
                continue
            cones = tuple(fan.cones)
            if cones in found:
                continue
            if fan.volume != target_vol or {i for c in cones for i in c} != active:
                continue
            if two_face_signature(poly, cones) != target_sig:
                continue
            found[cones] = fan
    published = tuple(sorted(tuple(sorted(c)) for c in published_cones))
    chambers = []
    for cones, fan in sorted(found.items(), key=lambda kv: (kv[0] != published, kv[0])):
        rows = wall_rows(poly, fan, basis, tmat)
        chambers.append({"cones": [list(c) for c in cones], "published": cones == published,
                         "normals": sorted({r["q"] for r in rows}),
                         "two_face_normals": sorted({r["q"] for r in rows if r["two_face"]})})
    return chambers, tried


def _chamber_record(poly, fan, basis, tmat, published):
    rows = wall_rows(poly, fan, basis, tmat)
    return {"cones": [list(c) for c in fan.cones], "published": tuple(fan.cones) == published,
            "normals": sorted({r["q"] for r in rows}),
            "two_face_normals": sorted({r["q"] for r in rows if r["two_face"]}),
            "facet_interior_normals": sorted({r["q"] for r in rows if not r["two_face"]})}


def _facet_point(normals, n):
    """A rational point in the relative interior of the facet n . t = 0 of the cone, or None."""
    others = [m for m in normals if primitive(m) != primitive(n)]
    dim = len(n)
    a_ub = [[-float(a) for a in m] + [1.0] for m in others]
    res = linprog(c=[0.0] * dim + [-1.0], A_ub=a_ub, b_ub=[0.0] * len(a_ub),
                  A_eq=[[float(a) for a in n] + [0.0]], b_eq=[0.0],
                  bounds=[(-1, 1)] * dim + [(None, 1)], method="highs")
    if not res.success or res.x[-1] <= 1e-9:
        return None
    # exact rational point on the hyperplane: project the float solution, then verify
    for den in (10 ** 4, 10 ** 6, 10 ** 9):
        t = [Fraction(v).limit_denominator(den) for v in res.x[:dim]]
        k = max(range(dim), key=lambda i: abs(n[i]))
        t[k] -= _dot(n, t) / n[k]
        if all(_dot(m, t) > 0 for m in others):
            return t
    return None


def _fan_from_class(poly, basis, tmat, tframe):
    """Heights h_b = (T^T t)_b on the basis rays reproduce the chamber whose ample cone holds t."""
    tb = [sum(tmat[a][k] * tframe[a] for a in range(len(tframe))) for k in range(len(basis))]
    den = 1
    for x in tb:
        den = den * x.denominator // gcd(den, x.denominator)
    h = [0] * (len(poly.active) + 1)
    for k, b in enumerate(basis):
        h[poly.active.index(b) + 1] = int(tb[k] * den)
    return T.Fan(poly, h)


def explore_chambers(poly, published_fan, basis, tmat, cap=64):
    """Breadth-first flips across facet-interior walls, keeping the 2-face triangulations fixed.

    Each neighbour is built from heights read off a Kahler class just across a
    facet of the current chamber, and kept only if it is fine, has the polytope's
    volume and the published 2-face triangulation. The published chamber's class
    is reproduced exactly by the same height map (checked by the caller).
    """
    published = tuple(published_fan.cones)
    target_sig = two_face_signature(poly, published)
    target_vol = published_fan.volume
    active = set(poly.active)
    start = _chamber_record(poly, published_fan, basis, tmat, published)
    chambers = [start]
    seen = {published}
    flips = 0
    queue = [start]
    while queue and len(chambers) < cap:
        ch = queue.pop(0)
        for n in ch["facet_interior_normals"]:
            t = _facet_point(ch["normals"], n)
            if t is None:
                continue
            eps = Fraction(1, 64)
            for _ in range(6):
                step = [a - eps * b for a, b in zip(t, n)]
                try:
                    fan = _fan_from_class(poly, basis, tmat, step)
                except (ValueError, ArithmeticError, ZeroDivisionError):
                    fan = None
                if fan is not None and tuple(fan.cones) != tuple(map(tuple, ch["cones"])):
                    break
                eps /= 8
            if fan is None:
                continue
            cones = tuple(fan.cones)
            if cones in seen:
                continue
            seen.add(cones)
            flips += 1
            if fan.volume != target_vol or {i for c in cones for i in c} != active:
                continue
            if two_face_signature(poly, cones) != target_sig:
                continue
            rec = _chamber_record(poly, fan, basis, tmat, published)
            chambers.append(rec)
            queue.append(rec)
    return chambers, {"flip_attempts_new_triangulations": flips, "cap": cap, "capped": bool(queue)}


def _dot(a, b):
    return sum(Fraction(x) * y for x, y in zip(a, b))


def _interior_point(normals, signs, e0, dim):
    """A rational point strictly on the given sides of each hyperplane and with e0 . x > 0."""
    rows = [[-s * a for a in n] for n, s in zip(normals, signs)] + [[-a for a in e0]]
    a_ub = [r + [1.0] for r in rows]
    res = linprog(c=[0.0] * dim + [-1.0], A_ub=a_ub, b_ub=[0.0] * len(a_ub),
                  bounds=[(-1, 1)] * dim + [(None, 1)], method="highs")
    if not res.success or res.x[-1] <= 1e-9:
        return None
    for den in (10 ** 4, 10 ** 6, 10 ** 9):
        x = [Fraction(v).limit_denominator(den) for v in res.x[:dim]]
        if all(s * _dot(n, x) > 0 for n, s in zip(normals, signs)) and _dot(e0, x) > 0:
            return x
    return None


def covering(p, chambers, e0):
    """Exact tangent-cone covering test of the half-space e0 . x >= 0 at p."""
    dim = len(p)
    holding = []
    for k, ch in enumerate(chambers):
        vals = [_dot(n, p) for n in ch["normals"]]
        if min(vals) < 0:
            continue
        active = [n for n, v in zip(ch["normals"], vals) if v == 0]
        positive = [v for v in vals if v > 0]
        holding.append((k, active, min(positive) if positive else None))
    if not holding:
        return {"certified": False, "reason": "no 2-face-equivalent chamber contains p", "chambers": []}
    lines = set()
    for _, act, _ in holding:
        for n in act:
            n = primitive(n)
            lead = next(x for x in n if x)
            n = n if lead > 0 else tuple(-x for x in n)
            if n != tuple(e0):
                lines.add(n)
    hyper = sorted(lines)
    if len(hyper) > MAX_ACTIVE:
        return {"certified": False, "reason": f"{len(hyper)} active walls exceed the cap",
                "chambers": [k for k, _, _ in holding], "active_hyperplanes": hyper, "open": True}
    # incremental cell enumeration of the arrangement inside e0 . x > 0: one LP per (cell, side)
    cells = [()]
    for k in range(len(hyper)):
        grown = []
        for c in cells:
            for sign in (1, -1):
                if _interior_point(hyper[:k + 1], c + (sign,), e0, dim) is not None:
                    grown.append(c + (sign,))
        cells = grown
    uncovered = []
    for c in cells:
        x = _interior_point(hyper, c, e0, dim)
        if not any(all(_dot(n, x) >= 0 for n in act) for _, act, _ in holding):
            uncovered.append(list(c))
    cells = len(cells)
    margins = [m for _, _, m in holding if m is not None]
    return {"certified": not uncovered, "chambers": [k for k, _, _ in holding], "active_hyperplanes": hyper,
            "cells": cells, "uncovered_cells": uncovered,
            "inner_margin": str(min(margins)) if margins else None}


def outer_rows(chambers, gv_rows, e0):
    """2-face wall curves of every chamber and the MMNS GV rows, without the conifold class."""
    rows = {tuple(n) for ch in chambers for n in ch["two_face_normals"]}
    rows |= {primitive(r[:len(e0)]) for r in gv_rows}
    rows.discard(tuple(e0))
    return sorted(rows)


def outer(p, chambers, gv_rows, e0, rows=None):
    """Necessary test: 2-face wall curves and GV rows, strict except multiples of e0."""
    rows = rows if rows is not None else outer_rows(chambers, gv_rows, e0)
    vals = sorted((_dot(n, p), n) for n in rows)
    return {"passes": vals[0][0] > 0, "margin": str(vals[0][0]), "rows": len(rows),
            "zero_or_negative": [list(n) for v, n in vals if v <= 0]}


def certify(p, chambers, gv_rows, e0, rows=None):
    """Outer test first; the exact covering test runs only when the necessary test passes."""
    out = outer(p, chambers, gv_rows, e0, rows)
    if not out["passes"]:
        return {"outer": out, "inner": {"certified": False, "reason": "outer test fails", "chambers": []},
                "certified": False}
    inn = covering(p, chambers, e0)
    return {"outer": out, "inner": inn, "certified": inn["certified"]}
