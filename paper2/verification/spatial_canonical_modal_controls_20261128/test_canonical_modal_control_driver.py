#!/usr/bin/env python3
"""Stdlib-only synthetic unit & lifecycle tests for canonical-modal-control-driver.

SYNTHETIC-ONLY VERIFICATION:
- Does NOT import or execute any real paper2/verification/* module, compiler,
  modal module, or archived fixture.
- Uses lightweight inline stdlib fake project modules for positive and negative
  modal-control verification (150 profiles, independent Cartesian reconstruction,
  monomial sphere-moment norms, exact P'=M^T P covector shear, omitted zero
  rejection, tampered replay/count rejection, auth/version refusal, wall/RSS
  preservation, cleanup/source-hash/relay/pipe supervisor invariants).
"""

from collections.abc import Mapping
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from fractions import Fraction as F
from functools import lru_cache
import io
import json
from math import factorial
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import textwrap
from types import MappingProxyType, ModuleType
import unittest
from unittest import mock

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import canonical_modal_control_driver as DRIVER
import run_canonical_modal_controls_bounded as SUP


# --- Tiny stdlib-only exact harmonic & fake-module helpers (zero real imports) ---

def _odd_df(n):
    acc = 1
    for v in range(n, 0, -2):
        acc *= v
    return acc


@lru_cache(maxsize=4096)
def _fake_sphere_avg(powers):
    if any(p % 2 for p in powers):
        return F(0)
    return F(
        _odd_df(powers[0] - 1) * _odd_df(powers[1] - 1) * _odd_df(powers[2] - 1),
        _odd_df(sum(powers) + 1),
    )


def _p_add(a, b, factor=F(1)):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, F(0)) + factor * v
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def _p_shift(a, axis, factor=F(1)):
    out = {}
    for p, v in a.items():
        r = list(p)
        r[axis] += 1
        nv = factor * v
        if nv:
            out[tuple(r)] = nv
    return out


def _p_mul(a, b):
    out = {}
    for p, c in a.items():
        for q, d in b.items():
            key = (p[0] + q[0], p[1] + q[1], p[2] + q[2])
            nv = out.get(key, F(0)) + c * d
            if nv:
                out[key] = nv
            else:
                out.pop(key, None)
    return out


@lru_cache(maxsize=32)
def _r2(k):
    if k == 0:
        return {(0, 0, 0): F(1)}
    unit = {(2, 0, 0): F(1), (0, 2, 0): F(1), (0, 0, 2): F(1)}
    return _p_mul(_r2(k - 1), unit)


@lru_cache(maxsize=256)
def _complex_solid(ell, m):
    if ell == m == 0:
        return {(0, 0, 0): F(1)}, {}
    if ell == m:
        re, im = _complex_solid(m - 1, m - 1)
        f = -(2 * m - 1)
        return _p_add(_p_shift(re, 0, f), _p_shift(im, 1, -f)), _p_add(_p_shift(im, 0, f), _p_shift(re, 1, f))
    if ell == m + 1:
        re, im = _complex_solid(m, m)
        return _p_shift(re, 2, 2 * m + 1), _p_shift(im, 2, 2 * m + 1)
    first, second = _complex_solid(ell - 1, m), _complex_solid(ell - 2, m)
    res = []
    for a, b in zip(first, second):
        num = _p_add(_p_shift(a, 2, 2 * ell - 1), _p_mul(_r2(1), b), -(ell + m - 1))
        res.append({p: c / F(ell - m) for p, c in num.items()})
    return res[0], res[1]


@dataclass(frozen=True)
class FakeSolidHarmonic:
    ell: int
    m: int
    polynomial: Mapping
    norm_over_4pi: F


@lru_cache(maxsize=256)
def _fake_solid_harmonic(ell, m):
    re, im = _complex_solid(ell, abs(m))
    poly = MappingProxyType(dict(im if m < 0 else re))
    h = F(1, 2 * ell + 1) if m == 0 else F(factorial(ell + abs(m)), 2 * (2 * ell + 1) * factorial(ell - abs(m)))
    return FakeSolidHarmonic(ell, m, poly, h)


class FakeAngularSupportError(ValueError):
    def __init__(self, remainder, statistics):
        super().__init__("Nonzero exact Fischer remainder outside declared ell_max")
        self.remainder = MappingProxyType(dict(remainder))
        self.statistics = statistics


class FakeCompilerLimitError(RuntimeError):
    bounded_resource_failure = True


def _fake_fischer_project(poly, ell_max):
    homog = {}
    for p, c in poly.items():
        homog.setdefault(sum(p), {})[p] = c
    coeffs = {}
    rebuilt = {}
    for deg, src in sorted(homog.items()):
        for ell in range(deg % 2, min(deg, ell_max) + 1, 2):
            k = (deg - ell) // 2
            for m in range(-ell, ell + 1):
                h = _fake_solid_harmonic(ell, m)
                proj = F(0)
                for p, c in src.items():
                    for q, d in h.polynomial.items():
                        proj += c * d * _fake_sphere_avg((p[0] + q[0], p[1] + q[1], p[2] + q[2]))
                proj /= h.norm_over_4pi
                if proj:
                    coeffs[(ell, m, k)] = proj
                    rebuilt = _p_add(rebuilt, _p_mul(_r2(k), h.polynomial), proj)
    rem = _p_add(poly, rebuilt, F(-1))
    if rem:
        raise FakeAngularSupportError(rem, {"work": {"products_and_scatters": 1, "peak_map_terms": len(rem)}})
    return coeffs


class FakeWorkBudget:
    def __init__(self, **caps):
        self.caps = dict(caps)
        self.counts = {k.replace("max_", ""): 0 for k in caps}

    def remaining(self, name):
        return self.caps["max_" + name] - self.counts[name]

    def charge(self, name, count):
        if type(count) is not int or count < 0:
            raise ValueError("count must be nonnegative int")
        if self.counts[name] + count > self.caps["max_" + name]:
            raise RuntimeError("FakeWorkBudget exceeded for " + name)
        self.counts[name] += count

    def snapshot(self):
        return {"caps": dict(self.caps), "counts": dict(self.counts)}


def _fake_modal_to_json(value):
    if type(value) is F:
        try:
            return str(value)
        except ValueError:
            return {"fraction_hex": [hex(value.numerator), hex(value.denominator)]}
    if isinstance(value, Mapping):
        if not value or all(type(k) is str for k in value):
            out = {}
            for k, v in value.items():
                if k == "profiles":
                    out[k] = [
                        {"key": _fake_modal_to_json(mk), "value": [{"key": rk, "value": _fake_modal_to_json(rv)} for rk, rv in mv.items()]}
                        for mk, mv in v.items()
                    ]
                elif k == "angular_norms_over_4pi":
                    out[k] = [{"key": _fake_modal_to_json(mk), "value": _fake_modal_to_json(mv)} for mk, mv in v.items()]
                else:
                    out[k] = _fake_modal_to_json(v)
            return out
        return [{"key": _fake_modal_to_json(k), "value": _fake_modal_to_json(v)} for k, v in value.items()]
    if isinstance(value, (tuple, list)):
        return [_fake_modal_to_json(x) for x in value]
    if value is None or type(value) in (str, bool, int):
        return value
    raise TypeError("Unsupported type: " + type(value).__name__)


def _make_fake_modules(*, fault=None):
    """Build stdlib-only fake scientific modules matching the driver's exact interface.

    Optional fault modes exercise negative verification controls without touching
    any real project source.
    """
    # Ten canonical synthetic vector templates for monopole_mixed (linear in basis slot!).
    # Note: slot 0 + 1/2*slot 0 -> slot 1 has exact cancellation on one mode when slot 1 has -1/2*(1,0,0)!
    base_vectors = {
        0: ({(0, 0, 0): F(2)}, {}, {}),                                # E0: constant (2,0,0)
        1: ({(0, 0, 0): F(-1)}, {(0, 0, 1): F(1)}, {}),                # E1: (-1, z, 0) -> E1' = E1 + 1/2 E0 cancels x-const to 0!
        2: ({(1, 0, 0): F(1)}, {(0, 1, 0): F(1)}, {(0, 0, 1): F(1)}),  # E2: radial (x,y,z)
        3: ({(0, 1, 0): F(-1)}, {(1, 0, 0): F(1)}, {}),                # E3: rotational (-y,x,0) -> X=0, div=0!
        4: ({}, {}, {}),                                               # E4: exact zero
        5: ({}, {}, {}),                                               # B0: exact zero
        6: ({}, {}, {(0, 0, 1): F(1)}),                                # B1: axial (0,0,z)
        7: ({(1, 1, 0): F(3)}, {}, {(0, 0, 2): F(3)}),                 # B2: quadratic (3xy, 0, 3z^2)
        8: ({(1, 1, 0): F(1)}, {}, {}),                                # B3: (xy, 0, 0) -> B3' = B3 - 1/3 B2 cancels xy to 0!
        9: ({}, {}, {}),                                               # B4: exact zero
    }

    rge = ModuleType("reduced_gaunt_exact")
    def five_polarizations():
        # Five distinct 3x3 marker matrices so tensor_from_labels produces 10 linearly independent basis tensors.
        mats = []
        coords = ((0, 0), (1, 1), (0, 1), (0, 2), (1, 2))
        for r, c in coords:
            m = [[F(0)] * 3 for _ in range(3)]
            m[r][c] = F(1)
            if r != c:
                m[c][r] = F(1)
            mats.append(m)
        return mats
    rge.five_polarizations = five_polarizations

    rgv = ModuleType("reduced_gaunt_vertices")
    def tensor_from_labels(e_mat, b_mat):
        # Encode each 3x3 label matrix cleanly as sparse degree-0/degree-1 polynomials so basis is linear & exact.
        out = [[{} for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                p = {}
                if e_mat[i][j]:
                    p[(0, 0, 0)] = F(e_mat[i][j])
                if b_mat[i][j]:
                    p[(1, 0, 0)] = F(b_mat[i][j])
                out[i][j] = p
        return out
    rgv.tensor_from_labels = tensor_from_labels

    hlg = ModuleType("higher_local_geometry")
    def local_geometry(q_tensor, s_tensor, *, local_R_order=0, density_order=0, york_order=1, progress=None):
        assert (local_R_order, density_order, york_order) == (0, 0, 1)
        if progress is not None:
            progress({"order": 1, "ok": True})
        is_pure_momentum = all(not q_tensor[i][j] for i in range(3) for j in range(3))
        return {"is_pure_momentum": is_pure_momentum}
    hlg.local_geometry = local_geometry

    syr = ModuleType("spherical_york_reference")
    syr.WorkBudget = FakeWorkBudget

    shr = ModuleType("solid_harmonic_reference")
    shr.solid_harmonic = _fake_solid_harmonic
    shr.AngularSupportError = FakeAngularSupportError
    shr.MAX_ELL = 16
    shr.MAX_DEGREE = 32

    # Recover exact linear coordinates of any basis tensor relative to the 10 standard synthetic basis tensors.
    std_labels = five_polarizations()
    zero_mat = [[F(0)] * 3 for _ in range(3)]
    std_basis = [tensor_from_labels(a, zero_mat) for a in std_labels] + [tensor_from_labels(zero_mat, a) for a in std_labels]
    # Basis slot probe signatures: (i, j, power) where std_basis[b][i][j][power] == 1 uniquely.
    slot_probes = [
        (0, 0, (0, 0, 0)), (1, 1, (0, 0, 0)), (0, 1, (0, 0, 0)), (0, 2, (0, 0, 0)), (1, 2, (0, 0, 0)),
        (0, 0, (1, 0, 0)), (1, 1, (1, 0, 0)), (0, 1, (1, 0, 0)), (0, 2, (1, 0, 0)), (1, 2, (1, 0, 0)),
    ]
    def extract_matrix_col(tensor):
        return [tensor[i][j].get(pw, F(0)) for (i, j, pw) in slot_probes]

    scs = ModuleType("spatial_canonical_sources")
    compiler_calls = {"n": 0}
    def prepare_spatial_canonical(local, basis, *, budget, caps, progress=None):
        compiler_calls["n"] += 1
        budget.charge("exact_products", 50)
        budget.charge("stored_values", 20)
        if fault == "compiler_failure_on_case2" and compiler_calls["n"] == 2:
            # Mirror frozen spatial_canonical_sources.py:595 failure callback (no top-level "work").
            if progress is not None:
                progress({
                    "stage": "spatial_canonical_sources_failure",
                    "failure_result": {
                        "phase": "gram_and_coordinates",
                        "exception": "FakeCompilerLimitError",
                        "message": "Spatial canonical exact_operations: requires 999, available 50",
                        "bounded_resource_failure": True,
                        "resource": {"name": "exact_operations", "required": 999, "available": 50},
                        "work": {"exact_operations_reserved": 50, "stored_terms_cumulative": 20},
                    },
                })
            raise FakeCompilerLimitError("Spatial canonical exact_operations: requires 999, available 50")
        # Extract M such that basis[a] = sum_b M[b][a] * std_basis[b].
        cols = [extract_matrix_col(t) for t in basis]  # cols[a][b] = M[b][a]
        is_pure = local["geometry"]["is_pure_momentum"]
        # Original diagonal Gram = I_10, so sheared Gram = M^T M!
        gram = []
        for i in range(10):
            row = []
            for j in range(10):
                val = sum((cols[i][k] * cols[j][k] for k in range(10)), F(0))
                row.append(val)
            gram.append(tuple(row))
        if fault == "diagonal_gram_on_shear" and gram[0][1] != 0:
            gram = tuple(tuple(F(i == j) for j in range(10)) for i in range(10))
        b1_list = []
        for a in range(10):
            if is_pure:
                vec = (MappingProxyType({}), MappingProxyType({}), MappingProxyType({}))
            else:
                comps = []
                for axis in range(3):
                    acc = {}
                    for b in range(10):
                        coeff_m = cols[a][b]
                        if fault == "bad_shear_covector" and a == 1 and b == 0 and coeff_m != 0:
                            # Simulate classic wrong orientation/sign (M^-1 instead of M^T) in b1 while Gram stays M^T G M.
                            coeff_m = -coeff_m
                        if coeff_m:
                            acc = _p_add(acc, base_vectors[b][axis], coeff_m)
                    comps.append(MappingProxyType(acc))
                vec = tuple(comps)
            b1_list.append(vec)
        if progress is not None:
            progress({"stage": "spatial_canonical_sources_completed", "work": {"exact_operations": 50}})
        return MappingProxyType({
            "passed": True,
            "labels": DRIVER.LABELS,
            "q": local["q"],
            "s": local["s"],
            "gram_bar": tuple(gram),
            "b1": tuple(b1_list),
            "gaussian_betas": MappingProxyType({"b1": F(1)}),
            "records": MappingProxyType({"passed": True}),
            "provenance": MappingProxyType({"production_targets_used": False}),
            "unavailable": MappingProxyType({
                k: MappingProxyType({"available": False, "value": None, "reason": "unavailable"})
                for k in ("g_York", "g_total", "kappa", "Ec", "gram_square_energy")
            }),
            "work": MappingProxyType({
                "exact_operations_reserved": 50,
                "stored_terms_cumulative": 20,
                "green_solves": 0,
                "field_evaluations": 0,
                "numerical_quadratures": 0,
                "geometry_rebuilds": 0,
            }),
        })
    scs.prepare_spatial_canonical = prepare_spatial_canonical

    scm = ModuleType("spatial_canonical_modal")
    call_counter = {"n": 0}
    def project_canonical_sources(catalog, *, budget, caps, progress=None):
        call_counter["n"] += 1
        call_idx = call_counter["n"]
        if fault == "angular_support_on_case2" and call_idx == 2:
            budget.charge("exact_products", 5)
            budget.charge("stored_values", 1)
            if progress is not None:
                progress({"stage": "spatial_canonical_modal_failure", "failure_result": {"exception": "AngularSupportError"}})
            raise FakeAngularSupportError({(0, 0, 3): F(1)}, {"work": {"products_and_scatters": 5, "peak_map_terms": 1}})
        budget.charge("exact_products", 100)
        budget.charge("stored_values", 40)

        norms = {}
        comp_modes, div_modes, rd_modes = set(), set(), set()
        nonzero_indices, zero_indices = [], []
        sources = []
        for a in range(10):
            vec = catalog["b1"][a]
            def proj_entry(poly, kind, ell_cap, extra=None):
                coeffs = _fake_fischer_project(poly, ell_cap)
                grouped = {}
                for (ell, m, k), c in coeffs.items():
                    grouped.setdefault((ell, m), {})[k] = c
                    norms[(ell, m)] = _fake_solid_harmonic(ell, m).norm_over_4pi
                if fault == "bad_reconstruction" and call_idx == 2 and a == 0 and kind == "cartesian_vector_component" and extra.get("axis") == 0:
                    grouped[(0, 0)][0] = grouped[(0, 0)][0] + F(1, 7)
                frozen_prof = MappingProxyType({m: MappingProxyType(dict(sorted(sp.items()))) for m, sp in sorted(grouped.items())})
                modes = tuple(frozen_prof.keys())
                res = {
                    "kind": kind,
                    "beta": F(1),
                    "exact_zero": not frozen_prof,
                    "cartesian_degree": max((sum(p) for p in poly), default=0),
                    "source_terms": len(poly),
                    "max_ell": max((ell for ell, _ in modes), default=None),
                    "max_s_degree": max((max(sp) for sp in frozen_prof.values()), default=None),
                    "min_r_power": min((ell + 2 * k for (ell, _), sp in frozen_prof.items() for k in sp), default=None),
                    "max_r_power": max((ell + 2 * k for (ell, _), sp in frozen_prof.items() for k in sp), default=None),
                    "modes": modes,
                    "profiles": frozen_prof,
                    "reconstruction_exact": True,
                    "remainder_terms": 0,
                }
                if extra:
                    res.update(extra)
                if fault == "bad_profile_max_ell" and call_idx == 2 and a == 7 and kind == "cartesian_vector_component" and extra.get("axis") == 0:
                    res["max_ell"] = 99
                if fault == "bad_profile_r_power" and call_idx == 2 and a == 7 and kind == "scalar_radial_dot":
                    res["max_r_power"] = 99
                return res

            comps = [proj_entry(vec[i], "cartesian_vector_component", caps["max_component_ell"], {"axis": i}) for i in range(3)]
            for c in comps:
                comp_modes.update(c["modes"])
            rd_poly = {}
            plain_div = {}
            for i in range(3):
                rd_poly = _p_add(rd_poly, _p_shift(vec[i], i))
                for p, val in vec[i].items():
                    if p[i]:
                        low = list(p)
                        low[i] -= 1
                        plain_div = _p_add(plain_div, {tuple(low): p[i] * val})
            div_poly = _p_add(plain_div, rd_poly, F(-2))
            rd_e = proj_entry(rd_poly, "scalar_radial_dot", caps["max_scalar_ell"])
            div_e = proj_entry(div_poly, "scalar_divergence", caps["max_scalar_ell"])
            rd_modes.update(rd_e["modes"])
            div_modes.update(div_e["modes"])
            if fault == "omit_zero_component" and call_idx == 2 and a == 0:
                comps = comps[:2]  # Drop zero component 2!
            if fault == "wrong_exact_zero_flag" and call_idx == 2 and a == 4:
                comps[0]["exact_zero"] = False
            is_zero_src = all(len(vec[i]) == 0 for i in range(3))
            if is_zero_src:
                zero_indices.append(a)
            else:
                nonzero_indices.append(a)
            sources.append(MappingProxyType({
                "label": DRIVER.LABELS[a],
                "index": a,
                "beta": F(1),
                "exact_zero": is_zero_src,
                "components": tuple(MappingProxyType(c) for c in comps),
                "divergence": MappingProxyType(div_e),
                "radial_dot": MappingProxyType(rd_e),
            }))
            if progress is not None:
                progress({"stage": "spatial_canonical_modal_source_projected", "completed": a + 1, "total": 10, "source": {"label": DRIVER.LABELS[a]}})

        if fault == "omit_zero_source" and call_idx == 1:
            sources = sources[:9]  # Drop zero column B4!
        if fault == "bad_norm" and call_idx == 2 and (0, 0) in norms:
            norms[(0, 0)] = F(2)  # Wrong norm (true is 1)!

        all_modes = tuple(sorted(comp_modes | div_modes | rd_modes))
        support_dict = {
            "declared_max_component_ell": caps["max_component_ell"],
            "declared_max_scalar_ell": caps["max_scalar_ell"],
            "declared_max_degree": caps["max_degree"],
            "measured_component_max_cartesian_degree": max((e["cartesian_degree"] for s in sources for e in s["components"]), default=0),
            "measured_component_max_ell": max((ell for ell, _ in comp_modes), default=None),
            "measured_divergence_max_cartesian_degree": max((s["divergence"]["cartesian_degree"] for s in sources), default=0),
            "measured_divergence_max_ell": max((ell for ell, _ in div_modes), default=None),
            "measured_radial_dot_max_cartesian_degree": max((s["radial_dot"]["cartesian_degree"] for s in sources), default=0),
            "measured_radial_dot_max_ell": max((ell for ell, _ in rd_modes), default=None),
            "measured_scalar_max_ell": max((ell for ell, _ in (div_modes | rd_modes)), default=None),
            "component_modes": tuple(sorted(comp_modes)),
            "divergence_modes": tuple(sorted(div_modes)),
            "radial_dot_modes": tuple(sorted(rd_modes)),
            "all_modes": all_modes,
            "nonzero_source_indices": tuple(nonzero_indices),
            "exact_zero_source_indices": tuple(zero_indices),
        }
        if fault == "bad_support_scalar_max_ell" and call_idx == 2:
            support_dict["measured_scalar_max_ell"] = 0
        if fault == "bad_support_component_modes" and call_idx == 2:
            support_dict["component_modes"] = ()
        plan = MappingProxyType({
            "schema": "spatial-canonical-modal-plan-v1",
            "passed": True,
            "labels": DRIVER.LABELS,
            "gaussian_beta": F(1),
            "angular_norms_over_4pi": MappingProxyType({m: norms[m] for m in all_modes}),
            "sources": tuple(sources),
            "support": MappingProxyType(support_dict),
            "unavailable": MappingProxyType({
                k: MappingProxyType({"available": False, "value": None, "reason": "unavailable"})
                for k in DRIVER.UNAVAILABLE_OUTPUTS
            }),
            "work": MappingProxyType({
                "exact_operations_reserved": 100,
                "fischer_operations_charged": 60,
                "fischer_failure_reserved_ops": 0,
                "stored_terms_cumulative": 40,
                "fischer_intermediate_terms_charged": 20,
                "fischer_failure_reserved_terms": 0,
                "fischer_peak_intermediate_terms": 5,
                "retained_modal_terms": 15,
                "maximum_coefficient_bits": 8,
                "fischer_internal_bits_unchecked": True,
                "cap_adequacy_measured": False,
                "green_solves": 0,
                "field_evaluations": 0,
                "numerical_quadratures": 0,
                "geometry_rebuilds": 0,
                "fixture_targets_used": False,
            }),
        })
        if progress is not None:
            progress({"stage": "spatial_canonical_modal_completed", "work": _fake_modal_to_json(plan["work"])})
        return plan
    scm.project_canonical_sources = project_canonical_sources
    scm.modal_to_json = _fake_modal_to_json

    return {
        "reduced_gaunt_exact": rge,
        "reduced_gaunt_vertices": rgv,
        "higher_local_geometry": hlg,
        "spherical_york_reference": syr,
        "solid_harmonic_reference": shr,
        "spatial_canonical_sources": scs,
        "spatial_canonical_modal": scm,
    }


def _load_base_config():
    return json.loads((HERE / "canonical_modal_control_config.json").read_text(encoding="utf-8"))


def _authorized_config(*, expires_offset_seconds=3600, verify_pins=False, wall_seconds=10, memory_bytes=2147483648, **control_overrides):
    cfg = _load_base_config()
    now = datetime.now(timezone.utc)
    cfg["launch_authorization"] = {
        "approved": True,
        "authorized_by": "synthetic-unit-test",
        "authorization_ref": "SYNTHETIC-TEST-ONLY",
        "authorized_utc": now.isoformat(),
        "expires_utc": (now + timedelta(seconds=expires_offset_seconds)).isoformat(),
    }
    cfg["verify_source_pins"] = verify_pins
    cfg["envelope"]["wall_seconds"] = wall_seconds
    cfg["envelope"]["memory_bytes"] = memory_bytes
    cfg["control_caps"].update(control_overrides)
    return cfg


def _write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2), encoding="utf-8")
    return Path(path)


def _write_fake_module_dir(mod_dir):
    """Write minimal stdlib-only fake modules on disk for supervised isolated subprocess test."""
    mod_dir = Path(mod_dir)
    mod_dir.mkdir(parents=True, exist_ok=True)
    # Write a tiny self-contained synthetic module bundle mirroring _make_fake_modules (zero real project code).
    (mod_dir / "_fake_core.py").write_text(textwrap.dedent("""
        from collections.abc import Mapping
        from dataclasses import dataclass
        from fractions import Fraction as F
        from functools import lru_cache
        from math import factorial
        from types import MappingProxyType

        LABELS = tuple("E" + str(i) for i in range(5)) + tuple("B" + str(i) for i in range(5))
        UNAVAIL = ("g_York","g_total","kappa","Ec","gram_square_energy","u4","independent_H6","four_graviton_amplitude")

        def odd_df(n):
            a = 1
            for v in range(n, 0, -2): a *= v
            return a

        @lru_cache(maxsize=4096)
        def sphere_avg(p):
            if any(x % 2 for x in p): return F(0)
            return F(odd_df(p[0]-1)*odd_df(p[1]-1)*odd_df(p[2]-1), odd_df(sum(p)+1))

        def p_add(a, b, f=F(1)):
            o = dict(a)
            for k, v in b.items():
                nv = o.get(k, F(0)) + f * v
                if nv: o[k] = nv
                else: o.pop(k, None)
            return o

        def p_shift(a, ax, f=F(1)):
            o = {}
            for p, v in a.items():
                r = list(p); r[ax] += 1
                nv = f * v
                if nv: o[tuple(r)] = nv
            return o

        def p_mul(a, b):
            o = {}
            for p, c in a.items():
                for q, d in b.items():
                    k = (p[0]+q[0], p[1]+q[1], p[2]+q[2])
                    nv = o.get(k, F(0)) + c * d
                    if nv: o[k] = nv
                    else: o.pop(k, None)
            return o

        @lru_cache(maxsize=32)
        def r2(k):
            if k == 0: return {(0,0,0): F(1)}
            return p_mul(r2(k-1), {(2,0,0): F(1), (0,2,0): F(1), (0,0,2): F(1)})

        @lru_cache(maxsize=256)
        def csolid(l, m):
            if l == m == 0: return {(0,0,0): F(1)}, {}
            if l == m:
                re, im = csolid(m-1, m-1); f = -(2*m-1)
                return p_add(p_shift(re, 0, f), p_shift(im, 1, -f)), p_add(p_shift(im, 0, f), p_shift(re, 1, f))
            if l == m+1:
                re, im = csolid(m, m)
                return p_shift(re, 2, 2*m+1), p_shift(im, 2, 2*m+1)
            a1, a2 = csolid(l-1, m), csolid(l-2, m)
            out = []
            for u, v in zip(a1, a2):
                num = p_add(p_shift(u, 2, 2*l-1), p_mul(r2(1), v), -(l+m-1))
                out.append({p: c/F(l-m) for p, c in num.items()})
            return out[0], out[1]

        @dataclass(frozen=True)
        class SH:
            ell: int; m: int; polynomial: Mapping; norm_over_4pi: F

        @lru_cache(maxsize=256)
        def solid_harmonic(l, m):
            re, im = csolid(l, abs(m))
            h = F(1, 2*l+1) if m == 0 else F(factorial(l+abs(m)), 2*(2*l+1)*factorial(l-abs(m)))
            return SH(l, m, MappingProxyType(dict(im if m < 0 else re)), h)

        def fischer(poly, ell_max):
            hom = {}
            for p, c in poly.items(): hom.setdefault(sum(p), {})[p] = c
            co, reb = {}, {}
            for deg, src in sorted(hom.items()):
                for l in range(deg % 2, min(deg, ell_max)+1, 2):
                    k = (deg - l) // 2
                    for m in range(-l, l+1):
                        h = solid_harmonic(l, m)
                        pr = sum((c*d*sphere_avg((p[0]+q[0], p[1]+q[1], p[2]+q[2])) for p, c in src.items() for q, d in h.polynomial.items()), F(0)) / h.norm_over_4pi
                        if pr:
                            co[(l, m, k)] = pr
                            reb = p_add(reb, p_mul(r2(k), h.polynomial), pr)
            assert p_add(poly, reb, F(-1)) == {}
            return co
    """), encoding="utf-8")

    (mod_dir / "reduced_gaunt_exact.py").write_text(textwrap.dedent("""
        from fractions import Fraction as F
        def five_polarizations():
            mats = []
            for r, c in ((0,0),(1,1),(0,1),(0,2),(1,2)):
                m = [[F(0)]*3 for _ in range(3)]
                m[r][c] = F(1)
                if r != c: m[c][r] = F(1)
                mats.append(m)
            return mats
    """), encoding="utf-8")

    (mod_dir / "reduced_gaunt_vertices.py").write_text(textwrap.dedent("""
        from fractions import Fraction as F
        def tensor_from_labels(e_mat, b_mat):
            out = [[{} for _ in range(3)] for _ in range(3)]
            for i in range(3):
                for j in range(3):
                    p = {}
                    if e_mat[i][j]: p[(0,0,0)] = F(e_mat[i][j])
                    if b_mat[i][j]: p[(1,0,0)] = F(b_mat[i][j])
                    out[i][j] = p
            return out
    """), encoding="utf-8")

    (mod_dir / "higher_local_geometry.py").write_text(textwrap.dedent("""
        def local_geometry(q_t, s_t, *, local_R_order=0, density_order=0, york_order=1, progress=None):
            if progress: progress({"order": 1})
            return {"is_pure": all(not q_t[i][j] for i in range(3) for j in range(3))}
    """), encoding="utf-8")

    (mod_dir / "spherical_york_reference.py").write_text(textwrap.dedent("""
        class WorkBudget:
            def __init__(self, **caps):
                self.caps = dict(caps)
                self.counts = {k.replace("max_", ""): 0 for k in caps}
            def remaining(self, name): return self.caps["max_" + name] - self.counts[name]
            def charge(self, name, n):
                if self.counts[name] + n > self.caps["max_" + name]: raise RuntimeError("budget exceeded")
                self.counts[name] += n
            def snapshot(self): return {"caps": dict(self.caps), "counts": dict(self.counts)}
    """), encoding="utf-8")

    (mod_dir / "solid_harmonic_reference.py").write_text("from _fake_core import solid_harmonic\nMAX_ELL = 16\nMAX_DEGREE = 32\n", encoding="utf-8")

    (mod_dir / "spatial_canonical_sources.py").write_text(textwrap.dedent("""
        from fractions import Fraction as F
        from types import MappingProxyType
        from _fake_core import LABELS, p_add

        PROBES = [(0,0,(0,0,0)),(1,1,(0,0,0)),(0,1,(0,0,0)),(0,2,(0,0,0)),(1,2,(0,0,0)),
                  (0,0,(1,0,0)),(1,1,(1,0,0)),(0,1,(1,0,0)),(0,2,(1,0,0)),(1,2,(1,0,0))]
        BASE = {
            0: ({(0,0,0): F(2)}, {}, {}),
            1: ({(0,0,0): F(-1)}, {(0,0,1): F(1)}, {}),
            2: ({(1,0,0): F(1)}, {(0,1,0): F(1)}, {(0,0,1): F(1)}),
            3: ({(0,1,0): F(-1)}, {(1,0,0): F(1)}, {}),
            4: ({}, {}, {}), 5: ({}, {}, {}),
            6: ({}, {}, {(0,0,1): F(1)}),
            7: ({(1,1,0): F(3)}, {}, {(0,0,2): F(3)}),
            8: ({(1,1,0): F(1)}, {}, {}),
            9: ({}, {}, {}),
        }
        def prepare_spatial_canonical(local, basis, *, budget, caps, progress=None):
            budget.charge("exact_products", 25); budget.charge("stored_values", 10)
            cols = [[t[i][j].get(pw, F(0)) for (i, j, pw) in PROBES] for t in basis]
            gram = tuple(tuple(sum((cols[i][k]*cols[j][k] for k in range(10)), F(0)) for j in range(10)) for i in range(10))
            b1 = []
            for a in range(10):
                if local["geometry"]["is_pure"]:
                    b1.append((MappingProxyType({}), MappingProxyType({}), MappingProxyType({})))
                else:
                    cs = []
                    for ax in range(3):
                        acc = {}
                        for b in range(10):
                            if cols[a][b]: acc = p_add(acc, BASE[b][ax], cols[a][b])
                        cs.append(MappingProxyType(acc))
                    b1.append(tuple(cs))
            return MappingProxyType({
                "passed": True, "labels": LABELS, "q": local["q"], "s": local["s"],
                "gram_bar": gram, "b1": tuple(b1), "gaussian_betas": MappingProxyType({"b1": F(1)}),
                "work": MappingProxyType({"exact_operations_reserved": 25, "stored_terms_cumulative": 10}),
            })
    """), encoding="utf-8")

    (mod_dir / "spatial_canonical_modal.py").write_text(textwrap.dedent("""
        from collections.abc import Mapping
        from fractions import Fraction as F
        from types import MappingProxyType
        from _fake_core import LABELS, UNAVAIL, fischer, p_add, p_shift, solid_harmonic

        def modal_to_json(v):
            if type(v) is F: return str(v)
            if isinstance(v, Mapping):
                if not v or all(type(k) is str for k in v):
                    out = {}
                    for k, it in v.items():
                        if k == "profiles":
                            out[k] = [{"key": list(mk), "value": [{"key": rk, "value": modal_to_json(rv)} for rk, rv in mv.items()]} for mk, mv in it.items()]
                        elif k == "angular_norms_over_4pi":
                            out[k] = [{"key": list(mk), "value": modal_to_json(mv)} for mk, mv in it.items()]
                        else:
                            out[k] = modal_to_json(it)
                    return out
                return [{"key": modal_to_json(k), "value": modal_to_json(it)} for k, it in v.items()]
            if isinstance(v, (tuple, list)): return [modal_to_json(x) for x in v]
            return v

        def project_canonical_sources(catalog, *, budget, caps, progress=None):
            budget.charge("exact_products", 50); budget.charge("stored_values", 20)
            norms, cm, dm, rm = {}, set(), set(), set()
            nz_idx, z_idx = [], []
            sources = []
            for a in range(10):
                vec = catalog["b1"][a]
                def pe(poly, kind, ell_cap, extra=None):
                    co = fischer(poly, ell_cap)
                    gr = {}
                    for (l, m, k), c in co.items():
                        gr.setdefault((l, m), {})[k] = c
                        norms[(l, m)] = solid_harmonic(l, m).norm_over_4pi
                    fp = MappingProxyType({m: MappingProxyType(dict(sorted(sp.items()))) for m, sp in sorted(gr.items())})
                    ms = tuple(fp.keys())
                    d = {"kind": kind, "beta": F(1), "exact_zero": not fp, "cartesian_degree": max((sum(p) for p in poly), default=0),
                         "source_terms": len(poly), "max_ell": max((l for l, _ in ms), default=None),
                         "max_s_degree": max((max(sp) for sp in fp.values()), default=None),
                         "min_r_power": min((l + 2 * k for (l, _), sp in fp.items() for k in sp), default=None),
                         "max_r_power": max((l + 2 * k for (l, _), sp in fp.items() for k in sp), default=None),
                         "modes": ms, "profiles": fp, "reconstruction_exact": True, "remainder_terms": 0}
                    if extra: d.update(extra)
                    return MappingProxyType(d)
                comps = tuple(pe(vec[i], "cartesian_vector_component", caps["max_component_ell"], {"axis": i}) for i in range(3))
                for c in comps: cm.update(c["modes"])
                rd, pd = {}, {}
                for i in range(3):
                    rd = p_add(rd, p_shift(vec[i], i))
                    for p, val in vec[i].items():
                        if p[i]:
                            low = list(p); low[i] -= 1
                            pd = p_add(pd, {tuple(low): p[i]*val})
                dv = p_add(pd, rd, F(-2))
                rde, dve = pe(rd, "scalar_radial_dot", caps["max_scalar_ell"]), pe(dv, "scalar_divergence", caps["max_scalar_ell"])
                rm.update(rde["modes"]); dm.update(dve["modes"])
                is_z = all(len(vec[i]) == 0 for i in range(3))
                (z_idx if is_z else nz_idx).append(a)
                sources.append(MappingProxyType({"label": LABELS[a], "index": a, "beta": F(1),
                    "exact_zero": is_z, "components": comps, "divergence": dve, "radial_dot": rde}))
            am = tuple(sorted(cm | dm | rm))
            return MappingProxyType({
                "schema": "spatial-canonical-modal-plan-v1", "passed": True, "labels": LABELS, "gaussian_beta": F(1),
                "angular_norms_over_4pi": MappingProxyType({m: norms[m] for m in am}), "sources": tuple(sources),
                "support": MappingProxyType({
                    "declared_max_component_ell": caps["max_component_ell"], "declared_max_scalar_ell": caps["max_scalar_ell"],
                    "declared_max_degree": caps["max_degree"],
                    "measured_component_max_cartesian_degree": max((e["cartesian_degree"] for s in sources for e in s["components"]), default=0),
                    "measured_component_max_ell": max((l for l, _ in cm), default=None),
                    "measured_divergence_max_cartesian_degree": max((s["divergence"]["cartesian_degree"] for s in sources), default=0),
                    "measured_divergence_max_ell": max((l for l, _ in dm), default=None),
                    "measured_radial_dot_max_cartesian_degree": max((s["radial_dot"]["cartesian_degree"] for s in sources), default=0),
                    "measured_radial_dot_max_ell": max((l for l, _ in rm), default=None),
                    "measured_scalar_max_ell": max((l for l, _ in (dm | rm)), default=None),
                    "component_modes": tuple(sorted(cm)), "divergence_modes": tuple(sorted(dm)),
                    "radial_dot_modes": tuple(sorted(rm)), "all_modes": am,
                    "nonzero_source_indices": tuple(nz_idx), "exact_zero_source_indices": tuple(z_idx),
                }),
                "unavailable": MappingProxyType({k: MappingProxyType({"available": False, "value": None, "reason": "unavailable"}) for k in UNAVAIL}),
                "work": MappingProxyType({"exact_operations_reserved": 50, "stored_terms_cumulative": 20, "maximum_coefficient_bits": 8,
                    "fischer_internal_bits_unchecked": True, "cap_adequacy_measured": False,
                    "green_solves": 0, "field_evaluations": 0, "numerical_quadratures": 0, "geometry_rebuilds": 0, "fixture_targets_used": False}),
            })
    """), encoding="utf-8")
    return mod_dir


class CanonicalModalControlDriverTests(unittest.TestCase):
    def test_01_driver_refuses_null_invalid_expired_and_wrong_python_before_scientific_import(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            loader_called = False
            def boom_loader(_):
                nonlocal loader_called
                loader_called = True
                raise AssertionError("scientific loader must never run when unauthorized")

            # (a) Default config starts with launch_authorization: null.
            base = _load_base_config()
            self.assertIsNone(base["launch_authorization"])
            cfg_null = _write_json(tmp_path / "null.json", base)
            with self.assertRaisesRegex(RuntimeError, "null"):
                DRIVER.run_driver(cfg_null, tmp_path / "out_null", module_loader=boom_loader)
            self.assertFalse(loader_called)

            # (b) approved=false rejected.
            bad_app = _authorized_config()
            bad_app["launch_authorization"]["approved"] = False
            cfg_bad = _write_json(tmp_path / "bad.json", bad_app)
            with self.assertRaisesRegex(RuntimeError, "approved=true"):
                DRIVER.run_driver(cfg_bad, tmp_path / "out_bad", module_loader=boom_loader)
            self.assertFalse(loader_called)

            # (c) Expired authorization rejected.
            cfg_exp = _write_json(tmp_path / "exp.json", _authorized_config(expires_offset_seconds=-10))
            with self.assertRaisesRegex(RuntimeError, "expired"):
                DRIVER.run_driver(cfg_exp, tmp_path / "out_exp", module_loader=boom_loader)
            self.assertFalse(loader_called)

            # (d) Wrong Python version rejected before import.
            wrong_py = _authorized_config()
            wrong_py["envelope"]["python_version"] = "3.99.0"
            cfg_py = _write_json(tmp_path / "py.json", wrong_py)
            with self.assertRaisesRegex(RuntimeError, "expected Python 3.99.0"):
                DRIVER.run_driver(cfg_py, tmp_path / "out_py", module_loader=boom_loader)
            self.assertFalse(loader_called)

            # (e) Narrowed modal angular band rejected by validate_config_structure.
            narrow = _authorized_config()
            narrow["modal_caps"]["max_component_ell"] = 8
            cfg_narrow = _write_json(tmp_path / "narrow.json", narrow)
            with self.assertRaisesRegex(ValueError, "complete helper-supported bands"):
                DRIVER.run_driver(cfg_narrow, tmp_path / "out_narrow", module_loader=boom_loader)
            self.assertFalse(loader_called)

    def test_02_supervisor_refuses_null_or_expired_auth_before_spawn(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_null = _load_base_config()
            with mock.patch.object(SUP.subprocess, "Popen", side_effect=AssertionError("must not spawn")):
                with self.assertRaisesRegex(RuntimeError, "null"):
                    SUP.supervise(tmp_path / "out1", ["true"], cfg_null, [])
                with self.assertRaisesRegex(RuntimeError, "expired"):
                    SUP.supervise(tmp_path / "out2", ["true"], _authorized_config(expires_offset_seconds=-5), [])

    def test_03_driver_end_to_end_150_profiles_replays_norms_shear_and_provisional_signal(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config())
            out_dir = tmp_path / "out"
            stdout_buf = io.StringIO()
            with mock.patch("sys.stdout", stdout_buf):
                ret = DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _: _make_fake_modules())

            self.assertTrue(ret["passed"])
            result = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertTrue(result["passed"])
            self.assertTrue(result["final_checks_passed"])
            self.assertFalse(result["incomplete"])
            self.assertEqual(result["cases_completed"], 3)
            self.assertEqual(result["profiles_verified"], 150)
            self.assertEqual(result["shear_profiles_verified"], 50)
            self.assertFalse(result["archived_targets_used"])
            self.assertFalse(result["cap_adequacy_measured"])
            self.assertTrue(result["fischer_internal_bits_unchecked"])

            # Verify shear congruence (nondiagonal Gram exercised) and exact cancellations in P'=M^T P.
            gram_c = result["shear_verification"]["gram_congruence"]
            self.assertTrue(gram_c["passed"])
            self.assertTrue(gram_c["nondiagonal_exercised"])
            self.assertEqual(gram_c["gram_bar_0_1"], "1/2")
            self.assertEqual(gram_c["gram_bar_7_8"], "-1/3")
            shear_rows = result["shear_verification"]["rows"]
            self.assertEqual(len(shear_rows), 50)
            self.assertTrue(all(r["passed"] and r["mismatched_entries"] == 0 for r in shear_rows))
            # E1 component_0 and B3 component_0 had exact cancellations to zero under shear!
            cancelled_rows = [r for r in shear_rows if r["cancelled_to_zero_entries"] > 0]
            self.assertGreaterEqual(len(cancelled_rows), 2)

            # Verify all 3 replay files exist, match hashes, contain full replayable data, and zero profiles retained.
            for cname in DRIVER.EXPECTED_CASES:
                info = result["case_replay_files"][cname]
                rp = out_dir / info["filename"]
                self.assertTrue(rp.is_file())
                self.assertEqual(DRIVER.sha256_file(rp), info["sha256"])
                replay = json.loads(rp.read_text(encoding="utf-8"))
                self.assertEqual(replay["schema"], DRIVER.REPLAY_SCHEMA)
                self.assertEqual(len(replay["source_vectors_b1"]), 10)
                self.assertEqual(len(replay["profile_comparison_rows"]), 50)
                self.assertTrue(all(r["passed"] and r["mismatched_keys"] == 0 for r in replay["profile_comparison_rows"]))
                if cname == "pure_momentum_axis":
                    self.assertTrue(all(r["exact_zero"] for r in replay["profile_comparison_rows"]))
                    self.assertEqual(replay["modal_plan"]["angular_norms_over_4pi"], [])
                else:
                    self.assertGreater(len(replay["encountered_harmonic_polynomials"]), 0)
                    self.assertGreater(len(replay["norm_comparison_rows"]), 0)
                    self.assertTrue(all(r["passed"] for r in replay["norm_comparison_rows"]))

            # Child stdout must NEVER emit terminal canonical_modal_controls_passed!
            raw_out = stdout_buf.getvalue()
            self.assertNotIn("canonical_modal_controls_passed", raw_out)
            self.assertIn("canonical_modal_child_completed", raw_out)

            # Offline replayability check: re-verify E0 component_0 AND all 100 entries of M^T G M == G' (B2).
            pm_replay = json.loads((out_dir / DRIVER.replay_filename_for_case("pure_momentum_axis")).read_text(encoding="utf-8"))
            mm_replay = json.loads((out_dir / DRIVER.replay_filename_for_case("monopole_mixed")).read_text(encoding="utf-8"))
            sh_replay = json.loads((out_dir / DRIVER.replay_filename_for_case("monopole_mixed_sheared")).read_text(encoding="utf-8"))
            e0_src = {tuple(row["powers"]): F(row["coeff"]) for row in mm_replay["source_vectors_b1"][0]["components"][0]}
            harm_map = {
                tuple(h["mode"]): {tuple(row["powers"]): F(row["coeff"]) for row in h["polynomial"]}
                for h in mm_replay["encountered_harmonic_polynomials"]
            }
            e0_prof = mm_replay["modal_plan"]["sources"][0]["components"][0]["profiles"]
            rebuilt_offline = {}
            for m_row in e0_prof:
                h_poly = harm_map[tuple(m_row["key"])]
                for k_row in m_row["value"]:
                    rebuilt_offline = _p_add(rebuilt_offline, _p_mul(_r2(k_row["key"]), h_poly), F(k_row["value"]))
            self.assertEqual(rebuilt_offline, e0_src)

            # B2: offline stdlib congruence replay of all 100 entries of M^T G M == G' from saved replay JSONs + M.
            for rep in (pm_replay, mm_replay, sh_replay):
                self.assertEqual(len(rep["gram_bar"]), 10)
                self.assertTrue(all(len(r) == 10 for r in rep["gram_bar"]))
            G_orig = [[F(v) for v in row] for row in mm_replay["gram_bar"]]
            G_sheared = [[F(v) for v in row] for row in sh_replay["gram_bar"]]
            M_saved = [[F(v) for v in row] for row in result["shear_verification"]["matrix_M"]]
            for i in range(10):
                for j in range(10):
                    expected_ij = sum(
                        (M_saved[p][i] * G_orig[p][q] * M_saved[q][j] for p in range(10) for q in range(10)),
                        F(0),
                    )
                    self.assertEqual(G_sheared[i][j], expected_ij)
            self.assertEqual(G_sheared[0][1], F(1, 2))
            self.assertEqual(G_sheared[7][8], F(-1, 3))

            # B1: verify aggregate coefficient-bit field is explicitly labeled as internal diagnostic & power metadata recorded.
            agg = result["measured_support_aggregate"]
            self.assertIn("reported_modal_work_maximum_coefficient_bits_diagnostic", agg)
            self.assertIn("independent_verification_maximum_coefficient_bits", agg)
            self.assertIs(agg["fischer_internal_bits_unchecked"], True)
            self.assertTrue(all("min_r_power" in r and "max_r_power" in r for r in mm_replay["profile_comparison_rows"]))

    def test_04_rejects_omitted_zero_profile_or_missing_source_slot(self):
        for fault in ("omit_zero_source", "omit_zero_component", "wrong_exact_zero_flag"):
            with self.subTest(fault=fault), tempfile.TemporaryDirectory() as tmp:
                tmp_path = Path(tmp)
                cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config())
                out_dir = tmp_path / "out"
                with mock.patch("sys.stdout", io.StringIO()):
                    with self.assertRaises(AssertionError):
                        DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _, f=fault: _make_fake_modules(fault=f))
                res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
                self.assertFalse(res["passed"])
                self.assertTrue(res["incomplete"])

    def test_05_rejects_corrupted_cartesian_reconstruction_independently(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config())
            out_dir = tmp_path / "out"
            with mock.patch("sys.stdout", io.StringIO()):
                with self.assertRaisesRegex(AssertionError, "independent Cartesian reconstruction"):
                    DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _: _make_fake_modules(fault="bad_reconstruction"))
            res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])
            self.assertEqual(res["failed_case"], "monopole_mixed")

    def test_06_rejects_incorrect_angular_normalization(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config())
            out_dir = tmp_path / "out"
            with mock.patch("sys.stdout", io.StringIO()):
                with self.assertRaisesRegex(AssertionError, "angular norm mismatch"):
                    DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _: _make_fake_modules(fault="bad_norm"))
            res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])

    def test_07_rejects_incorrect_shear_covector_or_diagonal_gram(self):
        for fault, pattern in (
            ("bad_shear_covector", "Shear covector P'=M\\^T P failed"),
            ("diagonal_gram_on_shear", "Sheared Gram verification failed"),
        ):
            with self.subTest(fault=fault), tempfile.TemporaryDirectory() as tmp:
                tmp_path = Path(tmp)
                cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config())
                out_dir = tmp_path / "out"
                with mock.patch("sys.stdout", io.StringIO()):
                    with self.assertRaisesRegex(AssertionError, pattern):
                        DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _, f=fault: _make_fake_modules(fault=f))
                res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
                self.assertFalse(res["passed"])
                self.assertEqual(res["failed_phase"], "shear_verification")

    def test_08_angular_support_failure_stops_and_preserves_prior_case_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config())
            out_dir = tmp_path / "out"
            with mock.patch("sys.stdout", io.StringIO()):
                with self.assertRaises(FakeAngularSupportError):
                    DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _: _make_fake_modules(fault="angular_support_on_case2"))
            res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])
            self.assertTrue(res["incomplete"])
            self.assertEqual(res["failed_case"], "monopole_mixed")
            self.assertEqual(res["cases_completed"], 1)
            self.assertEqual(res["profiles_verified"], 50)
            # Case 1 replay file and progress ledger survived with matching hashes!
            c1 = res["case_replay_files"]["pure_momentum_axis"]
            self.assertEqual(DRIVER.sha256_file(out_dir / c1["filename"]), c1["sha256"])
            self.assertEqual(DRIVER.sha256_file(out_dir / DRIVER.PROGRESS_LEDGER_FILENAME), res["progress_ledger_sha256"])
            # B3: shared_budget & verification_work refreshed in failure evidence to include case-2 charges!
            c1_replay = json.loads((out_dir / c1["filename"]).read_text(encoding="utf-8"))
            c1_ops = c1_replay["shared_budget"]["counts"]["exact_products"]
            c1_store = c1_replay["shared_budget"]["counts"]["stored_values"]
            # Case 2 ran prepare_spatial_canonical (+50 ops, +20 store) and failed modal (+5 ops, +1 store).
            self.assertEqual(res["shared_budget"]["counts"]["exact_products"], c1_ops + 55)
            self.assertEqual(res["shared_budget"]["counts"]["stored_values"], c1_store + 21)
            self.assertIsNotNone(res["verification_work"])

    def test_09_supervisor_end_to_end_terminal_1_after_execution_json_and_replay_hashes(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            mod_dir = _write_fake_module_dir(tmp_path / "fake_mods")
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config(wall_seconds=30))
            out_dir = tmp_path / "out"
            watched = [cfg_path, HERE / "canonical_modal_control_driver.py", HERE / "run_canonical_modal_controls_bounded.py"]
            cmd = [
                sys.executable, "-I", "-B", str(HERE / "canonical_modal_control_driver.py"),
                "--config", str(cfg_path),
                "--module-dir", str(mod_dir),
                "--output-dir", str(out_dir),
            ]
            captured_console = []
            def capture_write(data):
                text = data.decode("utf-8", errors="replace") if isinstance(data, bytes) else data
                if "canonical_modal_controls_passed" in text:
                    # Execution JSON MUST already be persisted before terminal signal!
                    self.assertTrue((out_dir / "execution.json").is_file())
                    ex_now = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
                    self.assertTrue(ex_now["passed"])
                captured_console.append(text)
                return True

            with mock.patch.object(SUP, "write_console", side_effect=capture_write):
                rc = SUP.supervise(out_dir, cmd, json.loads(cfg_path.read_text(encoding="utf-8")), watched, cwd=HERE)

            self.assertEqual(rc, 0)
            ex = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertTrue(ex["passed"])
            self.assertEqual(ex["status"], "passed")
            self.assertEqual(ex["progress_ledger_summary"]["completed_cases"], 3)
            self.assertEqual(ex["progress_ledger_summary"]["profiles_verified"], 150)
            for key in (
                "verification_log", "resource_samples", "progress_ledger", "modal_control_results",
                "case_replay_pure_momentum_axis", "case_replay_monopole_mixed", "case_replay_monopole_mixed_sheared",
            ):
                self.assertIn(key, ex["derived_evidence_sha256"])
            res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertTrue(res["python_isolated"])
            joined = "".join(captured_console)
            self.assertEqual(joined.count('"canonical_modal_controls_passed": 1'), 1)

    def test_10_supervisor_rejects_incomplete_counts_omitted_comparison_or_tampered_replay_hash(self):
        cases = (
            ("omitted_profile_count", '{"profiles_verified": 149}', "coverage counts incomplete"),
            ("omitted_shear_count", '{"shear_profiles_verified": 49}', "coverage counts incomplete"),
            ("tampered_replay_hash", '{"tamper_replay": true}', "case replay files missing or sha256 mismatch"),
            ("archived_targets_true", '{"archived_targets_used": true}', "schema or archived_targets_used"),
        )
        for label, patch_json, expected_err in cases:
            with self.subTest(case=label), tempfile.TemporaryDirectory() as tmp:
                tmp_path = Path(tmp)
                cfg = _authorized_config(wall_seconds=10)
                out_dir = tmp_path / "out"
                child = tmp_path / "child.py"
                child.write_text(textwrap.dedent(f"""
                    import hashlib, json
                    from pathlib import Path
                    out = Path({str(out_dir)!r})
                    out.mkdir(parents=True, exist_ok=True)
                    patch = json.loads({patch_json!r})
                    replays = {{}}
                    ledger_lines = []
                    for cname in ("pure_momentum_axis", "monopole_mixed", "monopole_mixed_sheared"):
                        rp = out / f"case-{{cname}}-replay.json"
                        rp.write_text('{{"ok":true}}\\n', encoding="utf-8")
                        h = hashlib.sha256(rp.read_bytes()).hexdigest()
                        if patch.get("tamper_replay") and cname == "monopole_mixed":
                            h = "0" * 64
                        replays[cname] = {{"filename": rp.name, "sha256": h, "bytes": rp.stat().st_size}}
                        ledger_lines.append(json.dumps({{"kind": "case_completed", "case": cname, "profiles_verified": 50}}))
                    lp = out / {DRIVER.PROGRESS_LEDGER_FILENAME!r}
                    lp.write_text("\\n".join(ledger_lines) + "\\n", encoding="utf-8")
                    res = {{
                        "schema": {DRIVER.RESULT_SCHEMA!r},
                        "archived_targets_used": patch.get("archived_targets_used", False),
                        "passed": True, "final_checks_passed": True, "incomplete": False,
                        "cases_completed": 3,
                        "profiles_verified": patch.get("profiles_verified", 150),
                        "shear_profiles_verified": patch.get("shear_profiles_verified", 50),
                        "case_replay_files": replays,
                        "progress_ledger_error": None,
                        "progress_ledger_sha256": hashlib.sha256(lp.read_bytes()).hexdigest(),
                    }}
                    (out / {DRIVER.RESULT_FILENAME!r}).write_text(json.dumps(res), encoding="utf-8")
                """), encoding="utf-8")
                console = []
                with mock.patch.object(SUP, "write_console", side_effect=lambda d: (console.append(d.decode() if isinstance(d, bytes) else d), True)[1]):
                    rc = SUP.supervise(out_dir, [sys.executable, "-B", str(child)], cfg, [child])
                self.assertEqual(rc, 1)
                ex = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
                self.assertFalse(ex["passed"])
                self.assertIn(expected_err, ex["final_result_error"])
                self.assertIn('"canonical_modal_controls_passed": 0', "".join(console))

    def test_11_supervisor_source_mutation_plus_child_spoofed_pass_never_publishes_1(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg = _authorized_config(wall_seconds=10)
            out_dir = tmp_path / "out"
            watched_file = tmp_path / "watched.py"
            watched_file.write_text("X = 1\n", encoding="utf-8")
            child = tmp_path / "mutate_child.py"
            child.write_text(textwrap.dedent(f"""
                import hashlib, json
                from pathlib import Path
                Path({str(watched_file)!r}).write_text("X = 2\\n", encoding="utf-8")
                out = Path({str(out_dir)!r})
                out.mkdir(parents=True, exist_ok=True)
                replays = {{}}
                lines = []
                for cname in ("pure_momentum_axis", "monopole_mixed", "monopole_mixed_sheared"):
                    rp = out / f"case-{{cname}}-replay.json"
                    rp.write_text('{{"ok":true}}\\n', encoding="utf-8")
                    replays[cname] = {{"filename": rp.name, "sha256": hashlib.sha256(rp.read_bytes()).hexdigest(), "bytes": rp.stat().st_size}}
                    lines.append(json.dumps({{"kind": "case_completed", "case": cname, "profiles_verified": 50}}))
                lp = out / {DRIVER.PROGRESS_LEDGER_FILENAME!r}
                lp.write_text("\\n".join(lines) + "\\n", encoding="utf-8")
                res = {{
                    "schema": {DRIVER.RESULT_SCHEMA!r}, "archived_targets_used": False,
                    "passed": True, "final_checks_passed": True, "incomplete": False,
                    "cases_completed": 3, "profiles_verified": 150, "shear_profiles_verified": 50,
                    "case_replay_files": replays, "progress_ledger_error": None,
                    "progress_ledger_sha256": hashlib.sha256(lp.read_bytes()).hexdigest(),
                }}
                (out / {DRIVER.RESULT_FILENAME!r}).write_text(json.dumps(res), encoding="utf-8")
                print('::orx:: ' + json.dumps({{"m": {{"canonical_modal_controls_passed": 1}}}}), flush=True)
            """), encoding="utf-8")
            console = []
            with mock.patch.object(SUP, "write_console", side_effect=lambda d: (console.append(d.decode() if isinstance(d, bytes) else d), True)[1]):
                rc = SUP.supervise(out_dir, [sys.executable, "-B", str(child)], cfg, [watched_file])
            self.assertEqual(rc, 1)
            ex = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertFalse(ex["passed"])
            self.assertEqual(ex["stop_reason"], "source files changed during invocation")
            self.assertEqual(ex["sanitized_child_headline_events"], 1)
            joined = "".join(console)
            self.assertNotIn('"canonical_modal_controls_passed": 1', joined)
            self.assertIn('"child_provisional_modal_controls_passed": 1', joined)
            self.assertIn('"canonical_modal_controls_passed": 0', joined)
            # Raw bytes preserved in verification.log.
            self.assertIn('"canonical_modal_controls_passed": 1', (out_dir / "verification.log").read_text(encoding="utf-8"))

    def test_12_supervisor_cleanup_failure_plus_child_pass_never_publishes_1(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg = _authorized_config(wall_seconds=10)
            out_dir = tmp_path / "out"
            child = tmp_path / "ok_child.py"
            child.write_text("import sys; sys.exit(0)\n", encoding="utf-8")
            console = []
            with mock.patch.object(SUP, "group_state", side_effect=OSError("probe failed")), \
                 mock.patch.object(SUP, "write_console", side_effect=lambda d: (console.append(d.decode() if isinstance(d, bytes) else d), True)[1]):
                rc = SUP.supervise(out_dir, [sys.executable, "-B", str(child)], cfg, [child])
            self.assertEqual(rc, 1)
            ex = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertFalse(ex["passed"])
            self.assertTrue(ex["cleanup_errors"])
            self.assertNotIn('"canonical_modal_controls_passed": 1', "".join(console))

    def test_13_incremental_ledger_and_case_replay_survive_wall_and_rss_stops(self):
        for stop_mode in ("wall", "rss"):
            with self.subTest(stop_mode=stop_mode), tempfile.TemporaryDirectory() as tmp:
                tmp_path = Path(tmp)
                cfg = _authorized_config(
                    wall_seconds=0.8 if stop_mode == "wall" else 10,
                    memory_bytes=1024 if stop_mode == "rss" else 2147483648,
                )
                cfg["envelope"]["sample_interval_seconds"] = 0.05
                out_dir = tmp_path / "out"
                child = tmp_path / "partial_child.py"
                child.write_text(textwrap.dedent(f"""
                    import json, time
                    from pathlib import Path
                    out = Path({str(out_dir)!r})
                    out.mkdir(parents=True, exist_ok=True)
                    rp = out / "case-pure_momentum_axis-replay.json"
                    rp.write_text('{{"case":"pure_momentum_axis","profiles":50}}\\n', encoding="utf-8")
                    lp = out / {DRIVER.PROGRESS_LEDGER_FILENAME!r}
                    with lp.open("ab") as fh:
                        fh.write((json.dumps({{"kind":"case_completed","case":"pure_momentum_axis","profiles_verified":50}}) + "\\n").encode())
                        fh.flush()
                    time.sleep(5)
                """), encoding="utf-8")
                with mock.patch.object(SUP, "write_console", return_value=True):
                    rc = SUP.supervise(out_dir, [sys.executable, "-B", str(child)], cfg, [child], term_grace=0.5, kill_grace=0.5)
                self.assertEqual(rc, 1)
                ex = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
                self.assertFalse(ex["passed"])
                expected_reason = "wall budget reached" if stop_mode == "wall" else "sampled process-group RSS exceeded threshold"
                self.assertEqual(ex["stop_reason"], expected_reason)
                self.assertEqual(ex["progress_ledger_summary"]["completed_cases"], 1)
                self.assertEqual(ex["progress_ledger_summary"]["profiles_verified"], 50)
                self.assertIn("case_replay_pure_momentum_axis", ex["derived_evidence_sha256"])
                self.assertIn("progress_ledger", ex["derived_evidence_sha256"])

    def test_14_evidence_and_ledger_byte_cap_cannot_silently_become_success(self):
        # (a) Tight progress ledger byte cap triggers EvidenceLimitError.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config(max_progress_ledger_bytes=120))
            out_dir = tmp_path / "out"
            with mock.patch("sys.stdout", io.StringIO()):
                with self.assertRaises(DRIVER.EvidenceLimitError) as ctx:
                    DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _: _make_fake_modules())
            self.assertTrue(ctx.exception.bounded_resource_failure)
            res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])
            self.assertTrue(res["error"]["bounded_resource_failure"])

        # (b) Tight total evidence byte cap triggers EvidenceLimitError on replay bundle write.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config(max_evidence_bytes=8000, max_progress_ledger_bytes=4000))
            out_dir = tmp_path / "out"
            with mock.patch("sys.stdout", io.StringIO()):
                with self.assertRaises(DRIVER.EvidenceLimitError):
                    DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _: _make_fake_modules())
            res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])

    def test_15_supervisor_wall_stop_reaps_descendant_group_and_relay_failure_gating(self):
        # (a) Descendant group reaping under wall stop.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg = _authorized_config(wall_seconds=0.5)
            cfg["envelope"]["sample_interval_seconds"] = 0.05
            out_dir = tmp_path / "out"
            child = tmp_path / "spawn_child.py"
            child.write_text("import subprocess, sys, time\nsubprocess.Popen([sys.executable, '-c', 'import time; time.sleep(30)'])\ntime.sleep(30)\n", encoding="utf-8")
            with mock.patch.object(SUP, "write_console", return_value=True):
                rc = SUP.supervise(out_dir, [sys.executable, "-B", str(child)], cfg, [child], term_grace=0.5, kill_grace=0.5)
            self.assertEqual(rc, 1)
            ex = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertEqual(ex["group_disposition"]["status"], "empty")

        # (b) Nonzero exit and missing result bundle rejected.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg = _authorized_config(wall_seconds=10)
            out_dir = tmp_path / "out"
            child = tmp_path / "fail_child.py"
            child.write_text("import sys; sys.exit(2)\n", encoding="utf-8")
            with mock.patch.object(SUP, "write_console", return_value=True):
                rc = SUP.supervise(out_dir, [sys.executable, "-B", str(child)], cfg, [child])
            self.assertEqual(rc, 1)
            ex = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertEqual(ex["exit_code"], 2)
            self.assertFalse(ex["passed"])

        # (c) Relay error causes supervisor failure even if child exits 0.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg = _authorized_config(wall_seconds=10)
            out_dir = tmp_path / "out"
            child = tmp_path / "echo_child.py"
            child.write_text("print('hello', flush=True)\n", encoding="utf-8")
            with mock.patch.object(SUP, "sanitize_console_line", side_effect=RuntimeError("relay boom")), \
                 mock.patch.object(SUP, "write_console", return_value=True):
                rc = SUP.supervise(out_dir, [sys.executable, "-B", str(child)], cfg, [child])
            self.assertEqual(rc, 1)
            ex = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertFalse(ex["passed"])
            self.assertTrue(ex["relay_errors"])

        # (d) run.sh wrapper refuses null launch_authorization cleanly with non-zero exit.
        with tempfile.TemporaryDirectory() as tmp:
            proc = subprocess.run(
                [str(HERE / "run.sh"), "--module-dir", tmp, "--output-dir", str(Path(tmp) / "out")],
                capture_output=True, text=True, timeout=15,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("launch_authorization is null", proc.stderr)

    def test_16_supervisor_full_console_pipe_never_blocks(self):
        r_fd, w_fd = os.pipe()
        try:
            os.set_blocking(w_fd, False)
            # Fill pipe buffer until EAGAIN.
            chunk = b"x" * 65536
            while True:
                try:
                    os.write(w_fd, chunk)
                except BlockingIOError:
                    break
            fake_stdout = mock.Mock()
            fake_stdout.fileno.return_value = w_fd
            with mock.patch.object(SUP.sys, "stdout", fake_stdout):
                result = SUP.write_console(b"nonblocking-payload\n")
            self.assertFalse(result)
        finally:
            os.close(r_fd)
            os.close(w_fd)

    def test_17_B1_rejects_corrupted_support_summary_and_profile_band_power_metadata(self):
        fault_cases = (
            ("bad_support_scalar_max_ell", r"support\.measured_scalar_max_ell mismatch"),
            ("bad_support_component_modes", r"support\.component_modes mismatch"),
            ("bad_profile_max_ell", r"independent Cartesian reconstruction or metadata mismatch"),
            ("bad_profile_r_power", r"independent Cartesian reconstruction or metadata mismatch"),
        )
        for fault, pattern in fault_cases:
            with self.subTest(fault=fault), tempfile.TemporaryDirectory() as tmp:
                tmp_path = Path(tmp)
                cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config())
                out_dir = tmp_path / "out"
                with mock.patch("sys.stdout", io.StringIO()):
                    with self.assertRaisesRegex(AssertionError, pattern):
                        DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _, f=fault: _make_fake_modules(fault=f))
                res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
                self.assertFalse(res["passed"])
                self.assertTrue(res["incomplete"])
                self.assertEqual(res["failed_case"], "monopole_mixed")

    def test_18_B3_compiler_failure_payload_verification_limit_and_secondary_snapshot_safety(self):
        # (a) Realistic frozen compiler failure callback preserves failure_result in ledger + refreshed shared_budget.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config())
            out_dir = tmp_path / "out"
            with mock.patch("sys.stdout", io.StringIO()):
                with self.assertRaises(FakeCompilerLimitError):
                    DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _: _make_fake_modules(fault="compiler_failure_on_case2"))
            res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])
            self.assertTrue(res["error"]["bounded_resource_failure"])
            self.assertEqual(res["failed_case"], "monopole_mixed")
            ledger_rows = [
                json.loads(line)
                for line in (out_dir / DRIVER.PROGRESS_LEDGER_FILENAME).read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
            comp_fail_rows = [
                row for row in ledger_rows
                if row.get("kind") == "compiler_stage" and row.get("stage") == "spatial_canonical_sources_failure"
            ]
            self.assertEqual(len(comp_fail_rows), 1)
            fr = comp_fail_rows[0]["failure_result"]
            self.assertIsInstance(fr, dict)
            self.assertEqual(fr["phase"], "gram_and_coordinates")
            self.assertIs(fr["bounded_resource_failure"], True)
            self.assertEqual(fr["resource"]["name"], "exact_operations")
            # Shared budget refreshed to include case-2 compiler +50 ops / +20 store over case-1 snapshot.
            c1_replay = json.loads((out_dir / res["case_replay_files"]["pure_momentum_axis"]["filename"]).read_text(encoding="utf-8"))
            self.assertEqual(
                res["shared_budget"]["counts"]["exact_products"],
                c1_replay["shared_budget"]["counts"]["exact_products"] + 50,
            )
            self.assertEqual(
                res["shared_budget"]["counts"]["stored_values"],
                c1_replay["shared_budget"]["counts"]["stored_values"] + 20,
            )

        # (b) Tight verification-operation cap raises VerificationLimitError with bounded_resource_failure & current work.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config(max_verification_exact_operations=2200))
            out_dir = tmp_path / "out"
            with mock.patch("sys.stdout", io.StringIO()):
                with self.assertRaises(DRIVER.VerificationLimitError) as ctx_vl:
                    DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _: _make_fake_modules())
            self.assertTrue(ctx_vl.exception.bounded_resource_failure)
            self.assertEqual(ctx_vl.exception.resource, "exact_operations")
            res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])
            self.assertEqual(res["error"]["exception"], "VerificationLimitError")
            self.assertTrue(res["error"]["bounded_resource_failure"])
            self.assertEqual(res["failed_case"], "monopole_mixed")
            self.assertGreater(res["verification_work"]["verification_exact_operations_used"], 2000)
            self.assertLessEqual(res["verification_work"]["verification_exact_operations_used"], 2200)
            self.assertGreaterEqual(
                res["shared_budget"]["counts"]["exact_products"],
                res["verification_work"]["verification_exact_operations_used"],
            )

        # (c) Secondary snapshot failure inside except must NEVER replace the primary exception.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            cfg_path = _write_json(tmp_path / "cfg.json", _authorized_config())
            out_dir = tmp_path / "out"
            mods = _make_fake_modules(fault="angular_support_on_case2")
            orig_snapshot = FakeWorkBudget.snapshot
            snap_calls = {"n": 0}
            def flaky_snapshot(self_budget):
                snap_calls["n"] += 1
                # Succeed during case 1, then crash when refreshed in except during case-2 failure.
                if snap_calls["n"] >= 4:
                    raise RuntimeError("secondary snapshot crash")
                return orig_snapshot(self_budget)
            with mock.patch.object(FakeWorkBudget, "snapshot", new=flaky_snapshot), \
                 mock.patch("sys.stdout", io.StringIO()):
                with self.assertRaises(FakeAngularSupportError):
                    DRIVER.run_driver(cfg_path, out_dir, module_loader=lambda _: mods)
            res = json.loads((out_dir / DRIVER.RESULT_FILENAME).read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])
            self.assertEqual(res["error"]["exception"], "FakeAngularSupportError")
            self.assertIn("secondary snapshot crash", res["snapshot_refresh_errors"]["shared_budget"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
