"""Probe P3: From-scratch exact Gaussian-rational (Q[i]) 4D tree Feynman calculation of
gamma gamma -> gamma gamma from HMRV 2203.08164v2 Eq. (1.1).

INDEPENDENCE POLICY: Zero builder (@photon) source files are imported or executed here.
Uses pure exact Python fractions.Fraction arithmetic (zero floating-point rounding) to
upgrade @photon Unit A1b-4's 1e-15 float modulus-only check to exact rational signed (+1)
and modulus verification for all 4 HMRV Eq. (2.12) terms at exact Pythagorean angles
cos(theta) in {3/5, 5/13, 8/17}, plus exact linearized Weyl symmetries & diff invariance,
exact photon Ward & graviton conservation identities, and exact W -> R, 2*beta, -beta
mutations.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Fr
import json
import pathlib
import time

from verdict import grade_p3_beta_map

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = AUDIT_DIR / "results"
OUT_JSON = RESULTS_DIR / "p3_beta_map.json"

ETA = (Fr(-1), Fr(1), Fr(1), Fr(1))
PYTHAGOREAN_ANGLES = (
    (3, 4, 5),
    (5, 12, 13),
    (8, 15, 17),
)


class Qi:
    """Exact Gaussian rational a + b*i with a, b in fractions.Fraction."""

    __slots__ = ("re", "im")

    def __init__(self, re: Fr | int = 0, im: Fr | int = 0) -> None:
        self.re = re if isinstance(re, Fr) else Fr(re)
        self.im = im if isinstance(im, Fr) else Fr(im)

    def __add__(self, o: Qi | Fr | int) -> Qi:
        if isinstance(o, Qi):
            return Qi(self.re + o.re, self.im + o.im)
        return Qi(self.re + o, self.im)

    def __sub__(self, o: Qi | Fr | int) -> Qi:
        if isinstance(o, Qi):
            return Qi(self.re - o.re, self.im - o.im)
        return Qi(self.re - o, self.im)

    def __neg__(self) -> Qi:
        return Qi(-self.re, -self.im)

    def __mul__(self, o: Qi | Fr | int) -> Qi:
        if isinstance(o, Qi):
            return Qi(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
        return Qi(self.re * o, self.im * o)

    def __rmul__(self, o: Fr | int) -> Qi:
        return Qi(self.re * o, self.im * o)

    def __truediv__(self, o: Qi | Fr | int) -> Qi:
        if isinstance(o, Qi):
            den = o.re * o.re + o.im * o.im
            return Qi((self.re * o.re + self.im * o.im) / den, (self.im * o.re - self.re * o.im) / den)
        return Qi(self.re / o, self.im / o)

    def __eq__(self, o: object) -> bool:
        if isinstance(o, Qi):
            return self.re == o.re and self.im == o.im
        if isinstance(o, (int, Fr)):
            return self.re == o and self.im == 0
        return NotImplemented

    def is_zero(self) -> bool:
        return self.re == 0 and self.im == 0

    def is_real(self) -> bool:
        return self.im == 0

    def to_str(self) -> str:
        if self.im == 0:
            return str(self.re)
        return f"({self.re})+({self.im})*I"


ZERO = Qi(0, 0)
I_UNIT = Qi(0, 1)


def dot4_real(a: list[Fr], b: list[Fr]) -> Fr:
    return sum((ETA[m] * a[m] * b[m] for m in range(4)), Fr(0))


def dot4_qi(a: list[Fr], b: list[Qi]) -> Qi:
    acc = ZERO
    for m in range(4):
        acc = acc + b[m] * (ETA[m] * a[m])
    return acc


def linearized_riemann_and_weyl_real(q: list[Fr], h: list[list[Fr]]) -> tuple[list, list]:
    """Exact rational MTW linearized Riemann R^{(1)}_{mnrs} and 4D Weyl W^{(1)}_{mnrs}
    for g_{mn} = eta_{mn} + (2/M_P) h_{mn} (M_P=1), incoming graviton momentum q.
    """
    qd = [ETA[m] * q[m] for m in range(4)]
    R1 = [
        [
            [
                [
                    qd[m] * qd[r] * h[n][s]
                    - qd[m] * qd[s] * h[n][r]
                    - qd[n] * qd[r] * h[m][s]
                    + qd[n] * qd[s] * h[m][r]
                    for s in range(4)
                ]
                for r in range(4)
            ]
            for n in range(4)
        ]
        for m in range(4)
    ]
    Ric1 = [[sum((ETA[m] * R1[m][n][m][s] for m in range(4)), Fr(0)) for s in range(4)] for n in range(4)]
    Rsc1 = sum((ETA[n] * Ric1[n][n] for n in range(4)), Fr(0))
    W1 = [
        [
            [
                [
                    R1[m][n][r][s]
                    - Fr(1, 2)
                    * (
                        (ETA[m] if m == r else Fr(0)) * Ric1[n][s]
                        - (ETA[m] if m == s else Fr(0)) * Ric1[n][r]
                        - (ETA[n] if n == r else Fr(0)) * Ric1[m][s]
                        + (ETA[n] if n == s else Fr(0)) * Ric1[m][r]
                    )
                    + Fr(1, 6)
                    * Rsc1
                    * (
                        (ETA[m] if m == r else Fr(0)) * (ETA[n] if n == s else Fr(0))
                        - (ETA[m] if m == s else Fr(0)) * (ETA[n] if n == r else Fr(0))
                    )
                    for s in range(4)
                ]
                for r in range(4)
            ]
            for n in range(4)
        ]
        for m in range(4)
    ]
    return R1, W1


def verify_linearized_weyl_symmetries() -> dict[str, bool]:
    q = [Fr(7, 3), Fr(-2, 5), Fr(11, 7), Fr(3, 2)]
    h = [
        [Fr(2, 3), Fr(-1, 2), Fr(4, 5), Fr(1, 7)],
        [Fr(-1, 2), Fr(5, 3), Fr(-3, 4), Fr(2, 9)],
        [Fr(4, 5), Fr(-3, 4), Fr(-1, 3), Fr(7, 5)],
        [Fr(1, 7), Fr(2, 9), Fr(7, 5), Fr(3, 8)],
    ]
    _, W1 = linearized_riemann_and_weyl_real(q, h)
    r4 = range(4)
    antisym_ok = all(W1[m][n][r][s] == -W1[n][m][r][s] and W1[m][n][r][s] == -W1[m][n][s][r]
                     for m in r4 for n in r4 for r in r4 for s in r4)
    pair_ok = all(W1[m][n][r][s] == W1[r][s][m][n] for m in r4 for n in r4 for r in r4 for s in r4)
    bianchi_ok = all(W1[m][n][r][s] + W1[m][r][s][n] + W1[m][s][n][r] == 0
                     for m in r4 for n in r4 for r in r4 for s in r4)
    traceless_ok = all(sum((ETA[m] * W1[m][n][m][s] for m in r4), Fr(0)) == 0 for n in r4 for s in r4)
    nontrivial = any(W1[m][n][r][s] != 0 for m in r4 for n in r4 for r in r4 for s in r4)

    qd = [ETA[m] * q[m] for m in r4]
    xi = [Fr(3, 5), Fr(-7, 2), Fr(1, 4), Fr(9, 7)]
    h_diff = [[qd[m] * xi[n] + qd[n] * xi[m] for n in r4] for m in r4]
    R_diff, W_diff = linearized_riemann_and_weyl_real(q, h_diff)
    diff_inv_ok = all(R_diff[m][n][r][s] == 0 and W_diff[m][n][r][s] == 0
                      for m in r4 for n in r4 for r in r4 for s in r4)

    return {
        "antisymmetry_exact": antisym_ok,
        "pair_symmetry_exact": pair_ok,
        "algebraic_bianchi_exact": bianchi_ok,
        "traceless_exact": traceless_ok,
        "nontrivial_weyl": nontrivial,
        "linearized_diff_invariance_exact": diff_inv_ok,
        "all_ok": all((antisym_ok, pair_ok, bianchi_ok, traceless_ok, nontrivial, diff_inv_ok)),
    }


def field_strength_qi(k: list[Fr], eps: list[Qi]) -> list[list[Qi]]:
    kd = [ETA[m] * k[m] for m in range(4)]
    ed = [eps[m] * ETA[m] for m in range(4)]
    return [[I_UNIT * (ed[n] * kd[m] - ed[m] * kd[n]) for n in range(4)] for m in range(4)]


def vertex_minimal(k1: list[Fr], e1: list[Qi], k2: list[Fr], e2: list[Qi]) -> list[list[Qi]]:
    F1 = field_strength_qi(k1, e1)
    F2 = field_strength_qi(k2, e2)
    F1F2 = ZERO
    for a in range(4):
        for b in range(4):
            F1F2 = F1F2 + (F1[a][b] * F2[a][b]) * (ETA[a] * ETA[b])
    V = [[ZERO] * 4 for _ in range(4)]
    for m in range(4):
        for n in range(4):
            t1 = ZERO
            for l in range(4):
                t1 = t1 + (F1[m][l] * F2[n][l] + F1[n][l] * F2[m][l]) * ETA[l]
            if m == n:
                t1 = t1 - F1F2 * (Fr(1, 2) * ETA[m])
            V[m][n] = t1
    return V


def build_weyl_basis_tensors(q: list[Fr], use_weyl: bool = True) -> dict[tuple[int, int], list[tuple[int, int, int, int, Fr]]]:
    """Precompute sparse nonzero entries of W^{(1)}(q; h^{(ab)}) (or R^{(1)}) for all 10 symmetric basis tensors."""
    sparse: dict[tuple[int, int], list[tuple[int, int, int, int, Fr]]] = {}
    for a in range(4):
        for b in range(a, 4):
            h_basis = [
                [
                    (Fr(1, 2) if (x == a and y == b) else Fr(0))
                    + (Fr(1, 2) if (x == b and y == a) else Fr(0))
                    for y in range(4)
                ]
                for x in range(4)
            ]
            R1, W1 = linearized_riemann_and_weyl_real(q, h_basis)
            T1 = W1 if use_weyl else R1
            entries: list[tuple[int, int, int, int, Fr]] = []
            for m in range(4):
                for n in range(4):
                    for r in range(4):
                        for s in range(4):
                            v = T1[m][n][r][s]
                            if v != 0:
                                entries.append((m, n, r, s, v))
            sparse[(a, b)] = entries
    return sparse


def vertex_beta(
    k1: list[Fr],
    e1: list[Qi],
    k2: list[Fr],
    e2: list[Qi],
    use_weyl: bool = True,
    precomputed: dict[tuple[int, int], list[tuple[int, int, int, int, Fr]]] | None = None,
) -> list[list[Qi]]:
    q = [-(k1[m] + k2[m]) for m in range(4)]
    sparse = precomputed if precomputed is not None else build_weyl_basis_tensors(q, use_weyl=use_weyl)
    F1 = field_strength_qi(k1, e1)
    F2 = field_strength_qi(k2, e2)
    F1u = [[F1[m][n] * (ETA[m] * ETA[n]) for n in range(4)] for m in range(4)]
    F2u = [[F2[m][n] * (ETA[m] * ETA[n]) for n in range(4)] for m in range(4)]

    V = [[ZERO] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(a, 4):
            acc = ZERO
            for m, n, r, s, coeff in sparse[(a, b)]:
                acc = acc + (F1u[m][n] * F2u[r][s]) * coeff
            val_dn = acc * (Fr(2) * ETA[a] * ETA[b])
            V[a][b] = val_dn
            V[b][a] = val_dn
    return V


def contract_de_donder(Va: list[list[Qi]], Vb: list[list[Qi]], p: list[Fr]) -> Qi:
    p2 = dot4_real(p, p)
    trA = ZERO
    trB = ZERO
    for m in range(4):
        trA = trA + Va[m][m] * ETA[m]
        trB = trB + Vb[m][m] * ETA[m]
    ab = ZERO
    for m in range(4):
        for n in range(4):
            ab = ab + (Va[m][n] * Vb[m][n]) * (ETA[m] * ETA[n])
    return (ab - (trA * trB) * Fr(1, 2)) / p2


def pythagorean_kinematics(a: int, b: int, c: int):
    assert a * a + b * b == c * c
    cos_t = Fr(a, c)
    sin_t = Fr(b, c)
    ks = [
        [Fr(1), Fr(0), Fr(0), Fr(1)],
        [Fr(1), Fr(0), Fr(0), Fr(-1)],
        [Fr(-1), -sin_t, Fr(0), -cos_t],
        [Fr(-1), sin_t, Fr(0), cos_t],
    ]
    s = -dot4_real([ks[0][m] + ks[1][m] for m in range(4)], [ks[0][m] + ks[1][m] for m in range(4)])
    t = -dot4_real([ks[0][m] + ks[3][m] for m in range(4)], [ks[0][m] + ks[3][m] for m in range(4)])
    u = -dot4_real([ks[0][m] + ks[2][m] for m in range(4)], [ks[0][m] + ks[2][m] for m in range(4)])
    assert s + t + u == 0
    assert all(dot4_real(k, k) == 0 for k in ks)

    def eps_scaled(idx: int, hel: int) -> list[Qi]:
        hi = Qi(0, hel)
        if idx == 0:
            return [ZERO, Qi(1), hi, ZERO]
        if idx == 1:
            return [ZERO, Qi(-1), hi, ZERO]
        if idx == 2:
            return [ZERO, Qi(cos_t), hi, Qi(-sin_t)]
        return [ZERO, Qi(-cos_t), hi, Qi(sin_t)]

    return ks, (s, t, u), eps_scaled


def verify_ward_and_conservation() -> dict[str, bool]:
    ks, _, eps_scaled = pythagorean_kinematics(3, 4, 5)
    k1, k2 = ks[0], ks[2]
    e1, e2 = eps_scaled(0, 1), eps_scaled(2, -1)
    k1_qi = [Qi(x) for x in k1]
    k2_qi = [Qi(x) for x in k2]
    q = [-(k1[m] + k2[m]) for m in range(4)]

    transverse_ok = (dot4_qi(k1, e1).is_zero() and dot4_qi(k2, e2).is_zero())
    ward_min_1 = all(x.is_zero() for row in vertex_minimal(k1, k1_qi, k2, e2) for x in row)
    ward_min_2 = all(x.is_zero() for row in vertex_minimal(k1, e1, k2, k2_qi) for x in row)
    ward_beta_1 = all(x.is_zero() for row in vertex_beta(k1, k1_qi, k2, e2, use_weyl=True) for x in row)
    ward_beta_2 = all(x.is_zero() for row in vertex_beta(k1, e1, k2, k2_qi, use_weyl=True) for x in row)

    Vm = vertex_minimal(k1, e1, k2, e2)
    Vb = vertex_beta(k1, e1, k2, e2, use_weyl=True)
    cons_min = all(
        sum((Vm[m][n] * (ETA[m] * q[m]) for m in range(4)), ZERO).is_zero() for n in range(4)
    )
    cons_beta = all(
        sum((Vb[m][n] * (ETA[m] * q[m]) for m in range(4)), ZERO).is_zero() for n in range(4)
    )
    return {
        "transverse_exact": transverse_ok,
        "photon_ward_min_leg1": ward_min_1,
        "photon_ward_min_leg2": ward_min_2,
        "photon_ward_beta_leg1": ward_beta_1,
        "photon_ward_beta_leg2": ward_beta_2,
        "graviton_conservation_min": cons_min,
        "graviton_conservation_beta": cons_beta,
        "all_ok": all((transverse_ok, ward_min_1, ward_min_2, ward_beta_1, ward_beta_2, cons_min, cons_beta)),
    }


def compute_channel_amplitudes(
    a: int,
    b: int,
    c: int,
    use_weyl: bool = True,
    beta_scale: Fr = Fr(1),
) -> dict[str, object]:
    """Compute exact (beta^0, beta^1, beta^2) Gaussian-rational coefficients across all 5 helicity channels."""
    ks, (s, t, u), eps_scaled = pythagorean_kinematics(a, b, c)

    # Precompute sparse Weyl/Riemann tensors for the 3 channel momenta (even in q so shared by both vertices!)
    ch_pairs = ((0, 1, 2, 3), (0, 3, 1, 2), (0, 2, 1, 3))
    ch_data = []
    for i, j, k, l in ch_pairs:
        p = [ks[i][m] + ks[j][m] for m in range(4)]
        sparse = build_weyl_basis_tensors(p, use_weyl=use_weyl)
        ch_data.append((i, j, k, l, p, sparse))

    def eval_hels_poly(hels: tuple[int, int, int, int]) -> tuple[Qi, Qi, Qi]:
        es = [eps_scaled(idx, hels[idx]) for idx in range(4)]
        c0 = ZERO
        c1 = ZERO
        c2 = ZERO
        for i, j, k, l, p, sparse in ch_data:
            Vm1 = vertex_minimal(ks[i], es[i], ks[j], es[j])
            Vb1 = vertex_beta(ks[i], es[i], ks[j], es[j], use_weyl=use_weyl, precomputed=sparse)
            Vm2 = vertex_minimal(ks[k], es[k], ks[l], es[l])
            Vb2 = vertex_beta(ks[k], es[k], ks[l], es[l], use_weyl=use_weyl, precomputed=sparse)
            c0 = c0 + contract_de_donder(Vm1, Vm2, p)
            c1 = c1 + (contract_de_donder(Vm1, Vb2, p) + contract_de_donder(Vb1, Vm2, p)) * beta_scale
            c2 = c2 + contract_de_donder(Vb1, Vb2, p) * (beta_scale * beta_scale)
        return (c0 / Fr(4), c1 / Fr(4), c2 / Fr(4))

    hmrv_expected: dict[str, tuple[tuple[int, int, int, int], tuple[Fr, Fr, Fr]]] = {
        "g_s_ppmm": ((1, 1, -1, -1), (s ** 3 / (t * u), Fr(0), 4 * s * t * u - Fr(2, 3) * s ** 3)),
        "h_pppm": ((1, 1, 1, -1), (Fr(0), s ** 2 + t ** 2 + u ** 2, Fr(0))),
        "g_u_pmpm": ((1, -1, 1, -1), (u ** 3 / (s * t), Fr(0), 4 * u * s * t - Fr(2, 3) * u ** 3)),
        "g_t_pmmp": ((1, -1, -1, 1), (t ** 3 / (s * u), Fr(0), 4 * t * s * u - Fr(2, 3) * t ** 3)),
        "f_pppp": ((1, 1, 1, 1), (Fr(0), Fr(0), 10 * s * t * u)),
    }

    channels: dict[str, dict[str, dict[str, str]]] = {}
    all_signed_exact = True
    all_modulus_exact = True

    for name, (hels, ref_tuple) in hmrv_expected.items():
        comp_tuple = eval_hels_poly(hels)
        terms: dict[str, dict[str, str]] = {}
        for deg in (0, 1, 2):
            cM = comp_tuple[deg]
            cR = ref_tuple[deg]
            if not cM.is_zero() or cR != 0:
                if cR != 0:
                    ratio = cM / cR
                    if ratio != 1:
                        all_signed_exact = False
                    if not (ratio.is_real() and abs(ratio.re) == 1):
                        all_modulus_exact = False
                    ratio_str = ratio.to_str()
                else:
                    all_signed_exact = False
                    all_modulus_exact = False
                    ratio_str = "SPURIOUS_NONZERO"
                terms[f"beta^{deg}"] = {
                    "computed": cM.to_str(),
                    "hmrv_eq_2_12": str(cR),
                    "signed_ratio": ratio_str,
                }
        channels[name] = terms

    parity_ok = True
    if use_weyl and beta_scale == 1:
        for hels in ((1, 1, -1, -1), (1, 1, 1, -1), (1, -1, 1, -1), (1, 1, 1, 1)):
            p_pos = eval_hels_poly(hels)
            p_neg = eval_hels_poly(tuple(-h for h in hels))  # type: ignore[arg-type]
            if p_pos != p_neg:
                parity_ok = False

    return {
        "triple": [a, b, c],
        "cos_theta": f"{a}/{c}",
        "sin_theta": f"{b}/{c}",
        "mandelstam": {"s": str(s), "t": str(t), "u": str(u)},
        "channels": channels,
        "all_signed_ratios_equal_plus_one": all_signed_exact,
        "all_modulus_ratios_equal_one": all_modulus_exact,
        "parity_exact": parity_ok,
    }


def run_p3() -> dict[str, object]:
    t0 = time.monotonic()
    weyl_sym = verify_linearized_weyl_symmetries()
    ward_cons = verify_ward_and_conservation()

    angle_results = [compute_channel_amplitudes(a, b, c, use_weyl=True) for a, b, c in PYTHAGOREAN_ANGLES]

    w_to_r_results = [compute_channel_amplitudes(a, b, c, use_weyl=False) for a, b, c in PYTHAGOREAN_ANGLES]
    w_to_r_f_ratios = [res["channels"]["f_pppp"]["beta^2"]["signed_ratio"] for res in w_to_r_results]
    w_to_r_h_ratios = [res["channels"]["h_pppm"]["beta^1"]["signed_ratio"] for res in w_to_r_results]
    w_to_r_gu_ratios = [res["channels"]["g_u_pmpm"]["beta^2"]["signed_ratio"] for res in w_to_r_results]
    w_to_r_detected = (
        all(r == "6/5" for r in w_to_r_f_ratios)
        and all(r == "1" for r in w_to_r_h_ratios)
        and all(r != "1" for r in w_to_r_gu_ratios)
        and all("beta^1" in res["channels"]["g_s_ppmm"] for res in w_to_r_results)
    )

    mut_2beta = compute_channel_amplitudes(3, 4, 5, use_weyl=True, beta_scale=Fr(2))
    mut_2beta_detected = (
        mut_2beta["channels"]["h_pppm"]["beta^1"]["signed_ratio"] == "2"
        and mut_2beta["channels"]["f_pppp"]["beta^2"]["signed_ratio"] == "4"
        and mut_2beta["channels"]["g_u_pmpm"]["beta^2"]["signed_ratio"] == "4"
    )

    mut_neg_beta = compute_channel_amplitudes(3, 4, 5, use_weyl=True, beta_scale=Fr(-1))
    mut_neg_beta_detected = (
        mut_neg_beta["channels"]["h_pppm"]["beta^1"]["signed_ratio"] == "-1"
        and mut_neg_beta["channels"]["f_pppp"]["beta^2"]["signed_ratio"] == "1"
        and mut_neg_beta["channels"]["g_u_pmpm"]["beta^2"]["signed_ratio"] == "1"
    )

    all_four_exact = all(res["all_modulus_ratios_equal_one"] and res["parity_exact"] for res in angle_results)
    signed_ok = all(res["all_signed_ratios_equal_plus_one"] for res in angle_results)

    grade = grade_p3_beta_map(
        weyl_symmetries_exact=weyl_sym["all_ok"],
        ward_identities_exact=ward_cons["all_ok"],
        all_four_hmrv_terms_exact=all_four_exact,
        signed_phase_check_ok=signed_ok,
        w_to_r_mutation_detected=(w_to_r_detected and mut_2beta_detected and mut_neg_beta_detected),
        minor_corrections=0,
    )

    return {
        "probe": "P3_exact_rational_beta_amplitude_map",
        "grade": grade,
        "weyl_symmetries": weyl_sym,
        "ward_and_conservation": ward_cons,
        "pythagorean_angle_checks": angle_results,
        "all_four_hmrv_terms_exact": all_four_exact,
        "signed_phase_check_ok": signed_ok,
        "mutations": {
            "W_to_R_all_3_angles": {
                "f_beta2_ratios": w_to_r_f_ratios,
                "h_beta1_ratios": w_to_r_h_ratios,
                "g_u_beta2_ratios": w_to_r_gu_ratios,
                "spurious_g_s_beta1_present": all("beta^1" in res["channels"]["g_s_ppmm"] for res in w_to_r_results),
                "detected": w_to_r_detected,
            },
            "scale_beta_by_2": {
                "h_beta1_ratio": mut_2beta["channels"]["h_pppm"]["beta^1"]["signed_ratio"],
                "f_beta2_ratio": mut_2beta["channels"]["f_pppp"]["beta^2"]["signed_ratio"],
                "g_u_beta2_ratio": mut_2beta["channels"]["g_u_pmpm"]["beta^2"]["signed_ratio"],
                "detected": mut_2beta_detected,
            },
            "flip_beta_sign": {
                "h_beta1_ratio": mut_neg_beta["channels"]["h_pppm"]["beta^1"]["signed_ratio"],
                "f_beta2_ratio": mut_neg_beta["channels"]["f_pppp"]["beta^2"]["signed_ratio"],
                "g_u_beta2_ratio": mut_neg_beta["channels"]["g_u_pmpm"]["beta^2"]["signed_ratio"],
                "detected": mut_neg_beta_detected,
                "note": "Proves beta^2-only amplitudes (f, g_s, g_u) are blind to beta -> -beta while signed h(+++-) flips to -1.",
            },
        },
        "elapsed_seconds": round(time.monotonic() - t0, 3),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Probe P3 (exact Gaussian-rational 4D tree Feynman beta map).")
    parser.add_argument("--write", action="store_true", help="Write results/p3_beta_map.json")
    args = parser.parse_args()

    res = run_p3()
    if args.write:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "probe": res["probe"],
        "grade": res["grade"],
        "weyl_symmetries_ok": res["weyl_symmetries"]["all_ok"],
        "ward_and_conservation_ok": res["ward_and_conservation"]["all_ok"],
        "all_four_hmrv_terms_exact": res["all_four_hmrv_terms_exact"],
        "signed_phase_check_ok": res["signed_phase_check_ok"],
        "w_to_r_f_ratios": res["mutations"]["W_to_R_all_3_angles"]["f_beta2_ratios"],
        "w_to_r_gu_ratios": res["mutations"]["W_to_R_all_3_angles"]["g_u_beta2_ratios"],
        "flip_beta_sign_h_ratio": res["mutations"]["flip_beta_sign"]["h_beta1_ratio"],
        "elapsed_seconds": res["elapsed_seconds"],
    }, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
