"""Probe 1 (exact part): level-wise UV residue projections in exact rational arithmetic.

For every Virasoro-Shapiro level n the imaginary part of the smeared UV amplitude is a positive weight
w(alpha/n) times the level polynomial R_n(theta) = prod_{k<n} (k - n theta)^2 (plus, for the mech_c
heterotic channels, the delta residues). The UV split is ghost-free level by level when the projection
of (channel prefactor) x R_n onto each partial wave is non-negative, and for the coupled 3x3 block when
the 3x3 matrix of projections is positive semidefinite. All projections here are exact rationals
(python-flint fmpq); the 3x3 test uses exact principal minors after the congruence D = diag(1/k_a),
k_lambda = sqrt((J + lambda)! (J - lambda)!), which removes the square roots of the Wigner d-functions.

Writes results/p1_exact_levels.json.
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import flint

LANE = Path(__file__).resolve().parent
RESULTS = LANE / "results"

# Level ranges: n <= floor(100.5 / a_w) for the supports [1, 2] (mech_b) and [0.85, 2.5] (mech_c)
N_MAX = {"mech_b_sm48_pole_free": 100, "mech_c_sm48_hybrid": 118}
C_BETA = Fraction(16, 25)  # 4 beta0^2 with beta0 = 2/5 (mech_c)
J_MAX = 60
TWOJ_MAX = 79

# W45 spin lists (p1_chiral_5channel_smatrix.py SPINS_*), used only to label W45-listed spins
W45_SPINS = {
    "hh_pp": set(range(0, 41, 2)),
    "gg_pp": set(range(0, 31, 2)),
    "psipsi_pp": set(range(0, 31, 2)),
    "hh_pm": set(range(4, 31)),
    "coupled_3x3": set(range(2, 31)),
    "hg_pp": set(range(1, 31)),
    "hg_pm": set(range(3, 31)),
    "hpsi_32": set(range(3, 60, 2)),
    "hpsi_52": set(range(5, 60, 2)),
    "gpsi_12": set(range(1, 60, 2)),
    "gpsi_32": set(range(3, 60, 2)),
}
EXTENDED = {
    "hh_pp": set(range(42, 61, 2)), "gg_pp": set(), "psipsi_pp": set(),
    "hh_pm": set(range(31, 61)), "coupled_3x3": set(range(31, 61)),
    "hg_pp": set(range(31, 61)), "hg_pm": set(range(31, 61)),
    "hpsi_32": set(range(61, 80, 2)), "hpsi_52": set(range(61, 80, 2)),
    "gpsi_12": set(range(61, 80, 2)), "gpsi_32": set(range(61, 80, 2)),
}

# Channel prefactors on the theta axis (|u| = s (1 - theta), |t| = s theta), doubled exponents (2A, 2B):
# prefactor = s^k (1 - theta)^(A) theta^(B); the overall s^k is a positive constant per alpha.
PREF2 = {
    "hh_pp": (0, 0), "gg_pp": (0, 0), "psipsi_pp": (0, 0),
    "hh_pm": (8, 0), "gg_pm": (8, 0), "psipsi_pm": (8, 0),
    "hg_pp": (2, 0), "hg_pm": (6, 0),
    "hpsi_32": (3, 0), "hpsi_52": (5, 0),
    "gpsi_12": (5, 0), "gpsi_32": (7, 0),
    "hh_to_gg_pm": (6, 2), "hh_to_psi_pm": (5, 3), "gg_to_psi_pm": (7, 1),
}
PREF2_REPAIRED = dict(PREF2)
PREF2_REPAIRED.update({"gpsi_12": (3, 0), "gpsi_32": (5, 0), "gg_to_psi_pm": (5, 3)})

# Doubled helicity labels (2 lambda, 2 mu) of the Wigner d-function per channel
D2 = {
    "hh_pp": (0, 0), "gg_pp": (0, 0), "psipsi_pp": (0, 0),
    "hh_pm": (8, 8), "gg_pm": (4, 4), "psipsi_pm": (2, 2),
    "hg_pp": (2, 2), "hg_pm": (6, 6),
    "hpsi_32": (3, 3), "hpsi_52": (5, 5), "gpsi_12": (1, 1), "gpsi_32": (3, 3),
    "hh_to_gg_pm": (8, 4), "hh_to_psi_pm": (8, 2), "gg_to_psi_pm": (4, 2),
}

# Relative sign of the gamma-gamma -> psi-psibar off-diagonal. Magnitudes come from the tree-level
# structure; the sign is the one for which the exactly rank-1 leading-level residue (J = 2n + 2) is
# g g^T (3-cycle product >= 0), as required by a unitary (positively weighted Virasoro-Shapiro) completion.
OFFDIAG_SIGN = {"lane": {}, "repaired_naive_sign": {}, "repaired": {"gg_to_psi_pm": -1}}

TH = flint.fmpq_poly([0, 1])
OMT = flint.fmpq_poly([1, -1])


def level_poly(n: int) -> flint.fmpq_poly:
    p = flint.fmpq_poly([1])
    for k in range(1, n):
        f = flint.fmpq_poly([k, -n])
        p = p * f * f
    return p


def level_poly_het_pp(n: int) -> flint.fmpq_poly:
    cb = flint.fmpq(C_BETA.numerator, C_BETA.denominator)
    br = flint.fmpq_poly([1]) - flint.fmpq_poly([0, 1, -1]) * (cb * n * n / (n + 1))
    return level_poly(n) * br


def level_poly_het_pm(n: int) -> flint.fmpq_poly:
    cb = flint.fmpq(C_BETA.numerator, C_BETA.denominator)
    if n == 1:
        return flint.fmpq_poly([1]) * (1 + cb)
    p = flint.fmpq_poly([1])
    for k in range(1, n - 1):
        f = flint.fmpq_poly([k, -n])
        p = p * f * f
    lin = flint.fmpq_poly([n - 1, -n])
    return p * lin * (lin - flint.fmpq_poly([0, 1]) * (cb * n * n))


def wigner_q(twoJ: int, two_l: int, two_m: int, pref2: tuple[int, int]) -> flint.fmpq_poly:
    """Rational polynomial q with d^J_{lam mu}(theta) (1-theta)^(A/2) theta^(B/2) = k_lam k_mu q(theta).

    Wigner (first index lam, second index mu, d^j_{lam mu} = <j lam| exp(-i beta J_y) |j mu>):
      d^j_{lam mu} = sqrt((j+lam)!(j-lam)!(j+mu)!(j-mu)!) sum_s (-1)^(lam - mu + s)
                     / ((j + mu - s)! s! (lam - mu + s)! (j - lam - s)!) cos^(2j + mu - lam - 2s) sin^(lam - mu + 2s)
    with cos^2(beta/2) = 1 - theta, sin^2(beta/2) = theta; (A, B) = pref2 are doubled exponents.
    """
    out = flint.fmpq_poly([0])
    for s in range(0, twoJ + 1):
        a1 = (twoJ + two_m) // 2 - s
        a3 = (two_l - two_m) // 2 + s
        a4 = (twoJ - two_l) // 2 - s
        if min(a1, a3, a4) < 0:
            continue
        sign = -1 if a3 % 2 else 1
        den = math.factorial(a1) * math.factorial(s) * math.factorial(a3) * math.factorial(a4)
        e_c = twoJ + (two_m - two_l) // 2 - 2 * s   # power of cos(beta/2) = doubled power of (1 - theta)
        e_s = (two_l - two_m) // 2 + 2 * s          # power of sin(beta/2) = doubled power of theta
        e_omt2 = e_c + pref2[0]
        e_th2 = e_s + pref2[1]
        if (e_omt2 % 2) or (e_th2 % 2) or e_omt2 < 0 or e_th2 < 0:
            raise ValueError(f"non-polynomial integrand 2J={twoJ} 2lam={two_l} 2mu={two_m} pref2={pref2}")
        term = (OMT ** (e_omt2 // 2)) * (TH ** (e_th2 // 2))
        out = out + term * flint.fmpq(sign, den)
    return out


def kfac(twoJ: int, two_m: int) -> int:
    """k_m^2 = (J + m)! (J - m)!"""
    return math.factorial((twoJ + two_m) // 2) * math.factorial((twoJ - two_m) // 2)


def project(q: flint.fmpq_poly, R: flint.fmpq_poly) -> flint.fmpq:
    """int_0^1 q(theta) R(theta) d theta, exact."""
    prim = (q * R).integral()
    return prim(flint.fmpq(1))


def sign_str(x: flint.fmpq) -> int:
    return (x > 0) - (x < 0)


def psd_exact(Q: list[list[flint.fmpq]]) -> tuple[bool, list[int]]:
    """Exact PSD test of a symmetric rational matrix by all principal minors (sizes 1..3)."""
    nloc = len(Q)
    signs = []
    ok = True
    import itertools
    for r in range(1, nloc + 1):
        for idx in itertools.combinations(range(nloc), r):
            sub = flint.fmpq_mat([[Q[i][j] for j in idx] for i in idx])
            d = sub.det()
            sg = sign_str(d)
            signs.append(sg)
            if sg < 0:
                ok = False
    return ok, signs


def run(n_limit: dict[str, int] | None = None) -> dict:
    n_limit = n_limit or N_MAX
    nmax = max(n_limit.values())
    single = ["hh_pp", "gg_pp", "psipsi_pp", "hh_pm", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32"]
    spins = {}
    for ch in single:
        two_l, two_m = D2[ch]
        if two_l % 2:
            spins[ch] = list(range(max(abs(two_l), abs(two_m)), TWOJ_MAX + 1, 2))
        else:
            lo = max(abs(two_l), abs(two_m))
            if ch in ("hh_pp", "gg_pp", "psipsi_pp"):
                spins[ch] = [2 * J for J in range(0, J_MAX + 1, 2)]
            else:
                spins[ch] = list(range(lo, 2 * J_MAX + 1, 2))
    variants = {"lane": PREF2, "repaired_naive_sign": PREF2_REPAIRED, "repaired": PREF2_REPAIRED}
    # q polynomials per variant / channel / spin
    qcache: dict[tuple, flint.fmpq_poly] = {}
    kmax = 0
    for var, pref in variants.items():
        for ch in single + ["gg_pm", "psipsi_pm", "hh_to_gg_pm", "hh_to_psi_pm", "gg_to_psi_pm"]:
            two_l, two_m = D2[ch]
            if ch in spins:
                sp = spins[ch]
            else:
                sp = list(range(8 if ch.startswith("hh") else max(two_l, two_m), 2 * J_MAX + 1, 2))
            for tJ in sp:
                key = (var, ch, tJ)
                q = wigner_q(tJ, two_l, two_m, pref[ch])
                qcache[key] = q
                kmax = max(kmax, q.degree())
    # level polynomials and moments
    levels = {}
    for n in range(1, nmax + 1):
        levels[n] = {"uv": level_poly(n), "het_pp": level_poly_het_pp(n), "het_pm": level_poly_het_pm(n)}
    out = {"schema_version": "w46_xfermionscat_p1_exact_levels_v1", "n_max": n_limit, "J_max": J_MAX,
           "twoJ_max": TWOJ_MAX, "c_beta": f"{C_BETA.numerator}/{C_BETA.denominator}", "variants": {}}
    for var in variants:
        vres = {"single_channel": {}, "coupled_3x3": {}}
        for ch in single:
            neg_by_mech = {m: [] for m in n_limit}
            for tJ in spins[ch]:
                q = qcache[(var, ch, tJ)]
                proj_cache: dict = {}
                for n in range(1, nmax + 1):
                    for mech, nl in n_limit.items():
                        if n > nl:
                            continue
                        kind = "uv"
                        if mech == "mech_c_sm48_hybrid" and ch == "hg_pp":
                            kind = "het_pp"
                        elif mech == "mech_c_sm48_hybrid" and ch == "hg_pm":
                            kind = "het_pm"
                        key = (n, kind)
                        if key not in proj_cache:
                            proj_cache[key] = project(q, levels[n][kind])
                        if proj_cache[key] < 0:
                            neg_by_mech[mech].append([tJ, n, kind])
            vres["single_channel"][ch] = {
                "twoJ_checked": [spins[ch][0], spins[ch][-1]],
                "negative_level_projections": neg_by_mech,
                "n_negative": {m: len(v) for m, v in neg_by_mech.items()},
            }
        # coupled 3x3 block (J >= 4) and 2x2 (J = 2, 3)
        neg3 = {m: [] for m in n_limit}
        first_block: dict = {}
        for J in range(2, J_MAX + 1):
            tJ = 2 * J
            for n in range(1, nmax + 1):
                mom = levels[n]["uv"]
                if J >= 4:
                    labels = [("hh_pm", 8), ("gg_pm", 4), ("psipsi_pm", 2)]
                    off = {(0, 1): "hh_to_gg_pm", (0, 2): "hh_to_psi_pm", (1, 2): "gg_to_psi_pm"}
                else:
                    labels = [("gg_pm", 4), ("psipsi_pm", 2)]
                    off = {(0, 1): "gg_to_psi_pm"}
                # M_ab = k_a k_b * project(q_ab); congruence by diag(1 / k_a) gives Q_ab = project(q_ab)
                Q = [[flint.fmpq(0)] * len(labels) for _ in labels]
                for a, (ch, _lam) in enumerate(labels):
                    Q[a][a] = project(qcache[(var, ch, tJ)], mom)
                for (a, b), ch in off.items():
                    v = project(qcache[(var, ch, tJ)], mom) * OFFDIAG_SIGN[var].get(ch, 1)
                    Q[a][b] = v
                    Q[b][a] = v
                ok, sg = psd_exact(Q)
                if J == 4 and n == 1:
                    first_block[var] = [[str(x) for x in row] for row in Q]
                if not ok:
                    for mech, nl in n_limit.items():
                        if n <= nl:
                            neg3[mech].append([J, n, sg])
        vres["coupled_3x3"] = {"J_checked": [2, J_MAX], "non_psd_levels": neg3,
                               "n_non_psd": {m: len(v) for m, v in neg3.items()},
                               "Q_J4_level1_congruent": first_block.get(var)}
        out["variants"][var] = vres
    return out


def classify(out: dict) -> dict:
    """Split negative level projections into W45-listed spins and audit-extended spins."""
    summary = {}
    for var, vres in out["variants"].items():
        rows = {}
        for ch, rec in vres["single_channel"].items():
            for mech, lst in rec["negative_level_projections"].items():
                w45 = [r for r in lst if (r[0] // 2 if r[0] % 2 == 0 else r[0]) in W45_SPINS[ch]]
                ext = [r for r in lst if (r[0] // 2 if r[0] % 2 == 0 else r[0]) in EXTENDED[ch]]
                rows[f"{ch}|{mech}"] = {"n_neg_w45_listed_spins": len(w45), "n_neg_extended_spins": len(ext),
                                        "n_neg_total": len(lst),
                                        "first_w45": w45[:5], "first_extended": ext[:5]}
        for mech, lst in vres["coupled_3x3"]["non_psd_levels"].items():
            w45 = [r for r in lst if r[0] in W45_SPINS["coupled_3x3"]]
            ext = [r for r in lst if r[0] in EXTENDED["coupled_3x3"]]
            rows[f"coupled_3x3|{mech}"] = {"n_neg_w45_listed_spins": len(w45), "n_neg_extended_spins": len(ext),
                                          "n_neg_total": len(lst), "first_w45": w45[:5], "first_extended": ext[:5]}
        summary[var] = rows
    return summary


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    lim = None
    if "--quick" in args:
        lim = {"mech_b_sm48_pole_free": 12, "mech_c_sm48_hybrid": 14}
    out = run(lim)
    out["summary"] = classify(out)
    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / ("p1_exact_levels_quick.json" if lim else "p1_exact_levels.json")
    if "--out" in args:
        path = Path(args[args.index("--out") + 1])
        path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(out["summary"], indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
