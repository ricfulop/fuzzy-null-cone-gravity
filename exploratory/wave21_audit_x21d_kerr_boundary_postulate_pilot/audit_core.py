"""Independent Audit X21D computations.

Written from the frozen 21D definitions (prereg_21d.json) and inherited data,
without importing or running any 21D code. Every number here is labelled
POSTULATED-extension where it concerns an added boundary postulate.

Sections
  1. inputs and the 168 draw/mode/frequency samples
  2. reflectivity moduli of the 68 frozen members (own formulas, P-B by quadrature)
  3. guarded gain screen and band envelopes (Probe 3)
  4. the 8,064 X19E rows and 9,072 20E aggregates under |dR| <= 4 Lambda A (Probe 3)
  5. Friedrich-Nagy flux conversion on the fixed-offset Kerr cylinder (Probe 4)
  6. multiplicity, echo delay and testability arithmetic (Probe 5)
"""

import csv
import gzip
import hashlib
import json
import math
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
LABEL = "POSTULATED-extension"
GUARD = Q(5, 10**10)
ROW_PAD = 1 + Q(1, 10**11)        # same declared rounding pad on archived A values
LAMBDAS = ("0", "1", "1e60", "1e66")
DPS = 40


def jload(name, exact=False):
    text = (INPUTS / name).read_text(encoding="utf-8")
    return json.loads(text, parse_float=Q) if exact else json.loads(text)


def verify_manifest():
    manifest = jload("manifest.json")
    for name, entry in manifest.items():
        digest = hashlib.sha256((INPUTS / name).read_bytes()).hexdigest()
        assert digest == entry["sha256"], name
    return manifest


# ---------------------------------------------------------------- 1. samples

SPIN_KEY = {
    "GW150914/median": "GW150914",
    "GW190519_153544/median": "GW190519_153544",
    "GW250114_082203/median": "GW250114_median",
    "GW250114_082203/spin_hi_mass_hi": "GW250114_spin_hi",
    "GW250114_082203/spin_hi_mass_lo": "GW250114_spin_hi",
    "GW250114_082203/spin_lo_mass_hi": "GW250114_spin_lo",
    "GW250114_082203/spin_lo_mass_lo": "GW250114_spin_lo",
}


def draw_mode_samples():
    """Return {(draw, mode): {...}} with 8 samples each (21 pairs, 168 samples)."""
    geometry = jload("21d_inputs_geometry.json", exact=True)
    spins = jload("21d_inputs_kerr_gains_own.json", exact=True)["spins"]
    pairs = {}
    for draw in geometry:
        spin = spins[SPIN_KEY[draw["key"]]]
        a = spin["a"]
        assert a == draw["spin"]
        # Two independent routes to x_max = m*Omega_H/kappa_H.
        ratio_geometry = float(draw["Omega_H"]) / float(draw["kappa_H"])
        ratio_spin = float(a) / math.sqrt(1 - float(a)**2)
        assert abs(ratio_geometry/ratio_spin - 1) < 1e-12
        for mode, rec in spin["modes"].items():
            ell, m = map(int, mode.split(","))
            points = list(rec["samples"]) + [rec[k] for k in ("near_bottom", "near_corotation", "band_max")]
            labels = [f"grid_{p['fraction']}" for p in rec["samples"]] + ["near_bottom", "near_corotation", "band_max"]
            samples = []
            for lab, p in zip(labels, points):
                f = p["fraction"]
                # x = |k|/kappa_H with k = omega - m Omega_H = -m Omega_H (1-f).
                x_sq = Q(m)**2 * a**2 / (1 - a**2) * (1 - f)**2
                assert abs(float(p["omega"]) - float(f)*m*float(spin["Omega_H"])) < 1e-12
                samples.append({"label": lab, "fraction": f, "gain": p["gain"], "x_sq": x_sq,
                                "omega": p["omega"], "lambda": p["lambda"]})
            pairs[(draw["key"], mode)] = {
                "a": a, "m": m, "ell": ell, "draw": draw, "samples": samples,
                "x_max_sq": Q(m)**2 * a**2 / (1 - a**2),
                "peak_gain": rec["band_max"]["gain"],
                "witness_gain": rec["best_gain"],
                "witness_fraction": rec["best_fraction"],
            }
    assert len(pairs) == 21 and sum(len(v["samples"]) for v in pairs.values()) == 168
    return pairs


# ---------------------------------------------------- 2. reflectivity moduli

def members(prereg):
    out = []
    for cand in prereg["candidates"]:
        name, free = cand["id"], cand["free"]
        if name == "P-B":
            out += [(name, (g,)) for g in free["gamma"]]
        elif name == "P-AQ":
            out += [(name, p) for p in product(free["alpha"], free["width_to_spacing_HWHM"],
                                              free["include_n_zero"])]
        elif name == "P-II":
            out += [(name, p) for p in product(free["d"], free["sigma"])]
        else:
            out.append((name, ()))
    return out


def aq_spacing(alpha):
    """Line spacing h = alpha/(8 pi) in kappa_H units (mpmath number)."""
    if alpha == "8pi":
        return mp.mpf(1)
    if alpha == "4log2":
        return 4*mp.log(2)/(8*mp.pi)
    return mp.mpf(alpha)/(8*mp.pi)


@mp.workdps(DPS)
def boltzmann_attenuation(x):
    """A_B(x) = int_0^32 log(1 + x^2/t^2) dt by adaptive quadrature."""
    x = mp.mpf(x)
    if x == 0:
        return mp.mpf(0)
    return mp.quad(lambda t: mp.log1p((x/t)**2), [0, min(x, 32), 32] if x < 32 else [0, 32])


@mp.workdps(DPS)
def modulus(name, params, x_sq):
    """|R| on the open superradiant band, x = |k|/kappa_H (mpmath)."""
    x = mp.sqrt(mp.mpf(x_sq.numerator)/x_sq.denominator)
    if name == "P-M":
        return mp.mpf(0)
    if name == "P-D":
        return mp.mpf(1)
    if name == "P-FN":
        return mp.mpf(1)/2
    if name == "P-II":
        d, sigma = mp.mpf(params[0]), params[1]
        y2 = mp.mpf(0) if sigma == "infinity" else x**2/mp.mpf(sigma)**2
        return mp.sqrt(((1-d)**2 + y2)/((1+d)**2 + y2))
    if name == "P-B":
        return mp.e**(-boltzmann_attenuation(x))
    if name == "P-AQ":
        alpha, w, zero_line = params
        w = mp.mpf(Q(w).numerator)/Q(w).denominator
        if w == 0:
            return mp.mpf(1)
        y = x/aq_spacing(alpha)
        start = 0 if zero_line else 1
        val = mp.mpf(1)
        for n in range(start, 9):
            val *= (y+n)**2/((y+n)**2 + w**2)
        return mp.sqrt(val)
    raise ValueError(name)


@mp.workdps(DPS)
def band_sup(name, params, x_max_sq):
    """Supremum of |R| over 0 < x < x_max, from monotonicity in x (checked on a grid)."""
    if name == "P-B":
        return mp.mpf(1)           # |R_B| -> 1 as x -> 0 (corotation)
    return modulus(name, params, x_max_sq)


@mp.workdps(DPS)
def monotone_check(name, params, x_max_sq, n=200):
    """Numerically confirm the monotonicity used by band_sup (non-decreasing in x)."""
    xs = [x_max_sq*Q(i*i, n*n) for i in range(1, n+1)]
    vals = [modulus(name, params, x) for x in xs]
    if name == "P-B":
        return all(vals[i] >= vals[i+1] - mp.mpf(10)**-30 for i in range(n-1))
    return all(vals[i] <= vals[i+1] + mp.mpf(10)**-30 for i in range(n-1))


# --------------------------------------------------------- 3. gain screen

def classify(gain, r):
    """Guarded decision for one sample: fails / clears / unresolved."""
    g = mp.mpf(gain.numerator)/gain.denominator
    gd = mp.mpf(GUARD.numerator)/GUARD.denominator
    if (g - gd)*r > 1:
        return "fails"
    if (g + gd)*r <= 1:
        return "clears"
    return "unresolved"


@mp.workdps(DPS)
def screen_member(name, params, pairs):
    counts = Counter()
    worst = None
    env_margins = []
    for pair in pairs.values():
        sup = band_sup(name, params, pair["x_max_sq"])
        g_pk = pair["peak_gain"]
        env_margins.append((mp.mpf(g_pk.numerator)/g_pk.denominator + mp.mpf(GUARD.numerator)/GUARD.denominator)*sup - 1)
        for s in pair["samples"]:
            r = modulus(name, params, s["x_sq"])
            counts[classify(s["gain"], r)] += 1
            margin = mp.mpf(s["gain"].numerator)/s["gain"].denominator*r - 1
            worst = margin if worst is None else max(worst, margin)
    return {
        "candidate": name, "parameters": list(params),
        "sample_counts": dict(counts),
        "worst_sampled_margin": float(worst),
        "envelope_cleared_pairs": sum(1 for e in env_margins if e <= 0),
        "worst_envelope_margin": float(max(env_margins)),
    }


def outcome_from_frozen_rules(name, rows):
    """What the frozen outcome classes allow given only the reduced gain screen.

    A PASS class needs all full gates (constraints, Kerr map and quantitative
    well-posedness at the ~1e-80 Brown-York ratio). Those gates are unmet for
    every candidate, so the reachable classes are FAIL and UNDETERMINED only.
    """
    if name == "P-M":
        return "FAIL"            # exact zero echo
    survivors = [r for r in rows if not r["sample_counts"].get("fails")]
    return "UNDETERMINED" if survivors else "FAIL"


# ---------------------------------------------- 4. X19E rows and 20E table

def csv_rows(name):
    with gzip.open(INPUTS / name, "rt", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def row_key(r):
    return (r["event"], r["draw"], r["ell"], r["m"], r["map_slot"], r["c_g"])


def archived_rows():
    parent = csv_rows("21d_inputs_track19e_response.csv.gz")
    audit = csv_rows("21d_inputs_response_rows_own.csv.gz")
    table = csv_rows("21d_inputs_port_table.csv.gz")
    assert len(parent) == len(audit) == 8064 and len(table) == 9072
    by_id = {}
    for r in audit:
        k = (row_key(r), r["N"], r["B"], r["B_ext"], r["regime"], Q(r["half_width"]))
        assert k not in by_id
        by_id[k] = r
    groups = defaultdict(list)
    kinds = Counter()
    for r in parent:
        k = (row_key(r), r["N"], r["B"], r["B_ext"], r["coupling_regime"], Q(r["window_half_width_cost"]))
        twin = by_id.pop(k)
        a_parent, a_audit = Q(r["all_line_absorption_upper"]), Q(twin["all_line_upper"])
        assert abs(a_parent - a_audit) <= Q(1, 10**12)*max(a_parent, a_audit)
        groups[(row_key(r), r["coupling_regime"])].append(max(a_parent, a_audit)*ROW_PAD)
        kinds[r["coupling_regime"]] += 1
    assert not by_id
    tab = defaultdict(Counter)
    for r in table:
        lam = next(x for x in LAMBDAS if Q(x) == Q(r["Lambda"]))
        tab[lam][row_key(r)] += 1
    for g in groups.values():
        g.sort()
    return groups, tab, dict(kinds)


@mp.workdps(DPS)
def surrogate_counts(name, params, pairs, groups, tab):
    """Classify every inherited row under |R(Z+Lambda Z_b) - R(Z)| <= 4 Lambda A."""
    gd = mp.mpf(GUARD.numerator)/GUARD.denominator
    limits = {}
    for (dkey, mode), pair in pairs.items():
        wit = next(s for s in pair["samples"] if s["fraction"] == pair["witness_fraction"])
        r_w = modulus(name, params, wit["x_sq"])
        g_w = mp.mpf(wit["gain"].numerator)/wit["gain"].denominator
        g_p = mp.mpf(pair["peak_gain"].numerator)/pair["peak_gain"].denominator
        sup = band_sup(name, params, pair["x_max_sq"])
        event, draw = dkey.split("/")
        ell, m = mode.split(",")
        limits[(event, draw, ell, m)] = ((r_w - 1/(g_w - gd))/4, (1/(g_p + gd) - sup)/4)
    out = {}
    for lam in LAMBDAS:
        overlap = 0 if name == "P-D" else mp.mpf(lam)     # ideal clamp ignores admittance
        res = {k: Counter() for k in ("lead_g2", "stress_exact", "20E_distinct", "20E_aggregates")}

        def classify_list(values, fail_below, pass_at_most):
            if overlap == 0:
                f = len(values) if fail_below > 0 else 0
                c = len(values) if pass_at_most >= 0 else 0
                return {"fail": f, "clear": c, "open": len(values) - f - c}
            fv = [float(v) for v in values]
            f = bisect_left(fv, float(fail_below/overlap))
            c = bisect_right(fv, float(pass_at_most/overlap))
            assert not (f and c)
            return {"fail": f, "clear": c, "open": len(values) - f - c}

        for (rk, kind), values in groups.items():
            res[kind].update(classify_list(values, *limits[rk[:4]]))
        for rk, count in tab[lam].items():
            upper = groups[(rk, "lead_g2")][-1]
            c = classify_list([upper], *limits[rk[:4]])
            res["20E_distinct"].update(c)
            res["20E_aggregates"].update({k: v*count for k, v in c.items()})
        out[lam] = {k: dict(v) for k, v in res.items()}
    return out


@mp.workdps(30)
def triangle_hilbert_sup():
    """sup_q |(q+1)ln|q+1| - 2q ln|q| + (q-1)ln|q-1|| for the 19E triangle line."""
    q = 1/mp.sqrt(2)
    f = (q+1)*mp.log(q+1) - 2*q*mp.log(q) + (q-1)*mp.log(1-q)
    grid = max(abs((t+1)*mp.log(abs(t+1)) - 2*t*mp.log(abs(t)) + (t-1)*mp.log(abs(t-1)))
               for t in [mp.mpf(i)/1000 for i in range(1, 5000) if i != 1000])
    return f, grid


# ------------------------------------------ 5. Friedrich-Nagy conversion

@mp.workdps(200)
def fn_frame_at_wall(a, r_plus, offset, cos_theta):
    """Kinnersley l in the FN frame (ZAMO e0, inward unit normal e3) at r_w.

    Returns (c1^2 * Delta/(2 Sigma) - 1, |tilt|) where l_K = c1 (l_FN + ...).
    """
    a = mp.mpf(a)
    rp = 1 + mp.sqrt(1 - a*a)            # exact horizon; the archived r_plus is a 16-digit float
    assert abs(rp - mp.mpf(r_plus)) < mp.mpf(10)**-14
    r = rp + mp.mpf(offset)
    c = mp.mpf(cos_theta)
    s2 = 1 - c*c
    Sigma = r*r + a*a*c*c
    Delta = r*r - 2*r + a*a
    Xi = (r*r + a*a)**2 - a*a*Delta*s2
    gtt = -(1 - 2*r/Sigma)
    gtp = -2*r*a*s2/Sigma
    gpp = Xi*s2/Sigma
    grr = Sigma/Delta
    gthth = Sigma
    omega = 2*a*r/Xi
    alpha = mp.sqrt(Sigma*Delta/Xi)
    e0 = (1/alpha, 0, 0, omega/alpha)                 # (t, r, theta, phi)
    e3 = (0, mp.sqrt(Delta/Sigma), 0, 0)
    e1 = (0, 0, 1/mp.sqrt(Sigma), 0)
    e2 = (0, 0, 0, 1/mp.sqrt(gpp)) if s2 > 0 else (0, 0, 0, 0)
    lK = ((r*r + a*a)/Delta, 1, 0, a/Delta)

    def dot(u, v):
        return (gtt*u[0]*v[0] + gtp*(u[0]*v[3] + u[3]*v[0]) + gpp*u[3]*v[3]
                + grr*u[1]*v[1] + gthth*u[2]*v[2])

    E = -dot(lK, e0)
    N3 = dot(lK, e3)
    T1, T2 = dot(lK, e1), (dot(lK, e2) if s2 > 0 else mp.mpf(0))
    c1 = (E + N3)/mp.sqrt(2)          # coefficient on l_FN = (e0+e3)/sqrt 2
    tilt = mp.sqrt(T1*T1 + T2*T2)/(E + N3)
    return c1*c1*Delta/(2*Sigma) - 1, tilt, Delta


def ts_constant_sq(lam, a, m, omega, M=1):
    """Teukolsky-Starobinsky |C|^2 in two textbook forms; returns both."""
    lam, a, w = mp.mpf(lam), mp.mpf(a), mp.mpf(omega)
    alpha2 = a*a - a*m/w
    tp = (lam**2*(lam + 2)**2 - 8*w*w*lam*(alpha2*(5*lam + 6) - 12*a*a)
          + 144*w**4*alpha2**2 + 144*w*w*M*M)
    Qx = lam + 2   # Xin et al. Q = E + a^2 w^2 - 2 a w m with E = lambda_T + 2 at s = -2 convention
    xin = ((Qx**2 + 4*a*w*m - 4*a*a*w*w)*((Qx - 2)**2 + 36*a*w*m - 36*a*a*w*w)
           + (2*Qx - 1)*(96*a*a*w*w - 48*a*w*m) + 144*w*w*(M*M - a*a))
    return tp, xin


@mp.workdps(40)
def fn_conversion(pairs, beta=mp.mpf(1)/2):
    """Energy reflectivity of the FN condition psi4 = beta conj(psi0) per sample.

    The FN-to-Kinnersley boost gives Z_refl = (beta/4) e^{-4 i chi} conj(Y_hole),
    and the horizon flux prefactors differ by 16, so F_out/F_in = |beta|^2 for
    every (omega, m) and every l-mixing (unitary angular map). The psi4-only
    misreading |Z_refl/Z_hole| = beta instead gives |R_E| = 4 beta/|sigma|.
    """
    rows = []
    for (dkey, mode), pair in pairs.items():
        a = mp.mpf(pair["a"].numerator)/pair["a"].denominator
        m = pair["m"]
        rp = 1 + mp.sqrt(1 - a*a)
        Om = a/(2*rp)
        kappa = mp.sqrt(1 - a*a)/(2*rp)
        eps = kappa/2
        for s in pair["samples"]:
            w = mp.mpf(s["omega"].numerator)/s["omega"].denominator
            lam = mp.mpf(s["lambda"].numerator)/s["lambda"].denominator
            g = mp.mpf(s["gain"].numerator)/s["gain"].denominator
            p = w - m*Om
            c_tp, c_xin = ts_constant_sq(lam, a, m, w)
            sigma_abs = 64*(2*rp)**4*abs(p)*(p*p + 4*eps*eps)*mp.sqrt(p*p + 16*eps*eps)/mp.sqrt(c_tp)
            r_e = beta
            r_misread = 4*beta/sigma_abs
            rows.append({
                "draw": dkey, "mode": mode, "label": s["label"],
                "converted_margin": float(g*r_e - 1),
                "ts_forms_relative_gap": float(abs(c_tp - c_xin)/c_tp),
                "C_sq": float(c_tp),
                "sigma_over_4": float(sigma_abs/4),
                "psi4_only_misread_RE": float(r_misread),
                "psi4_only_misread_margin": float(g*r_misread - 1),
            })
    return rows


# ------------------------------------------------- 6. multiplicity, delays

def floor_windows(alpha):
    """Smallest N with (N+1)*alpha >= 1 (zero exceedances among N background windows)."""
    n = math.ceil(1/alpha) - 1
    assert (n + 1)*alpha >= 1 > n*alpha
    return n


MSUN_S = mp.mpf("4.925490947e-6")       # G M_sun / c^3 in seconds
MSUN_M = mp.mpf("1476.625")             # G M_sun / c^2 in metres
L_PLANCK = mp.mpf("1.616255e-35")       # metres


@mp.workdps(60)
def echo_geometry(draw, detector_mass=None):
    a = mp.mpf(str(draw["spin"]))
    rp = 1 + mp.sqrt(1 - a*a)
    rm = 1 - mp.sqrt(1 - a*a)
    eps = mp.mpf(str(draw["r_wall_offset_M"]))
    r = rp + eps
    rstar = r + 2*rp/(rp - rm)*mp.log(eps/2) - 2*rm/(rp - rm)*mp.log((rp - rm + eps)/2)
    delay_eq3 = -4*rp/(rp - rm)*mp.log(eps/2)
    proper = 2*rp*mp.sqrt(eps/(rp - rm))
    mass = mp.mpf(str(draw["mass_source"]))
    out = {
        "draw": draw["key"],
        "r_star_wall_M": float(rstar),
        "round_trip_estimate_M": float(delay_eq3),
        "round_trip_source_frame_s": float(delay_eq3*mass*MSUN_S),
        "proper_distance_over_planck_source_frame": float(proper*mass*MSUN_M/L_PLANCK),
    }
    if detector_mass is not None:
        out["round_trip_detector_frame_s"] = float(delay_eq3*mp.mpf(detector_mass)*MSUN_S)
    return out


@mp.workdps(30)
def one_sided_z(p):
    return float(mp.sqrt(2)*mp.erfinv(1 - 2*mp.mpf(p)))
