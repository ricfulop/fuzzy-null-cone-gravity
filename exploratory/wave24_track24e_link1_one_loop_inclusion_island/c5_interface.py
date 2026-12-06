"""C5 inclusion interface for Core Link 1 (Track 24E, rules frozen in design_gate.json).

A Link 3 record (a candidate vacuum's four-graviton data) is classified as

  INVALID    a required field is missing or malformed; lambda outside [1/1600, 1/100];
             W1 (2 E^2 <= 1/2500, i.e. ln E <= -42587/10000) or W2 (lambda ln(1/E) <= 1/10)
             fails; light content not N8; normalization, basis, mass powers or cap
             normalization differ from the frozen conventions; off the supersymmetric slice
             (a3 or f0 nonzero); unknown scheme or negative tolerance.
  PASS       the coefficient box widened by the scheme tolerance has all four (lambda, l)
             corner target enclosures inside the certified inner box B1 / lambda_hi; by the
             corner lemma and Z(lambda) >= Z(lambda_hi) every point of the box has an exact
             capped witness at every (lambda, ln E) of the record. Necessary condition only:
             membership in the outer (linear, capped) relaxation of unitarity.
  REJECT     some row f and sign s give min over the four corners of
             lower(s t_f) - N_f / lambda_corner > 0 (exact): the whole box is outside the
             island at every (lambda, ln E) of the record.
  UNDECIDED  neither; the record gets the inner and outer brackets per row.

Every outcome carries the exact rational data needed to replay it. Inclusion-only (D5):
the reflection lemma makes the capped IR-safe island symmetric, so no sign of a coefficient
is ever discriminated; REJECT is reachable only at strong coupling (|g| lambda of order 0.3
or larger, X21G floor).
"""
from math import ceil, floor

from flint import arb, ctx, fmpq

import common24e as c
from island24e import I, corners, load_model, target

Q = c.Q

FROZEN = {
    "light_content": {"label": "N8", "gravitons": 1, "gravitinos": 8, "vectors": 28,
                      "weyl": 56, "scalars": 70},
    "basis": ["1", "s^2+t^2+u^2", "stu", "(s^2+t^2+u^2)^2"],
    "mass_powers": [6, 10, 12, 14],
    "units": "M_gap = 1, 8 pi G and the MHV spinor factor stripped, lambda = G_N M_gap^2",
    "cap_normalization": "x^-3",
    "schemes": ("finite_transfer_mu_E", "keyhole_genus_one"),
}
LAMBDA_RANGE = (Q(1, 1600), Q(1, 100))
L_W1_MAX = Q(-42587, 10000)


def _q(x):
    if isinstance(x, bool) or x is None:
        raise ValueError("not a rational")
    if isinstance(x, float):
        raise ValueError("floats are not accepted; give exact rationals as strings")
    return Q(x)


def _pair(x):
    if not isinstance(x, (list, tuple)) or len(x) != 2:
        raise ValueError("expected [lo, hi]")
    lo, hi = _q(x[0]), _q(x[1])
    if lo > hi:
        raise ValueError("lo > hi")
    return lo, hi


def _ln_bounds(E_lo, E_hi):
    """Outward rational bounds on [ln E_lo, ln E_hi] (Arb, 128 bits)."""
    ctx.prec = 128

    def lnq(x):
        return arb(fmpq(x.numerator, x.denominator)).log()
    lo = lnq(E_lo).lower()
    hi = lnq(E_hi).upper()

    def to_q(v, up):
        m, e = v.man_exp()
        val = Q(int(m)) * Q(2) ** int(e)
        return Q(ceil(val * 10**15), 10**15) if up else Q(floor(val * 10**15), 10**15)
    return to_q(lo, False), to_q(hi, True)


def validate(rec):
    """Return (parsed, reasons). reasons non-empty means INVALID."""
    reasons = []
    p = {}
    try:
        p["lambda"] = _pair(rec["lambda"])
    except (KeyError, ValueError, TypeError, ZeroDivisionError) as e:
        reasons.append(f"lambda missing or malformed ({e})")
    try:
        if "lnE" in rec:
            p["L"] = _pair(rec["lnE"])
        elif "E" in rec:
            elo, ehi = _pair(rec["E"])
            if elo <= 0:
                raise ValueError("E must be positive")
            p["L"] = _ln_bounds(elo, ehi)
        else:
            raise KeyError("lnE or E")
    except (KeyError, ValueError, TypeError, ZeroDivisionError) as e:
        reasons.append(f"IR scale missing or malformed ({e})")
    lc = rec.get("light_content")
    if lc != FROZEN["light_content"]:
        reasons.append("light content is not the certified N8 content")
    norm = rec.get("normalization")
    if not isinstance(norm, dict) or norm.get("basis") != FROZEN["basis"] or \
            norm.get("mass_powers") != FROZEN["mass_powers"] or norm.get("units") != FROZEN["units"]:
        reasons.append("normalization differs from the frozen conventions")
    if rec.get("cap_normalization") != FROZEN["cap_normalization"]:
        reasons.append("cap normalization is not the x^-3 cap of X17C")
    sl = rec.get("slice")
    try:
        if not isinstance(sl, dict) or sl.get("susy_slice") != "maximal" or \
                _q(sl.get("a3")) != 0 or _q(sl.get("f0")) != 0:
            reasons.append("off the maximally supersymmetric MHV slice (a3, f0 or slice label)")
    except (ValueError, TypeError, ZeroDivisionError):
        reasons.append("slice malformed")
    sch = rec.get("scheme")
    try:
        if not isinstance(sch, dict) or sch.get("name") not in FROZEN["schemes"]:
            raise ValueError("unknown scheme")
        tol = [_q(x) for x in sch.get("tolerance")]
        if len(tol) != 4 or any(x < 0 for x in tol):
            raise ValueError("tolerance must be four nonnegative rationals")
        p["tol"] = tol
    except (ValueError, TypeError, ZeroDivisionError) as e:
        reasons.append(f"scheme malformed ({e})")
    try:
        co = rec["coefficients"]
        if not isinstance(co, (list, tuple)) or len(co) != 4:
            raise ValueError("need four [lo, hi] pairs")
        p["g"] = [_pair(x) for x in co]
    except (KeyError, ValueError, TypeError, ZeroDivisionError) as e:
        reasons.append(f"coefficients missing or malformed ({e})")
    if "lambda" in p:
        lo, hi = p["lambda"]
        if lo < LAMBDA_RANGE[0] or hi > LAMBDA_RANGE[1]:
            reasons.append("lambda outside the certified window [1/1600, 1/100]")
    if "L" in p:
        if p["L"][1] > L_W1_MAX:
            reasons.append("W1 fails: ln E above -42587/10000 (2 E^2 > 1/2500)")
        if "lambda" in p and p["lambda"][1] > 0 and p["L"][0] < -1 / (10 * p["lambda"][1]):
            reasons.append("W2 fails: lambda ln(1/E) > 1/10")
    return p, reasons


class Interface:
    def __init__(self, model=None, support=None, inner=None):
        import support24e
        import witness24e
        self.model = model or load_model()
        self.support = support or support24e.load()
        self.inner = inner or witness24e.load()

    def classify(self, rec):
        p, reasons = validate(rec)
        if reasons:
            return {"class": "INVALID", "reasons": reasons}
        lam_lo, lam_hi = p["lambda"]
        ell = (2 * p["L"][0], 2 * p["L"][1])
        gbox = [I(lo - t, hi + t) for (lo, hi), t in zip(p["g"], p["tol"])]
        corner_targets = []
        for lam, el in corners((lam_lo, lam_hi), ell):
            corner_targets.append(((lam.lo, el.lo),
                                   [target(self.model, r, lam, el, gbox) for r in c.ROW_IDS]))
        inner = [r / lam_hi for r in self.inner]
        cert_common = {"widened_box": [x.pair() for x in gbox],
                       "corners": [{"lambda": c.fstr(lc), "l": c.fstr(ec),
                                    "targets": [t.pair() for t in ts]}
                                   for (lc, ec), ts in corner_targets]}
        if all(-inner[f] <= ts[f].lo and ts[f].hi <= inner[f]
               for _, ts in corner_targets for f in range(4)):
            return {"class": "PASS", "certificate": dict(cert_common, inner_box=[c.fstr(x) for x in inner],
                                                          inner_box_source="certificates/inner_box.json")}
        for f, row in enumerate(c.ROW_IDS):
            for s in (1, -1):
                margins = []
                for (lc, _), ts in corner_targets:
                    lower = ts[f].lo if s == 1 else -ts[f].hi
                    margins.append(lower - self.support[row] / lc)
                if min(margins) > 0:
                    return {"class": "REJECT",
                            "certificate": dict(cert_common, row=row, sign=s,
                                                support_N=c.fstr(self.support[row]),
                                                min_margin=c.fstr(min(margins)),
                                                min_margin_float=float(min(margins)))}
        brackets = {row: {"target_range": [c.fstr(min(ts[f].lo for _, ts in corner_targets)),
                                           c.fstr(max(ts[f].hi for _, ts in corner_targets))],
                          "inner_half_width": c.fstr(inner[f]),
                          "outer_half_width": c.fstr(self.support[row] / lam_lo)}
                    for f, row in enumerate(c.ROW_IDS)}
        return {"class": "UNDECIDED", "brackets": brackets, "certificate": cert_common}


def make_record(g, lam, L=None, tol=None, **over):
    """Record builder for the frozen conventions (g: list of rationals or [lo, hi] pairs)."""
    L = L or [c.fstr(x) for x in c.L_WINDOW]
    coeffs = [[c.fstr(v[0]), c.fstr(v[1])] if isinstance(v, (list, tuple)) else [c.fstr(v), c.fstr(v)]
              for v in g]
    rec = {"lambda": [c.fstr(lam), c.fstr(lam)] if not isinstance(lam, (list, tuple)) else
           [c.fstr(lam[0]), c.fstr(lam[1])],
           "lnE": list(L),
           "light_content": dict(FROZEN["light_content"]),
           "normalization": {"units": FROZEN["units"], "basis": list(FROZEN["basis"]),
                             "mass_powers": list(FROZEN["mass_powers"])},
           "cap_normalization": FROZEN["cap_normalization"],
           "slice": {"susy_slice": "maximal", "a3": "0", "f0": "0"},
           "scheme": {"name": "finite_transfer_mu_E", "tolerance": [c.fstr(x) for x in (tol or [0] * 4)]},
           "coefficients": coeffs}
    rec.update(over)
    return rec


def box_record(center, half, lam, **kw):
    return make_record([[Q(x) - Q(half), Q(x) + Q(half)] for x in center], lam, **kw)
