"""Pure verdict function for the wave-25 V-L4 Link 4 source check.

Rules are frozen in design_gate.json (commit 6bcab82). Precedence:
UNSOURCED > AMBIGUOUS > MISMATCH > VERIFIED.

Stdlib only, no I/O. A record is a dict with the fields listed in REQUIRED.
A value of None means the builder (or the source) did not state that field.
"""

from decimal import Decimal, InvalidOperation, ROUND_HALF_EVEN

VERDICTS = ("UNSOURCED", "AMBIGUOUS", "MISMATCH", "VERIFIED")
NOT_STATED = "not_stated"
CHANNELS = ("p->e+pi0", "p->mu+pi0", "p->nubarK+", "not_applicable")
CLS = ("90%", "95%")

REQUIRED = (
    "check_id",
    "builder_value",
    "builder_channel",
    "builder_cl",
    "builder_exposure",
    "source_located",
    "source_primary",
    "source_value",
    "source_channel",
    "source_cl",
    "source_exposure",
)


def validate(rec):
    """Raise ValueError on a malformed record. Never guesses a missing field."""
    missing = [key for key in REQUIRED if key not in rec]
    if missing:
        raise ValueError("missing fields: %s" % missing)
    for key in ("builder_channel", "source_channel"):
        if rec[key] is not None and rec[key] != NOT_STATED and rec[key] not in CHANNELS:
            raise ValueError("unknown channel code in %s: %r" % (key, rec[key]))
    for key in ("builder_cl", "source_cl"):
        if rec[key] is not None and rec[key] != NOT_STATED and rec[key] not in CLS:
            raise ValueError("unknown CL code in %s: %r" % (key, rec[key]))
    for key in ("builder_exposure", "source_exposure"):
        if rec[key] is not None and (not isinstance(rec[key], str) or not rec[key].strip()):
            raise ValueError("%s must be a non-empty string or None" % key)
    for key in ("builder_value", "source_value"):
        try:
            Decimal(rec[key])
        except (InvalidOperation, TypeError) as exc:
            raise ValueError("%s is not a decimal literal: %r" % (key, rec[key])) from exc
    for key in ("source_located", "source_primary"):
        if not isinstance(rec[key], bool):
            raise ValueError("%s must be a boolean" % key)


def printed_sig_figs(text):
    """Significant figures as printed: '2.40e34' -> 3, '0.17' -> 2, '7.8e34' -> 2."""
    mantissa = text.strip().lower().split("e")[0].lstrip("+-")
    digits = mantissa.replace(".", "").lstrip("0")
    return max(len(digits), 1)


def round_to_sig(value, sig):
    """Round a Decimal to `sig` significant figures, half-even."""
    if value == 0:
        return Decimal(0)
    exponent = value.adjusted() - sig + 1
    return value.quantize(Decimal(1).scaleb(exponent), rounding=ROUND_HALF_EVEN)


def value_matches(builder_value, source_value):
    """True when the source, rounded to the builder's printed figures, equals the builder."""
    sig = printed_sig_figs(builder_value)
    return round_to_sig(Decimal(source_value), sig) == Decimal(builder_value)


def classify(rec):
    """Return one of VERDICTS for a validated check record."""
    validate(rec)
    # 1. UNSOURCED: no located primary source for the quantity.
    if not (rec["source_located"] and rec["source_primary"]):
        return "UNSOURCED"
    # 2. AMBIGUOUS: the builder omitted an identifying field, or the source is silent on one.
    if rec["builder_channel"] is None or rec["builder_cl"] is None or rec["builder_exposure"] is None:
        return "AMBIGUOUS"
    if NOT_STATED in (rec["source_channel"], rec["source_cl"]) or rec["source_exposure"] is None:
        return "AMBIGUOUS"
    # 3. MISMATCH: an identifying field or the printed value differs.
    if rec["builder_channel"] != rec["source_channel"]:
        return "MISMATCH"
    if rec["builder_cl"] != rec["source_cl"]:
        return "MISMATCH"
    if rec["builder_exposure"] != rec["source_exposure"]:
        return "MISMATCH"
    if not value_matches(rec["builder_value"], rec["source_value"]):
        return "MISMATCH"
    # 4. VERIFIED: everything agrees.
    return "VERIFIED"
