"""Pure verdict functions for the wave-25 V-L4 round-2 source check.

The rules are frozen in design_gate.json (commit a34874f). Precedence is
UNSOURCED > AMBIGUOUS > MISMATCH > VERIFIED, and every finding is recorded.
Stdlib only, no I/O. Values are strings and Decimal does all the arithmetic.

Decisions beyond the frozen text are listed in decisions_r2.tsv:
  - lt and le form one upper-bound class (strictness does not change a
    printed limit at its printed figures);
  - the source's approximate bound (approx_le, the similar-to sign) is a
    different class from le, so a builder's exact bound on an approximate
    source is a relation MISMATCH;
  - a builder value of not_stated counts as an omitted identifier.
"""

import re
from decimal import Decimal, InvalidOperation, ROUND_HALF_EVEN

VERDICTS = ("UNSOURCED", "AMBIGUOUS", "MISMATCH", "VERIFIED")
NOT_STATED = "not_stated"
NOT_APPLICABLE = "not_applicable"
MINUS = "−"
RELATIONS = ("gt", "lt", "le", "eq", "pm", "pm_asym", "eq_unc", "sigma", "range", "cite")
SOURCE_ONLY_RELATIONS = ("approx_le",)
ENTRY_COUNT = {"gt": 1, "lt": 1, "le": 1, "sigma": 1, "pm": 2, "pm_asym": 3, "eq_unc": 3, "range": 2}
EQ_UNC = re.compile(r"([0-9]+(?:\.[0-9]+)?)((?:\([0-9]+\))+)")

CANONICAL = {
    "channel": ("p->e+pi0", "p->nubarK+", NOT_STATED, NOT_APPLICABLE),
    "cl": ("90%", "95%", NOT_STATED),
    "exposure": None,
    "ordering": ("NO", "IO", NOT_STATED, NOT_APPLICABLE),
    "model": ("LCDM", "w0waCDM", NOT_STATED, NOT_APPLICABLE),
    "data_set": ("nufit6_ic24_skatm", "desi_dr2_plus_cmb", "desi_dr2", "euclid_alone",
                 "euclid_plus_planck", "planck_plus_boss", NOT_STATED),
    "sigma_level": ("1sigma", "2sigma", "3sigma", NOT_STATED),
    "normalization": ("f_a_1e12GeV", NOT_STATED),
    "regime": ("m1_perturbative", NOT_STATED),
    "method": ("feldman_cousins", NOT_STATED),
    "type": ("forecast", NOT_STATED),
    "configuration": ("one_tank", NOT_STATED),
    "model_class": ("KSVZ", "DFSZ", NOT_STATED),
}


def finding(cls, kind, field, builder, source, note):
    return {"class": cls, "kind": kind, "field": field,
            "builder": builder, "source": source, "note": note}


def norm(text):
    """Strip whitespace and map the Unicode minus sign to ASCII."""
    return str(text).strip().replace(MINUS, "-")


def to_decimal(text):
    try:
        value = Decimal(norm(text))
    except (InvalidOperation, ValueError, TypeError) as exc:
        raise ValueError("not a decimal literal: %r" % (text,)) from exc
    if not value.is_finite():
        raise ValueError("not a finite decimal: %r" % (text,))
    return value


def printed_sig_figs(text):
    """Significant figures as printed: 2.40e34 -> 3, 0.020 -> 2, 1900 -> 2, 10 -> 1."""
    body = norm(text).lstrip("+-").lower()
    mantissa = body.split("e")[0]
    if "." in mantissa:
        digits = mantissa.replace(".", "").lstrip("0")
    else:
        digits = mantissa.lstrip("0").rstrip("0")
    return max(len(digits), 1)


def round_to_sig(value, sig):
    """Round a Decimal to sig significant figures, half-even."""
    if value == 0:
        return Decimal(0)
    exponent = value.adjusted() - sig + 1
    return value.quantize(Decimal(1).scaleb(exponent), rounding=ROUND_HALF_EVEN)


def value_equal(builder_text, source_text, signed=True):
    """True when the source, rounded to the builder's printed figures, equals the builder."""
    b, s = norm(builder_text), norm(source_text)
    if not signed:
        b, s = b.lstrip("+-"), s.lstrip("+-")
    return round_to_sig(to_decimal(s), printed_sig_figs(b)) == to_decimal(b)


def expand_eq_unc(text):
    """5.70(6)(4) -> ['5.70', '0.06', '0.04']: each parenthesised digit is in the last printed place."""
    match = EQ_UNC.fullmatch(norm(text))
    if match is None:
        raise ValueError("not an eq_unc string: %r" % (text,))
    central, parens = match.group(1), match.group(2)
    places = len(central.split(".")[1]) if "." in central else 0
    unit = Decimal(1).scaleb(-places)
    return [central] + [str(Decimal(digit) * unit) for digit in re.findall(r"\(([0-9]+)\)", parens)]


def cite_key(text):
    return re.sub(r"[^A-Za-z0-9]", "", str(text))


def relation_class(relation):
    return {"gt": "gt", "lt": "upper", "le": "upper", "approx_le": "approx_upper"}.get(relation, relation)


def check_identifier_value(name, value):
    if name not in CANONICAL:
        raise ValueError("unknown identifier %r" % (name,))
    if value is None or value == NOT_STATED:
        return
    if name == "exposure":
        if not re.fullmatch(r"[0-9]+", str(value)):
            raise ValueError("exposure must be integer kt-yr digits: %r" % (value,))
        return
    if value not in CANONICAL[name]:
        raise ValueError("unknown canonical code %s=%r" % (name, value))


def compare_identifier(name, builder_value, source_value):
    """One identifier. None or not_stated means not stated. Returns a finding or None."""
    b_stated = builder_value not in (None, NOT_STATED)
    s_stated = source_value not in (None, NOT_STATED)
    if not b_stated and not s_stated:
        return None
    if s_stated and not b_stated:
        kind = "builder_omits" if builder_value is None else "builder_not_stated"
        return finding("AMBIGUOUS", kind, name, builder_value, source_value,
                       "the located passage states %s and the builder does not" % name)
    if b_stated and not s_stated:
        return finding("AMBIGUOUS", "source_silent", name, builder_value, source_value,
                       "the builder states %s and the located passage does not" % name)
    if name == "exposure":
        same = int(builder_value) == int(source_value)
    else:
        same = builder_value == source_value
    if same:
        return None
    return finding("MISMATCH", "both_stated_differ", name, builder_value, source_value,
                   "both sides state %s and the values differ" % name)


def value_entries(relation, b, s):
    """Entries that must agree, in order, each with its sign rule (True = signed)."""
    if relation == "eq":
        return [("entry %d" % i, x, y, True) for i, (x, y) in enumerate(zip(b, s), 1)]
    if relation == "pm":
        return [("central", b[0], s[0], True), ("uncertainty", b[1], s[1], False)]
    if relation == "pm_asym":
        return [("central", b[0], s[0], True), ("plus", b[1], s[1], True), ("minus", b[2], s[2], True)]
    if relation == "eq_unc":
        return [("central", b[0], s[0], True),
                ("uncertainty 1", b[1], s[1], False),
                ("uncertainty 2", b[2], s[2], False)]
    if relation == "range":
        return [("low end", b[0], s[0], True), ("high end", b[1], s[1], True)]
    return [("value", b[0], s[0], True)]


def compare_values(relation, b, s):
    if relation == "eq_unc" and len(s) == 1:
        s = expand_eq_unc(s[0])
    if relation == "eq":
        counts_differ = len(b) != len(s)
    else:
        counts_differ = len(s) != ENTRY_COUNT[relation]
    if counts_differ:
        return [finding("MISMATCH", "entry_count", "values", b, s,
                        "the number of entries differs (builder %d, source %d)" % (len(b), len(s)))]
    findings = []
    for label, x, y, signed in value_entries(relation, b, s):
        if not value_equal(x, y, signed=signed):
            findings.append(finding("MISMATCH", "value", label, x, y,
                                    "the source value %s differs at the builder's printed figures" % y))
    if relation == "range" and to_decimal(s[0]) > to_decimal(s[1]):
        findings.append(finding("MISMATCH", "range_order", "values", b, s,
                                "the source endpoints are not in order"))
    return findings


def compare_cite(tokens, journal_line):
    key = cite_key(journal_line)
    return [finding("MISMATCH", "cite_token", "journal", token, journal_line,
                    "the token does not appear in the located journal line")
            for token in tokens if cite_key(token) not in key]


def verdict_of(findings):
    classes = {item["class"] for item in findings}
    for verdict in VERDICTS:
        if verdict in classes:
            return verdict
    return "VERIFIED"


def check_values(relation, values, side, order_check):
    if not isinstance(values, list) or not values:
        raise ValueError("%s values must be a non-empty list" % side)
    if not all(isinstance(item, str) for item in values):
        raise ValueError("%s values must be strings" % side)
    if relation == "cite":
        if any(not item.strip() for item in values):
            raise ValueError("%s cite tokens must be non-empty" % side)
        return
    if relation == "eq_unc" and side == "source" and len(values) == 1:
        expand_eq_unc(values[0])
        return
    if relation == "eq":
        for item in values:
            to_decimal(item)
        return
    # The builder's form is validated; a source list with another count is reported by
    # compare_values as an entry_count MISMATCH, not refused.
    if side == "builder" and len(values) != ENTRY_COUNT[relation]:
        raise ValueError("%s needs %d entries for %s, got %d"
                         % (side, ENTRY_COUNT[relation], relation, len(values)))
    for item in values:
        to_decimal(item)
    if order_check and relation == "range" and to_decimal(values[0]) > to_decimal(values[1]):
        raise ValueError("%s range endpoints are out of order" % side)


def validate(rec):
    """Raise ValueError on a malformed record. A missing field is never guessed."""
    for key in ("check_id", "claim", "source"):
        if key not in rec:
            raise ValueError("missing field %s" % key)
    claim, src = rec["claim"], rec["source"]
    for key in ("relation", "values", "units", "identifiers"):
        if key not in claim:
            raise ValueError("claim is missing %s" % key)
    for key in ("located", "primary", "source_id", "relation", "values",
                "units", "identifiers", "journal_line"):
        if key not in src:
            raise ValueError("source is missing %s" % key)
    if claim["relation"] not in RELATIONS:
        raise ValueError("unknown builder relation %r" % (claim["relation"],))
    if not isinstance(src["located"], bool) or not isinstance(src["primary"], bool):
        raise ValueError("located and primary must be booleans")
    if src["relation"] is not None and src["relation"] not in RELATIONS + SOURCE_ONLY_RELATIONS:
        raise ValueError("unknown source relation %r" % (src["relation"],))
    if not isinstance(claim["identifiers"], dict) or not isinstance(src["identifiers"], dict):
        raise ValueError("identifiers must be objects")
    check_values(claim["relation"], claim["values"], "builder", order_check=True)
    if src["values"] is not None:
        check_values(claim["relation"], src["values"], "source", order_check=False)
    for name, value in list(claim["identifiers"].items()) + list(src["identifiers"].items()):
        check_identifier_value(name, value)
    return True


def classify(rec):
    """Return (verdict, findings) for one validated check record."""
    validate(rec)
    claim, src = rec["claim"], rec["source"]
    if not (src["located"] and src["primary"]):
        findings = [finding("UNSOURCED", "pointer", "source", None, src["source_id"],
                            "the cited pointer was not located in primary text")]
        return verdict_of(findings), findings
    findings = []
    if relation_class(claim["relation"]) != relation_class(src["relation"]):
        findings.append(finding("MISMATCH", "relation", "relation", claim["relation"], src["relation"],
                                "the relation differs"))
    if src["units"] is not None and claim["units"] != src["units"]:
        findings.append(finding("MISMATCH", "units", "units", claim["units"], src["units"],
                                "the units differ"))
    if claim["relation"] == "cite":
        if src["journal_line"] is None:
            findings.append(finding("UNSOURCED", "journal_line", "journal", claim["values"], None,
                                    "no journal line in the located metadata"))
        else:
            findings += compare_cite(claim["values"], src["journal_line"])
    elif src["values"] is None:
        findings.append(finding("UNSOURCED", "value", "values", claim["values"], None,
                                "the quantity is not in the located passage"))
    else:
        findings += compare_values(claim["relation"], claim["values"], src["values"])
    for name in sorted(set(claim["identifiers"]) | set(src["identifiers"])):
        hit = compare_identifier(name, claim["identifiers"].get(name), src["identifiers"].get(name))
        if hit is not None:
            findings.append(hit)
    return verdict_of(findings), findings
