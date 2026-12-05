"""Wave 25 E-cosmo reproduce step, slice 1 (gate v2.9; decision D57).

Scope of this slice:
  - strict reading of the pinned gates v2.8 and v2.9: sha256 pin, ASCII, no duplicate keys, no
    non-finite constants, every JSON number read as a decimal (Decimal);
  - Rule E: the exact sign of s - (x + sqrt(A) + sqrt(B)) for rational s, x, A and B (Fraction);
  - Rule B: the radicands of every boundary reference, from the NuFIT 6.0 box constants quoted in
    the gate's own rule text, checked against the splittings the gate writes;
  - T31 (the NO 0.0225 probe brackets), T32 (the six v2.8 edges) and T33 (the three v2.9 edges):
    certified 41-place brackets, irrationality, the in-box label from evaluation rules 1 to 8,
    and the in-box and outside neighbours;
  - the point labels of the box fixtures and the subregion probes (rules 1 to 8, exact);
  - T34: the footprint of the candidate edges against the reference list;
  - M43 to M48 as live negative controls: each mutant is applied in memory and must be caught by
    the check that the gate names for it.

Outside this slice (later slices): interval rules (T17, T24, T25), the joint rule (T28), flags
(T14), sum-only floor verdicts (T21, T22), mutants M1 to M42, the D53 partition replay, the T32
and T33 pair counts (218 and 232), and the handoff of boundaries by reference (T31, pending).

Exactness: verdicts use fractions.Fraction only. Decimal reads the gate's strings and places a
bracket, and a bracket is used only when Rule E certifies it. Importing this module writes nothing.
"""
import functools
import hashlib
import json
import math
import pathlib
import re
from dataclasses import dataclass
from decimal import ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
GATE28_PATH = HERE / "design_gate_v2_8.json"
GATE29_PATH = HERE / "design_gate_v2_9.json"
OUTPUT_PATH = HERE / "results" / "reproduce_v2_slice1.json"
PIN28 = "befaacb76bb10dc9447afd39eb4b95f696d9d2ae6241f85c35604986b3556d27"
PIN29 = "b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730"

PLACES = 41
GRID = Fraction(1, 10 ** PLACES)
SIXTY = Fraction(1, 10 ** 60)
NEAR = Fraction(1, 10 ** 12)          # T34 near-tie tolerance, eV
MIN_GAP = Fraction(16305, 10 ** 8)    # 1.6305e-4 eV, the T34 claim for non-footprint edges
ZERO = Fraction(0)
RAISE = "RAISE_ValueError"

# NuFIT 6.0 IC24 with SK-atm, 3 sigma, eV^2: the numbers quoted in rules.box_range of the gate.
A_LO, A_HI = Fraction("0.0000692"), Fraction("0.0000805")
B_LO, B_HI = Fraction("0.002451"), Fraction("0.002578")
C_LO, C_HI = Fraction("0.002421"), Fraction("0.002547")
# Best-fit splittings, eV^2: the numbers quoted in rules.sum_only_floors of the gate.
A_BEST, B_BEST, C_BEST = Fraction("0.0000749"), Fraction("0.002513"), Fraction("0.002484")

BOX_TEXT = ("[6.92, 8.05] x 1e-5", "[2.451, 2.578] x 1e-3", "[2.421, 2.547] x 1e-3")
CENTRAL_TEXT = ("NO: a 7.49e-5, b 2.513e-3", "IO: c 2.484e-3, a 7.49e-5")
CONSTANTS = {"a_lo": A_LO, "a_hi": A_HI, "b_lo": B_LO, "b_hi": B_HI, "c_lo": C_LO, "c_hi": C_HI}
LABEL_IN_TEXT = re.compile(r"\b(SURVIVES_OSC_LCDM|UNRESOLVED_CONVENTION|UNRESOLVED_CONTACT|MARGINAL_OSC|FAIL_OSC)\b")
PLAIN_NUMBER = re.compile(r"[0-9]+(?:\.[0-9]+)?(?:/[0-9]+)?\Z")

# name -> (kind, edge id). "drop" removes the reference; "open" makes the edge a FAIL at equality.
MUTANTS = {
    "M43": ("drop", "S_min(IO, 0.0225)"),
    "M44": ("drop", "S_max(NO, 0.022)"),
    "M45": ("drop", "S_max(IO, 0.0225)"),
    "M46": ("open", "S_min(IO, 0.0225)"),
    "M47": ("open", "S_max(NO, 0.022)"),
    "M48": ("open", "S_max(IO, 0.0225)"),
}
# The check the gate names as the one that kills each mutant (alone).
KILLED_BY = {"M43": ["T34"], "M44": ["T34"], "M45": ["T34"], "M46": ["T33"], "M47": ["T33"], "M48": ["T33"]}
# The checks whose failure counts as a kill. T34_gap_claim reports a printed bound and is not a kill.
KILL_CHECKS = ("constants", "rule_b", "T31", "T32", "T33", "points", "T34")
# The ten T24 intervals that T34's text names as the step (ii) crossings of the footprint.
EXPECTED_CROSSINGS = ("I05", "I11", "I12", "I14", "I19", "I21", "I24", "I27", "I30", "I43")


# ---------------------------------------------------------------- strict reading of the gates

def _no_constant(token):
    raise ValueError("non-finite constant in gate: " + token)


def _no_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate key in gate: " + key)
        out[key] = value
    return out


def parse_strict(text):
    """Parse gate text: ASCII only, no non-finite constants, no duplicate keys, numbers as Decimal."""
    text.encode("ascii")
    return json.loads(text, parse_constant=_no_constant, parse_float=Decimal, object_pairs_hook=_no_duplicates)


def strict_load(path, pin):
    raw = pathlib.Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("sha256 pin mismatch for " + pathlib.Path(path).name)
    return parse_strict(raw.decode("ascii"))


def dec_fraction(text):
    """Exact value of a number from the gate: a plain decimal or fraction string, or a JSON number
    that parse_strict has already read as a Decimal (its spelling is exact in Fraction)."""
    if isinstance(text, Decimal):
        if not text.is_finite():
            raise ValueError("non-finite number in gate")
        return Fraction(text)
    if not isinstance(text, str) or not PLAIN_NUMBER.match(text):
        raise ValueError("not a plain decimal or fraction string: %r" % (text,))
    return Fraction(text)


def exact_decimal(q):
    """Exact decimal spelling of a non-negative Fraction whose denominator divides a power of ten."""
    if q < 0:
        raise ValueError("negative value")
    k = 0
    while (q * 10 ** k).denominator != 1:
        k += 1
        if k > 400:
            raise ValueError("not a terminating decimal")
    digits = str(int(q * 10 ** k)).rjust(k + 1, "0")
    return digits if k == 0 else digits[:-k] + "." + digits[-k:]


def fixed_decimal(q, places):
    """Decimal spelling of a non-negative Fraction rounded to a fixed number of places."""
    n = math.floor(q * 10 ** places + Fraction(1, 2))
    digits = str(n).rjust(places + 1, "0")
    return digits[:-places] + "." + digits[-places:]


def is_square(q):
    """True when the non-negative rational q is the square of a rational."""
    p, r = q.numerator, q.denominator
    return math.isqrt(p) ** 2 == p and math.isqrt(r) ** 2 == r


# ---------------------------------------------------------------- Rule E and certified brackets

def rule_e(s, x, A, B):
    """Exact sign of s - (x + sqrt(A) + sqrt(B)), for rational s, x >= 0 and rational A, B >= 0.

    T = s - x and Q = T^2 - A - B. The sign is -1 when T < 0 or Q < 0; otherwise it is the sign of
    Q^2 - 4AB. This covers the gate's text: Q = 0 gives -1 when AB > 0 and 0 when AB = 0.
    """
    for value in (s, x, A, B):
        if not isinstance(value, Fraction):
            raise TypeError("Rule E takes exact fractions only")
    if x < 0 or A < 0 or B < 0:
        raise ValueError("Rule E needs x, A, B >= 0")
    T = s - x
    if T < 0:
        return -1
    Q = T * T - A - B
    if Q < 0:
        return -1
    D = Q * Q - 4 * A * B
    return (D > 0) - (D < 0)


def _dec(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


@functools.lru_cache(maxsize=None)
def enclosure(x, A, B):
    """A bracket (lo, hi), 41 places apart, with lo < x + sqrt(A) + sqrt(B) < hi, certified by Rule E."""
    with localcontext() as ctx:
        ctx.prec = 120
        approx = _dec(x) + _dec(A).sqrt() + _dec(B).sqrt()
        units = int(approx.scaleb(PLACES).to_integral_value(rounding=ROUND_FLOOR))
    for k in (0, -1, 1):    # the approximation is far finer than one grid step; neighbours are a margin
        lo = Fraction(units + k, 10 ** PLACES)
        hi = lo + GRID
        if rule_e(lo, x, A, B) < 0 and rule_e(hi, x, A, B) > 0:
            return lo, hi
    raise ArithmeticError("no certified 41-place bracket")


# ---------------------------------------------------------------- edges (Rule B)

@dataclass(frozen=True)
class Edge:
    """A box edge or a sum-only floor: x + sqrt(A) + sqrt(B) with the radicands A, B carrying x^2."""
    name: str
    ordering: str
    corner: str          # "min", "max" or "best"
    lightest: Fraction   # 0 for the sum-only floors
    A: Fraction
    B: Fraction

    def key(self):
        return (self.ordering, self.corner, self.lightest)


def edge_name(ordering, corner, text):
    if text == "0" and corner == "min":
        return "%s box3 floor" % ordering
    return "S_%s(%s, %s)" % (corner, ordering, text)


def box_edge(ordering, corner, lightest, name=""):
    """Rule B: S_min and S_max of the closed 3-sigma box at a lightest mass x >= 0."""
    x2 = lightest * lightest
    if ordering == "NO" and corner == "min":
        A, B = x2 + A_LO, x2 + B_LO
    elif ordering == "NO" and corner == "max":
        A, B = x2 + A_HI, x2 + B_HI
    elif ordering == "IO" and corner == "min":
        A, B = x2 + C_LO, x2 + C_LO - A_HI
    elif ordering == "IO" and corner == "max":
        A, B = x2 + C_HI, x2 + C_HI - A_LO
    else:
        raise ValueError("no box corner for %s %s" % (ordering, corner))
    return Edge(name, ordering, corner, lightest, A, B)


def central_edge(ordering):
    """Rule E at lightest mass 0 with the best-fit splittings: the central floor."""
    if ordering == "NO":
        return Edge("NO central floor", "NO", "best", ZERO, A_BEST, B_BEST)
    return Edge("IO central floor", "IO", "best", ZERO, C_BEST, C_BEST - A_BEST)


def sign_diff(a, b):
    """Exact sign of a - b. Each side is a Fraction (a rational sum or threshold) or an Edge."""
    if isinstance(a, Fraction) and isinstance(b, Fraction):
        return (a > b) - (a < b)
    if isinstance(a, Fraction):
        return rule_e(a, b.lightest, b.A, b.B)
    if isinstance(b, Fraction):
        return -rule_e(b, a.lightest, a.A, a.B)
    if a.key() == b.key() and (a.A, a.B) == (b.A, b.B):
        return 0
    lo_a, hi_a = enclosure(a.lightest, a.A, a.B)
    lo_b, hi_b = enclosure(b.lightest, b.A, b.B)
    if hi_a <= lo_b:
        return -1
    if lo_a >= hi_b:
        return 1
    raise ArithmeticError("two edges are not separated at %d places" % PLACES)


# ---------------------------------------------------------------- evaluation rules 1 to 8

def thresholds(gate):
    out = {}
    for ordering in ("NO", "IO"):
        t = gate["thresholds"][ordering]
        out[ordering] = {"survival": dec_fraction(t["survival_edge"]),
                         "kill_sum": dec_fraction(t["kill_sum"]),
                         "kill_lightest": dec_fraction(t["kill_lightest"])}
    return out


def label(s, ordering, lightest, th, cosmology="LCDM", closed=True):
    """Gate rules.evaluation_order, steps 1 to 8, for one sum.

    s is a Fraction (a point) or an Edge (a box edge or floor). lightest is a Fraction, or None for a
    sum-only point. closed=False is the open-edge mutant: a sum equal to a box edge is FAIL_OSC.
    Raises ValueError when the 3x guard fails (step 1; equality passes).
    """
    if lightest is not None and sign_diff(s, 3 * lightest) < 0:
        raise ValueError("3x guard: sum below 3 x lightest")
    if lightest is None:
        c = sign_diff(s, box_edge(ordering, "min", ZERO))          # floor_box3 = S_min(0)
        if c < 0 or (c == 0 and not closed):
            return "FAIL_OSC"
    else:
        c_lo = sign_diff(s, box_edge(ordering, "min", lightest))
        c_hi = sign_diff(s, box_edge(ordering, "max", lightest))
        if c_lo < 0 or c_hi > 0:
            return "FAIL_OSC"
        if (c_lo == 0 or c_hi == 0) and not closed:
            return "FAIL_OSC"
    if sign_diff(s, central_edge(ordering)) < 0:
        return "MARGINAL_OSC"
    if cosmology == "DE":
        return "UNRESOLVED_DE"
    t = th[ordering]
    if sign_diff(s, t["kill_sum"]) > 0 or (lightest is not None and lightest > t["kill_lightest"]):
        return "KILLED_OSC_95"
    if sign_diff(s, t["survival"]) == 0 or (lightest is not None and lightest == t["kill_lightest"]):
        return "UNRESOLVED_CONTACT"
    if sign_diff(s, t["survival"]) > 0:
        return "UNRESOLVED_CONVENTION"
    return "SURVIVES_OSC_LCDM"


# ---------------------------------------------------------------- the reference list

def lightest_of(record):
    value = record.get("lightest_eV")
    return ZERO if value is None else dec_fraction(value)


def edge_from_ref(ref):
    """The Rule B edge a boundary reference names (its id is the edge name)."""
    if ref["corner"] == "best":
        return central_edge(ref["ordering"])
    return box_edge(ref["ordering"], ref["corner"], dec_fraction(ref["lightest_eV"]), ref["id"])


def _named(expr):
    terms = expr.split(" - ")
    value = CONSTANTS[terms[0]]
    for term in terms[1:]:
        value -= CONSTANTS[term]
    return value


def check_constants_in_gate(gate):
    fails = []
    for text in BOX_TEXT:
        if text not in gate["rules"]["box_range"]:
            fails.append("rules.box_range does not quote %r" % text)
    for text in CENTRAL_TEXT:
        if text not in gate["rules"]["sum_only_floors"]:
            fails.append("rules.sum_only_floors does not quote %r" % text)
    return fails


def check_rule_b(refs):
    """Radicands of each reference from the constants, against the gate's splittings and radicands."""
    fails = []
    for ref in refs:
        e = edge_from_ref(ref)
        if isinstance(ref["splittings"], dict):
            for entry in ref["splittings"].values():
                lhs, rhs = entry.split(" = ")
                if dec_fraction(rhs) != _named(lhs):
                    fails.append("%s: splitting %r is not the constant it names" % (ref["id"], entry))
            listed = [dec_fraction(v) for v in ref["radicands_with_x2"]]
        else:
            listed = [dec_fraction(v) for v in ref["splittings"]]
            if ref.get("irrational") is not True:
                fails.append("%s: floor not marked irrational" % ref["id"])
        if listed != [e.A, e.B]:
            fails.append("%s: gate radicands %s, Rule B gives %s" % (ref["id"], listed, [e.A, e.B]))
    return fails


def expected_labels(ref):
    """The in-box label and the outside label the gate writes for a reference."""
    if isinstance(ref["splittings"], list):
        return ref["edge_verdict"], ref["outside_verdict"]
    return LABEL_IN_TEXT.search(ref["in_box_side"]).group(1), LABEL_IN_TEXT.search(ref["FAIL_side"]).group(1)


# ---------------------------------------------------------------- the checks

def check_T31(refs_by_id, gate):
    fails, brackets = [], []
    probes = {p["id"]: p for p in gate["subregion_probes"]}
    for rid in ("S_min(NO, 0.0225)", "S_max(NO, 0.0225)"):
        ref = refs_by_id.get(rid)
        if ref is None:
            fails.append("%s is missing from the references" % rid)
            continue
        e = edge_from_ref(ref)
        sums = sorted({dec_fraction(probes[p]["sum_eV"]) for p in ref["probes"]})
        if len(sums) != 2 or sums[1] - sums[0] != GRID:
            fails.append("%s: its probes are not one 41-place bracket" % rid)
            continue
        lo, hi = sums
        if rule_e(lo, e.lightest, e.A, e.B) != -1 or rule_e(hi, e.lightest, e.A, e.B) != 1:
            fails.append("%s: the probe bracket is not strictly around the edge" % rid)
        brackets += sums
    endpoints = {dec_fraction(iv[k]) for iv in gate["interval_fixtures"] for k in ("sum_lo_eV", "sum_hi_eV")}
    for b in brackets:
        if b in endpoints:
            fails.append("an interval endpoint equals the bracket %s" % exact_decimal(b))
    return fails


def check_edges(gate28, gate29, refs, th, closed_for):
    """T32 for the six v2.8 references and T33 for the three v2.9 references."""
    v28_ids = {r["id"] for r in gate28["boundary_references"]}
    dec_table = gate29["derived_expected"]["box_edges_decimal"]
    fails = {"T32": [], "T33": []}
    records = []
    for ref in refs:
        rid = ref["id"]
        tag = "T32" if rid in v28_ids else "T33"
        e = edge_from_ref(ref)
        lt = None if e.lightest == 0 else e.lightest
        if is_square(e.A) and is_square(e.B):
            fails[tag].append("%s: both radicands are rational squares" % rid)
        lo, hi = enclosure(e.lightest, e.A, e.B)
        if lt is None:
            key = "floor_box3_report_F60" if e.corner == "min" else "floor_central_report_F60"
            F60 = dec_fraction(gate29["thresholds"][e.ordering][key])
            if not (sign_diff(F60, e) < 0 and sign_diff(F60 + SIXTY, e) > 0):
                fails[tag].append("%s: the 60-place value is not F60 < edge <= F60 + 1e-60" % rid)
        else:
            D = dec_fraction(dec_table[e.ordering][ref["lightest_eV"]]["S_" + e.corner])
            if D not in (lo, hi):
                fails[tag].append("%s: the gate's 41-place value is not a bracket end" % rid)
        inside = hi if e.corner in ("min", "best") else lo
        outside = lo if e.corner in ("min", "best") else hi
        want_in, want_out = expected_labels(ref)
        got_edge = label(e, e.ordering, lt, th, closed=closed_for.get(rid, True))
        got_in = label(inside, e.ordering, lt, th)
        got_out = label(outside, e.ordering, lt, th)
        if got_edge != want_in:
            fails[tag].append("%s: edge label %s, gate says %s" % (rid, got_edge, want_in))
        if got_in != got_edge:
            fails[tag].append("%s: in-box neighbour %s differs from the edge %s" % (rid, got_in, got_edge))
        if got_out != want_out:
            fails[tag].append("%s: outside neighbour %s, gate says %s" % (rid, got_out, want_out))
        records.append({"id": rid, "tag": tag, "lo": lo, "hi": hi, "edge_label": got_edge,
                        "in_box_label": got_in, "outside_label": got_out})
    return fails, records


def check_points(gate, th):
    """Rules 1 to 8 on every box fixture and subregion probe, against the gate's expectations."""
    fails, n = [], 0
    for fx in gate["box_fixtures"] + gate["subregion_probes"]:
        s = dec_fraction(fx["sum_eV"])
        lt = None if fx["lightest_eV"] is None else dec_fraction(fx["lightest_eV"])
        try:
            got = label(s, fx["ordering"], lt, th, cosmology=fx["cosmology"])
        except ValueError:
            got = RAISE
        n += 1
        if got != fx["expect"]:
            fails.append("%s: label %s, gate says %s" % (fx["id"], got, fx["expect"]))
    return fails, n


def candidate_edges(gate):
    """Decision edges named by the gate's tables, plus the edges at the lightest masses that the
    non-raising fixtures use (both corners for a point or interval; hull ends for a joint)."""
    found = {}

    def add(ordering, corner, lightest, text):
        key = (ordering, corner, lightest)
        if key not in found:
            found[key] = box_edge(ordering, corner, lightest, edge_name(ordering, corner, text))

    table = gate["derived_expected"]["box_edges_decimal"]
    for ordering in ("NO", "IO"):
        for text in table[ordering]:
            x = dec_fraction(text)
            add(ordering, "min", x, text)
            if x > 0:
                add(ordering, "max", x, text)
    for ordering in ("NO", "IO"):
        found[(ordering, "best", ZERO)] = central_edge(ordering)
    for fx in gate["box_fixtures"] + gate["rows"] + gate["subregion_probes"]:
        if fx.get("expect") == RAISE or fx.get("lightest_eV") is None:
            continue
        x = dec_fraction(fx["lightest_eV"])
        if x > 0:
            add(fx["ordering"], "min", x, fx["lightest_eV"])
            add(fx["ordering"], "max", x, fx["lightest_eV"])
    for iv in gate["interval_fixtures"]:
        if iv["expect"] == RAISE:
            continue
        if "lightest_eV" in iv:
            if iv["lightest_eV"] is not None and dec_fraction(iv["lightest_eV"]) > 0:
                x = dec_fraction(iv["lightest_eV"])
                add(iv["ordering"], "min", x, iv["lightest_eV"])
                add(iv["ordering"], "max", x, iv["lightest_eV"])
        else:
            add(iv["ordering"], "min", dec_fraction(iv["lightest_lo_eV"]), iv["lightest_lo_eV"])
            add(iv["ordering"], "max", dec_fraction(iv["lightest_hi_eV"]), iv["lightest_hi_eV"])
    return list(found.values())


def fixture_group(gate, ordering, lightest):
    """Fixture sums (points and interval endpoints) and interval spans that share the lightest mass."""
    pts, spans = [], []
    for fx in gate["box_fixtures"] + gate["rows"] + gate["subregion_probes"]:
        if fx["ordering"] == ordering and lightest_of(fx) == lightest:
            pts.append((dec_fraction(fx["sum_eV"]), fx["id"]))
    for iv in gate["interval_fixtures"]:
        if iv["ordering"] == ordering and "lightest_eV" in iv and lightest_of(iv) == lightest:
            lo, hi = dec_fraction(iv["sum_lo_eV"]), dec_fraction(iv["sum_hi_eV"])
            spans.append((lo, hi, iv["id"]))
            pts += [(lo, iv["id"]), (hi, iv["id"])]
    return spans, pts


def footprint_evidence(e, spans, pts):
    """Why an edge is in the footprint: the ids of the step (ii) intervals it crosses (lo < edge < hi),
    and the ids of the fixtures whose sums lie within NEAR of it."""
    crossing = sorted(i for lo, hi, i in spans if sign_diff(lo, e) < 0 and sign_diff(hi, e) > 0)
    near = sorted({i for s, i in pts if sign_diff(s - NEAR, e) <= 0 and sign_diff(s + NEAR, e) >= 0})
    return crossing, near


def min_gap(e, pts):
    """Smallest distance from the edge to a fixture sum of its group, with that fixture's id."""
    if not pts:
        return None, None
    lo, hi = enclosure(e.lightest, e.A, e.B)
    mid = (lo + hi) / 2
    return min(((abs(s - mid), fid) for s, fid in pts), key=lambda t: t[0])


def check_T34(gate, refs):
    """Footprint of the candidate edges against the reference list (a kill check), and the printed
    1.6305e-4 gap bound for the non-footprint edges (a claim, reported but not a kill check)."""
    footprint_fails, claim_fails, rows = [], [], []
    footprint, evidence = [], {}
    for e in candidate_edges(gate):
        spans, pts = fixture_group(gate, e.ordering, e.lightest)
        crossing, near = footprint_evidence(e, spans, pts)
        hit = bool(crossing or near)
        gap, fid = (None, None) if hit else min_gap(e, pts)
        detail = None
        if hit:
            footprint.append(e)
            detail = (crossing, near)
            evidence[e.name] = detail
        rows.append((e, hit, gap, fid, detail))
    names = sorted(e.name for e in footprint)
    want = sorted(r["id"] for r in refs)
    if names != want:
        footprint_fails.append("footprint %s differs from the references %s" % (names, want))
    crossings = sorted({i for c, _ in evidence.values() for i in c})
    if crossings != sorted(EXPECTED_CROSSINGS):
        footprint_fails.append("crossing intervals %s, T34 names %s" % (crossings, sorted(EXPECTED_CROSSINGS)))
    no_crossing = sorted(n for n, (c, _) in evidence.items() if not c)
    if no_crossing != ["S_min(IO, 0.0225)"]:
        footprint_fails.append("footprint edges with no crossing are %s, T34 names S_min(IO, 0.0225)" % no_crossing)
    io_near = evidence.get("S_min(IO, 0.0225)", ([], []))[1]
    if io_near != ["B05", "B06"]:
        footprint_fails.append("S_min(IO, 0.0225) near-ties are %s, T34 names B05 and B06" % io_near)
    for e, hit, gap, fid, _ in rows:
        if not hit and gap is not None and gap < MIN_GAP:
            claim_fails.append("%s: nearest fixture %s is %s eV away, below the printed 1.6305e-4"
                               % (e.name, fid, fixed_decimal(gap, 12)))
    return footprint_fails, claim_fails, rows


def uncovered_lightests(gate):
    """Lightest masses that non-raising fixtures use and that box_edges_decimal does not list."""
    table = gate["derived_expected"]["box_edges_decimal"]
    listed = {(o, dec_fraction(t)) for o in table for t in table[o]}
    out = set()
    for fx in gate["box_fixtures"] + gate["rows"] + gate["subregion_probes"]:
        if fx.get("expect") != RAISE and fx.get("lightest_eV") is not None:
            x = dec_fraction(fx["lightest_eV"])
            if x > 0 and (fx["ordering"], x) not in listed:
                out.add((fx["ordering"], exact_decimal(x)))
    for iv in gate["interval_fixtures"]:
        if iv["expect"] == RAISE:
            continue
        if "lightest_eV" in iv:
            values = [] if iv["lightest_eV"] is None else [iv["lightest_eV"]]
        else:
            values = [iv["lightest_lo_eV"], iv["lightest_hi_eV"]]
        for v in values:
            x = dec_fraction(v)
            if x > 0 and (iv["ordering"], x) not in listed:
                out.add((iv["ordering"], exact_decimal(x)))
    return sorted(out)


def run_checks(gate28, gate29, mutant=None):
    """All slice-1 checks. Returns (failures by check name, records). mutant is a key of MUTANTS."""
    refs = list(gate29["boundary_references"])
    closed_for = {}
    if mutant is not None:
        kind, target = MUTANTS[mutant]
        if kind == "drop":
            refs = [r for r in refs if r["id"] != target]
        else:
            closed_for[target] = False
    th = thresholds(gate29)
    refs_by_id = {r["id"]: r for r in refs}
    fails = {}
    fails["constants"] = check_constants_in_gate(gate29)
    fails["rule_b"] = check_rule_b(refs)
    fails["T31"] = check_T31(refs_by_id, gate29)
    edge_fails, edge_records = check_edges(gate28, gate29, refs, th, closed_for)
    fails["T32"], fails["T33"] = edge_fails["T32"], edge_fails["T33"]
    fails["points"], n_points = check_points(gate29, th)
    fails["T34"], fails["T34_gap_claim"], t34_rows = check_T34(gate29, refs)
    return fails, {"edges": edge_records, "t34_rows": t34_rows, "points": n_points, "refs": len(refs)}


def build_report():
    gate28 = strict_load(GATE28_PATH, PIN28)
    gate29 = strict_load(GATE29_PATH, PIN29)
    base, rec = run_checks(gate28, gate29)
    mutant_results = {}
    for name in MUTANTS:
        res, _ = run_checks(gate28, gate29, name)
        mutant_results[name] = sorted(k for k in KILL_CHECKS if res[k])
    by_id = {r["id"]: r for r in rec["edges"]}
    edges = []
    for e, hit, gap, fid, detail in rec["t34_rows"]:
        item = {"name": e.name, "ordering": e.ordering, "corner": e.corner,
                "lightest_eV": exact_decimal(e.lightest),
                "radicands_with_x2": [exact_decimal(e.A), exact_decimal(e.B)],
                "footprint": hit,
                "crossing_intervals": [] if detail is None else detail[0],
                "near_fixtures": [] if detail is None else detail[1],
                "nearest_fixture": fid,
                "nearest_fixture_sum_gap_eV": None if gap is None else fixed_decimal(gap, 12)}
        if e.name in by_id:
            r = by_id[e.name]
            item.update({"tag": r["tag"], "bracket_41_lo_eV": exact_decimal(r["lo"]),
                         "bracket_41_hi_eV": exact_decimal(r["hi"]),
                         "edge_label": r["edge_label"], "in_box_label": r["in_box_label"],
                         "outside_label": r["outside_label"]})
        edges.append(item)
    gaps = [(e, g, f) for e, hit, g, f, _ in rec["t34_rows"] if not hit and g is not None]
    gap_e, gap_v, gap_f = min(gaps, key=lambda t: t[1])
    claims = {"T34_printed_gap_bound": {
        "printed_bound_eV": "1.6305e-4",
        "holds": gap_v >= MIN_GAP,
        "exact_minimum_gap_eV": fixed_decimal(gap_v, 12),
        "edge": gap_e.name,
        "nearest_fixture": gap_f,
        "non_footprint_edges_with_fixtures": len(gaps)}}
    return {
        "gate": "wave25_E_cosmo_numass_reproduce_slice1",
        "decision": "D57",
        "pins": {"design_gate_v2_8.json": PIN28, "design_gate_v2_9.json": PIN29},
        "checks": {k: ("PASS" if not v else "FAIL") for k, v in base.items()},
        "failures": {k: v for k, v in base.items() if v},
        "counts": {"point_expectations": rec["points"], "references": rec["refs"],
                   "candidate_edges": len(edges),
                   "footprint": sorted(e["name"] for e in edges if e["footprint"])},
        "mutants": {m: {"kills": mutant_results[m], "expected": KILLED_BY[m],
                        "as_expected": mutant_results[m] == KILLED_BY[m]} for m in MUTANTS},
        "claims": claims,
        "table_coverage": {"used_by_non_raising_fixtures_not_in_box_edges_decimal": [
            [o, x] for o, x in uncovered_lightests(gate29)]},
        "edges": edges,
        "open_in_slice_1": ["T17", "T24", "T25", "T28", "T14", "T21", "T22", "M1-M42", "D53 partition replay",
                            "T32/T33 pair counts (218, 232)", "handoff by reference (T31, pending)"],
    }


def canonical(obj):
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"


def main():
    report = build_report()
    OUTPUT_PATH.parent.mkdir(exist_ok=True)
    OUTPUT_PATH.write_bytes(canonical(report).encode("ascii"))
    print("checks:", report["checks"])
    print("candidate edges:", report["counts"]["candidate_edges"], "| point expectations:",
          report["counts"]["point_expectations"])
    print("footprint:", report["counts"]["footprint"])
    print("claims:", report["claims"])
    print("table coverage gaps:", report["table_coverage"])
    print("mutants:", {m: v["kills"] for m, v in report["mutants"].items()})
    print("wrote", OUTPUT_PATH)


if __name__ == "__main__":
    main()
