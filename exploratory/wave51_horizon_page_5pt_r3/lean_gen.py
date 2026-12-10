"""Generate lean/Wave51R3Data.lean from an evidence-shaped results JSON (W51-HORIZON-5PT-R3).

Usage (from this lane folder):
    python3 lean_gen.py results/<evidence>.json          # writes lean/Wave51R3Data.lean
    python3 lean_gen.py --write-synthetic tests/lean_synthetic_evidence.json

The input follows the evidence payload layout that verdict.py reads:
    h1.rotation[*].{A, p, comm_defect, adapted_intertwiner_defect, closed_form_defect,
                    k4_comm_defect, k4_cg_intertwiner_defect}
    h2.four.fixed[*].{n, blocks[*].{J, states, exact}}, h2.four.klt_det_n1_J3, h2.four.legacy.det_n1_J3
    h2.regge.rows[*].{sector, form, t, T_max, alpha, local_slopes}
    h2.five.checks[check][sector][form] = list of residuals (coverage, forms, tolerances from design_gate.json)

Every float becomes an outward rational bracket [lo, hi] with relative guard 10^-12 on a decimal
grid of 24 significant digits; exact residue entries ("p/q" strings) are used verbatim. The
generator states each Boolean outcome it observes (true or false); Lean re-evaluates every
outcome with `decide +kernel`, so a wrong outcome fails compilation. Non-PSD residue blocks get
an explicit rational witness vector when one is found.
"""
import argparse
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "lean" / "Wave51R3Data.lean"
GUARD = Fraction(1, 10 ** 12)
SIG = 24
WIN_LO = Fraction(3732132, 10 ** 6)
WIN_HI = Fraction(4287093, 10 ** 6)
EXPONENTS = list(range(10, 25))
DESIGN = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
FIVE = DESIGN["h2"]["five"]


# ---------------------------------------------------------------- rational helpers

def finite(x):
    if type(x) not in (int, float) or not math.isfinite(x):
        raise ValueError(f"expected a finite number, got {x!r}")
    return x


def bracket(x, guard=GUARD):
    """Outward rational bracket of a finite float: [x - g|x|, x + g|x|] rounded outward."""
    f = Fraction(finite(x))
    if f == 0:
        return Fraction(0), Fraction(0)
    lo, hi = f - guard * abs(f), f + guard * abs(f)
    k = SIG - 1 - math.floor(math.log10(abs(float(f))))
    scale = Fraction(10) ** k
    lo_n = math.floor(lo * scale)
    hi_n = math.ceil(hi * scale)
    return Fraction(lo_n) / scale, Fraction(hi_n) / scale


def rational(text):
    if type(text) is not str:
        raise ValueError(f"exact entry must be a string, got {text!r}")
    num, _, den = text.partition("/")
    value = Fraction(int(num), int(den) if den else 1)
    return value


def lean_rat(q):
    q = Fraction(q)
    if q.denominator == 1:
        return f"({q.numerator} : Rat)"
    return f"({q.numerator} / {q.denominator} : Rat)"


def lean_bool(b):
    return "true" if b else "false"


def lean_bools(bs):
    return "[" + ", ".join(lean_bool(b) for b in bs) + "]"


# ---------------------------------------------------------------- Python mirrors of the Lean checks

def window_ok(a, b):
    (lo1, hi1), (lo2, hi2) = a, b
    return 0 < lo2 and lo2 <= hi2 and lo1 <= hi1 and WIN_LO * hi2 <= lo1 and hi1 <= WIN_HI * lo2


def final_ok(rows, control, floor):
    if not rows:
        return False
    hi = rows[-1][1]
    return 10 ** 9 * hi < control and 10 ** 9 * hi < floor


def convergent(rows, control, floor):
    return len(rows) == 15 and all(window_ok(a, b) for a, b in zip(rows, rows[1:])) and final_ok(rows, control, floor)


def minors(m):
    n = len(m)
    if n == 1:
        return [m[0][0]]
    if n == 2:
        (a, b), (c, d) = m
        return [a, d, a * d - b * c]
    (a, b, c), (d, e, f), (g, h, i) = m
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return [a, e, i, a * e - b * d, a * i - c * g, e * i - f * h, det]


def symmetric(m):
    n = len(m)
    return all(m[i][k] == m[k][i] for i in range(n) for k in range(n))


def psd_cert(m):
    return symmetric(m) and all(v >= 0 for v in minors(m))


def evaluate(m, v):
    n = len(m)
    return sum(m[i][k] * v[i] * v[k] for i in range(n) for k in range(n))


def det(m):
    return minors(m)[-1]


def witness(m):
    """A rational vector with v^T m v < 0 for a symmetric block failing the certificate, or None."""
    n = len(m)
    cands = []
    for i in range(n):
        cands.append([Fraction(int(i == k)) for k in range(n)])
    for i in range(n):
        for k in range(i + 1, n):
            a, b, d = m[i][i], m[i][k], m[k][k]
            for xi, xk in ((b, -a), (d, -b), (1, -1), (1, 1)):
                v = [Fraction(0)] * n
                v[i], v[k] = Fraction(xi), Fraction(xk)
                cands.append(v)
    if n == 3:
        # cofactor directions and a numerical eigenvector of the smallest eigenvalue
        import itertools
        for row in range(3):
            r = [x for x in range(3) if x != row]
            cof = []
            for col in range(3):
                c = [x for x in range(3) if x != col]
                sub = m[r[0]][c[0]] * m[r[1]][c[1]] - m[r[0]][c[1]] * m[r[1]][c[0]]
                cof.append(sub * (-1) ** (row + col))
            cands.append(cof)
        fl = [[float(x) for x in row] for row in m]
        vec = smallest_eigvec(fl)
        for den in (10, 100, 1000, 10 ** 4, 10 ** 6):
            cands.append([Fraction(round(x * den), den) for x in vec])
        for signs in itertools.product((1, -1), repeat=2):
            cands.append([Fraction(1), Fraction(signs[0]), Fraction(signs[1])])
    for v in cands:
        if any(x != 0 for x in v) and evaluate(m, v) < 0:
            return v
    return None


def smallest_eigvec(a):
    """Jacobi eigen-decomposition of a small symmetric float matrix; returns the eigenvector of the smallest eigenvalue."""
    n = len(a)
    a = [row[:] for row in a]
    vecs = [[float(i == k) for k in range(n)] for i in range(n)]
    for _ in range(100):
        off = sum(a[i][k] ** 2 for i in range(n) for k in range(n) if i != k)
        if off < 1e-30:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if a[p][q] == 0.0:
                    continue
                theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
                t = math.copysign(1.0, theta) / (abs(theta) + math.hypot(theta, 1.0))
                c = 1.0 / math.hypot(t, 1.0)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = vecs[k][p], vecs[k][q]
                    vecs[k][p], vecs[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    j = min(range(n), key=lambda i: a[i][i])
    v = [vecs[k][j] for k in range(n)]
    scale = max(abs(x) for x in v) or 1.0
    return [x / scale for x in v]


# ---------------------------------------------------------------- Lean emitters

def lean_pairs(rows):
    return "[" + ",\n    ".join(f"({lean_rat(lo)}, {lean_rat(hi)})" for lo, hi in rows) + "]"


def lean_blk(m):
    flat = " ".join(lean_rat(v) for row in m for v in row)
    tag = {1: ".one", 2: ".two", 3: ".three"}[len(m)]
    return f"{tag} {flat}"


def lean_vec(v):
    v = list(v) + [Fraction(0)] * (3 - len(v))
    return " ".join(lean_rat(x) for x in v)


def extract(data):
    h1 = data["h1"]["rotation"]
    areas = [int(r["A"]) for r in h1]
    if areas != [2 ** e for e in EXPONENTS]:
        raise ValueError("h1.rotation must hold the 15 frozen areas 2^10 .. 2^24 in order")
    levels = [int(r["p"]) for r in h1]
    cols = {key: [bracket(r[key]) for r in h1] for key in
            ("comm_defect", "adapted_intertwiner_defect", "closed_form_defect",
             "k4_comm_defect", "k4_cg_intertwiner_defect")}
    four = data["h2"]["four"]
    fixed, scales = [], {}
    for row in four["fixed"]:
        blocks = []
        for b in row["blocks"]:
            m = [[rational(v) for v in r] for r in b["exact"]]
            if len(m) not in (1, 2, 3) or any(len(r) != len(m) for r in m):
                raise ValueError("exact block must be square of size 1..3")
            blocks.append((int(b["J"]), m))
            if int(row["n"]) == 1 and int(b["J"]) == 3:
                scales[(1, 3)] = b.get("scale")
        fixed.append((int(row["n"]), blocks))
    klt_det = Fraction(*[int(v) for v in four["klt_det_n1_J3"]])
    legacy_det = Fraction(*[int(v) for v in four["legacy"]["det_n1_J3"]])
    regge = []
    for r in data["h2"]["regge"]["rows"]:
        t1, t2 = (Fraction(finite(v)) for v in r["t"])
        tmax = Fraction(finite(r["T_max"]))
        slopes = [bracket(v)[1] for v in r["local_slopes"]]
        regge.append({"sector": r["sector"], "form": r["form"], "t1": t1, "t2": t2, "T": tmax,
                      "alpha_hi": bracket(r["alpha"])[1], "slopes_hi": slopes})
    five = []
    checks = data["h2"]["five"]["checks"]
    for name, sectors in FIVE["coverage"].items():
        cells = []
        for sector in sectors:
            for form in FIVE["forms"]:
                values = [finite(v) for v in checks[name][sector][form]]
                if not values:
                    raise ValueError(f"five-point check {name}/{sector}/{form} is empty")
                cells.append((sector, form, bracket(min(values))[0], bracket(max(values))[1]))
        five.append((name, Fraction(repr(float(FIVE["tolerance"][name]))), cells))
    return areas, levels, cols, fixed, klt_det, legacy_det, regge, scale_squares(scales.get((1, 3))), five


def scale_squares(scale):
    """Recognise each float scale^2 as a rational of denominator <= 10^6 within 1e-12 (relative); else None."""
    if not isinstance(scale, list) or not scale:
        return None
    out = Fraction(1)
    for v in scale:
        sq = finite(v) * v
        q = Fraction(sq).limit_denominator(10 ** 6)
        if sq <= 0 or abs(float(q) - sq) > 1e-12 * sq:
            return None
        out *= q
    return out


def generate(path, out=OUT):
    raw = Path(path).read_bytes()
    data = json.loads(raw)
    synthetic = bool(data.get("_meta", {}).get("synthetic", False))
    areas, levels, cols, fixed, klt_det, legacy_det, regge, scale_sq, five = extract(data)
    comm, inter, closed = cols["comm_defect"], cols["adapted_intertwiner_defect"], cols["closed_form_defect"]
    k4c, k4i = cols["k4_comm_defect"], cols["k4_cg_intertwiner_defect"]
    comm_control, inter_control = k4c[-1][0], k4i[-1][0]

    def wins(rows):
        return [window_ok(a, b) for a, b in zip(rows, rows[1:])]

    cert = [[psd_cert(m) for _, m in blocks] for _, blocks in fixed]
    all_cert = all(all(r) for r in cert)
    by_level = {n: blocks for n, blocks in fixed}
    n1j3 = next(m for j, m in by_level[1] if j == 3)
    n1j3_det = det(n1j3)
    slopes = [s for r in regge for s in r["slopes_hi"] + [r["alpha_hi"]]]
    below = [r["alpha_hi"] < 2 and all(s < 2 for s in r["slopes_hi"]) for r in regge]
    spacelike = [r["t1"] < 0 and r["t2"] < 0 and r["T"] > 0 for r in regge]
    core = (all_cert and all(s < 2 for s in slopes) and convergent(comm, comm_control, Fraction(1, 4))
            and convergent(inter, inter_control, Fraction(1, 10)))
    try:
        rel = Path(path).resolve().relative_to(HERE).as_posix()
    except ValueError:
        rel = Path(path).name
    sha = hashlib.sha256(raw).hexdigest()
    src = "SYNTHETIC development packet (not a measurement)" if synthetic else "evidence payload"

    L = []
    w = L.append
    w("/-!")
    w("# W51-HORIZON-5PT-R3 data certificates (generated by lean_gen.py; do not edit by hand)")
    w("")
    w(f"Source: `{rel}`, sha256 `{sha}`.")
    w(f"Data kind: {src}.")
    w("Compiled after `Wave51R3.lean` as one unit (pure Init has no local imports); see lean_check.py.")
    w("Floats enter as outward rational brackets (relative guard 10^-12, 24 significant digits).")
    w("Each theorem states the Boolean outcome the generator observed; Lean re-evaluates it.")
    w("These statements certify finite arithmetic on the recorded numbers only.")
    w("-/")
    w("set_option warningAsError true")
    w("")
    w("namespace W51R3")
    w("namespace Data")
    w("")
    w("/-! ## H1-R3 area-scaled cavity defects -/")
    w("")
    w(f"def areas : List Nat := {areas}")
    w(f"def levels : List Nat := {levels}")
    for name, rows, doc in (("comm", comm, "comm_defect"), ("inter", inter, "adapted_intertwiner_defect"),
                            ("closedForm", closed, "closed_form_defect"), ("k4Comm", k4c, "k4_comm_defect"),
                            ("k4Cg", k4i, "k4_cg_intertwiner_defect")):
        w(f"/-- Brackets of `h1.rotation[*].{doc}`. -/")
        w(f"def {name} : List (Rat × Rat) :=\n  {lean_pairs(rows)}")
        w("")
    w(f"def commControl : Rat := {lean_rat(comm_control)}")
    w(f"def interControl : Rat := {lean_rat(inter_control)}")
    w("")
    w("theorem h1_grid :")
    w("    areas = (List.range 15).map (fun i => 2 ^ (i + 10)) ∧ levels = areas.map (fun a => a / 4 + 2) := by")
    w("  decide")
    w("")
    for name, rows, col in (("h1_comm_window", comm, "comm"), ("h1_inter_window", inter, "inter"),
                            ("h1_closed_form_window", closed, "closedForm")):
        w(f"theorem {name} :")
        w(f"    (consecutive {col}).map windowOk = {lean_bools(wins(rows))} := by")
        w("  decide +kernel")
        w("")
    w("/-- Every fixed-level k = 4 commutator defect sits above the analytic floor 1/4 < 2 - sqrt 3. -/")
    w("theorem h1_k4_comm_floor :")
    w(f"    k4Comm.map (fun r => decide (1 / 4 < r.1)) = {lean_bools([lo > Fraction(1, 4) for lo, _ in k4c])} := by")
    w("  decide +kernel")
    w("")
    w("/-- Every fixed-level k = 4 intertwiner control sits above the frozen floor 1/10. -/")
    w("theorem h1_k4_cg_floor :")
    w(f"    k4Cg.map (fun r => decide (1 / 10 ≤ r.1)) = {lean_bools([lo >= Fraction(1, 10) for lo, _ in k4i])} := by")
    w("  decide +kernel")
    w("")
    w("theorem h1_comm_convergent :")
    w(f"    convergent comm commControl (1 / 4) = {lean_bool(convergent(comm, comm_control, Fraction(1, 4)))} := by")
    w("  decide +kernel")
    w("")
    w("theorem h1_inter_convergent :")
    w(f"    convergent inter interControl (1 / 10) = {lean_bool(convergent(inter, inter_control, Fraction(1, 10)))} := by")
    w("  decide +kernel")
    w("")
    w("/-! ## H2-R3 fixed-tension KLT residue blocks (exact) -/")
    w("")
    w("def kltFixed : List (Nat × List Blk) := [")
    for idx, (n, blocks) in enumerate(fixed):
        inner = ",\n      ".join(lean_blk(m) for _, m in blocks)
        w(f"  ({n}, [\n      {inner}])" + ("," if idx + 1 < len(fixed) else ""))
    w("]")
    w("")
    w("def blockAt (n J : Nat) : Blk := ((kltFixed.lookup n).getD []).getD (J - 1) (.one 0)")
    w("")
    shape = [(n, len(blocks)) for n, blocks in fixed]
    w("theorem h2_klt_shape :")
    w(f"    kltFixed.map (fun r => (r.1, r.2.length)) = {shape} := by".replace("[(", "[(").replace("), (", "), ("))
    w("  decide")
    w("")
    w("theorem h2_klt_cert :")
    w("    kltFixed.map (fun r => r.2.map Blk.psdCert) =")
    w("      [" + ",\n       ".join(lean_bools(r) for r in cert) + "] := by")
    w("  decide +kernel")
    w("")
    if all_cert:
        w("theorem h2_klt_cert_all : ∀ r ∈ kltFixed, ∀ b ∈ r.2, b.psdCert = true := by")
        w("  decide +kernel")
        w("")
        w("/-- Every exact fixed-tension block (levels 1..5, all recorded spins) is positive semidefinite. -/")
        w("theorem h2_klt_psd : ∀ r ∈ kltFixed, ∀ b ∈ r.2, b.PSD := by")
        w("  intro r hr b hb")
        w("  exact Blk.psdCert_sound b (h2_klt_cert_all r hr b hb)")
        w("")
    witnesses = []
    for n, blocks in fixed:
        for j, m in blocks:
            if not psd_cert(m) and symmetric(m):
                v = witness(m)
                if v is None:
                    w(f"-- n = {n}, J = {j}: certificate fails; no rational witness found by the generator.")
                    continue
                witnesses.append((n, j))
                w(f"/-- Non-PSD witness for the block at n = {n}, J = {j}. -/")
                w(f"theorem h2_klt_witness_n{n}_J{j} : ¬ (blockAt {n} {j}).PSD :=")
                w(f"  Blk.not_psd_of_witness _ {lean_vec(v)} (by decide +kernel)")
                w("")
    w("/-- Exact determinant of the n = 1, J = 3 KLT block (unscaled exact matrix). -/")
    w("theorem h2_klt_n1_J3_det :")
    w(f"    (blockAt 1 3).det = {lean_rat(n1j3_det)} ∧ decide (0 < (blockAt 1 3).det) = {lean_bool(n1j3_det > 0)} := by")
    w("  decide +kernel")
    w("")
    w(f"def kltDetReported : Rat := {lean_rat(klt_det)}")
    w(f"def legacyDetReported : Rat := {lean_rat(legacy_det)}")
    w("")
    w("/-- The reported scaled KLT determinant has the sign of the exact unscaled determinant. -/")
    w("theorem h2_klt_det_reported :")
    w(f"    decide (0 < kltDetReported) = {lean_bool(klt_det > 0)} ∧")
    w("      decide (0 < kltDetReported) = decide (0 < (blockAt 1 3).det) := by")
    w("  decide +kernel")
    w("")
    if scale_sq is not None:
        w("/-- Scale congruence (see `detScale`): `prod scale_i^2` with each float `scale_i^2` recognised as a")
        w("rational within 1e-12 relative (denominator <= 10^6). -/")
        w(f"def kltScaleSq : Rat := {lean_rat(scale_sq)}")
        w("")
        w("/-- The reported KLT determinant equals the exact determinant times the recognised scale product. -/")
        w("theorem h2_klt_det_scaled :")
        w(f"    decide (kltDetReported = (blockAt 1 3).det * kltScaleSq) = {lean_bool(klt_det == n1j3_det * scale_sq)} := by")
        w("  decide +kernel")
        w("")
    w("/-- The reported legacy determinant equals the exact legacy minor `(1/4)(1/40) - (5/2)(1/12)^2`. -/")
    w("theorem h2_legacy_det :")
    w("    decide (legacyDetReported = 1 / 4 * (1 / 40) - 5 / 2 * ((1 / 12) * (1 / 12))) = "
      f"{lean_bool(legacy_det == Fraction(1, 160) - Fraction(5, 2) * Fraction(1, 144))} ∧")
    w(f"      decide (legacyDetReported < 0) = {lean_bool(legacy_det < 0)} := by")
    w("  decide +kernel")
    w("")
    w("/-! ## H2-R3 Regge rows: (t1, t2, T_max, alpha upper bracket, local-slope upper brackets) -/")
    w("")
    w("def regge : List (Rat × Rat × Rat × Rat × List Rat) := [")
    rows = []
    for r in regge:
        sl = "[" + ", ".join(lean_rat(s) for s in r["slopes_hi"]) + "]"
        rows.append(f"  -- {r['sector']} {r['form']}\n  ({lean_rat(r['t1'])}, {lean_rat(r['t2'])}, {lean_rat(r['T'])}, "
                    f"{lean_rat(r['alpha_hi'])}, {sl})")
    w(",\n".join(rows))
    w("]")
    w("")
    w("theorem h2_regge_spacelike :")
    w(f"    regge.map (fun r => decide (r.1 < 0) && decide (r.2.1 < 0) && decide (0 < r.2.2.1)) = {lean_bools(spacelike)} := by")
    w("  decide +kernel")
    w("")
    w("/-- Each measured Regge exponent and every local slope is strictly below 2. -/")
    w("theorem h2_regge_below_two :")
    w(f"    regge.map (fun r => decide (r.2.2.2.1 < 2) && r.2.2.2.2.all (fun s => decide (s < 2))) = {lean_bools(below)} := by")
    w("  decide +kernel")
    w("")
    if all(spacelike):
        w("theorem h2_regge_spacelike_all : ∀ r ∈ regge, r.1 < 0 ∧ r.2.1 < 0 ∧ 0 < r.2.2.1 := by")
        w("  decide +kernel")
        w("")
        w("/-- The predicted trajectory `2 + (t1 + t2) / T_max` is below 2 on every recorded row. -/")
        w("theorem h2_regge_predicted_below_two : ∀ r ∈ regge, 2 + (r.1 + r.2.1) / r.2.2.1 < 2 := by")
        w("  intro r hr")
        w("  obtain ⟨h1, h2, h3⟩ := h2_regge_spacelike_all r hr")
        w("  exact reggeBelowTwo r.1 r.2.1 r.2.2.1 h1 h2 h3")
        w("")
    w("/-! ## H2-R3 five-point checks against the frozen tolerances of design_gate.json h2.five -/")
    w("")
    five_ok = {}
    for name, tol, cells in five:
        camel = "five" + "".join(part.capitalize() for part in name.split("_"))
        order = ", ".join(f"{sec}/{form}" for sec, form, _, _ in cells)
        outcomes = [lo >= 0 and hi <= tol for _, _, lo, hi in cells]
        five_ok[name] = all(outcomes)
        w(f"/-- `{name}`: (lower bracket of the smallest, upper bracket of the largest) recorded residual per")
        w(f"(sector, form), in coverage order {order}. Frozen tolerance {float(tol)!r}. -/")
        w(f"def {camel} : List (Rat × Rat) :=\n  {lean_pairs([(lo, hi) for _, _, lo, hi in cells])}")
        w("")
        w(f"theorem h2_five_{name} :")
        w(f"    {camel}.map (fun r => decide (0 ≤ r.1) && decide (r.2 ≤ {lean_rat(tol)})) = {lean_bools(outcomes)} := by")
        w("  decide +kernel")
        w("")
    w("/-! ## Gate core evaluated on the data -/")
    w("")
    w("/-- Only the core fields are read by `coreOk`; the remaining fields are placeholders. -/")
    w("def coreEvidence : Evidence :=")
    w("  { checksumOk := true, skipped := 0, anchors := [], contour := [],")
    w("    blocks := kltFixed.flatMap (fun r => r.2),")
    w("    slopes := regge.flatMap (fun r => r.2.2.2.1 :: r.2.2.2.2),")
    w("    comm := comm, inter := inter, commControl := commControl, interControl := interControl,")
    w("    others := [] }")
    w("")
    w("theorem data_core :")
    w(f"    coreOk coreEvidence = {lean_bool(core)} := by")
    w("  decide +kernel")
    w("")
    w("end Data")
    w("end W51R3")
    text = "\n".join(L) + "\n"
    Path(out).write_text(text, encoding="utf-8")
    return {"source": rel, "sha256": sha, "synthetic": synthetic, "core_ok": core, "all_psd": all_cert,
            "five_ok": five_ok,
            "witnesses": [f"n{n}_J{j}" for n, j in witnesses]}


# ---------------------------------------------------------------- data mutants for lean_check

def data_mutants(text):
    """Statement mutants for the generated theorems: (theorem, old, new, why), scoped to the statement."""
    import re
    muts = []

    def stmt(name):
        m = re.search(rf"^theorem {re.escape(name)}(\s|$)", text, re.M)
        if not m:
            return None
        p = re.compile(r":=(\s*by\b|\s*\n)").search(text, m.end())
        return text[m.start():p.start()]

    def flip_first(name):
        s = stmt(name)
        if s is None:
            return
        m = re.search(r"=\s*\[+", s)
        t = re.search(r"true|false", s[m.end():])
        b = t.group(0)
        other = "false" if b == "true" else "true"
        old = s[m.start():m.end() + t.end()]
        muts.append((name, old, s[m.start():m.end() + t.start()] + other, f"first recorded outcome {b} -> {other}"))

    def swap(name, old, new, why):
        s = stmt(name)
        if s is not None and old in s:
            muts.append((name, old, new, why))

    swap("h1_grid", "2 ^ (i + 10))", "2 ^ (i + 9))", "area grid shifted by one octave")
    for name in ("h1_comm_window", "h1_inter_window", "h1_closed_form_window", "h2_klt_cert",
                 "h2_regge_below_two", "h2_regge_spacelike", "h1_k4_comm_floor", "h1_k4_cg_floor"):
        flip_first(name)
    swap("h1_k4_comm_floor", "decide (1 / 4 < r.1)", "decide (27 / 100 < r.1)",
         "floor raised above 2 - sqrt 3 (upper bracket 27/100)")
    swap("h1_k4_cg_floor", "decide (1 / 10 ≤ r.1)", "decide (11 / 100 ≤ r.1)", "intertwiner floor raised to 0.11")
    for name in ("h1_comm_convergent", "h1_inter_convergent", "data_core", "h2_klt_det_scaled"):
        s = stmt(name)
        if s is not None:
            b = "true" if s.rstrip().endswith("= true") else "false"
            other = "false" if b == "true" else "true"
            muts.append((name, f"= {b}", f"= {other}", f"outcome {b} -> {other}"))
    s = stmt("h2_klt_shape")
    if s is not None:
        k = s.rfind(")]")
        lp = s.rfind(", ", 0, k)
        num = s[lp + 2:k]
        muts.append(("h2_klt_shape", s[lp:k + 2], f", {int(num) + 1})]", "one spin block added at top level"))
    swap("h2_klt_cert_all", "b.psdCert = true", "b.psdCert = false", "certificate claim negated")
    swap("h2_klt_psd", "∀ b ∈ r.2, b.PSD", "∀ b ∈ r.2, ¬ b.PSD", "PSD claim negated")
    s = stmt("h2_klt_n1_J3_det")
    if s is not None:
        k = s.find("(blockAt 1 3).det = (") + len("(blockAt 1 3).det = (")
        e = s.find(" ", k)
        num = s[k:e]
        muts.append(("h2_klt_n1_J3_det", f"(blockAt 1 3).det = ({num} ", f"(blockAt 1 3).det = ({int(num) + 1} ",
                     "exact determinant numerator +1"))
    for name in ("h2_klt_det_reported", "h2_legacy_det"):
        s = stmt(name)
        if s is not None:
            m = re.search(r"\) = (true|false) ∧", s)
            b = m.group(1)
            other = "false" if b == "true" else "true"
            muts.append((name, m.group(0), m.group(0).replace(b, other), f"first recorded outcome {b} -> {other}"))
    swap("h2_regge_predicted_below_two", "/ r.2.2.1 < 2", "/ r.2.2.1 < 1", "trajectory bound lowered to 1")
    swap("h2_regge_spacelike_all", "r.1 < 0 ∧", "0 < r.1 ∧", "first transfer made timelike")
    for name in [m for m in _names(text) if m.startswith("h2_five_")]:
        flip_first(name)
        s = stmt(name)
        tol_m = re.search(r"decide \(r\.2 ≤ (\((-?\d+)(?: / (\d+))? : Rat\))\)", s)
        tol = Fraction(int(tol_m.group(2)), int(tol_m.group(3) or 1))
        camel = re.search(r"(five\w+)\.map", s).group(1)
        body = re.search(rf"def {camel} : List \(Rat × Rat\) :=\n  (\[.*?\])\n", text, re.S).group(1)
        pairs = re.findall(r"\(\((-?\d+)(?: / (\d+))? : Rat\), \((-?\d+)(?: / (\d+))? : Rat\)\)", body)
        if any(Fraction(int(ln), int(ld or 1)) >= 0 and 0 < Fraction(int(hn), int(hd or 1)) <= tol
               for ln, ld, hn, hd in pairs):
            muts.append((name, f"decide (r.2 ≤ {tol_m.group(1)})", "decide (r.2 ≤ (0 : Rat))",
                         "tolerance set to 0 (some passing maximum is positive)"))
    for name in [m for m in _names(text) if m.startswith("h2_klt_witness_")]:
        swap(name, ": ¬ (blockAt", ": (blockAt", "witness claim inverted to PSD")
    return muts


def _names(text):
    out = []
    for line in text.splitlines():
        if line.startswith("theorem "):
            out.append(line.split()[1])
    return out


# ---------------------------------------------------------------- synthetic development packet

def twice_cosh_minus_cos(x):
    return 4.0 * math.fsum(x ** (4 * k + 2) / math.factorial(4 * k + 2) for k in range(10))


def synthetic():
    rows = []
    for e in EXPONENTS:
        a = 2 ** e
        p = a // 4 + 2
        x = math.pi / p
        rows.append({"A": a, "p": p, "comm_defect": 4.4 / p ** 2, "adapted_intertwiner_defect": 3.1 / p ** 2,
                     "closed_form_defect": twice_cosh_minus_cos(x),
                     "k4_comm_defect": 2 * math.cosh(x) - math.sqrt(3),
                     "k4_cg_intertwiner_defect": 0.1054578089298755})
    weight = {"hh": 4, "gg": 2, "pp": 1}

    def states(j):
        return [s for s in ("hh", "gg", "pp") if weight[s] <= j]

    fixed = []
    for n in range(1, 6):
        blocks = []
        for j in range(1, 2 * n + 5):
            k = len(states(j))
            if j == 3:
                q = [[Fraction(1, 4), Fraction(1, 12)], [Fraction(1, 12), Fraction(1, 20)]]
            else:
                zero = j > 2 * n + 2
                q = [[Fraction(0) if zero else (Fraction(2, j) if i == c else Fraction(1, 3 * j)) for c in range(k)]
                     for i in range(k)]
            scale = [1.0, math.sqrt(2.5)] if j == 3 else [1.0 + 0.5 * i for i in range(k)]
            blocks.append({"J": j, "states": states(j), "exact": [[f"{v.numerator}/{v.denominator}" for v in r] for r in q],
                           "scale": scale})
        fixed.append({"n": n, "blocks": blocks})
    regge = []
    for sector in ("hhhhh", "hhh_gg", "hhh_psipsi"):
        for form, tm in (("fixed", 1.0), ("smeared", 2.5)):
            for t1, t2 in ((-.4, -.3), (-.1, -.075), (-.02, -.015), (-.002, -.0015)):
                pred = 2 + (t1 + t2) / tm
                alpha = pred if form == "fixed" else pred - .005
                regge.append({"sector": sector, "form": form, "T_max": tm, "t": [t1, t2],
                              "local_slopes": [alpha] * 3, "alpha": alpha, "predicted": pred})
    five_checks = {}
    for name, sectors in FIVE["coverage"].items():
        value = 1e-14 if FIVE["tolerance"][name] < 1e-9 else 1e-8
        five_checks[name] = {sec: {form: [value] * FIVE["min_points"] for form in FIVE["forms"]} for sec in sectors}
    return {
        "_meta": {"synthetic": True,
                  "note": "Synthetic development packet for lean_gen.py; mirrors the Task-0 test fixture "
                          "formulas. It is not a measurement."},
        "h1": {"rotation": rows},
        "h2": {"four": {"fixed": fixed, "klt_det_n1_J3": [1, 72], "legacy": {"det_n1_J3": [-1, 90]}},
               "five": {"points": FIVE["min_points"], "checks": five_checks},
               "regge": {"method": "klt_five_point", "rows": regge}},
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("evidence", nargs="?", help="evidence-shaped results JSON")
    ap.add_argument("--write-synthetic", metavar="PATH", help="write the synthetic development JSON and exit")
    ap.add_argument("--out", default=str(OUT), help="output Lean file (default lean/Wave51R3Data.lean)")
    args = ap.parse_args()
    if args.write_synthetic:
        Path(args.write_synthetic).write_text(json.dumps(synthetic(), indent=1, sort_keys=True) + "\n", encoding="utf-8")
        return
    if not args.evidence:
        ap.error("evidence JSON path required")
    print(json.dumps(generate(args.evidence, args.out), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
