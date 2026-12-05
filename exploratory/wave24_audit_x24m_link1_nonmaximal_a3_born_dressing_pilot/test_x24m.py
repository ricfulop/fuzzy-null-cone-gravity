"""X24M audit tests: hygiene contract, headline numbers, verdict consistency, handoff mutations,
grade flips (erratum 51), key-input mutations and the Lean file with its live mutations."""
import copy
from fractions import Fraction as Q
import json
from pathlib import Path
import re
import subprocess
import zlib

import mpmath as mp
import pytest
import sympy as sp

import common as c
import controls_x24m as cx
import dressed_exact as dx
import inputs_24m as im
import lean_x24m
import verdict_x24m as vx

ROOT = Path(__file__).resolve().parent
BANNED = bytes([111, 114, 120])
TEXT_SUFFIXES = {".py", ".json", ".tsv", ".md", ".lean", ".log", ".txt"}


def files():
    return sorted(p for p in ROOT.rglob("*") if p.is_file() and "__pycache__" not in p.parts
                  and p.suffix != ".pyc")


@pytest.fixture(scope="module")
def facts():
    return vx.facts()


@pytest.fixture(scope="module")
def verdict(facts):
    return vx.compute(facts)


# ------------------------------------------------------------------ hygiene

def test_banned_token_absent_in_bytes_and_paths():
    for p in files():
        assert BANNED not in p.read_bytes().lower(), p
        assert BANNED.decode() not in str(p.relative_to(ROOT)).lower(), p


def decompressed_streams(p):
    """Every zlib stream inside a PNG (IDAT, zTXt, iTXt) or a PDF (FlateDecode objects)."""
    data = p.read_bytes()
    out = []
    if p.suffix == ".png":
        pos, idat = 8, b""
        while pos < len(data):
            n = int.from_bytes(data[pos:pos + 4], "big")
            kind, body = data[pos + 4:pos + 8], data[pos + 8:pos + 8 + n]
            if kind == b"IDAT":
                idat += body
            elif kind in (b"zTXt", b"iTXt"):
                out.append(body)
                head = body.split(b"\0", 1)[1] if b"\0" in body else b""
                for k in range(len(head)):
                    try:
                        out.append(zlib.decompress(head[k:]))
                        break
                    except zlib.error:
                        continue
            pos += 12 + n
        out.append(zlib.decompress(idat))
    elif p.suffix == ".pdf":
        for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", data, re.S):
            try:
                out.append(zlib.decompress(m.group(1)))
            except zlib.error:
                out.append(m.group(1))
    return out


def test_banned_token_absent_in_compressed_binaries(tmp_path):
    binaries = [p for p in files() if p.suffix in (".png", ".pdf")]
    assert len(binaries) >= 2
    for p in binaries:
        streams = decompressed_streams(p)
        assert streams, p
        assert all(BANNED not in st.lower() for st in streams), p
    # mutation: a token hidden in a FlateDecode stream is invisible in raw bytes but found by the scan
    fake = tmp_path / "fake.pdf"
    fake.write_bytes(b"%PDF-1.4\nstream\n" + zlib.compress(b"xx" + BANNED.upper() + b"yy") + b"\nendstream\n")
    assert BANNED not in fake.read_bytes().lower()
    assert any(BANNED in st.lower() for st in decompressed_streams(fake))


def test_no_control_bytes_in_text_files():
    """Erratum 27: no bytes 0x00-0x1F other than tab and newline, and no 0x7F, in any text deliverable."""
    allowed = {9, 10}
    for p in files():
        if p.suffix in TEXT_SUFFIXES:
            bad = sorted({b for b in p.read_bytes() if (b < 32 and b not in allowed) or b == 127})
            assert not bad, (p, bad)


def test_json_strict():
    def bad(x):
        raise ValueError(x)
    for p in files():
        if p.suffix == ".json":
            with p.open() as fh:
                obj = json.load(fh, parse_constant=bad)
            json.dumps(obj, allow_nan=False)


def test_figure_fonts_dpi_and_no_mathtext():
    pdfs = sorted((ROOT / "figures").glob("*.pdf"))
    assert pdfs
    for pdf in pdfs:
        out = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf)], capture_output=True, text=True,
                             check=True).stdout
        names = {ln.split()[0].split("+", 1)[-1] for ln in out.splitlines()[2:] if ln.strip()}
        assert names and names <= {"ArialMT", "Arial-BoldMT"}, names
        png = pdf.with_suffix(".png").read_bytes()
        i = png.index(b"pHYs") + 4
        assert png[i + 8] == 1 and round(int.from_bytes(png[i:i + 4], "big") * 0.0254) == 300
    script = (ROOT / "figures" / "dressing_columns.py").read_text()
    assert "$" not in script and "FuncFormatter(plain)" in script


def test_decisions_and_findings_tables(verdict):
    rows = (ROOT / "decisions.tsv").read_text().splitlines()
    assert len(rows) == len(set(rows)) and len({r.split("\t")[0] for r in rows}) == len(rows)
    assert all(len(r.split("\t")) == 3 for r in rows)
    assert (ROOT / "findings.tsv").read_text() == vx.findings_tsv(verdict)


def test_report_structure(verdict):
    text = (ROOT / "report.md").read_text()
    heads = re.findall(r"^## (.+)$", text, re.M)
    assert heads[-1] == "Honest Open Limits"
    assert "Certified" in text and "Numerical" in text
    for fid, sev in verdict["grades"].items():
        assert re.search(rf"\| {fid} \| {sev} \|", text), (fid, sev)
    for s in (verdict["route"]["grade"], verdict["pilot"]["label"], verdict["f04_three_way"],
              verdict["two_strike"]["recommendation"], "LINK1-CONDITIONAL", "READY"):
        assert s in text, s


def test_report_cites_only_verified_ids():
    lit = c.read_json("results/literature.json")
    ok = {p["id"] for p in lit["papers"]}
    cited = set(re.findall(r"\b(\d{4}\.\d{4,5})\b", (ROOT / "report.md").read_text()))
    assert cited <= ok, cited - ok
    assert lit["n_verified"] == len(ok) == 12


def test_cpu_ledger_within_caps():
    led = c.read_json("cpu_ledger.json")
    jobs = led["jobs"]
    total = sum(r["core_seconds"] for r in jobs)
    assert abs(total - led["total_core_seconds"]) < 1e-5
    assert total <= c.BUDGET_S and led["by_part"].get("probe2", 0) <= c.PROBE2_S
    assert all(0 <= r["core_seconds"] <= c.JOB_CAP_S and r["load_1m_at_start"] <= c.LOAD_LIMIT for r in jobs)


# ------------------------------------------------------------------ headline numbers

def test_smearing_moments_exact():
    assert [c.smear_monomial(n) for n in range(3)] == [0, 0, 0]
    assert c.smear_monomial(3) == Q(-632736, 18798828125)


def test_bare_columns_exact():
    for name, poly in dx.CONTACTS.items():
        assert dx.bare_column(poly) == 0, name
    for name, poly in dx.BORN.items():
        assert dx.bare_column(poly) == 0, name
    assert dx.bare_column(dx.DEGREE9["y3"]) == Q(-632736, 18798828125)
    assert dx.bare_column(dx.DEGREE9["x3y"]) == Q(-10123776, 18798828125)


def test_exact_B_recomputed_from_closed_forms():
    """Every committed B_soft value is recomputed from the exact log-basis integrals (30 digits)."""
    saved = c.read_json("results/dressed_exact.json")["columns"]
    names = dict(dx.CONTACTS, **dx.BORN)
    assert set(names) == set(saved)
    with mp.workdps(50):  # the generator's working precision
        for name, poly in names.items():
            pib = dx.smear_terms(dx.b_terms(poly))
            assert mp.nstr(pib.value() / mp.pi, 30) == saved[name]["B_soft_per_lambda_ell"], name
            assert pib.strings() == saved[name]["pi_times_B_exact"], name


def test_dressed_columns_headline(facts):
    assert facts["new_contacts"] == 9 and facts["contact_bare_zero"] == 9
    assert facts["universal_B_nonzero"] == 9 and facts["certified_remainder_independent_nonzero"] == 6
    assert facts["a3_B_nonzero"] and facts["exact_B_inside_enclosures"]
    assert not facts["soft_zero_inside_window_any"] and facts["nonzero_on_every_piece"]
    assert facts["B_ratio_abs_range"] == ["0.0233177", "2.80977"]
    assert facts["tail_bare_nonzero"] == 2


def test_controls_c5_and_hygiene_headline(facts):
    assert facts["controls_agree"] and facts["negative_controls"] and facts["bkz_612"] == "-1"
    assert facts["corrected_column"] == ["313/2500", "629/20000", "0", "0"] and facts["soft_z4"] == "5/3"
    assert facts["n8_sample"] == [8, 8]
    assert facts["c5_records"] == [184, 184] and facts["c5_mismatches"] == 0
    assert facts["c5_adversary_cases"] == 31 and facts["c5_adversary_evaluations"] == 61
    assert facts["c5_critical_deviations"] == 0 and facts["c5_crashes"] == 0 and facts["c5_predictions_met"] == 61
    assert facts["c5_f06_f07"] == [21, 21] and facts["c5_x24j_all_fixed"]
    assert facts["pytest_24m"] == {"passed": 80, "failed": 0, "skipped": 0, "warnings": 0, "errors": 0}
    assert facts["lean_24m"]["theorems"] == 12 and len(facts["lean_24m"]["mutations_failing"]) == 3
    assert facts["ledger_24m_complete"] and abs(facts["ledger_24m_core_seconds"] - 40.378451) < 1e-9


def test_circular_zero_slice_control_is_measured():
    ctl = c.read_json("results/controls.json")
    circ = ctl["circular_zero_slice"]
    assert circ["flagged"] and circ["rows_admit_every_a3"]
    assert circ["det_C"] == "3251029926933/6272000000000000"
    assert circ["derived_a3sq_bound_target1"] == circ["derived_a3sq_bound_target2"]
    assert cx.circular_zero_slice(ctl["bare_rows"], ctl["corrected_column"]) == circ
    # mutations: no a3 column -> nothing to be circular about; singular rows -> no solved family
    assert not cx.circular_zero_slice(ctl["bare_rows"], ["0", "0", "0", "0"])["flagged"]
    sing = dict(ctl["bare_rows"], R2=ctl["bare_rows"]["R1"])
    assert not cx.circular_zero_slice(sing, ctl["corrected_column"])["flagged"]


def test_self_supplied_literal_detector():
    src = ('def run():\n    return {"circular_control_detected": circular(("lit_A=0",))}\n\n\n'
           'def circular(constraints):\n    return "lit_A=0" in constraints\n')
    assert im.self_supplied_literal(src, "circular")
    assert not im.self_supplied_literal(src.replace('circular(("lit_A=0",))', "circular(load())"), "circular")
    assert not im.self_supplied_literal(src.replace('circular(("lit_A=0",))', 'circular(("other",))'), "circular")
    assert not im.self_supplied_literal(src.replace('return "lit_A=0" in constraints',
                                                    "return measure(constraints)"), "circular")


def test_24m_input_facts(facts):
    m = facts["m24"]
    assert m["circular_control_self_supplied_literal"] and m["counting_prose_requires_tail_bound"]
    assert not m["n3_text_mentions_tail"] and not m["n3_code_mentions_tail"]
    assert c.read_json("results/inputs_24m.json")["circular_control_reported"] is True


def test_a3_residue_identity_exact():
    """<3P>[P2] = <3|P|2] = <31>[12] and <3P>[P4] = <31>[14] on P = p1 + p3: the glued t13 residue
    <3P>^4 [24]^2 [4P]^2 [P2]^2 / <13>^2 equals <13>^2 [12]^2 [14]^2 [24]^2 identically (rational spinors)."""
    a, b, cc = sp.Rational(3, 7), sp.Rational(-5, 2), sp.Rational(11, 13)
    l3, l4 = sp.Matrix([2, 5]), sp.Matrix([-3, 7])
    l2, l1 = -b * l4, -cc * l3 - a * l4
    t1, t2 = sp.Matrix([1, -4]), sp.Matrix([6, 9])
    t3, t4 = cc * t1, a * t1 + b * t2
    lam, lt = [l1, l2, l3, l4], [t1, t2, t3, t4]
    assert sum((lam[i] * lt[i].T for i in range(4)), sp.zeros(2, 2)) == sp.zeros(2, 2)
    det = lambda x, y: x[0] * y[1] - x[1] * y[0]  # noqa: E731
    ang = lambda i, j: det(lam[i - 1], lam[j - 1])  # noqa: E731
    sq = lambda i, j: det(lt[j - 1], lt[i - 1])  # noqa: E731
    lp, ltp = -a * l4, t1
    glued = (det(lam[2], lp) ** 4 * sq(2, 4) ** 2 * det(ltp, lt[3]) ** 2 * det(ltp, lt[1]) ** 2 / ang(1, 3) ** 2)
    res = ang(1, 3) ** 2 * sq(1, 2) ** 2 * sq(1, 4) ** 2 * sq(2, 4) ** 2
    assert sq(1, 3) == 0 and ang(2, 4) == 0 and res != 0 and glued == res


def test_unknown_counts_headline(facts):
    assert facts["four_photon_contacts"] == [18, 30] and facts["mixed_contacts"] == [28, 60]
    assert facts["validation_counts_ok"] and facts["three_point_parity_even"] == 2
    assert facts["a3_residue_D_nonzero"] and facts["a3_exchange_P"] == 6 and facts["min_contact_P_D"] == 8
    assert not facts["mixed_rows_contain_g_k"]


# ------------------------------------------------------------------ verdict and handoff

def test_verdict_headline(verdict):
    assert verdict["route"]["grade"] == "STRUCTURALLY-OBSTRUCTED"
    assert verdict["pilot"] == {"verdict": "AMENDED", "label": "PILOT-FAIL [N2-data; N3-structural (certified)]",
                                "base_24m": "PILOT-FAIL [N2-data]"}
    assert verdict["c5"]["grade"] == "READY" and verdict["link1"]["verdict"] == "CONFIRMED"
    assert verdict["f04_three_way"] == "DATA-GAP-CONFIRMED"
    assert verdict["tally"] == {"CRITICAL": 0, "MAJOR": 2, "MINOR": 6, "OPEN": 3, "VERIFIED_PASS": 6}
    assert verdict["grades"]["F01"] == "MINOR" and verdict["grades"]["F08"] == "OPEN"
    assert verdict["two_strike"]["recommendation"] == "RECOMMEND-CLOSE-SCOPED"
    assert verdict["next"]["computation"] == "graviton-photon G0 gate" and verdict["next"]["cost_core_hours_max"] <= 1
    dc = verdict["route"]["dimension_count"]
    assert (dc["equations_needed_to_isolate_a3"], dc["equations_needed_lower_bound_certified"], dc["deficit"]) == (10, 7, 9)


def test_committed_verdict_and_handoff_match_recomputation(facts, verdict):
    saved = c.read_json("results/verdict.json")
    assert saved == json.loads(json.dumps({"facts": facts, "verdict": verdict}))
    assert c.read_json("wave24_handoff.json") == json.loads(json.dumps(vx.handoff(facts, verdict)))


def leaves(obj, path=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list) and obj:
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def mutate(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, float)):
        return value + 1
    if isinstance(value, str):
        return value + "_x"
    if value is None:
        return "x"
    return ["x"]


def test_every_handoff_field_mutation_is_detected(facts, verdict):
    expected = json.loads(json.dumps(vx.handoff(facts, verdict)))
    doc = c.read_json("wave24_handoff.json")
    paths = list(leaves(doc))
    assert len(paths) > 100
    for path, value in paths:
        bad = copy.deepcopy(doc)
        node = bad
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] = mutate(value)
        assert bad != expected, path


def test_handoff_input_hashes_current(facts, verdict):
    for rel, digest in c.read_json("wave24_handoff.json")["input_sha256"].items():
        assert vx.sha(rel) == digest, rel


# ------------------------------------------------------------------ grade flips (erratum 51)

def flipped(facts, **changes):
    f = copy.deepcopy(facts)
    for k, v in changes.items():
        if "." in k:
            a, b = k.split(".", 1)
            f[a][b] = v
        else:
            f[k] = v
    return vx.compute(f)


def test_flip_route_not_obstructed(facts):
    v = flipped(facts, universal_B_nonzero=0, certified_remainder_independent_nonzero=0, tail_bare_nonzero=0)
    assert v["route"]["grade"] == "NOT-OBSTRUCTED"
    assert v["pilot"]["verdict"] == "CONFIRMED" and v["pilot"]["label"] == "PILOT-FAIL [N2-data]"
    assert v["two_strike"]["recommendation"] == "DO-NOT-CLOSE"
    assert v["grades"]["X01"] == v["grades"]["X02"] == "VERIFIED_PASS" and v["grades"]["F05"] == "OPEN"
    assert v["ranking"][0].startswith("(b)")


def test_flip_route_undecided(facts):
    v = flipped(facts, certified_remainder_independent_nonzero=0)
    assert v["route"]["grade"] == "UNDECIDED" and v["pilot"]["verdict"] == "CONFIRMED"


def test_flip_next_computation_hold(facts):
    assert flipped(facts, a3_residue_D_nonzero=False)["next"]["computation"] == "HOLD"
    assert flipped(facts, min_contact_P_D=6)["next"]["computation"] == "HOLD"


def test_flip_c5_and_f06(facts):
    v = flipped(facts, c5_critical_deviations=1)
    assert v["c5"]["grade"] == "NOT-READY" and v["grades"]["F06"] == "MAJOR"
    assert flipped(facts, c5_crashes=1)["grades"]["F07"] == "MAJOR"


def test_flip_f04_and_f09_and_link1(facts):
    v = flipped(facts, **{"f04.abreu_one_loop_R3_insertion_given": True})
    assert v["f04_three_way"] == "DATA-OBTAINABLE" and v["grades"]["F04"] == "MAJOR"
    v = flipped(facts, **{"f04.cut_inventory_matches_source": False})
    assert v["f04_three_way"] == "MISCHARACTERIZED"
    assert flipped(facts, verdict_effect="flips")["grades"]["F09"] == "MAJOR"
    l1 = dict(facts["m24"]["link1_grades"], **{"L1-g": "CERTIFIED"})
    f = copy.deepcopy(facts)
    f["m24"]["link1_grades"] = l1
    assert vx.compute(f)["link1"]["verdict"] == "AMENDED"


def test_flip_minor_findings(facts):
    v = flipped(facts, c5_duplicate_key_pass=False, c5_duplicate_id_outcome="REPORTED", edit_disclosed=True)
    assert v["grades"]["X05"] == v["grades"]["X06"] == v["grades"]["X04"] == "VERIFIED_PASS"


def test_flip_f01_f08_x02_x07(facts):
    assert flipped(facts, **{"m24.circular_control_self_supplied_literal": False})["grades"]["F01"] == "VERIFIED_PASS"
    assert flipped(facts, negative_controls=False)["grades"]["F01"] == "MAJOR"
    assert flipped(facts, **{"f08.scheme_valid_g0_inequality_found": True})["grades"]["F08"] == "MINOR"
    assert flipped(facts, **{"m24.n3_code_mentions_tail": True})["grades"]["X02"] == "VERIFIED_PASS"
    assert flipped(facts, tail_bare_nonzero=0)["grades"]["X02"] == "VERIFIED_PASS"
    assert flipped(facts, literature_lists_min_kappa3_in_D=True)["grades"]["X07"] == "VERIFIED_PASS"


# ------------------------------------------------------------------ key-input mutations

def phi_with(pcoeffs, n, a=c.A_MIN, b=c.B_C1):
    """Phi[q^n] for an arbitrary weight polynomial P (coefficients by power of v), weight P'''."""
    d3 = [Q(i * (i - 1) * (i - 2)) * pcoeffs[i] for i in range(3, len(pcoeffs))]
    w = b - a
    return sum(ck * c.binom(n, j) * a ** (n - j) * w ** j * Q(1, k + j + 1)
               for k, ck in enumerate(d3) for j in range(n + 1))


def test_mutation_weight_breaks_cancellation():
    good = [Q(0)] * 5 + [Q((-1) ** j * c.binom(5, j)) for j in range(6)]
    assert [phi_with(good, n) for n in range(3)] == [0, 0, 0]
    bad = [Q(0)] * 2 + [Q((-1) ** j * c.binom(2, j)) for j in range(3)]      # v^2 (1-v)^2
    assert phi_with(bad, 2) != 0


def test_mutation_moment_order_breaks_cancellation():
    poly = dx.CONTACTS["h_x2y"]          # degree 7: its z^4 coefficient carries q^3
    z4 = poly[1].get(4, Q(0)) * c.smear_monomial(poly[0] - 4)
    assert z4 != 0 and dx.bare_column(poly) == 0


# ------------------------------------------------------------------ Lean

def test_lean_source_generated_and_mutations_live():
    text = lean_x24m.source()
    assert (ROOT / "lean" / "X24M.lean").read_text() == text
    status = lean_x24m.check(text)
    assert status == c.read_json("lean/status.json")
    assert status["exit"] == 0 and status["warnings"] == 0 and status["errors"] == 0
    assert status["axioms_allowed"] and status["theorems"] == 15
    assert status["mutations_live"] == len(status["mutations"]) >= 3
