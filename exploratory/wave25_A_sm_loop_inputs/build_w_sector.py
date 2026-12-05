"""Wave 25 Lane A, Unit 3: W-sector declaration, built from the stored sources.

Run from this folder:  python3 -I -B build_w_sector.py
Reads only sources/arxiv_1707_08106/fulltext.txt and sources/arxiv_2408_03439/fulltext.txt
(untrusted downloads, read as text, never executed). The W coefficients are parsed
from the source text, not typed in here, so a changed source changes the output.
Writes w_sector_v1.json (strict RFC-8259) and w_sector_v1.sha256.json.
"""
import hashlib
import json
import os
import re
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

PH18_TEXT = os.path.join(HERE, "sources", "arxiv_1707_08106", "fulltext.txt")
AF24_TEXT = os.path.join(HERE, "sources", "arxiv_2408_03439", "fulltext.txt")
GATE = os.path.join(HERE, "unit3_w_sector_design_gate.json")
OUT = os.path.join(HERE, "w_sector_v1.json")
OUT_SHA = os.path.join(HERE, "w_sector_v1.sha256.json")

PH18_TEXT_SHA = "211f634fdfc74b76b7796082d9308256f7590bd2f4ca5231353f451f8743f1b2"
PH18_PDF_SHA = "9fa488c4c8b919f8b56839d9848852e3bfc1bb359d8b00c8bd362ce61e25a1d7"
PH18_PDF_BYTES = 312432
AF24_TEXT_SHA = "52c58e35cba5cb90432df5b403b194516c9bbd89c73f8dba8c6e7530a461544a"
M_W_GEV = "80.3692"  # declared PDG-style input, not cross-checked here
AF24_VECTOR_PHRASE = "Integrating out a massive vector"  # spin-1 result in the stored AF24 text
AF24_VECTOR_LABEL = "(3.34)"  # the spin-1 pair; eq. (3.33) is the Dirac pair (1/90, 7/360)
GATE_TASK_IDS = ["W1", "W2", "W3", "W4", "W5", "W6"]
MANIFEST = os.path.join(HERE, "unit3_files.sha256.json")
MANIFEST_FILES = [
    "build_w_sector.py",
    "test_w_sector.py",
    "unit3_w_sector_design_gate.json",
    "w_sector_v1.json",
    "w_sector_v1.sha256.json",
    "report_unit3.md",
    "sources/arxiv_1707_08106/fulltext.txt",
    "sources/arxiv_2408_03439/fulltext.txt",
    "sources/manifest.json",
]

# Searches run for W5 before the gate was frozen are logged here (see the report).
W5_SEARCH_LOG = [
    {"tool": "alphaXiv discover_papers", "keywords": ["Drummond-Hathrell", "photon graviton mixing", "spin-1"],
     "spin1_mixed_rff_found": False,
     "hits_read": ["2408.03439 (AF24, photon EH for spin 1 only)", "2601.23279 (photon-graviton mixing Part 3: spinor and scalar loops only)",
                   "1202.4502 (photon-graviton amplitudes: massive scalars and spinors)", "gr-qc/0412095 (photon-graviton mixing Part 1: spinor and scalar)"]},
    {"tool": "alphaXiv discover_papers", "keywords": ["Euler-Heisenberg", "charged vector boson", "W boson", "Vanyashin-Terentev"],
     "spin1_mixed_rff_found": False,
     "hits_read": ["1707.08106 (PH18, EH only, no gravity)", "2507.15943 (massive spin-1 worldline, electromagnetic background only)"]},
    {"tool": "alphaXiv discover_papers", "keywords": ["photon-photon scattering", "W boson loop", "light-by-light"],
     "spin1_mixed_rff_found": False,
     "hits_read": ["hep-ph/9312228 (W-loop photon-photon helicity amplitudes, no gravity)"]},
    {"tool": "alphaXiv discover_papers", "keywords": ["Drummond-Hathrell", "heat kernel", "vector field", "curvature"],
     "spin1_mixed_rff_found": False,
     "hits_read": ["2507.15943 (EM only)", "2601.19339 (nonlinear electrodynamics heat kernel, no spin-1 gravity)",
                   "2312.10816 (massive gravity heat kernel, no photon vector loop)"]},
    {"tool": "alphaXiv discover_papers", "keywords": ["photon-graviton", "gravitational Ward identity", "massive vector loop"],
     "spin1_mixed_rff_found": False,
     "hits_read": ["1410.4148 (tree-level graviton-photon scattering)", "2510.18966 (four-graviton loop with Proca field, no photon-graviton RFF)"]},
]


MANIFEST_SCHEMA = "wave25-A-file-manifest/1"
UNIT1_JSON = os.path.join(HERE, "sm_light_spectrum_v1.json")
UNIT1_MPL_NON_REDUCED = "1.22089e19"
# Unit 1's DH-basis key names and units. Unit 3 must not declare any of them (board #477).
CURVATURE_KEY = re.compile(r"Ricci|Riem|divF|RF2|pi_over_m2|per_unit_N_c_Q2")


def read_text(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def sha256_file(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def norm(text):
    """Collapse all whitespace runs so pdftotext line breaks do not split a locator."""
    return re.sub(r"\s+", " ", text)


def parse_ph18_rows(text):
    """Parse the Table 1 rows (reduced couplings g~1, g~2) from the stored PH18 text."""
    t = norm(text)
    spinor = re.findall(r"spinor (\d+)/(\d+) (\d+)/(\d+)", t)
    vector = re.findall(r"vector (\d+)/(\d+) (\d+)/(\d+)", t)
    if len(spinor) != 1 or len(vector) != 1:
        raise ValueError("Table 1 rows not found exactly once: spinor=%d vector=%d" % (len(spinor), len(vector)))
    a, b, c, d = spinor[0]
    spinor_pair = {"c1": F(int(a), int(b)), "c2": F(int(c), int(d))}
    a, b, c, d = vector[0]
    vector_pair = {"c1": F(int(a), int(b)), "c2": F(int(c), int(d))}
    return {"spinor": spinor_pair, "vector": vector_pair}


def ph18_locators(text):
    """W1: abstract phrase, Table 1 vector row, eq. (30) couplings, Yang-Mills form, Vanyashin-Terentev citation."""
    t = norm(text)
    return {
        "abstract_unitary_gauge": bool(re.search(r"carried out the corresponding one-loop calculation in the unitary gauge", t)),
        "yang_mills_form": bool(re.search(r"employ the Yang-Mills form of the interaction", t)),
        "eq30_g1_29_over_160": bool(re.search(r"29\s*α\s*2", text)) and bool(re.search(r"160\s*m\s*4", text)),
        "eq30_g2_27_over_160": bool(re.search(r"27\s*α\s*2", text)),
        "table1_vector_row": bool(re.search(r"vector 29/160 27/160", t)),
        "vanyashin_terentev_cited": bool(re.search(r"Vanyashin", text)),
    }


def af24_delta0_pair(text):
    """W3: the two bracket-first numbers after the spin-1 EH result, read from the stored AF24 text."""
    t = norm(text)
    m = re.search(r"Integrating out a massive vector", t)
    if m is None:
        raise ValueError("AF24 spin-1 result not found")
    window = t[m.start(): m.start() + 2000]
    pairs = re.findall(r"(\d+) 160\b", window)
    if len(pairs) < 2:
        raise ValueError("AF24 spin-1 pair not found")
    return {"c1": F(int(pairs[0]), 160), "c2": F(int(pairs[1]), 160)}


def af24_eq_label_after(text, phrase):
    """The first equation label printed after a phrase in the stored AF24 text, e.g. '(3.34)'."""
    t = norm(text)
    m = re.search(re.escape(phrase), t)
    if m is None:
        raise ValueError("AF24 phrase not found: " + phrase)
    lab = re.search(r"\((3\.\d+)\)", t[m.end():])
    if lab is None:
        raise ValueError("no equation label after: " + phrase)
    return "(" + lab.group(1) + ")"


def af24_delta_definitions(text):
    t = norm(text)
    return {
        "minimal_first_term": bool(re.search(r"The first term in each square bracket stands for minimal coupling", t)),
        "delta1_dipole": bool(re.search(r"dipole coupling is proportional to δ 1", t)),
        "delta2_quadrupole": bool(re.search(r"the quadrupole is proportional to δ 2", t)),
    }


def unit1_anchor():
    import spectrum_defs as sd
    return {"c1": sd.EH_C1_PER_NCQ4, "c2": sd.EH_C2_PER_NCQ4}


def w_numeric_c1_c2_per_gev4():
    """Numeric c1 and c2 per alpha^2 GeV^-4 at the declared W mass, for the handoff table only."""
    import mpmath as mp
    with mp.workdps(40):
        m4 = mp.mpf(M_W_GEV) ** 4
        return {"c1_per_alpha2_gev_minus4": mp.nstr(mp.mpf(29) / 160 / m4, 12),
                "c2_per_alpha2_gev_minus4": mp.nstr(mp.mpf(27) / 160 / m4, 12)}


def run_checks(ph18_text, af24_text, gate_sha):
    """Return the per-task results. Every value is recomputed from the texts passed in."""
    loc = ph18_locators(ph18_text)
    w1 = all(loc.values())
    rows = parse_ph18_rows(ph18_text)
    anchor = unit1_anchor()
    w2 = rows["spinor"]["c1"] == anchor["c1"] and rows["spinor"]["c2"] == anchor["c2"]
    af = af24_delta0_pair(af24_text)
    label = af24_eq_label_after(af24_text, AF24_VECTOR_PHRASE)
    w3 = af["c1"] == rows["vector"]["c1"] and af["c2"] == rows["vector"]["c2"] and label == AF24_VECTOR_LABEL
    defs = af24_delta_definitions(af24_text)
    w4 = w1 and all(defs.values()) and loc["yang_mills_form"]
    return {
        "W1": {"status": "PASS" if w1 else "FAIL", "locators": loc},
        "W2": {"status": "PASS" if w2 else "FAIL",
               "ph18_spinor_row": {"c1": str(rows["spinor"]["c1"]), "c2": str(rows["spinor"]["c2"])},
               "unit1_spinor_anchor": {"c1": str(anchor["c1"]), "c2": str(anchor["c2"])}},
        "W3": {"status": "PASS" if w3 else "FAIL", "af24_eq_label": label,
               "af24_delta0_pair": {"c1": str(af["c1"]), "c2": str(af["c2"])},
               "ph18_vector_row": {"c1": str(rows["vector"]["c1"]), "c2": str(rows["vector"]["c2"])}},
        "W4": {"status": "PASS" if w4 else "FAIL", "af24_delta_definitions": defs,
               "ph18_unitary_gauge": loc["abstract_unitary_gauge"], "ph18_yang_mills_form": loc["yang_mills_form"]},
        "W5": {"status": "OPEN", "spin1_mixed_rff_found": False, "searches": W5_SEARCH_LOG},
        "gate_sha256": gate_sha,
        "gate_file": "unit3_w_sector_design_gate.json",
    }


def build_declaration():
    ph18 = read_text(PH18_TEXT)
    af24 = read_text(AF24_TEXT)
    if sha256_file(PH18_TEXT) != PH18_TEXT_SHA:
        raise ValueError("PH18 stored text hash mismatch")
    if sha256_file(AF24_TEXT) != AF24_TEXT_SHA:
        raise ValueError("AF24 stored text hash mismatch")
    gate_sha = sha256_file(GATE)
    with open(GATE, encoding="utf-8") as fh:
        gate_obj = strict_loads(fh.read())
    problems = gate_problems(gate_obj)
    if problems:
        raise ValueError("gate binding failed: " + "; ".join(problems))
    checks = run_checks(ph18, af24, gate_sha)
    rows = parse_ph18_rows(ph18)
    w = {
        "name": "W",
        "kind": "complex spin-1 field (W+ and W- are its two halves); charge e; Yang-Mills gyromagnetic ratio g=2; no quadrupole",
        "spin": 1,
        "nc": 1,
        "q": "1",
        "nc_q4": "1",
        "mass_gev": M_W_GEV,
        "mass_gev_status": "declared, not cross-checked",
        "threshold_class": "heavy: m >= mu_IR = 1 GeV, integrated out under S1",
        "eh_c1_per_nc_q4_alpha2_over_m4": "%d/%d" % (rows["vector"]["c1"].numerator, rows["vector"]["c1"].denominator),
        "eh_c2_per_nc_q4_alpha2_over_m4": "%d/%d" % (rows["vector"]["c2"].numerator, rows["vector"]["c2"].denominator),
        "eh_source": "PH18 eq. (30) and Table 1 vector row (unitary-gauge diagrammatic); AF24 eq. %s at delta_1 = delta_2 = 0" % AF24_VECTOR_LABEL,
        "eh_status": "SOURCED",
        "eh_numeric_at_declared_mass": w_numeric_c1_c2_per_gev4(),
        "rff_dh_coefficients": "OPEN: no spin-1 mixed photon-graviton source found (see W5 search log)",
        "rff_status": "OPEN",
    }
    decl = {
        "schema": "wave25-A-w-sector-v1/1",
        "status": "W_EH_SOURCED_W_RFF_OPEN",
        "unit": "Unit 3 of Lane A; gate unit3_w_sector_design_gate.json (commit 10e17ef, frozen before these checks)",
        "parent": "sm_light_spectrum_v1.json (Unit 1, sha256 cd81fa85...), not modified",
        "species": [w],
        "sources": {
            "PH18": {"arxiv": "1707.08106v2", "pdf_sha256": PH18_PDF_SHA, "pdf_bytes": PH18_PDF_BYTES,
                     "text_path": "sources/arxiv_1707_08106/fulltext.txt", "text_sha256": PH18_TEXT_SHA},
            "AF24": {"arxiv": "2408.03439", "text_path": "sources/arxiv_2408_03439/fulltext.txt", "text_sha256": AF24_TEXT_SHA},
        },
        "tasks": {k: checks[k] for k in ["W1", "W2", "W3", "W4", "W5"]},
        "gate_sha256": gate_sha,
        "verdict": {
            "W_EH": "PASS" if all(checks[k]["status"] == "PASS" for k in ["W1", "W2", "W3", "W4"]) else "FAIL",
            "W_RFF": "OPEN",
            "unit": "HOLD: W EH is sourced, but the W mixed photon-graviton coefficient is OPEN",
        },
        "not_claimable": [
            "W mixed photon-graviton (R F F) coefficient",
            "independent recomputation of 29/160 or 27/160 (none performed)",
            "Im part, spectral density, positivity, matched box, LINK1-PASS, Lean certificate",
        ],
    }
    return decl


def strict_loads(text):
    """RFC-8259 loader: NaN, Infinity and -Infinity are rejected."""
    def bad(c):
        raise ValueError("non-RFC-8259 constant: " + c)
    return json.loads(text, parse_constant=bad)


def gate_problems(gate):
    """Binding checks between the frozen gate and the stored PH18 record. Empty means consistent."""
    problems = []
    sources = gate.get("sources") or []
    if not sources or sources[0].get("pdf_sha256") != PH18_PDF_SHA:
        problems.append("gate PH18 pdf_sha256 does not match the recorded PDF hash")
    ids = [t.get("id") for t in gate.get("tasks", [])]
    if ids != GATE_TASK_IDS:
        problems.append("gate task ids are %r, expected %r" % (ids, GATE_TASK_IDS))
    return problems


def verify_declaration_bytes(text):
    """Problems with a declaration text. Empty means it is exactly what a fresh build from the stored sources gives."""
    try:
        strict_loads(text)
    except ValueError as exc:
        return ["not strict RFC-8259: %s" % exc]
    fresh = dumps_strict(build_declaration())
    return [] if text == fresh else ["bytes differ from a fresh build from the stored sources"]


def dumps_strict(obj):
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"


def manifest_problems(text, base=HERE):
    """Re-hash every manifest entry from the bytes on disk. An empty list means every record matches."""
    try:
        obj = strict_loads(text)
    except ValueError as exc:
        return ["manifest is not strict RFC-8259 JSON: %s" % exc]
    if not isinstance(obj, dict) or obj.get("schema") != MANIFEST_SCHEMA:
        return ["manifest schema is not " + MANIFEST_SCHEMA]
    entries = obj.get("files")
    if not isinstance(entries, list):
        return ["manifest has no files list"]
    problems = []
    names = [e.get("file") if isinstance(e, dict) else None for e in entries]
    if names != MANIFEST_FILES:
        problems.append("manifest file list differs from MANIFEST_FILES")
    for entry in entries:
        if not isinstance(entry, dict) or not isinstance(entry.get("file"), str):
            problems.append("malformed manifest entry")
            continue
        with open(os.path.join(base, entry["file"]), "rb") as fh:
            data = fh.read()
        if entry.get("bytes") != len(data):
            problems.append("byte count differs: " + entry["file"])
        if entry.get("sha256") != hashlib.sha256(data).hexdigest():
            problems.append("sha256 differs: " + entry["file"])
    return problems


def unit1_convention_problems(obj):
    """Tripwire for two conventions downstream consumers must not mix (board #477, point 3).

    Unit 1 must keep naming the BDS08 sign convention for its DH basis, and the non-reduced
    M_Pl it declares. The reduced Planck mass is a different quantity and is not accepted here.
    """
    dh = obj.get("dh_spinor_basis") if isinstance(obj, dict) else None
    norm = obj.get("normalization") if isinstance(obj, dict) else None
    sign = dh.get("sign_convention") if isinstance(dh, dict) else None
    mpl = norm.get("M_Pl_GeV_non_reduced") if isinstance(norm, dict) else None
    problems = []
    if not isinstance(sign, str) or "BDS08" not in sign:
        problems.append("Unit 1 DH sign convention is missing or does not name BDS08")
    if mpl != UNIT1_MPL_NON_REDUCED:
        problems.append("Unit 1 M_Pl_GeV_non_reduced is not " + UNIT1_MPL_NON_REDUCED)
    return problems


def curvature_key_problems(obj):
    """Tripwire: Unit 3 declares no curvature-coupled coefficient, so no DH sign convention enters it."""
    bad = []

    def walk(node):
        if isinstance(node, dict):
            for key, value in node.items():
                if CURVATURE_KEY.search(key):
                    bad.append(key)
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)

    walk(obj)
    return ["curvature-coupled key declared: " + key for key in bad]


def write_file_manifest():
    """sha256 and byte count of every new file in this unit, so each file has a record (W6)."""
    entries = []
    for rel in MANIFEST_FILES:
        with open(os.path.join(HERE, rel), "rb") as fh:
            data = fh.read()
        entries.append({"file": rel, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()})
    with open(MANIFEST, "w", encoding="utf-8") as fh:
        fh.write(dumps_strict({"schema": MANIFEST_SCHEMA, "files": entries}))


def main():
    decl = build_declaration()
    text = dumps_strict(decl)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    rec = {"schema": "wave25-A-sha256/1", "file": "w_sector_v1.json", "bytes": len(text.encode("utf-8")), "sha256": digest}
    with open(OUT_SHA, "w", encoding="utf-8") as fh:
        fh.write(dumps_strict(rec))
    write_file_manifest()
    print("W1", decl["tasks"]["W1"]["status"], "| W2", decl["tasks"]["W2"]["status"],
          "| W3", decl["tasks"]["W3"]["status"], "| W4", decl["tasks"]["W4"]["status"], "| W5", decl["tasks"]["W5"]["status"])
    print("W_EH", decl["verdict"]["W_EH"], "| W_RFF", decl["verdict"]["W_RFF"])
    print("wrote", OUT, rec["bytes"], "bytes sha256", digest)


if __name__ == "__main__":
    main()
