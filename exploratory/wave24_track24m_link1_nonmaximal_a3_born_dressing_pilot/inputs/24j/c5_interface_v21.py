"""C5 contract v2.1: classify matching enclosures on the 24E N=8 MHV slice (24H v2 plus hardening).

Classes: PASS (inside the certified inner set at every corner), REJECT (one row and sign beyond the
outer support at every corner), UNDECIDED (no verified finite-transfer enclosure, or between the
sets), INVALID (malformed or off the frozen rectangle/slice). Fixes over 24H's v2:
  X02  a conversion admission needs a declared shift, and the reviewed converted box must contain
       the submitted box plus that shift; otherwise UNDECIDED.
  X03  E is decided against rigorous 256-bit exp enclosures of e^-10 and e^-4.2587 (no log series);
       records just inside either edge classify, an inseparable endpoint is INVALID.
  X04  replay attestations are derived from the pinned archive bytes; every class result carries its
       evidence scope (REPLAY-BENCHMARK, REVIEWED-ADMISSION, REVIEWED-CONVERSION) in the result itself;
       provenance is either (commit, repo_path) that exists at the commit with the declared sha256,
       or an explicit sha256-only binding to the local evidence bytes.
  X06  (in verdict.py) PASS definition pinned by sha256; empty role table fails closed; one IR scheme
       is a single-string, single-value check.
The production admission registry is empty; tests pass synthetic admissions explicitly.
"""
from fractions import Fraction as F
import hashlib
from itertools import product
import json
import math
from pathlib import Path, PurePosixPath
import re
import subprocess

import common24j as c

NATIVE = "finite_transfer_mu_E"
LIGHT = {"label": "N8", "gravitons": 1, "gravitinos": 8, "vectors": 28, "weyl": 56, "scalars": 70}
NORM = {"basis": ["1", "s^2+t^2+u^2", "stu", "(s^2+t^2+u^2)^2"], "mass_powers": [6, 10, 12, 14],
        "units": "M_gap = 1, 8 pi G and the MHV spinor factor stripped, lambda = G_N M_gap^2"}
LAMBDA = (F(1, 1600), F(1, 100))
LOGWIN = (F(-10), F(-42587, 10000))
ARCHIVES = {
    "24E": {"local_path": "inputs/24e/c5_runs.json", "commit": c.C24E,
            "repo_path": f"{c.DIR24E}/results/c5_runs.json",
            "sha256": "da590f9042d5918551d9f33754e938cadd86d4ac6c2a540eda49a3a2bfcf953d"},
    "X24E": {"local_path": "inputs/x24e/adversarial_records.json", "commit": c.CX24E,
             "repo_path": f"{c.DIRX24E}/adversarial_records.json",
             "sha256": "1f6413791af45323a1318cd6c60b9fe0df49b17dc27a9963690bf22352ca74af"},
}
PROV_KEYS_COMMIT = {"source", "local_path", "sha256", "commit", "repo_path"}
PROV_KEYS_SHA = {"source", "local_path", "sha256", "binding"}
BITS = 256
APPROVED_MATCHES = {}      # production registry: empty


# ------------------------------------------------------------------ exact values

def exact(value):
    if type(value) not in (str, int):
        raise ValueError("exact rationals must be JSON strings or integers")
    return F(value)


class Box:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError("reversed interval")
        self.lo, self.hi = lo, hi

    @classmethod
    def of(cls, pair):
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError("expected a closed interval [lo, hi]")
        return cls(exact(pair[0]), exact(pair[1]))


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def payload_digest(record):
    return hashlib.sha256(canonical({k: v for k, v in record.items() if k != "matching_provenance"}).encode()).hexdigest()


# ------------------------------------------------------------------ X03: rigorous exp edges

def _round(lo, hi):
    scale = 2 ** BITS
    return F(math.floor(lo * scale), scale), F(math.ceil(hi * scale), scale)


def exp_enclosure(x):
    x = F(x)
    if x < 0:
        lo, hi = exp_enclosure(-x)
        return 1 / hi, 1 / lo
    k, y = 0, x
    while y > F(1, 2):
        y /= 2
        k += 1
    total, term = F(0), F(1)
    for n in range(60):
        total += term
        term = term * y / (n + 1)
    lo, hi = _round(total, total + 2 * term)
    for _ in range(k):
        lo, hi = _round(lo * lo, hi * hi)
    return lo, hi


EDGE = {"lower": exp_enclosure(LOGWIN[0]), "upper": exp_enclosure(LOGWIN[1])}


def log_enclosure(value):
    guess = F(math.log(value.numerator) - math.log(value.denominator))
    delta = F(1, 10 ** 9)
    while True:
        lo, hi = guess - delta, guess + delta
        if exp_enclosure(lo)[1] <= value <= exp_enclosure(hi)[0]:
            return lo, hi
        delta *= 4


def cutoff(record):
    if ("E" in record) == ("lnE" in record):
        raise ValueError("exactly one of E and lnE is required")
    if "lnE" in record:
        box = Box.of(record["lnE"])
        if box.lo < LOGWIN[0] or box.hi > LOGWIN[1]:
            raise ValueError("lnE outside the closed frozen rectangle")
        return box
    box = Box.of(record["E"])
    if box.lo <= 0:
        raise ValueError("E must be positive")
    lower, upper = EDGE["lower"], EDGE["upper"]
    if box.lo < lower[0] or box.hi > upper[1]:
        raise ValueError("E outside the closed frozen rectangle")
    if box.lo < lower[1] or box.hi > upper[0]:
        raise ValueError("E endpoint not separable from the rectangle edge; submit exact lnE")
    lo, _ = log_enclosure(box.lo)
    _, hi = log_enclosure(box.hi)
    return Box(max(lo, LOGWIN[0]), min(hi, LOGWIN[1]))


# ------------------------------------------------------------------ parsing

def parse(record):
    if not isinstance(record, dict):
        raise ValueError("record must be an object")
    lam = Box.of(record["lambda"])
    if lam.lo < LAMBDA[0] or lam.hi > LAMBDA[1]:
        raise ValueError("lambda outside the closed frozen rectangle")
    cut = cutoff(record)
    light, norm = record.get("light_content"), record.get("normalization")
    if light != LIGHT or norm != NORM:
        raise ValueError("light content or normalization off the certified N=8 slice")
    if any(type(light[k]) is not int for k in LIGHT if k != "label"):
        raise ValueError("species counts must be integers")
    if any(type(n) is not int for n in norm["mass_powers"]):
        raise ValueError("mass powers must be integers")
    if record.get("cap_normalization") != "x^-3":
        raise ValueError("cap normalization must be x^-3")
    piece = record["slice"]
    if piece.get("susy_slice") != "maximal" or exact(piece["a3"]) != 0 or exact(piece["f0"]) != 0:
        raise ValueError("off the maximal MHV slice")
    scheme = record["scheme"]
    if not isinstance(scheme, dict) or not isinstance(scheme.get("name"), str) or not scheme["name"].strip():
        raise ValueError("scheme name required")
    tol = scheme.get("tolerance", ["0"] * 4)
    if not isinstance(tol, list) or len(tol) != 4:
        raise ValueError("four tolerances required")
    tol = [exact(x) for x in tol]
    if min(tol) < 0:
        raise ValueError("tolerances must be nonnegative")
    coeffs = record["coefficients"]
    if not isinstance(coeffs, list) or len(coeffs) != 4:
        raise ValueError("four coefficient intervals required")
    return lam, cut, scheme["name"], tol, [Box.of(x) for x in coeffs]


# ------------------------------------------------------------------ X04: provenance

def safe_path(path):
    if not isinstance(path, str) or not path:
        return False
    parts = PurePosixPath(path)
    return not parts.is_absolute() and ".." not in parts.parts and ":" not in path


_GIT_CACHE = {}


def committed_sha(commit, repo_path):
    """sha256 of commit:repo_path, or None when the commit or the path does not exist there."""
    key = (commit, repo_path)
    if key not in _GIT_CACHE:
        ok = (isinstance(commit, str) and re.fullmatch(r"[0-9a-f]{40}", commit) and safe_path(repo_path))
        digest = None
        if ok:
            kind = subprocess.run(["git", "cat-file", "-t", commit], cwd=c.ROOT, capture_output=True, check=False)
            if kind.stdout == b"commit\n":
                obj = subprocess.run(["git", "show", f"{commit}:{repo_path}"], cwd=c.ROOT,
                                     capture_output=True, check=False)
                if obj.returncode == 0:
                    digest = hashlib.sha256(obj.stdout).hexdigest()
        _GIT_CACHE[key] = digest
    return _GIT_CACHE[key]


def expected_provenance(source, name, binding="commit"):
    arch = ARCHIVES[source]
    if binding == "sha256-only":
        return {"source": f"{source}:{name}", "local_path": arch["local_path"], "sha256": arch["sha256"],
                "binding": "sha256-only"}
    return {"source": f"{source}:{name}", "local_path": arch["local_path"], "sha256": arch["sha256"],
            "commit": arch["commit"], "repo_path": arch["repo_path"]}


class Classifier:
    def __init__(self, root=None, admissions=None):
        self.root = Path(root) if root is not None else c.ROOT
        self.model = c.load_model()
        self.N = [c.load_support()[r] for r in c.ROW_IDS]
        self.r = [c.load_inner_r()[r] for r in c.ROW_IDS]
        self.admissions = dict(APPROVED_MATCHES if admissions is None else admissions)
        self.allow = self._replay_allow_list()

    def _local_ok(self, ref):
        if not safe_path(ref.get("local_path")) or not isinstance(ref.get("sha256"), str):
            return False
        if not re.fullmatch(r"[0-9a-f]{64}", ref["sha256"]):
            return False
        path = self.root / ref["local_path"]
        return path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == ref["sha256"]

    def provenance_binding(self, ref):
        """'commit' or 'sha256-only' for a verified reference, else None."""
        if not isinstance(ref, dict) or not self._local_ok(ref):
            return None
        if set(ref) == PROV_KEYS_COMMIT and committed_sha(ref["commit"], ref["repo_path"]) == ref["sha256"]:
            return "commit"
        if set(ref) == PROV_KEYS_SHA and ref.get("binding") == "sha256-only":
            return "sha256-only"
        return None

    def _replay_allow_list(self):
        allow = {}
        for source, arch in ARCHIVES.items():
            path = self.root / arch["local_path"]
            if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != arch["sha256"]:
                continue
            if committed_sha(arch["commit"], arch["repo_path"]) != arch["sha256"]:
                continue
            doc = json.loads(path.read_bytes())
            items = {n: d["record"] for n, d in doc["runs"].items()} if source == "24E" else doc
            for name, rec in items.items():
                if isinstance(rec, dict) and isinstance(rec.get("scheme"), dict) and rec["scheme"].get("name") == NATIVE:
                    allow.setdefault(payload_digest(rec), []).append((source, name))
        return allow

    def _trust(self, record, scheme, tol, box):
        ref = record.get("matching_provenance")
        if not isinstance(ref, dict):
            return None, "no matching provenance", None
        binding = self.provenance_binding(ref)
        if binding is None:
            return None, "provenance not verified at its commit or by sha256-only binding", None
        digest = payload_digest(record)
        for hit in self.allow.get(digest, []):
            if ref == expected_provenance(*hit, binding=binding) and scheme == NATIVE:
                return [Box(g.lo - t, g.hi + t) for g, t in zip(box, tol)], "REPLAY-BENCHMARK", binding
        admission = self.admissions.get(digest)
        if admission is None or ref != admission.get("provenance"):
            return None, "no verified finite-transfer enclosure", binding
        if admission.get("kind") == "native" and scheme == NATIVE:
            return [Box(g.lo - t, g.hi + t) for g, t in zip(box, tol)], "REVIEWED-ADMISSION", binding
        if admission.get("kind") == "conversion" and admission.get("target_scheme") == NATIVE:
            if "conversion_shift" not in admission:
                return None, "conversion without declared uncertainty", binding
            converted = [Box.of(x) for x in admission["finite_transfer_coefficients"]]
            shift = [Box.of(x) for x in admission["conversion_shift"]]
            image = [Box(g.lo + s.lo, g.hi + s.hi) for g, s in zip(box, shift)]
            if all(cv.lo <= im.lo and im.hi <= cv.hi for cv, im in zip(converted, image)):
                return converted, "REVIEWED-CONVERSION", binding
            return None, "reviewed conversion box does not contain the converted image", binding
        return None, "no verified finite-transfer enclosure", binding

    def classify(self, record):
        try:
            lam, cut, scheme, tol, box = parse(record)
        except (ArithmeticError, AttributeError, KeyError, TypeError, ValueError) as error:
            return {"class": "INVALID", "scope": "PARSE", "reason": str(error), "qualified_class": "INVALID[PARSE]"}
        enclosure, scope, binding = self._trust(record, scheme, tol, box)
        if enclosure is None:
            return {"class": "UNDECIDED", "scope": "UNVERIFIED", "reason": scope, "provenance_binding": binding,
                    "qualified_class": "UNDECIDED[UNVERIFIED]"}
        out = self.geometry(lam, cut, enclosure)
        out.update(scope=scope, provenance_binding=binding, qualified_class=f"{out['class']}[{scope}]")
        return out

    def geometry(self, lam, cut, box):
        targets = {}
        for a, L in product((lam.lo, lam.hi), (cut.lo, cut.hi)):
            row_t = []
            for r in c.ROW_IDS:
                tot = c.source(self.model, r, c.I(a), c.I(2 * L))
                for k, g in enumerate(box):
                    tot = tot + c.column(self.model, r, k, c.I(a), c.I(2 * L)) * c.I(g.lo, g.hi)
                row_t.append(tot)
            targets[(a, L)] = row_t
        inner = [rr / lam.hi for rr in self.r]
        if all(t.mag() <= rad for ts in targets.values() for t, rad in zip(ts, inner)):
            return {"class": "PASS", "reason": "inside the certified inner set at every corner"}
        for i, sign in product(range(4), (1, -1)):
            margin = min((ts[i].lo if sign == 1 else -ts[i].hi) - self.N[i] / a for (a, _), ts in targets.items())
            if margin > 0:
                return {"class": "REJECT", "row": c.ROW_IDS[i], "sign": sign, "min_margin": c.fstr(margin),
                        "reason": "beyond the outer support at every corner"}
        return {"class": "UNDECIDED", "reason": "between inner and outer sets"}
