"""Classify C5 v2.2 matching enclosures on the frozen 24E N=8 MHV slice.
The geometry and exact cutoff logic derive from the pinned v2.1 implementation.
"""
import hashlib
from fractions import Fraction as F
from itertools import product
import json
import math
from pathlib import Path, PurePosixPath
import re
import subprocess

import row_model as c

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


def four_boxes(values, label):
    if not isinstance(values, list) or len(values) != 4:
        raise ValueError(f"{label} must contain exactly four intervals")
    return [Box.of(pair) for pair in values]


class Classifier:
    def __init__(self, root=None, admissions=None):
        self.root = Path(root if root is not None else c.ROOT).resolve()
        self.admissions = dict(APPROVED_MATCHES if admissions is None else admissions)
        self.model = c.load_model()
        self.N = [c.load_support()[r] for r in c.ROW_IDS]
        self.r = [c.load_inner_r()[r] for r in c.ROW_IDS]

    def _verified_bytes(self, ref):
        name, digest = ref.get("local_path"), ref.get("sha256")
        if not safe_path(name) or not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
            return None
        path = (self.root / name).resolve()
        if not path.is_relative_to(self.root) or not path.is_file():
            return None
        data = path.read_bytes()
        return data if hashlib.sha256(data).hexdigest() == digest else None

    @staticmethod
    def _dependencies():
        return {"artifact_bytes": {"verified": False}, "payload_authorization": {"verified": False}}

    def _trust(self, record, scheme, tol, box, audit):
        ref = record.get("matching_provenance")
        if not isinstance(ref, dict):
            return None, "no matching provenance"
        binding = None
        if set(ref) == PROV_KEYS_COMMIT:
            binding = "commit"
        elif set(ref) == PROV_KEYS_SHA and ref.get("binding") == "sha256-only":
            binding = "sha256-only"
        if binding is None:
            return None, "unsupported provenance schema"
        audit["replay_policy"] = "byte-only" if binding == "sha256-only" else "commit-backed"
        deps = audit["dependencies"]
        data = self._verified_bytes(ref)
        deps["artifact_bytes"] = {"verified": data is not None, "sha256": ref.get("sha256")}
        if data is None:
            return None, "artifact bytes did not verify"
        if binding == "commit":
            try:
                digest = committed_sha(ref["commit"], ref["repo_path"])
            except FileNotFoundError:
                digest = None
            deps["artifact_bytes"].update(commit=ref["commit"], repo_path=ref["repo_path"],
                                          commit_blob_verified=digest == ref["sha256"])
            if digest != ref["sha256"]:
                return None, "owning commit blob unavailable or did not verify"
        audit["provenance_binding"] = binding

        digest = payload_digest(record)
        deps["payload_authorization"]["sha256"] = digest
        deps["payload_authorization"]["source"] = ref.get("source")
        source_ref = ref.get("source")
        if isinstance(source_ref, str) and ":" in source_ref and scheme == NATIVE:
            source, name = source_ref.split(":", 1)
            if source in ARCHIVES and ref == expected_provenance(source, name, binding):
                doc = json.loads(data)
                entry = doc["runs"].get(name, {}).get("record") if source == "24E" else doc.get(name)
                if isinstance(entry, dict) and payload_digest(entry) == digest:
                    deps["payload_authorization"].update(verified=True, basis="pinned benchmark record")
                    return [Box(g.lo - t, g.hi + t) for g, t in zip(box, tol, strict=True)], "REPLAY-BENCHMARK"
        admission = self.admissions.get(digest)
        if admission is None or ref != admission.get("provenance"):
            return None, "no verified finite-transfer enclosure"
        deps["payload_authorization"].update(verified=True, basis="reviewed admission")
        if admission.get("kind") == "native" and scheme == NATIVE:
            return [Box(g.lo - t, g.hi + t) for g, t in zip(box, tol, strict=True)], "REVIEWED-ADMISSION"
        if admission.get("kind") == "conversion" and admission.get("target_scheme") == NATIVE:
            if "conversion_shift" not in admission:
                return None, "conversion without declared uncertainty"
            audit["stage"] = "CONVERSION"
            converted = four_boxes(admission["finite_transfer_coefficients"], "converted box")
            shift = four_boxes(admission["conversion_shift"], "conversion shift")
            image = [Box(g.lo - t + s.lo, g.hi + t + s.hi) for g, t, s in zip(box, tol, shift, strict=True)]
            if all(cv.lo <= im.lo and im.hi <= cv.hi for cv, im in zip(converted, image, strict=True)):
                return converted, "REVIEWED-CONVERSION"
            return None, "reviewed conversion box does not contain the converted image"
        return None, "no verified finite-transfer enclosure"

    def classify(self, record):
        audit = {"replay_policy": None, "provenance_binding": None, "dependencies": self._dependencies(),
                 "stage": "PARSE"}
        try:
            lam, cut, scheme, tol, box = parse(record)
            audit["stage"] = "PROVENANCE"
            enclosure, scope = self._trust(record, scheme, tol, box, audit)
            if enclosure is None:
                out, scope = {"class": "UNDECIDED", "reason": scope}, "UNVERIFIED"
            else:
                audit["stage"] = "GEOMETRY"
                out = self.geometry(lam, cut, enclosure)
        except Exception as error:
            out, scope = {"class": "INVALID", "reason": f"{type(error).__name__}: {error}"}, audit["stage"]
        audit.pop("stage")
        out.update(audit, scope=scope, qualified_class=f"{out['class']}[{scope}]")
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


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path, help="JSON coefficient record")
    parser.add_argument("--evidence-root", type=Path, default=c.ROOT)
    args = parser.parse_args()
    try:
        record = json.loads(args.record.read_text(), parse_constant=c.reject_constant)
        result = Classifier(root=args.evidence_root).classify(record)
    except Exception as error:
        result = {"class": "INVALID", "scope": "INPUT", "qualified_class": "INVALID[INPUT]",
                  "reason": f"{type(error).__name__}: {error}", "replay_policy": None,
                  "provenance_binding": None, "dependencies": Classifier._dependencies()}
    print(c.dumps(result), end="")
