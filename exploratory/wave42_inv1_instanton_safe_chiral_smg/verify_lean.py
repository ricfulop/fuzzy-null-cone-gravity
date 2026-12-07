"""Compile the pure-Init certificate, audit axioms, and reject one live mutation per theorem."""

import os
import re
import subprocess
from pathlib import Path

PROOF = Path(__file__).parent / "lean" / "InstantonSafe.lean"
ALLOWED_AXIOMS = {"propext", "Quot.sound"}
MUTATIONS = {
    "fermionParityIsBminusL": ("(0 - 3 * lN) % 2 = 1", "(0 - 3 * lN) % 2 = 0"),
    "quarkQuarticNeutral": ("2 * bQ + bU + bD = 0", "2 * bQ + bU + bD = 1"),
    "leptonQuarticNeutral": ("2 * lL + lE + lN = 0", "2 * lL + lE + lN = 1"),
    "dodecicHypercharge": ("3 * (3 * yQ + yL) = 0", "3 * (3 * yQ + yL) = 1"),
    "dodecicBaryonLepton": ("3 * lL = 3", "3 * lL = 2"),
    "dodecicTrialityNeutral": ("(3 * lL) % 3 = 0", "(3 * lL) % 3 = 1"),
    "protonQQQLForbidden": ("lL % 3 = 1", "lL % 3 = 0"),
    "protonUUDEForbidden": ("lE % 3 = 2", "lE % 3 = 0"),
    "minimalDegreeTriality": ("6 ≤ Qp", "7 ≤ Qp"),
    "minimalDegreeBminusL": ("12 ≤ Qp", "13 ≤ Qp"),
    "lowDegreeConservesL": ("np + nm ≤ 5)", "np + nm ≤ 6)"),
    "sexticWitness": ("(2 + 1 + 1 + 2 : Nat) = 6", "(2 + 1 + 1 + 2 : Nat) = 5"),
    "dodecicWitness": ("yQ * 9 + yL * 3 = 0", "yQ * 9 + yL * 2 = 0"),
    "dodecicNormBound": ("3300 ^ 2", "3290 ^ 2"),
    "stabilizedFloor": ("52 * 1000000 > (50 * 346077 : Int)", "52 * 100000 > (50 * 346077 : Int)"),
    "baselineNearCritical": ("(175 : Int) < 180", "(185 : Int) < 180"),
    "gaussDimensions": ("= 24960", "= 24961"),
    "stringEnergyBounded": ("< 7 * 100000", "< 6 * 100000"),
}


def lean_binary():
    default = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    return os.environ.get("W42_LEAN", str(default))


def run_lean(source):
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run([lean_binary(), "-j1", "--stdin"], input=source, text=True,
                          capture_output=True, env=env, cwd=PROOF.parent)


def strip_comments(source):
    source = re.sub(r"/-.*?-/", "", source, flags=re.DOTALL)
    return re.sub(r"--[^\n]*", "", source)


def theorem_block(rows, name):
    start = next(i for i, line in enumerate(rows) if line.startswith(f"theorem {name} "))
    end = next(i for i in range(start, len(rows)) if ":= by" in rows[i])
    return start, end


def verify():
    version = subprocess.check_output([lean_binary(), "--version"], text=True,
                                      env=dict(os.environ, ELAN_OFFLINE="1")).strip()
    assert "version 4.36.0," in version
    with PROOF.open() as handle:
        source = handle.read()
    code = strip_comments(source)
    assert re.findall(r"^import (.*)$", source, flags=re.MULTILINE) == ["Init"]
    assert not re.search(r"\b(?:sorry|admit|native_decide|axiom|unsafe)\b", code)
    names = re.findall(r"^theorem (\w+) ", source, flags=re.MULTILINE)
    assert sorted(names) == sorted(MUTATIONS)
    body = source.rstrip("\n").removesuffix("end W42").rstrip("\n")
    driver = body + "\n\n" + "".join(f"#print axioms {n}\n" for n in names) + "\nend W42\n"
    baseline = run_lean(driver)
    assert baseline.returncode == 0, baseline.stdout
    assert "warning" not in baseline.stdout.lower() and "error" not in baseline.stdout.lower()
    axioms = {}
    for n in names:
        if f"'W42.{n}' does not depend on any axioms" in baseline.stdout:
            axioms[n] = []
        else:
            match = re.search(rf"'W42\.{n}' depends on axioms: \[([^\]]*)\]", baseline.stdout)
            assert match, n
            axioms[n] = [a.strip() for a in match.group(1).split(",")]
            assert set(axioms[n]) <= ALLOWED_AXIOMS, (n, axioms[n])
    rows = source.splitlines()
    rejected = []
    for name, (old, new) in MUTATIONS.items():
        start, end = theorem_block(rows, name)
        hits = [i for i in range(start, end + 1) if old in rows[i]]
        assert len(hits) == 1, (name, hits)
        mutated = rows.copy()
        mutated[hits[0]] = mutated[hits[0]].replace(old, new, 1)
        result = run_lean("\n".join(mutated) + "\n")
        lines = [int(x) for x in re.findall(r"<stdin>:(\d+):\d+: error", result.stdout)]
        assert result.returncode != 0 and lines, name
        assert any(start + 1 <= x <= end + 2 for x in lines), (name, lines, start, end)
        rejected.append(name)
    return {"version": version.split(",")[0], "imports": ["Init"], "theorems": names,
            "axiom_free": [n for n in names if not axioms[n]],
            "standard_axioms_only": {n: a for n, a in axioms.items() if a},
            "warnings": 0, "sorry": 0,
            "rejected_live_mutations": rejected,
            "scope": "Finite charge arithmetic, operator-degree counting, norm-bound arithmetic, "
                     "Gauss dimensions and coupling-floor arithmetic. Spectra are outside the proof."}


if __name__ == "__main__":
    import json
    print(json.dumps(verify(), indent=1))
