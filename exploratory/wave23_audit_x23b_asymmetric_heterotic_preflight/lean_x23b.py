"""Bind X23B.lean's input block to live X23B computations and run the Lean checks.

The Lean file is pure Init.  Its input block (between "-- BEGIN INPUT" and
"-- END INPUT") is regenerated here from the X23B Python code and must match
the committed file byte for byte; the theorems below the block are fixed.
"""
import os
import re
import subprocess

import numpy as np

from ffcore import Model, IDX, REALS
from inputs_x23b import (BASIS_11_5, BASIS_ORDER, BASIS_11_1, BASIS_11_1_ORDER, TABLE14)

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
LEAN_FILE = os.path.join(HERE, "X23B.lean")


def bits_to_nat(bits):
    return sum(int(b) << i for i, b in enumerate(bits))


def restricted_rows(model, k, internal=False):
    """Rows of every generator restricted to the periodic reals of sector k; with
    internal=True only the reals other than psi^mu and psib^{1..5}."""
    per = [i for i in range(len(REALS)) if model.B[k][i]]
    if internal:
        per = [i for i in per if not REALS[i].startswith("psi")]
    return [bits_to_nat(b[per]) for b in model.B], len(per)


def ps_pairs_complex(model):
    """True when every generator contains both reals of psi^mu and of each psib^a,
    so the projectors act diagonally on the Pati-Salam zero-mode weights."""
    names = ["psi"] + ["psib%d" % a for a in range(1, 6)]
    return all(int(b[IDX[n + "_a"]]) == int(b[IDX[n + "_b"]]) for b in model.B for n in names)


def f2_independent_and_deps(rows):
    """Greedy F2 basis (indices) and, for every other row, the basis indices
    whose XOR equals it."""
    basis = []   # (pivot value reduced, combo set of original indices)
    ind = []
    deps = []
    for k, r in enumerate(rows):
        v, combo = r, {k}
        for (bv, bc) in basis:
            if v ^ bv < v:
                v ^= bv
                combo ^= bc
        if v:
            basis.append((v, combo))
            basis.sort(key=lambda t: -t[0])
            ind.append(k)
        else:
            combo.discard(k)
            deps.append((k, sorted(combo)))
    # express dependencies in terms of original independent rows only
    for k, js in deps:
        acc = 0
        for j in js:
            acc ^= rows[j]
        assert acc == rows[k] and set(js) <= set(ind)
    return ind, deps


def mask64(model, name):
    return bits_to_nat(model.B[model.order.index(name)])


def lean_list(xs):
    out = []
    for x in xs:
        if isinstance(x, (list, tuple)):
            out.append(lean_list(x))
        else:
            out.append(str(x))
    return "[" + ", ".join(out) + "]"


def lean_deps(deps):
    return "[" + ", ".join("(%d, %s)" % (k, lean_list(js)) for k, js in deps) + "]"


def inputs_block(results):
    """Render the Lean input block from the X23B results dict (reproduce.py)."""
    # distinct (bidoublet, left, right) non-PS charge triples: the stored list
    # repeats each supported entry once per bidoublet weight
    yuk = sorted({tuple(tuple(v) for v in t) for t in results["c4"]["yukawa_entries_nonPS"]})
    c4 = {"qqql": results["c4"]["qqql"], "uude": results["c4"]["uude"], "yuk": yuk}
    counts = [(r["NB"], r["NF"], r["Z_low"]["0,0"]) for r in results["matrices"]]
    scan_hist = results["scan"]["net_histogram"]
    M = Model(BASIS_11_5, BASIS_ORDER, TABLE14[0]["C"])
    lines = []
    for i, k in ((1, 2), (2, 3), (3, 4)):
        rows, n = restricted_rows(M, k)
        ind, deps = f2_independent_and_deps(rows)
        lines.append("def per%d : Nat := %d" % (i, n))
        lines.append("def rows%d : List Nat := %s" % (i, lean_list(rows)))
        lines.append("def ind%d : List Nat := %s" % (i, lean_list(ind)))
        lines.append("def dep%d : List (Nat × List Nat) := %s" % (i, lean_deps(deps)))
        rows, n = restricted_rows(M, k, internal=True)
        ind, deps = f2_independent_and_deps(rows)
        lines.append("def perI%d : Nat := %d" % (i, n))
        lines.append("def rowsI%d : List Nat := %s" % (i, lean_list(rows)))
        lines.append("def indI%d : List Nat := %s" % (i, lean_list(ind)))
        lines.append("def depI%d : List (Nat × List Nat) := %s" % (i, lean_deps(deps)))
    M1 = Model(BASIS_11_1, BASIS_11_1_ORDER, [[1] * 10 for _ in range(10)])
    rows, n = restricted_rows(M1, BASIS_11_1_ORDER.index("b1"))
    ind, deps = f2_independent_and_deps(rows)
    lines.append("def rowsQ : List Nat := %s" % lean_list(rows))
    lines.append("def indQ : List Nat := %s" % lean_list(ind))
    lines.append("def depQ : List (Nat × List Nat) := %s" % lean_deps(deps))
    rows, n = restricted_rows(M1, BASIS_11_1_ORDER.index("b1"), internal=True)
    ind, deps = f2_independent_and_deps(rows)
    lines.append("def rowsQI : List Nat := %s" % lean_list(rows))
    lines.append("def indQI : List Nat := %s" % lean_list(ind))
    lines.append("def depQI : List (Nat × List Nat) := %s" % lean_deps(deps))
    for nm in ("alpha", "beta", "gamma", "delta"):
        lines.append("def m%s : Nat := %d" % (nm, mask64(M, nm)))
    for i in (1, 2, 3):
        lines.append("def mb%d : Nat := %d" % (i, mask64(M, "b%d" % i)))
    z1 = np.zeros(len(REALS), dtype=np.int64)
    for k in (3, 4, 7, 8):
        z1[IDX["phib%d_a" % k]] = 1
        z1[IDX["phib%d_b" % k]] = 1
    lines.append("def mz1 : Nat := %d" % bits_to_nat(z1))
    lines.append("def qqql : List (List Int) := %s" % lean_list(c4["qqql"]))
    lines.append("def uude : List (List Int) := %s" % lean_list(c4["uude"]))
    lines.append("def yuk : List (List Int × List Int × List Int) := [%s]" % ", ".join(
        "(%s, %s, %s)" % (lean_list(h), lean_list(l), lean_list(r)) for (h, l, r) in c4["yuk"]))
    lines.append("def counts : List (Int × Int × Int) := [%s]" % ", ".join(
        "(%d, %d, %d)" % (nb, nf, a00) for (nb, nf, a00) in counts))
    lines.append("def hist : List (Int × Nat) := [%s]" % ", ".join(
        "(%d, %d)" % (k, v) for k, v in scan_hist))
    return "\n".join(lines)


def file_block():
    with open(LEAN_FILE) as f:
        raw = f.read()
    return raw.split("-- BEGIN INPUT\n")[1].split("\n-- END INPUT")[0]


MUTATIONS = [
    # (label, line prefix, function old line -> new line)
    ("rows1_bit", "def rows1 ", lambda s: _flip_first_number(s)),
    ("internal_rows2_bit", "def rowsI2 ", lambda s: _flip_first_number(s)),
    ("delta_mask_bit", "def mdelta ", lambda s: _flip_first_number(s)),
    ("qqql_component", "def qqql ", lambda s: s.replace("[[-1,", "[[1,", 1)),
    ("hist_odd_net", "def hist ", lambda s: s.replace("(-6,", "(-3,", 1)),
]


def _flip_first_number(line):
    m = re.search(r"(\d+)", line.split(":=", 1)[1])
    head, tail = line.split(":=", 1)
    a, b = m.span(1)
    val = int(tail[a:b])
    return head + ":=" + tail[:a] + str(val ^ 1) + tail[b:]


def run_lean(source_text=None):
    env = dict(os.environ, ELAN_OFFLINE="1")
    if source_text is None:
        res = subprocess.run([LEAN, "-j1", LEAN_FILE], capture_output=True, text=True,
                             timeout=600, env=env)
    else:
        res = subprocess.run([LEAN, "-j1", "--stdin"], input=source_text, capture_output=True,
                             text=True, timeout=600, env=env)
    return res.returncode, res.stdout + res.stderr


def run_mutations():
    with open(LEAN_FILE) as f:
        raw = f.read()
    out = []
    for label, prefix, change in MUTATIONS:
        old = next(line for line in raw.splitlines() if line.startswith(prefix))
        new = change(old)
        assert new != old, label
        code, text = run_lean(raw.replace(old, new, 1))
        out.append((label, code, "error" in text))
    return out
