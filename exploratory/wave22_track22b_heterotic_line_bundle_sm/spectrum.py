"""Downstairs spectrum of an S(U(1)^5) line-bundle model on X/Gamma, Gamma = Z2 x Z2, and the
frozen C2 classifier.

Conventions (frozen in DESIGN_GATE.md):
  * L_a = O_X(k_a) carries the natural linearization times a character chi_a; prod chi_a = 1.
  * The Wilson line is g -> diag(W3, W3, W3, W2, W2) in SU(5)_GUT.  For Z2 x Z2 every character
    squares to 1, so det = W3 and SU(5) forces W3 = (0,0); W2 runs over the 3 non-trivial characters.
  * Multiplet counts use n(psi) = dim [H^1(X, B) (x) chi_B (x) W(psi)]^Gamma with
      W(Q) = W2 W3, W(u) = W3 W3, W(e) = W2 W2, W(d) = W3*, W(L) = W2*, W(H_u) = W2, W(T) = W3,
    i.e. for Z2 x Z2 (all characters real): Q, L, H doublets carry W2 and u, e, d, T carry trivial.
  * Character tables h_nat[k][chi] (q = 0..3) are for the natural linearization; the invariant part
    of rep (x) psi is the isotypic component of the inverse (= same) character.
GUT sectors:  10_{e_a} <- H^1(L_a);  10bar <- H^1(L_a^*);  5bar_{e_a+e_b} <- H^1(L_a L_b);
              5_{-e_a-e_b} <- H^1(L_a^* L_b^*);  1_{e_a-e_b} <- H^1(L_a L_b^*).
"""
from __future__ import annotations

from itertools import combinations, product

CHARS = [(0, 0), (1, 0), (0, 1), (1, 1)]


def cm(*cs):
    a = sum(c[0] for c in cs) % 2
    b = sum(c[1] for c in cs) % 2
    return (a, b)


def neg(k):
    return tuple(-x for x in k)


def add(*ks):
    return tuple(sum(x) for x in zip(*ks))


def required_bundles(ks):
    """All line bundles whose cohomology enters the spectrum, keyed by a sector label."""
    out = {}
    n = len(ks)
    for a in range(n):
        out[("10", a)] = ks[a]
        out[("10b", a)] = neg(ks[a])
    for a, b in combinations(range(n), 2):
        out[("5b", a, b)] = add(ks[a], ks[b])
        out[("5", a, b)] = neg(add(ks[a], ks[b]))
    for a in range(n):
        for b in range(n):
            if a != b:
                out[("1", a, b)] = add(ks[a], neg(ks[b]))
    return out


def unit(a, n=5):
    v = [0] * n
    v[a] = 1
    return v


def sector_charge(label):
    kind = label[0]
    if kind == "10":
        return tuple(unit(label[1]))
    if kind == "10b":
        return tuple(-x for x in unit(label[1]))
    if kind == "5b":
        return tuple(x + y for x, y in zip(unit(label[1]), unit(label[2])))
    if kind == "5":
        return tuple(-x - y for x, y in zip(unit(label[1]), unit(label[2])))
    if kind == "1":
        return tuple(x - y for x, y in zip(unit(label[1]), unit(label[2])))
    raise ValueError(label)


def downstairs(table, chis, w2):
    """table[label] = {chi: [h0,h1,h2,h3]} (natural linearization).  Returns field multiplicities."""
    fields = []

    def h1(label, chi):
        return table[label][chi][1]

    for label in table:
        kind = label[0]
        if kind in ("10", "10b"):
            tw = chis[label[1]]
            entries = {"Q": cm(tw, w2), "u": tw, "e": tw}
        elif kind in ("5b", "5"):
            tw = cm(chis[label[1]], chis[label[2]])
            entries = {"T": tw, "D": cm(tw, w2)}
        else:
            tw = cm(chis[label[1]], chis[label[2]])
            entries = {"S": tw}
        for comp, chi in entries.items():
            mult = h1(label, chi)
            if mult:
                fields.append({"sector": list(map(str, label)), "kind": kind, "component": comp,
                               "charge": list(sector_charge(label)), "mult": mult})
    return fields


def totals(fields):
    t = {}
    for f in fields:
        key = f["kind"] + ":" + f["component"]
        t[key] = t.get(key, 0) + f["mult"]
    return t


def c2_matter(fields):
    """Frozen C2 matter rule.  Returns (verdict, reasons)."""
    t = totals(fields)
    reasons = []
    for comp in ("Q", "u", "e"):
        if t.get("10:" + comp, 0) != 3:
            reasons.append(f"n10:{comp}={t.get('10:' + comp, 0)}")
        if t.get("10b:" + comp, 0) != 0:
            reasons.append(f"n10bar:{comp}={t.get('10b:' + comp, 0)}")
    if t.get("5b:T", 0) != 3:
        reasons.append(f"n5bar:triplet={t.get('5b:T', 0)}")
    if t.get("5:T", 0) != 0:
        reasons.append(f"n5:triplet={t.get('5:T', 0)}")
    if t.get("5:D", 0) != 1:
        reasons.append(f"N_H={t.get('5:D', 0)}")
    if t.get("5b:D", 0) != 4:
        reasons.append(f"n5bar:doublet={t.get('5b:D', 0)}")
    return ("PASS" if not reasons else "FAIL"), reasons


def twist_choices(n=5):
    """All (chi_1..chi_n) with product trivial: 4^(n-1) choices."""
    out = []
    for first in product(CHARS, repeat=n - 1):
        last = cm(*first) if first else (0, 0)
        out.append(tuple(first) + (last,))
    return out


def wilson_choices():
    return [(1, 0), (0, 1), (1, 1)]
