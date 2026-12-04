"""Equivariant section counts and frozen verdict logic."""
from collections import Counter
from itertools import product

CHARACTERS = tuple(product(range(3), repeat=2))
FAMILY = dict(zip(("Q", "u", "d", "L", "e", "N"),
                  ((1, 2), (2, 2), (2, 0), (0, 0), (0, 2), (0, 1)), strict=True))
VECTOR = {"Hu": (0, 2), "Hd": (0, 1), "T": (2, 2), "Tbar": (1, 1)}


def add(first, second):
    return tuple((a + b) % 3 for a, b in zip(first, second, strict=True))


def inverse(character):
    return tuple(-a % 3 for a in character)


def p1_cohomology(degree, twist=(0, 0), base=(1, 0)):
    """H^0 and H^1 using monomials in the two homogeneous base coordinates."""
    h0 = Counter(add(twist, tuple(k * a for a in base)) for k in range(degree + 1))
    h1 = Counter(add(twist, tuple(k * a for a in base)) for k in range(degree + 1, 0))
    return h0, h1


def project(module, embedding):
    return {field: module.get(inverse(character), 0) for field, character in embedding.items()}


def spectrum(visible, dual, wedge):
    return {
        "family": project(visible, FAMILY),
        "conjugate": project(dual, {field: inverse(c) for field, c in FAMILY.items()}),
        "vector": project(wedge, VECTOR),
    }


def classify(*evidence, stop=False):
    if False in evidence:
        return "STOP" if stop else "FAIL"
    if None in evidence:
        return "OPEN"
    return "PASS"


def c2(matter, charged_sectors_closed):
    if matter is None:
        return classify(None, charged_sectors_closed)
    return classify(set(matter["family"].values()) == {3},
                    set(matter["conjugate"].values()) == {0},
                    matter["vector"] == {"Hu": 1, "Hd": 1, "T": 0, "Tbar": 0},
                    charged_sectors_closed)
