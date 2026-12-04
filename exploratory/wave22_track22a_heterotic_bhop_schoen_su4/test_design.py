from collections import Counter

from gate import CHARACTERS, add, c2, classify, inverse, p1_cohomology, spectrum


def test_cohomology_and_projection_reachability():
    families = Counter()
    for character in CHARACTERS:
        twist = add(character, (1, 0))
        for _ in range(3):
            families.update(p1_cohomology(-2, twist)[1])
    assert families == Counter(dict.fromkeys(CHARACTERS, 3))
    dual = p1_cohomology(-1)[1]
    higgs = p1_cohomology(-2, (1, 1))[1] + p1_cohomology(-2, (1, 2))[1]
    assert c2(spectrum(families, dual, higgs), True) == "PASS"
    assert c2(spectrum(families, dual, higgs), None) == "OPEN"
    higgs.update(p1_cohomology(-2, (1, 1))[1])
    assert c2(spectrum(families, dual, higgs), True) == "FAIL"


def test_other_gate_reachability():
    for count in (3, 5, 7):
        assert classify(*([True] * count)) == "PASS"
        assert classify(*([True] * count), None) == "OPEN"
        assert classify(*([True] * count), False) == "FAIL"
    even_operator = (1 + 1 + 0) % 2 == 0
    dangerous_charge = (1 + 1 + 1) % 2
    assert classify(even_operator, dangerous_charge != 0, True, stop=True) == "PASS"
    assert classify(dangerous_charge % 1 != 0, True, stop=True) == "STOP"
    assert inverse((2, 2)) == (1, 1)
