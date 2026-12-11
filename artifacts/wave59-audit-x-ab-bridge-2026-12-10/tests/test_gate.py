"""Immutable tests for numerical, evidence and counterfactual boundaries."""
from copy import deepcopy
from decimal import Decimal
import unittest

from verdict import DESIGN, classify, strict_json


def fixture():
    return {
        "counts": dict(DESIGN["minimum_counts"]),
        "budget": dict(paid_usd=0, remote_launches=0, vbm_writes=0),
        "amendments": dict.fromkeys(DESIGN["scope_amendments"], False),
        "metrics": {key: (Decimal(lo) + Decimal(hi)) / 2
                    for key, (lo, hi) in DESIGN["benchmark_intervals"].items()},
        "regulators": True,
    }


class FrozenGate(unittest.TestCase):
    def test_branches(self):
        clean = fixture()
        self.assertEqual(classify(clean)["verdict"], "VERIFIED")
        for amendment in clean["amendments"]:
            case = deepcopy(clean)
            case["amendments"][amendment] = True
            self.assertEqual(classify(case)["verdict"], "AMENDED")
        for metric in ("area_slope", "ir_slope", "regge", "smooth_ews", "fixed_rank_slope"):
            case = deepcopy(clean)
            case["metrics"][metric] = 0
            self.assertEqual(classify(case)["verdict"], "REFUTED")
        clean["regulators"] = False
        self.assertEqual(classify(clean)["verdict"], "REFUTED")

    def test_hostile_types(self):
        for section in ("counts", "budget", "amendments", "metrics"):
            for key in fixture()[section]:
                with self.subTest(section=section, key=key):
                    missing = fixture()
                    del missing[section][key]
                    with self.assertRaises(ValueError):
                        classify(missing)
                    forged = fixture()
                    original = forged[section][key]
                    forged[section][key] = int(original) if type(original) is bool else True
                    with self.assertRaises(ValueError):
                        classify(forged)

    def test_hostile_json(self):
        for payload in ('{"a":1,"a":2}', '{"a":NaN}', '{"a":Infinity}',
                        '{"a":-Infinity}', r'{"a":0,"\u0061":1}'):
            with self.subTest(payload=payload), self.assertRaises(ValueError):
                strict_json(payload)
