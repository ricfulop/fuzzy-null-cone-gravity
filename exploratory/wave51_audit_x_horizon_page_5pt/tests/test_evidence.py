from fractions import Fraction
from pathlib import Path
import sys

import pytest

ROOT=Path(__file__).resolve().parents[1]
REPO=ROOT.parents[1]
sys.path.insert(0,str(ROOT))
from custody import audit_git
from kinematics import momentum,points
from lean_check import check
from singularities import jacobi_projection
from summarize import evaluate,load


def test_rational_kinematics():
    for l,t,_,_ in points(510205,5,4):
        assert momentum(l,t)==[0]*4


@pytest.mark.parametrize("n",range(1,6))
def test_support_and_sign_of_elastic_projection(n):
    assert all(jacobi_projection(n,j)>0 for j in range(4,2*n+3))
    assert all(jacobi_projection(n,j)==0 for j in range(2*n+3,2*n+7))
    assert jacobi_projection(1,4)==Fraction(1)


def test_laurent_double_pole_estimate_quadratic_decrease():
    for row in load(ROOT,"spark_payload")["thresholds"]:
        near=row["laurent"]["1/10000000"]
        far=row["laurent"]["1/100000"]
        for sector in near:
            assert abs(float(near[sector]["double"])/float(far[sector]["double"])) < 1.01e-4


def test_lean_replay():
    assert check()==load(ROOT,"lean")


def test_custody_and_scientific_decision():
    got=audit_git(REPO)
    assert set(got["forbidden_exit_codes"].values())=={1}
    assert evaluate(ROOT,REPO)==load(ROOT,"audit_verdict")


def test_hygiene():
    forbidden="".join(chr(x) for x in (111,114,120)).encode()
    assert not [path for path in ROOT.rglob("*") if path.is_file() and forbidden in path.read_bytes()]
