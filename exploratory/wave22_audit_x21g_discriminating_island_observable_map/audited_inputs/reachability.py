"""The same gate for synthetic systems and scientific outputs."""
from fractions import Fraction as Q


def gate(*, retains_contact, summable, outside, inside, stable, continuum,
         scope, obstruction=False):
    if retains_contact and summable and outside and inside and stable and continuum and scope:
        return "PASS"
    if retains_contact and summable and outside and inside:
        return "PARTIAL"
    if obstruction and not (retains_contact and summable):
        return "STOP"
    return "OPEN"


def synthetic(contact):
    # One unit-capped aggregate ray on x in [1,2]. Rows are constant and
    # only J=0 is supported. Unit density realizes the cap; no tail.
    source, center, named_control, support = Q(1, 2), Q(0), Q(-1, 8), Q(1)
    center_target = source + contact * center
    control_target = source + contact * named_control
    outside = -control_target > 0
    return gate(retains_contact=bool(contact), summable=True, outside=outside,
                inside=0 <= center_target <= support, stable=outside,
                continuum=True, scope=True, obstruction=not contact)


if __name__ == "__main__":
    assert synthetic(Q(8)) == "PASS"
    assert synthetic(Q(0)) == "STOP"
    print("contact retained: PASS; contact cancelled: STOP")
