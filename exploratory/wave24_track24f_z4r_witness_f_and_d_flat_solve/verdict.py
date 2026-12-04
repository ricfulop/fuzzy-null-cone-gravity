"""Frozen grading policy. Every verdict is derived from item grades."""
WITNESS = "F-FLAT-WITNESS"
OBSTRUCTED = "F-OBSTRUCTED"
OPEN = "UNDECIDED"


def draw_pass(grades):
    return all(grades.get(item) == "PASS" for item in
               ("interval", "support", "D", "hypercharge", "doublets", "triplets"))


def variant(grades, required_draws=3):
    successes = sum(draw_pass(draw) for draw in grades["draws"])
    obstruction = all(grades.get(item) == "PASS" for item in ("exact_elimination", "genericity"))
    if successes >= required_draws:
        if obstruction:
            raise ValueError("A generic obstruction and independent certified draws conflict")
        return WITNESS
    return OBSTRUCTED if obstruction else OPEN


def scoring(grades):
    variants = {name: variant(value) for name, value in grades["variants"].items()}
    opened = WITNESS in variants.values()
    obstructed = set(variants.values()) == {OBSTRUCTED}
    next_computation = (
        {"task": "C1 minimum-input preflight for S, T, U and blow-up modes", "local_core_hours": 4}
        if not obstructed else
        {"task": "C1 source-coupling preflight for any proposal to reopen this stratum",
         "local_core_hours": 4}
    )
    return {
        "variants": variants,
        "stage2": (grades["stage2"] if opened else "NOT-TRIGGERED"),
        "recommendation": "PASS" if opened else "KILL-SCOPED" if obstructed else "HOLD",
        "strict_tier_A": ("LEADING-ORDER OPERATOR-LEVEL PASS" if
                          grades["inherited_tier_A"] == "PASS" else "OPEN"),
        "tier_B": grades["tier_B"] if opened else "UNASSESSED AT JOINT POINT",
        "M02": grades["M02"] if opened else "UNASSESSED AT JOINT POINT",
        "next_computation": next_computation,
    }
