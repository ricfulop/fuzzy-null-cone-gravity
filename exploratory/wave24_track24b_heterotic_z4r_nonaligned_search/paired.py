"""Joint fixed slots of two phased gauge elements on a pointwise column span."""
from itertools import product
from functools import cache


@cache
def factor_intersections(size, allowed):
    choices = [tuple(sorted(x)) + (None,) for x in allowed]
    result = []
    for eigen in product(*choices):
        missing = eigen.count(None)
        if missing == 0 and sum(eigen) % 1:
            continue
        if missing == 1:
            j = eigen.index(None)
            forced = -sum(x for x in eigen if x is not None) % 1
            if forced in allowed[j]:
                continue
        result.append(eigen)
    return result


def joint_spaces(model, first_support, second_profile):
    phases = dict(zip(model.candidates, second_profile))
    singles = {n: s for n, s in first_support.items() if n not in model.block and phases[n] == 0}
    hidden = []
    for prefix, size in model.blocks:
        fields = {n: -sign * phases[n] % 1 for n, (tag, sign) in model.block.items()
                  if tag == prefix and n in first_support}
        allowed = tuple(frozenset(e for n, e in fields.items() if j in first_support[n])
                        for j in range(size))
        options = []
        for phases_by_slot in factor_intersections(size, allowed):
            scope = {n: tuple(j for j in first_support[n] if phases_by_slot[j] == phase)
                     for n, phase in fields.items()}
            options.append({n: x for n, x in scope.items() if x})
        hidden.append(options)
    for bundle in product(*hidden):
        yield singles | bundle[0] | bundle[1] | bundle[2]
