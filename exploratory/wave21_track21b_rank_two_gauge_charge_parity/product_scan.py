"""Bounded equal-J integral ambient-lattice scan for the I x A survivor."""
from itertools import product
from geometry import base_rows

COLOR_CLASS = (1,2,1)


def candidates():
    # Wsum=3 would force [c1] to vanish and Wsum>=5 violates the volume floor 4/3.
    # Simultaneous base-factor permutations reduce equal and distinct stack degrees.
    for W2 in ((1,2,1),(2,1,1)):
        W3 = COLOR_CLASS
        candidates = []
        for i in range(3):
            candidates.append([
                (alpha,beta) for alpha,beta in product(range(-2,3), repeat=2)
                if all(v[0] >= 0 for v in
                       base_rows("IA",(2,),(W2[i],),(W3[i],),(alpha,),(beta,)).values())
            ])
        for pairs in product(*candidates):
            alpha,beta = tuple(zip(*pairs))
            if sum(alpha) != 4 or (W2==W3 and pairs[0]>pairs[2]):
                continue
            c = base_rows("IA",(2,2,2),W2,W3,alpha,beta)
            if not any(c["c1"][i]*c["c2"][j] for i in range(3) for j in range(3) if i!=j):
                continue
            yield W2,W3,alpha,beta


def two_factor_candidates():
    for volume in (5,6):
        stack_classes = ((1,volume-2),(2,volume-4))
        for W2,W3 in product(stack_classes,repeat=2):
            for alpha,beta in product(product(range(-4,4),repeat=2),repeat=2):
                if 2*alpha[0]+alpha[1] != 2*(8-volume):
                    continue
                c = base_rows("IA",(3,2),W2,W3,alpha,beta)
                if any(min(v)<0 for v in c.values()):
                    continue
                x,y = c["c1"],c["c2"]
                if x[0]*y[0]+x[0]*y[1]+x[1]*y[0]:
                    yield W2,W3,alpha,beta


def sweep():
    from flux import product_lattice
    for cap,cases in (((1,1,1),candidates()),((2,1),two_factor_candidates())):
        for case in cases:
            row = product_lattice(cap,*case)
            yield {"base_cap": cap, "input": case,
                   **{key:row[key] for key in ("matrix_rank","augmented_rank","integer_image_contains_partial_target")},
                   "integral_separator":row.get("integral_separator"),
                   "integral_flux":row.get("integral_flux")}


if __name__ == "__main__":
    from reproduce import encode
    import json
    for row in sweep():
        print(json.dumps(encode(row),allow_nan=False),flush=True)
