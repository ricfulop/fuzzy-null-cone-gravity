"""Generate an audit-owned coefficient table (same JSON layout as 18A's geometry files)
for a member of the Sage 410 (D4,D6) family tuned so that a toric stratum V(face)
lies in Y: random nonzero integers on every anticanonical monomial, with the
monomials that do not vanish on V(face) switched off.

    python3 tune.py e1,u1,y 18   ->  tuned_410_4_6_e1_u1_y.json
"""
import json
import sys
from pathlib import Path
from random import Random

from fivefold import B_EXC, B_FIBER, Model

HERE = Path(__file__).resolve().parent


def main(face, seed):
    face = face.split(",")
    m = Model(4, 6, 410)
    sec = m.coefficient_sections()
    rng = Random(seed)
    fib = dict(zip(("x", "t", "y", "s"), range(4)))
    coeffs, off = {}, 0
    for i, mons in sorted(sec.items()):
        rows = []
        for base in mons:
            e = {n: 0 for n in m.fan.names}
            for j, a in enumerate(base):
                for n in m.pull[j]:
                    e[n] += a
            for n, k in fib.items():
                e[n] += B_FIBER[i][k]
            for n, k in B_EXC[i].items():
                e[n] += k
            if sum(e[n] for n in face) == 0:
                off += 1
                continue
            c = 0
            while c == 0:
                c = rng.randint(-60, 60)
            rows.append([list(base), c])
        coeffs[str(i)] = rows
    data = {"index": 410, "W2_W3": [4, 6], "tuned_face": face, "seed": seed, "switched_off": off,
            "rays": {n: list(v) for n, v in m.fan.rays.items()}, "cones": [sorted(c) for c in m.fan.cones],
            "coefficients": coeffs}
    out = HERE / f"tuned_410_4_6_{'_'.join(face)}.json"
    out.write_text(json.dumps(data, indent=1, allow_nan=False, sort_keys=True) + "\n")
    print(out.name, "switched off", off)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
