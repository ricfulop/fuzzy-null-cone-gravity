"""GGSO tests and direct light-cone Fock projection at mass squared <= 0."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement

from inputs import BASIS, FERMIONS, GAUGE, LEFT, RIGHT, NAMES, PHASES, PSI, symmetric, gauge

INDEX = {name: 1 << k for k, name in enumerate(FERMIONS)}
LEFT_MASK = sum(INDEX[f] for f in LEFT)
RIGHT_MASK = sum(INDEX[f] for f in RIGHT)
PSI_MASK = INDEX["p1"]
BENCHMARK = ("-+", "++")


def parity(x):
    return x.bit_count() % 2


def dot2(a, b):
    overlap = a & b
    return (overlap & LEFT_MASK).bit_count() - (overlap & RIGHT_MASK).bit_count()


def bit_sum(vectors):
    result = 0
    for vector in vectors:
        result ^= vector
    return result


class Model:
    def __init__(self, basis, phases, names):
        self.names = tuple(names)
        self.basis_sets = basis
        self.basis = tuple(sum(INDEX[f] for f in vector) for vector in basis)
        self.phases = tuple(phases)
        self.size = 1 << len(self.basis)
        self.sectors = tuple(bit_sum(v for k, v in enumerate(self.basis) if a >> k & 1)
                             for a in range(self.size))
        self.spin = tuple(-1 if a & PSI_MASK else 1 for a in self.sectors)
        self.signatures = {f: sum(1 << k for k, v in enumerate(self.basis_sets) if f in v) for f in FERMIONS}

    def validate_basis(self):
        """Appendix A with twice the signed dot, quadruples including repeats."""
        errors = []
        n = len(self.basis)
        if self.basis[0] != LEFT_MASK | RIGHT_MASK or len(set(self.sectors)) != self.size:
            errors.append("identity or independence")
        for i, v in enumerate(self.basis):
            if dot2(v, v) % 8:
                errors.append(f"self:{i}")
            if ("p1" in self.basis_sets[i]) != ("p2" in self.basis_sets[i]):
                errors.append(f"light-cone:{i}")
            for j in range(1, 7):
                if sum(f in self.basis_sets[i] for f in ("p1", f"c{j}", f"y{j}", f"w{j}")) % 2:
                    errors.append(f"supercurrent:{i},{j}")
        for i, j in combinations(range(n), 2):
            if dot2(self.basis[i], self.basis[j]) % 4:
                errors.append(f"pair:{i},{j}")
        for i, j, k, l in combinations_with_replacement(range(n), 4):
            if parity(self.basis[i] & self.basis[j] & self.basis[k] & self.basis[l]):
                errors.append(f"four-overlap:{i},{j},{k},{l}")
        return errors

    def validate_input(self):
        errors = self.validate_basis()
        n = len(self.basis)
        if len(self.phases) != n or any(len(row) != n or set(row) - {"+", "-"} for row in self.phases):
            return errors + ["phase-domain"]
        for i, v in enumerate(self.basis):
            same = (dot2(v, v) // 8) % 2
            if (self.phases[i][i] == self.phases[i][0]) != bool(same):
                errors.append(f"diagonal:{i}")
        for i, j in combinations(range(n), 2):
            expect_same = (dot2(self.basis[i], self.basis[j]) // 4) % 2 == 0
            if (self.phases[i][j] == self.phases[j][i]) != expect_same:
                errors.append(f"reciprocity:{i},{j}")
        return errors

    @cache
    def row(self, a):
        """Mask for the character C[a,b]/delta_a from A.5 and A.6."""
        out = 0
        for i, vi in enumerate(self.basis):
            row_i = sum(1 << k for k, x in enumerate(self.phases[i]) if x == "-")
            exponent = (self.spin[1 << i] < 0) + parity(a & (row_i ^ ((self.size - 1) if self.spin[1 << i] < 0 else 0)))
            exponent += dot2(self.sectors[a], vi) // 4 + (self.spin[a] < 0)
            out |= (exponent % 2) << i
        return out

    def phase(self, a, b):
        return self.spin[a] * (-1 if parity(self.row(a) & b) else 1)

    def validate_extension(self):
        errors = []
        for a, va in enumerate(self.sectors):
            row_a = self.row(a)
            if parity(row_a & (a ^ 1)) != ((dot2(va, va) + dot2(self.basis[0], self.basis[0])) // 8) % 2:
                errors.append(("T", a))
            for b in range(a):
                vb = self.sectors[b]
                ab = dot2(va, vb)
                if ab % 4 or self.phase(a, b) * self.phase(b, a) != (-1 if ab // 4 % 2 else 1):
                    errors.append(("S", a, b))
        return errors

    def label(self, a):
        return "+".join(n for k, n in enumerate(self.names) if a >> k & 1) or "NS"

    def pairs(self, side):
        """Complexify like-signature real pairs on each chirality separately."""
        fixed = [("p", "p1", "p2"), ("c12", "c1", "c2"), ("c34", "c3", "c4"),
                 ("c56", "c5", "c6")] if side == "left" else [(f, f+"a", f+"b") for f in GAUGE]
        pending = (LEFT if side == "left" else RIGHT) - {f for _, a, b in fixed for f in (a, b)}
        groups = defaultdict(list)
        for f in sorted(pending):
            groups[self.signatures[f]].append(f)
        for group in groups.values():
            for a, b in zip(group[::2], group[1::2]):
                fixed.append((a+"_"+b, a, b))
        return fixed, sorted(f for group in groups.values() if len(group) % 2 for f in group[-1:])

    def spectrum(self, max_mass16=0):
        """Emit ungraded projected states as counters of doubled charges.

        A real Ramond Clifford trace vanishes on every nonempty selected
        subset of its periodic coordinates. Inverse character projection
        then gives a uniform multiplicity on the image of the signatures
        of those coordinates. Fermion-oscillator insertions shift that image.
        """
        if self.validate_input():
            raise ValueError(self.validate_input())
        pl, rl = self.pairs("left")
        pr, rr = self.pairs("right")
        left_name = ["helicity"] + [name for name, _, _ in pl]
        right_name = ["helicity"] + [name for name, _, _ in pr]
        spectra = {}
        candidate_tachyons = []
        for a, bitset in enumerate(self.sectors):
            ml = -8 + (bitset & LEFT_MASK).bit_count()
            mr = -16 + (bitset & RIGHT_MASK).bit_count()
            if max(ml, mr) > max_mass16 or (ml - mr) % 8:
                continue
            span = {0}
            periodic = [f for f in rl + rr if bitset & INDEX[f]]
            if len(periodic) % 2:
                raise ValueError("Odd real Clifford dimension")
            for f in periodic:
                span |= {u ^ self.signatures[f] for u in span}
            multiplicity, remainder = divmod(1 << (len(periodic) // 2), len(span))
            if remainder:
                raise ValueError("Nonintegral real Clifford projection")
            row = self.row(a)
            for level in range(max(ml, mr), max_mass16 + 1, 8):
                ls = self.side_states(bitset, pl, rl, level - ml)
                rs = self.side_states(bitset, pr, rr, level - mr)
                survivors = Counter()
                for u, ql in ls:
                    for v in span:
                        for qr in rs.get(u ^ v ^ row, ()):
                            survivors[(ql[0] + ql[1] + qr[0], qr[1:])] += multiplicity
                if level < 0 and ls and rs:
                    blockers = {}
                    annihilator = [b for b in range(1, self.size) if all(not parity(b & v) for v in span)]
                    for u, _ in ls:
                        for v, charges in rs.items():
                            mismatch = u ^ v ^ row
                            first = next((b for b in annihilator if parity(b & mismatch)), 0)
                            label = self.label(first) if first else "survives"
                            blockers[label] = blockers.get(label, 0) + len(charges) * (1 << (len(periodic) // 2))
                    candidate_tachyons.append({"sector": a, "label": self.label(a), "mass_times_16": level,
                                                "states_by_first_blocker": blockers, "survivors": sum(survivors.values())})
                if survivors:
                    spectra[a, level] = survivors
        return right_name[1:], spectra, candidate_tachyons

    def side_states(self, bitset, pairs, reals, cost):
        """List sign syndromes and charges, expanding only at the requested level."""
        vacua = [(0, (0,) * (1 + len(pairs)))]
        modes = [(16, 0, 0, sign, f"X{sign}") for sign in (-2, 2)]
        for j, (_, f, _) in enumerate(pairs, 1):
            periodic = bool(bitset & INDEX[f])
            sig = self.signatures[f]
            if periodic:
                vacua = [(u ^ (sig if q < 0 else 0), charge[:j] + (q,) + charge[j+1:])
                          for u, charge in vacua for q in (-1, 1)]
            modes.extend((16 if periodic else 8, sig, j, sign, f) for sign in (-2, 2))
        for f in reals:
            modes.append((16 if bitset & INDEX[f] else 8, self.signatures[f], 0, 0, f))
        modes = tuple(m for m in modes if m[0] <= cost)
        if cost == 0:
            combinations_at_cost = [()]
        elif cost == 8:
            combinations_at_cost = [(m,) for m in modes if m[0] == 8]
        elif cost == 16:
            combinations_at_cost = [(m,) for m in modes if m[0] == 16]
            combinations_at_cost.extend(combinations((m for m in modes if m[0] == 8), 2))
        else:
            raise ValueError(f"unsupported oscillator budget {cost}")
        states = defaultdict(list)
        for choice in combinations_at_cost:
            shift = bit_sum(m[1] for m in choice)
            increment = [0] * (1 + len(pairs))
            for _, _, j, sign, _ in choice:
                increment[j] += sign
            for base, charge in vacua:
                states[base ^ shift].append(tuple(q + dq for q, dq in zip(charge, increment)))
        # Left chirality has to retain the sign syndrome per individual state.
        if pairs[0][0] == "p":
            return [(s, c) for s, charges in states.items() for c in charges]
        return states


def target():
    return Model(BASIS, PHASES, NAMES)


def benchmark():
    return Model(BASIS[:2], BENCHMARK, NAMES[:2])


def reachability():
    model = benchmark()
    labels, states, tachyons = model.spectrum()
    bosons = sum(n for (a, _), row in states.items() if model.spin[a] > 0 for n in row.values())
    fermions = sum(n for (a, _), row in states.items() if model.spin[a] < 0 for n in row.values())
    roots = {charges for (h, charges), n in states[0, 0].items() if h == 2 and any(charges) and n}
    # Six N=4 graviphotons share the neutral helicity-one weight.
    helicity_one = sum(n for (h, _), n in states[0, 0].items() if h == 2) - 6
    gravitons = states[0, 0][4, (0,) * len(labels)]
    mutant = Model(BASIS[:2], ("--", "++"), NAMES[:2])
    helicities = Counter()
    for row in states.values():
        for (h, _), number in row.items():
            helicities[h] += number
    expected_helicities = {0: 5678, 2: 952, -2: 952, 4: 1, -4: 1,
                           1: 3788, -1: 3788, 3: 4, -3: 4}
    status = ("PASS" if (bosons, fermions, helicity_one, len(roots), gravitons, len(labels))
              == (7584, 7584, 946, 924, 1, 22)
              and not any(row["survivors"] for row in tachyons)
              and helicities == expected_helicities
              and not model.validate_input() and not model.validate_extension() else "FAIL")
    errors = mutant.validate_input()
    assert status == "PASS" and errors == ["reciprocity:0,1"], (status, errors)
    return {"published_model": "4D N=4 SO(44) {1,S}", "status": status, "bosons": bosons,
            "fermions": fermions, "gauge_vectors_per_helicity": helicity_one, "roots": len(roots),
            "cartan_rank": len(labels), "doubled_helicities": dict(helicities), "negative_control": "FAIL", "negative_witness": errors}


def transcribed_equal():
    return BASIS[6:] == [
        BASIS[5] ^ symmetric("1245"),
        BASIS[5] ^ symmetric("2346"),
        BASIS[5] ^ symmetric("1356") ^ gauge(f="3478"),
    ]


if __name__ == "__main__":
    print(reachability())
    print("Transcription via Eq. 11.4:", transcribed_equal())

