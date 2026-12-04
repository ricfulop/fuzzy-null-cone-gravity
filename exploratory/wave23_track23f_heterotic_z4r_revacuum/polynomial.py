"""Finite-degree gauge singlets and their restricted derivatives."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

from model import ORBIT


def add(a, b):
    return (tuple(x + y for x, y in zip(a[0], b[0])), a[1] ^ b[1],
            tuple((x + y) % 4 for x, y in zip(a[2], b[2])))


IDENTITY = ((0,) * 16, 0, (0, 0, 0))


def allows(names, fields):
    shift = 0
    options = {0}
    for name in names:
        f = fields[name]
        shift ^= f['loc']
        flip = ORBIT[f['twist']]
        if flip:
            options |= {p ^ flip for p in options}
    return shift in options


def catalog(fields, cut=6, accept=lambda names: True):
    """Meet in the middle on integer charges; split the sorted word uniquely."""
    names = tuple(sorted(fields))
    keys = {n: (fields[n]['gauge'], fields[n]['twist'], fields[n]['r']) for n in names}
    index = [{IDENTITY: [()]}]
    for degree in range(1, (cut+1)//2 + 1):
        group = defaultdict(list)
        for word in combinations_with_replacement(names, degree):
            g = IDENTITY
            for name in word:
                g = add(g, keys[name])
            group[g].append(word)
        index.append(group)
    for degree in range(1, cut + 1):
        left, right = index[degree//2], index[(degree+1)//2]
        for (q, twist, r), words in left.items():
            target = (tuple(-x for x in q), twist, tuple((2-x) % 4 for x in r))
            for a in words:
                for b in right.get(target, ()):
                    if a and a[-1] > b[0]:
                        continue
                    term = a + b
                    if accept(term) and allows(term, fields):
                        yield term


def parity(seq):
    return (-1) ** sum(a > b for i, a in enumerate(seq) for b in seq[i+1:])


@cache
def epsilon(size):
    return [(p, parity(p)) for p in permutations(range(size))]


def partitions(indices, size):
    if not indices:
        yield ()
        return
    first, *tail = indices
    for others in combinations(tail, size - 1):
        rest = tuple(x for x in tail if x not in others)
        for partition in partitions(rest, size):
            yield ((first, *others), *partition)


@cache
def pairings(reps, fundamental):
    positive = tuple(i for i, a in enumerate(reps) if a == fundamental)
    if fundamental == 2:
        return tuple(((), blocks) for blocks in partitions(positive, 2))
    negative = tuple(i for i, a in enumerate(reps) if a == -fundamental)
    if len(positive) > len(negative):
        # The choice of paired indices is part of the contraction basis.
        longer, shorter, flip = positive, negative, False
    else:
        longer, shorter, flip = negative, positive, True
    choices = []
    for matched in permutations(longer, len(shorter)):
        rest = tuple(i for i in longer if i not in matched)
        for blocks in partitions(rest, 3):
            pairs = tuple(zip(shorter, matched)) if flip else tuple(zip(matched, shorter))
            choices.append((pairs, blocks))
    return tuple(choices)


def factor_terms(contraction, size):
    pairs, epsilons = contraction
    for chosen in product(product(range(size), repeat=len(pairs)),
                          product(epsilon(size), repeat=len(epsilons))):
        deltas, signs = chosen
        axes = {i: c for indices, c in zip(pairs, deltas) for i in indices}
        sign = 1
        for indices, (p, s) in zip(epsilons, signs):
            sign *= s
            axes.update(zip(indices, p))
        yield axes, sign


def tensor_polynomials(names, fields):
    """Span invariants by delta and epsilon tensors, imposing boson symmetrization."""
    sizes = (3, 2, 3, 2, 2)
    reps = tuple(zip(*(fields[n]['reps'] for n in names)))
    contractions = [pairings(r, d) for r, d in zip(reps, sizes)]
    unique = set()
    for factors in product(*contractions):
        poly = Counter()
        for columns in product(*(factor_terms(c, d) for c,d in zip(factors, sizes))):
            key = tuple(sorted((n, tuple(axes.get(i, 0) for axes, _ in columns))
                               for i,n in enumerate(names)))
            poly[key] += prod(sign for _,sign in columns)
        cleaned = tuple(sorted((term, v) for term,v in poly.items() if v))
        if cleaned and cleaned[0][1] < 0:
            cleaned = tuple((key,-v) for key,v in cleaned)
        if cleaned and cleaned not in unique:
            unique.add(cleaned)
            yield cleaned


def patch(spec):
    """Map the marked hidden weight labels to the fundamental tensor axes."""
    names = {}
    for n, indices in spec['vev_components'].items():
        factor = 2 if n.startswith('x') else 4 if n.startswith('y') else None
        for k in indices:
            component = tuple(k-1 if j == factor else 0 for j in range(5))
            names[n, component] = 1
    return names


def mass_words(catalogue, fields, all_vevs, row_labels, col_labels):
    """Terms contributing to Hessian entries, with the visible contraction factored out."""
    targets = {tuple(sorted((a,b))) for a in row_labels for b in col_labels}
    contributions = defaultdict(list)
    for term in catalogue:
        off = tuple(n for n in term if n not in all_vevs)
        if off not in targets:
            continue
        background = tuple(n for n in term if n in all_vevs)
        for poly in tensor_polynomials(background, fields):
            contributions[off].append((len(term), poly, term))
    return contributions


def evaluate(poly, point, p=None):
    result = sum(c*prod(point.get(k, 0) for k in mon) for mon,c in poly)
    return result if p is None else result % p


def matcher(pattern):
    """A support upper bound for the rank and a matching attaining it generically."""
    matching = {}

    def extend(i, seen):
        for j, flag in enumerate(pattern[i]):
            if flag and j not in seen:
                seen.add(j)
                if j not in matching or extend(matching[j], seen):
                    matching[j] = i
                    return True
        return False

    for i in range(len(pattern)):
        extend(i, set())
    return sorted((i,j) for j,i in matching.items())


def rank_mod(rows, p):
    rows = [[v % p for v in row] for row in rows]
    rank = 0
    for j in range(len(rows[0]) if rows else 0):
        pivot = next((k for k in range(rank,len(rows)) if rows[k][j]), None)
        if pivot is None:
            continue
        rows[rank],rows[pivot] = rows[pivot],rows[rank]
        base = rows[rank]
        inverse = pow(base[j], -1, p)
        for k in range(rank+1,len(rows)):
            coefficient = rows[k][j]*inverse % p
            rows[k] = [(a-coefficient*b) % p for a,b in zip(rows[k],base)]
        rank += 1
    return rank


def controls_catalog(fields, point, rows, cols, max_dressing):
    """Targeted enumeration for legacy control with at most six insertions."""
    names = sorted({n for n,_ in point})
    keys = {n: (f['gauge'], f['twist'], f['r']) for n,f in fields.items()}
    partials = []
    for d in range((max_dressing+1)//2+1):
        bucket = defaultdict(list)
        for word in combinations_with_replacement(names,d):
            g = IDENTITY
            for n in word:
                g = add(g, keys[n])
            bucket[g].append(word)
        partials.append(bucket)
    entries = {}
    for r,c in product(rows,cols):
        ext = add(keys[r], keys[c])
        found = []
        for d in range(max_dressing+1):
            for left, words in partials[d//2].items():
                q, t, h = add(ext,left)
                target = tuple(-x for x in q), t, tuple((2-x)%4 for x in h)
                for a,b in product(words, partials[(d+1)//2].get(target, ())):
                    if a and a[-1] > b[0]:
                        continue
                    word = a+b
                    if allows((r,c,*word),fields) and any(
                        any(all(k in point for k in mon) for mon,_ in poly)
                        for poly in tensor_polynomials(word,fields)
                    ):
                        found.append((d+2,word))
            if found:
                break
        entries[r,c] = found
    return entries
