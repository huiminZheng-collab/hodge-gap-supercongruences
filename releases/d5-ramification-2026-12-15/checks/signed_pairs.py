"""A finite certificate for the degree-sixteen intersection.

Use Python 3.10 or newer. Only the standard library is used. The script
also works under python -O. No external files are read or written.
Permutations act on the right. The letter i stands for inverse x.
"""
from collections import defaultdict
from itertools import product
from math import gcd


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bits(x):
    """Indices of the set bits, in increasing order."""
    while x:
        v = x & -x
        yield v.bit_length() - 1
        x -= v


def parity(x):
    return x.bit_count() % 2


def reduce_bin(x, basis):
    while x:
        i = x.bit_length() - 1
        if i not in basis:
            break
        x ^= basis[i]
    return x


def add_bin(x, basis):
    r = reduce_bin(x, basis)
    if r:
        basis[r.bit_length()-1] = r


def perm(u, v):
    return tuple(v[i] for i in u)


def sylow(n):
    if n == 1:
        return [(0,)]
    m = n//2
    prev = sylow(m)
    return [tuple(x+m*e for x in a) + tuple(x+m*(1-e) for x in b)
            for a, b, e in product(prev, prev, (0, 1))]


def actions():
    """A list of transitive right actions on eight points."""
    sy = sylow(8)
    seen = set()
    for x, s in product(sy, sy):
        if perm(s, s) != sy[0]:
            continue
        codes = []
        for root in range(8):
            vertices, code = [root], []
            for u in vertices:
                for v in (x[u], s[u]):
                    if v not in vertices:
                        vertices.append(v)
                    code.append(vertices.index(v))
            if len(vertices) < 8:
                break
            codes.append(tuple(code))
        if codes and min(codes) not in seen:
            seen.add(min(codes))
            yield x, s


def group(acts):
    """Breadth-first enumeration of the image in the product."""
    one = (tuple(range(8)),)*len(acts)
    elements, lookup = [one], {one: 0}
    x, s = [], []
    for u in elements:
        for j, table in enumerate((x, s)):
            v = tuple(perm(a, pair[j]) for a, pair in zip(u, acts))
            if v not in lookup:
                lookup[v] = len(elements)
                elements.append(v)
            table.append(lookup[v])
    check(len(elements) == 256, "product order")
    return x, s


def rank_mod(rows, p=65537):
    basis = {}
    for r in rows:
        v = [u % p for u in r]
        for j, c in enumerate(v):
            if c == 0:
                continue
            if j not in basis:
                a = pow(c, -1, p)
                basis[j] = [(a*z) % p for z in v]
                break
            w = basis[j]
            for k in range(j, len(v)):
                v[k] = (v[k] - c*w[k]) % p
    return len(basis)


def transfer(x, s):
    """Ten subgroups and their conjugates suffice."""
    gens = ((132, 134, 136), (11, 30, 37), (13, 15), (11, 17, 79, 150),
            (22, 40, 50), (22, 38, 41), (11, 17, 40, 59), (30, 50, 117),
            (59, 66, 68, 92), (30, 37, 50))
    n = len(x)
    mul = []
    for i in range(n):
        row = [i]
        for j in range(n):
            for gen in (x, s):
                if gen[j] == len(row):
                    row.append(gen[row[j]])
                check(row[gen[j]] == gen[row[j]], "right multiplication")
        mul.append(row)
    inv = [r.index(0) for r in mul]

    sums = [0]*n
    circles = set()
    for family in gens:
        h = [0]
        for i in h:
            for g in family:
                u = mul[i][g]
                if u not in h:
                    h.append(u)
        check(len(h) == 16, "index-sixteen subgroup")
        for g in range(n):
            circles.add(frozenset(mul[mul[g][j]][inv[g]] for j in h))
    for h in circles:
        for j in h:
            sums[j] += 1

    classes = []
    remaining = set(range(n))
    while remaining:
        j = min(remaining)
        c = {mul[mul[g][j]][inv[g]] for g in range(n)}
        check(len({sums[k] for k in c}) == 1, "central element")
        classes.append(sorted(c))
        remaining -= c
    matrix = [[sum(sums[mul[inv[a[0]]][j]] for j in b)
               for b in classes] for a in classes]
    check(rank_mod(matrix) == len(classes) == 46, "transfer invertibility")
    print("TRANSFER", len(circles), "subgroups, rank 46 on 46 conjugacy classes")


def inverse(word):
    return word[::-1].translate(str.maketrans("xi", "ix"))


def tree(x, s):
    """First take every two-point s-edge, then complete a spanning tree."""
    order, reps, edges = [], {}, set()

    def attach(i, w):
        order.append(i)
        reps[i] = w
        if i != s[i]:
            order.append(s[i])
            reps[s[i]] = w+"s"

    attach(0, "")
    for i in order:
        if x[i] not in reps:
            edges.add(i)
            attach(x[i], reps[i]+"x")
    check(len(order) == len(x), "connectivity")
    return reps, edges


def schreier(x, s):
    reps, edges = tree(x, s)
    words = [reps[i]+"x"+inverse(reps[x[i]]) for i in range(256) if i not in edges]
    check(len(words) == 129, "Schreier rank")
    return words



def probes(acts, words):
    """Signed x-edge counts on the loops defined by the Schreier words."""
    data = defaultdict(set)
    counts = 0
    for x, s in acts:
        _, edges = tree(x, s)
        slots = [("x", i) for i in range(8) if i not in edges]
        slots.extend(("s", i) for i in range(8) if i == s[i])
        labels = {a: 1 << i for i, a in enumerate(slots)}
        xs = [labels.get(("x", i), 0) for i in range(8)]
        ss = [labels.get(("s", i), 0) for i in range(8)]
        for start in range(8):
            flips, steps = [], [[] for _ in range(8)]
            for j, w in enumerate(words):
                i, mask = start, 0
                for g in w:
                    if g == "s":
                        mask ^= ss[i]
                        i = s[i]
                    elif g == "x":
                        steps[i].append((j, mask, 1))
                        mask ^= xs[i]
                        i = x[i]
                    else:
                        i = x.index(i)
                        mask ^= xs[i]
                        steps[i].append((j, mask, -1))
                check(i == start, "word in the permutation kernel")
                flips.append(mask)
            for choice in range(1, 1 << len(slots)):
                tau = sum(parity(choice & mask) << j for j, mask in enumerate(flips))
                if not tau:
                    continue
                counts += 1
                for edge in steps:
                    row = [0]*len(words)
                    for j, mask, direction in edge:
                        row[j] += -direction if parity(choice & mask) else direction
                    leading = next((a for a in row if a), 0)
                    if leading:
                        data[tau].add(tuple(row) if leading > 0 else tuple(-a for a in row))
    print("PROBES", counts, "marked covers,", len(data),
          "characters,", sum(map(len, data.values())), "rows")
    check(len(data) == 277, "nonzero characters")
    return data


def coordinates(data, words):
    """Replace P's basis by a_i and b_k. Each b_k kills all the signs."""
    basis = {}
    for tau in data:
        add_bin(tau, basis)
    pivots = sorted(basis)
    check(len(pivots) == 15, "rank of sign constraints")
    for i in pivots:
        for j in pivots:
            if j > i and (basis[j] >> i) & 1:
                basis[j] ^= basis[i]
    rest = [i for i in range(len(words)) if i not in basis]
    corr = [[l for l, j in enumerate(pivots) if (basis[j] >> i) & 1] for i in rest]
    awords = [words[i] for i in pivots]
    bwords = [words[k] + "".join(inverse(awords[j]) for j in choices)
              for k, choices in zip(rest, corr)]
    reduced = {}
    for tau, rows in data.items():
        t = sum(((tau >> j) & 1) << i for i, j in enumerate(pivots))
        rem = tau
        for j in bits(t):
            rem ^= basis[pivots[j]]
        check(rem == 0 and t not in reduced, "sign decomposition")
        reduced[t] = rows
    return reduced, pivots, rest, corr, awords, bwords


def primitive_rows(rows):
    """Retain integral rational combinations with odd echelon pivots."""
    basis = {}
    for raw in sorted(rows):
        row = raw
        for j, b in basis.items():
            if row[j]:
                u, v = b[j], row[j]
                row = tuple(u*x-v*y for x, y in zip(row, b))
        g = gcd(*row)
        if not g:
            continue
        row = tuple(x//g for x in row)
        j = min((j for j, x in enumerate(row) if x & 1), key=lambda j: abs(row[j]))
        basis[j] = row
    return basis.values()


def cocycle_rows(reduced, pivots, rest, corr):
    """Change basis. An entry on b_k needs the sign on the remaining suffix."""
    for t, rows in reduced.items():
        changes = []
        for choices in corr:
            sign, coeffs = -1, []
            for j in reversed(choices):
                coeffs.append((pivots[j], sign))
                if (t >> j) & 1:
                    sign = -sign
            changes.append(coeffs)
        for row in primitive_rows(rows):
            a = sum((row[k] & 1) << j for j, k in enumerate(pivots))
            b0 = b1 = 0
            for j, (k, coeffs) in enumerate(zip(rest, changes)):
                v = row[k] + sum(s*row[i] for i, s in coeffs)
                b0 |= (v & 1) << j
                b1 |= ((v >> 1) & 1) << j
            yield t, a, b0, b1



def wedge(t, a, mask=1, step=1):
    """Antisymmetrized coefficients in characteristic two."""
    row = 0
    for i in bits(t):
        for j in bits(a):
            if i != j:
                u, v = max(i, j), min(i, j)
                row ^= mask << (step*(u*(u-1)//2 + v))
    return row


def tensor(t, b):
    return sum(b << (114*i) for i in bits(t))


def equations(rows):
    # The first 105 columns are the lower bits of the (a_i,a_j) counts.
    # The next 1710 are the lower bits for the mixed (a_i,b_k) pairs.
    first = {}
    even = defaultdict(dict)
    extra = []
    size = 0
    for t, a, b, c in rows:
        size += 1
        add_bin(wedge(t, a) ^ (tensor(t, b) << 105), first)
        # Add rows with this same t until all b_k entries are even.
        current = even[t]
        while b:
            k = b.bit_length()-1
            if k not in current:
                current[k] = (a, b, c)
                break
            r, u, v = current[k]
            a ^= r
            c ^= v ^ (b & u)
            b ^= u
        if not b:
            extra.append((t, a, c))
    for i in range(105):
        check(reduce_bin(1 << i, first) == 0, "even a-pair totals")
    print("FIRST", size, "equations, rank", len(first), "all 105 a-pair totals even")

    # The first 16*105 columns now carry half the a-pair totals and
    # 15 bits of conjugator data per pair. The final columns are unchanged.
    second = {}
    for row in first.values():
        add_bin((row >> 105) << 1680, second)
    for t, a, c in extra:
        add_bin(wedge(t, a, 1+2*t, 16) ^ (tensor(t, c) << 1680), second)
    print("SECOND", len(extra), "additional equations, combined rank", len(second))
    return second


def test_projection(a, b, basis):
    # Three coordinates of one half of the quaternion commutator exponent.
    for i in range(3):
        for j in range(i):
            row = wedge(a[i], a[j], 1, 16)
            row ^= (tensor(a[i], b[j]) ^ tensor(a[j], b[i])) << 1680
            check(reduce_bin(row, basis) == 0, ("undetected projection", i, j))


ONE = (1, 0, 0, 0)
M = 128


def mult(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return ((a*e-b*f-c*g-d*h) % M, (a*f+b*e+c*h-d*g) % M,
            (a*g-b*h+c*e+d*f) % M, (a*h+b*g-c*f+d*e) % M)


def conjugate(q):
    a, b, c, d = q
    return a, -b, -c, -d


def powers(q, n):
    row = [ONE]
    for _ in range(n-1):
        row.append(mult(row[-1], q))
    check(mult(row[-1], q) == ONE, "order modulo 128")
    return row


def quaternions(d, w, awords, bwords):
    t = 2*pow(5, -1, M) % M
    x, y = (t, d+1, d-1, w), (t, d-1, d+1, -w)
    h, hstar = mult(x, y), mult(y, x)
    z0 = mult(mult(mult(h, h), h), conjugate(hstar))

    def square(q):
        return mult(q, q)

    generators = (square(square(square(x))), square(square(h)), square(z0))
    u, v, z = generators
    check(all(mult(a, b) == mult(b, a) for a, b in product(generators, repeat=2)),
          "abelian image modulo 128")
    for a, depth, allowed in zip(generators, (4, 3, 5),
                                  (("001",), ("110",), ("011", "101"))):
        check(all(b % (1 << depth) == 0 for b in a[1:]), "pure vector depth")
        check("".join(str((b >> depth) & 1) for b in a[1:]) in allowed, "initial vector")
    table = {}
    for i, r in enumerate(powers(u, 8)):
        for j, q in enumerate(powers(v, 16)):
            for k, a in enumerate(powers(z, 4)):
                table[mult(mult(r, q), a)] = (i, j, k)
    check(len(table) == 512, "coordinate bijection")

    def indices(word):
        sign = 0
        q = ONE
        for c in word:
            if c == "s":
                sign ^= 1
            else:
                r = y if sign else x
                q = mult(q, r if c == "x" else conjugate(r))
        check(not sign and q in table, "Schreier image in N8")
        return table[q]

    def masks(words, shift):
        rows = list(map(indices, words))
        check(all(x % (1 << shift) == 0 for row in rows for x in row),
              "b-word image in N16")
        return tuple(sum(((row[j] >> shift) & 1) << i for i, row in enumerate(rows))
                     for j in range(3))
    return masks(awords, 0), masks(bwords, 1)


def main():
    acts = list(actions())
    check(len(acts) == 36, "eight-point action list")
    x, s = group(acts)
    transfer(x, s)
    words = schreier(x, s)
    data = probes(acts, words)
    reduced, pivots, rest, corr, aw, bw = coordinates(data, words)
    basis = equations(cocycle_rows(reduced, pivots, rest, corr))
    cases = 0
    found = set()
    for d, w in product(range(1, M, 2), repeat=2):
        if (25*(2*d*d+2+w*w)-21) % (2*M):
            continue
        a, b = quaternions(d, w, aw, bw)
        test_projection(a, b, basis)
        found.add((a, b))
        cases += 1
    check(cases == 128, "dyadic parameters")
    print("ALL_PARAMETERS", cases, "coordinate patterns", len(found))
    print("SIGNED_PAIRS_OK all three projected rows vanish, degree", 2**28)


if __name__ == "__main__":
    main()
