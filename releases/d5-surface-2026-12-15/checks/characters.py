"""Independent computation with the 64 characters of D in R_16.

Decompose the left regular module under D. Project the indicator vectors
of all right cosets of all subgroups of index 16. Each character gives a
16-column matrix. An empty matrix means all projected vectors vanish also
in characteristic zero, by nontriviality on the intersection with D.
Full rank modulo five implies full rank in characteristic zero.
"""
from itertools import product
from collections import Counter
from check_sixteen import check, parameters, quotient, group_table, maximal_subgroups, words


def graphs():
    kernel = {(1, 16*j, -16*j % 64, 32*k) for j in range(4) for k in range(2)}
    seen = set()
    for d, w in parameters(64):
        edges = quotient(words(d, w, 64)[0], kernel)
        if edges not in seen:
            seen.add(edges)
            yield edges


def one_graph(edge):
    table = group_table(edge)
    x, s = edge[0]

    def mul(*args):
        z = 0
        for a in args:
            z = table[z][a]
        return z

    def power(a, n):
        return mul(*([a]*n))

    y = mul(s, x, s)
    h = mul(x, y)
    z = mul(power(h, 3), table[mul(y, x)].index(0))
    gens = power(x, 4), power(h, 2), z
    check(all(power(g, 4) == 0 and mul(g, u) == mul(u, g)
              for g in gens for u in gens), "abelian exponent")
    all_t = list(product(range(4), repeat=3))
    D = {mul(*(power(g, i) for g, i in zip(gens, t))): t for t in all_t}
    check(len(D) == 64, "D")
    full = frozenset(range(1024))
    coset = {}
    for g in sorted(full):
        if g not in coset:
            k = len(coset)//64
            for d in D:
                coset[mul(d, g)] = (d, k)
    check(len(coset) == 1024, "cosets")
    sub = {full}
    for i in range(4):
        sub = {K for G in sub for K in maximal_subgroups(table, G)}
    check(len(sub) == 243 and all(len(B) == 64 for B in sub), "index 16")

    def representatives(B):
        rest = set(full)
        while rest:
            g = min(rest)
            yield g
            rest.difference_update(table[b][g] for b in B)

    def rank(t):
        val = {d: sum(a*b for a, b in zip(v, t)) % 4 for d, v in D.items()}
        weight = {d: pow(2, r, 5) for d, r in val.items()}
        pivots = {}
        for B in sub:
            if any(val[d] for d in B if d in D):
                continue
            for g in representatives(B):
                row = [0]*16
                for b in B:
                    d, k = coset[table[b][g]]
                    row[k] += weight[d]
                for i in range(16):
                    c = row[i] % 5
                    if c and i in pivots:
                        row = [(a-c*b) % 5 for a, b in zip(row, pivots[i])]
                    elif c:
                        pivots[i] = [(a*pow(c, -1, 5)) % 5 for a in row]
                        break
                if len(pivots) == 16:
                    return 16
            check(pivots, "unexplained zero projection")
        return len(pivots)

    ranks = {t: rank(t) for t in all_t}
    check(Counter(ranks.values()) == {0: 32, 16: 32}, "regular ranks")
    check(all(any(a%2 for a in t) for t in all_t if not ranks[t]), "order four")
    return ranks


def main():
    results = [one_graph(g) for g in graphs()]
    check(results and all(r == results[0] for r in results), "different ranks")
    print("REGULAR_OK distinct_tables=%d index16=243 zero=32 full=32" % len(results))
    missing = ["".join(map(str, t)) for t, v in results[0].items() if not v]
    print("MISSING", *missing)
    print("TRANSFER_RANK", 8*len(missing))


if __name__ == "__main__":
    main()
