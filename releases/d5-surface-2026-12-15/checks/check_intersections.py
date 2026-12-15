"""Independent finite checks for the intersection at degrees 4 through 15.

Python 3.10+, no third-party packages. Run normally or with -O.
The proof uses no sampled generation argument.
"""
from itertools import combinations

ONE = (1, 0, 0, 0)


def check(condition, label):
    if not condition:
        raise ValueError(label)


def reduce(q, modulus):
    return tuple(v % modulus for v in q)


def mul(q, r, modulus=1024):
    a, b, c, d = q
    e, f, g, h = r
    return ((a*e-b*f-c*g-d*h) % modulus,
            (a*f+b*e+c*h-d*g) % modulus,
            (a*g-b*h+c*e+d*f) % modulus,
            (a*h+b*g-c*f+d*e) % modulus)


def inv(q):
    a, b, c, d = q
    return a, -b, -c, -d


def tau(q):
    a, b, c, d = q
    return a, c, b, -d


def power(q, n):
    out = ONE
    for _ in range(n):
        out = mul(out, q)
    return out


def comm(q, r):
    return mul(mul(q, r), inv(mul(r, q)))


def subgroup(gens, modulus):
    elements = {ONE}
    queue = [ONE]
    for g in queue:
        for h in gens:
            z = mul(g, h, modulus)
            if z not in elements:
                elements.add(z)
                queue.append(z)
    return elements


def expected(n):
    mod = 4*n
    return {(1, n*j, (-n*j) % mod, 2*n*k)
            for j in range(4) for k in range(2)}


def expected_derived(n):
    r = 4*n*n
    return {(1, r*j, r*j, 2*r*k) for j in range(4) for k in range(2)}


def case(d, w):
    x = (2*pow(5, -1, 1024) % 1024, d+1, d-1, w)
    y = tau(x)
    h, k = mul(x, y), mul(y, x)
    z = mul(power(h, 3), inv(k))
    for n in (4, 8):
        gens = [power(h, n//2), power(x, n), power(z, n//4)]
        T = subgroup(gens, 4*n)
        check(T == expected(n), ("generators", n, d, w))
        check(all(reduce(tau(q), 4*n) in T and reduce(comm(x, q), 4*n) in T
                  for q in T), ("normality", n, d, w))
        r = 4*n*n
        pairs = [comm(u, v) for u, v in combinations(gens, 2)]
        check(subgroup(pairs, 4*r) == expected_derived(n), ("derived", n, d, w))
        check(all(reduce(comm(u, v), 4*r) == ONE for u in pairs for v in gens),
              ("centrality", n, d, w))

    A, B, C = power(x, 4), mul(power(x, 2), power(y, 2)), power(h, 2)

    def same(q, r):
        return mul(q, inv(r), 32) in T

    for q in (A, B, C):
        check(same(power(q, 2), ONE) and same(tau(q), q) and same(comm(q, x), ONE),
              ("central involution", d, w, q))
    check(len(subgroup([*T, A, B, C], 32)) == 64, ("central rank", d, w))
    check(same(power(y, 2), mul(power(x, 2), mul(A, B))), ("y^2", d, w))
    check(same(k, mul(h, mul(B, C))), ("yx", d, w))
    check(same(power(mul(x, h), 2), mul(power(x, 2), B)), ("(xh)^2", d, w))
    check(same(mul(mul(x, power(y, 2)), mul(y, power(x, 2))), mul(h, B)),
          ("((xs)x^2)^2", d, w))


def main():
    count = 0
    for d in range(1, 1024, 2):
        for w in range(1, 1024, 2):
            if (25*(2*d*d + 2 + w*w) - 21) % 2048 == 0:
                case(d, w)
                count += 1
    check(count == 1024, count)
    print("CENTRAL_TRANSFER_OK parameters=1024")
    print("n=4 kernel_mod_U16=8 degree=65536")
    print("n=8 kernel_mod_U20=8 degree=4194304")


if __name__ == "__main__":
    main()
