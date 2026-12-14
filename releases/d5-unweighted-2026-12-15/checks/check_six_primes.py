"""Check the finite group in the six-prime comparison, Python 3.9+.

Act on a,b,c,d and their negatives as signed permutations of 1,...,4.
The only polynomial arithmetic is in F_p[X] for six small primes.
"""
from itertools import product


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def group():
    # r^2=2, i^2=-1, s^2=1+r, t=i/s. Signs e,f are the actions on r,i.
    # Images of s,t have respective signs h,fh, with a swap if e=-1.
    # Squares of a,b,c,d are -1+s,-1-s,-1+t,-1-t, and abcd=i*r.
    G = {}
    for e, f, h, j, k, l in product((1, -1), repeat=6):
        A, B = (1, 3) if e == 1 else (3, 1)
        a, b = A+(h < 0), A+(h > 0)
        c, d = B+(f*h < 0), B+(f*h > 0)
        g = (j*a, k*b, l*c, e*f*j*k*l*d)
        G[g] = (e, f)
    return G


ID = (1, 2, 3, 4)


def action(g, i):
    return g[i-1] if i > 0 else -g[-1-i]


def mul(g, h):
    return tuple(action(g, i) for i in h)


def square(g):
    return mul(g, g)


def inv(g):
    return mul(g, square(g))


def conjugate(g, h):
    return mul(mul(g, h), inv(g))


def cycle_type(g):
    remaining = {1, 2, 3, 4, -1, -2, -3, -4}
    lengths = []
    while remaining:
        a = next(iter(remaining))
        k = 0
        while a in remaining:
            remaining.remove(a)
            a = action(g, a)
            k += 1
        lengths.append(k)
    return tuple(sorted(lengths))


def trim(v):
    while v and not v[-1]:
        v.pop()
    return v


def remainder(a, b, p):
    v = a.copy()
    inv_lead = pow(b[-1], -1, p)
    while len(v) >= len(b):
        k = len(v)-len(b)
        scale = v[-1]*inv_lead % p
        for j, c in enumerate(b):
            v[k+j] = (v[k+j]-scale*c) % p
        trim(v)
    return v


def gcd_degree(a, b, p):
    while b:
        a, b = b, remainder(a, b, p)
    return len(a)-1


def frobenius_type(p):
    # The group has exponent four. Degrees of gcd(F,X^(p^j)-X)
    # for j=1,2,4 count all cycles of length dividing j.
    F = [p-2, 0, 0, 0, 4, 0, 4, 0, 1]
    deriv = trim([i*F[i] % p for i in range(1, 9)])
    check(gcd_degree(F, deriv, p) == 0, (p, "separability"))

    def times(a, b):
        v = [0]*(len(a)+len(b)-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                v[i+j] = (v[i+j]+x*y) % p
        return remainder(trim(v), F, p)

    def fixed(j):
        m, x, a = p**j, [0, 1], [1]
        while m:
            if m & 1:
                a = times(a, x)
            x = times(x, x)
            m //= 2
        a += [0, 0]
        a[1] = (a[1]-1) % p
        return gcd_degree(F, trim(a), p)

    m, n = fixed(1), fixed(2)
    check(fixed(4) == 8 and (n-m) % 2 == (8-n) % 4 == 0, (p, "cycle counts"))
    return (1,)*m+(2,)*((n-m)//2)+(4,)*((8-n)//4)


def main():
    G = group()
    check(len(G) == 64 and ID in G, "size")
    for g, (e, f) in G.items():
        check(square(square(g)) == ID, "exponent")
        for h, (u, v) in G.items():
            check(G[mul(g, h)] == (e*u, f*v), "closure or quotient map")
    K = {ID}
    squares = {square(g) for g in G}
    while True:
        expanded = K | {mul(g, h) for g in K for h in squares}
        if expanded == K:
            break
        K = expanded
    check(len(K) == 16 and K == {g for g in G if G[g] == (1, 1)}, "Frattini")
    classes = {min(conjugate(h, g) for h in G) for g in G}
    check(len(classes) == 13, "conjugacy classes")
    covered = set()
    print("p,sign_sqrt2,sign_i,cycles,candidates,covered_by_powers_and_conjugacy")
    for p in (5, 7, 11, 17, 23, 31):
        signs = ((-1)**((p*p-1)//8), (-1)**((p-1)//2))
        kind = frobenius_type(p)
        candidates = [g for g in G if G[g] == signs and cycle_type(g) == kind]
        check(candidates, (p, "missing class"))
        sets = [{conjugate(h, a) for h in G for a in (ID, g, square(g), inv(g))}
                for g in candidates]
        # Even if the Frobenius class itself is ambiguous, the family
        # of conjugates of its powers must be independent of that choice.
        check(all(s == sets[0] for s in sets), (p, "ambiguous cyclic family"))
        covered.update(sets[0])
        print(p, *signs, "".join(map(str, kind)), len(candidates), len(sets[0]), sep=",")
    check(covered == set(G), "incomplete comparison list")
    print("SIX_PRIMES_OK group=64 exponent=4 frattini=16 classes=13 primes=6 covered=64")


if __name__ == "__main__":
    main()
