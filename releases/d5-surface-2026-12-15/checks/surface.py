"""Small independent checks for the surface, Kummer characters and eta series."""
from math import comb, isqrt


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def prime(p):
    return all(p % d for d in range(2, isqrt(p) + 1))


def eta(bound):
    # D_1 = q prod_n (1-t^(2n))^12 / ((1-t^n)(1-t^(4n))^5), t=q^8.
    m = bound // 8
    a = [1] + [0] * m
    for n in range(1, m + 1):
        for i in range(n, m + 1):
            a[i] += a[i-n]
        for _ in range(5):
            for i in range(4*n, m + 1):
                a[i] += a[i-4*n]
        for _ in range(12):
            for i in range(m, 2*n-1, -1):
                a[i] -= a[i-2*n]
    return a


def check_prime(p, cp):
    m = (p - 1) // 8
    roots = [[] for _ in range(p)]
    for x in range(p):
        roots[x*x % p].append(x)
    chi = [len(sol) - 1 for sol in roots]
    # An order-eight character encoded by the powers of a primitive eighth root.
    z = next(pow(x, m, p) for x in range(1, p) if chi[x] == -1)
    expo = {pow(z, j, p): j for j in range(8)}
    require(len(expo) == 8, p)
    coeff = [0] * 8
    xx = [x*(x-1) % p for x in range(p)]
    for t in range(2, p):
        j = expo[pow(t*(1-t)**5, m, p)]
        coeff[j] += sum(chi[a*(x-t) % p] for x, a in enumerate(xx))
    reduced = [a-b for a, b in zip(coeff, coeff[4:])]
    require(reduced == [cp, 0, 0, 0], (p, reduced, cp))
    # Direct cubic at all good base points. For 2u=1 use W/v, with
    # coefficient 2/(u(1+2u)) = 2 there. The two additive traces are zero.
    trace = 0
    for u in range(1, p):
        for v in roots[u*(1-4*u*u) % p]:
            h = 2 if 2*u % p == 1 else 2*(1-2*u) % p
            trace += chi[h] * sum(chi[(u*x*x-1)*(u*x+v) % p] for x in range(p))
    require(trace == 2*cp, (p, trace, cp))
    short = sum((-1)**j * comb(4*m, j)**2 * comb(3*m, m-j)
                for j in range(m + 1)) % p
    require(short == cp % p, (p, short, cp))
    require((2*p-cp) % 2 == 0 and short, p)
    return trace, short


def main():
    limit = 1600
    series = eta(limit)
    n = 0
    print("p,c_p,surface_trace,short_residue")
    for p in range(17, limit, 16):
        if prime(p):
            c = series[p // 8]
            print(p, c, *check_prime(p, c), sep=",")
            n += 1
    require(n > 0, "empty run")
    print("SURFACE_OK", n, sep=",")


if __name__ == "__main__":
    main()
