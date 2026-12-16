"""Finite-field controls for the two manuscripts. Only Python 3.9+ is needed."""
from collections import Counter
from math import isqrt


def need(test, label):
    if not test:
        raise ArithmeticError(label)


def eta_coefficient(n):
    # Coefficient of q^n in the product after removal of q^(1/8).
    # Use logarithmic differentiation, with exact integer division.
    logs = [0]*(n+1)
    for d in range(1, n+1):
        a = -1 + 12*(d % 2 == 0) - 5*(d % 4 == 0)
        for j in range(d, n+1, d):
            logs[j] -= d*a
    terms = [1]
    for j in range(1, n+1):
        v, r = divmod(sum(logs[d]*terms[j-d] for d in range(1, j+1)), j)
        need(r == 0, 'integrality')
        terms.append(v)
    return terms[n]


def run(p):
    roots = [[] for _ in range(p)]
    for y in range(p):
        roots[y*y % p].append(y)
    chi = [len(t)-1 for t in roots]
    i = roots[-1][0]

    def inv(z):
        return pow(z, -1, p)

    def coeff(u, v):
        d = 1-2*u
        return -2*d*v*inv(u) % p, -4*u*d*d % p

    def translate(u, v):
        return -inv(4*u) % p, v*inv(4*u*u) % p

    def psi(u, v, x, y):
        a, b = coeff(u, v)
        l = v*inv(2*u*(1-2*u)) % p
        return (*translate(u, v), l*l*(x+a+b*inv(x)) % p,
                l**3*y*(1-b*inv(x)**2) % p)

    def J(u, v, x, y):
        return u, -v % p, -x % p, i*y % p

    def neg(u, v, x, y):
        return u, v, x, -y % p

    def minus_double(u, v, x, y):
        a, b = coeff(u, v)
        l = (3*x*x+2*a*x+b)*inv(2*y) % p
        X = (l*l-a-2*x) % p
        return u, v, X, (y-l*(x-X)) % p

    hist, nmap, nquot = Counter(), 0, 0
    for u in range(1, p):
        for v in roots[u*(1-4*u*u) % p]:
            # At +1/2 transport to its isogenous good fiber over -1/2.
            z0 = -u if 2*u % p == 1 else u
            tr = -sum(chi[2*(1-2*z0)*(z0*z*z-1)*(z0*z+v) % p] for z in range(p))
            hist[tr] += 1
            if v == 0:
                continue

            # Compute u(m+rho*m) by the secant slope on v^2 = u-4u^3.
            slope = (i-1)*v*inv(-2*u) % p
            t = -slope*slope*inv(4) % p
            a0 = -u
            need(t == i*v*v*inv(8*u*u) % p, 'quadratic extension')
            r = ((2*a0-1)*inv(2*a0+1))**2 % p
            j2 = 256*(1-r+r*r)**3*inv(r*r*(1-r)**2) % p
            need(j2 == 256*(1-t*t)**3*inv(t**4) % p, 'second quotient')
            nquot += 1

            a, b = coeff(u, v)
            need(tr == -sum(chi[x*(x*x+a*x+b) % p] for x in range(p)), 'model')
            need(translate(*translate(u, v)) == (u, v), 'base translation')
            for x in range(1, p):
                ys = roots[x*(x*x+a*x+b) % p]
                if not ys or not ys[0]:
                    continue
                point = u, v, x, ys[0]
                u1, v1, X, Y = image = psi(*point)
                A, B = coeff(u1, v1)
                need((Y*Y-X*(X*X+A*X+B)) % p == 0, 'isogeny')
                need(J(*J(*point)) == neg(*point), 'J^2')
                need(psi(*image) == minus_double(*point), 'Psi^2')
                need(psi(*J(*point)) == neg(*J(*image)), 'anticommutator')
                nmap += 1

    total = sum(a*n for a, n in hist.items())
    need(total % 8 == 4, 'orbit congruence')
    c = -total//2
    need((eta_coefficient((p-1)//8)-c) % (4*p) == 0, 'eta control')
    disc = c*c-4*p*p
    need(disc < 0 and nquot and nmap, 'nonempty controls')
    need(c == {17: -10, 97: 150, 113: -190}.get(p, c), 'trace')
    print('p', p, 'A', c, 'D(F)', -4*disc, 'quotient tests', nquot, 'map tests', nmap)
    if p in (17, 113):
        print('histogram', sorted(hist.items()))
    return disc


if __name__ == '__main__':
    values = {p: run(p) for p in range(17, 434, 16)
              if all(p % j for j in range(2, isqrt(p)+1))}
    need(values[17] == -16*66 and values[113] == -576*26, 'discriminants')
    need(33*pow(13, -1, 8) % 8 == 5, 'dyadic fields')
    print('GEOMETRY_OK', len(values), 'primes')
