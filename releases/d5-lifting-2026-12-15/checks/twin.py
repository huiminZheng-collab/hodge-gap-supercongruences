"""Finite-field checks for the genus-two input to the paired surfaces.

Use X(X^2-sX+s) after scaling the two conjugate roots so that a=1.
The checks concern the curves and the normalized graphs, independently
of the choice of sections on the fourfold. Standard library only.
"""
from math import isqrt


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def check(p):
    require(p % 16 == 1 and all(p % j for j in range(2, isqrt(p)+1)), p)
    A, B = next((a, isqrt(p-a*a)) for a in range(1, isqrt(p)+1)
                if isqrt(p-a*a)**2 == p-a*a)
    m = (p-1)//2
    chi = [0] + [1 if pow(i, m, p) == 1 else -1 for i in range(1, p)]
    candidates = [s for s in range(p) if chi[s*(s-4) % p] == -1 and
                  sum(chi[x*(x*x-s*x+s) % p] for x in range(p)) == 0]
    require(candidates, ("trace zero", p))
    s = candidates[0]
    # The cubic has simple roots, and 1 is not a root. Thus its pullback
    # under X=x^2+1 is a squarefree sextic with two rational points at infinity.
    def cubic(x):
        return x*(x*x-s*x+s) % p

    def sextic(x):
        return cubic(x*x+1)

    points = {(x, y) for x in range(p) for y in range(p) if y*y % p == sextic(x)}
    points.update([(None, 1), (None, p-1)])  # infinity, with sign y/x^3

    def eta(x, y):
        if x is None:
            return (0, y)
        if x == 0:
            return (None, -y % p)
        return (-pow(x, -1, p) % p, y*pow(x, -3, p) % p)

    require(len(points) == p+1, "C over the prime field")
    require({eta(*z) for z in points} == points, "eta permutation")
    require(all(eta(*eta(x, y)) == (x, -y % p) for x, y in points), "eta squared")
    fixed = sum(eta(*z) == z for z in points)
    require(fixed == 2, "eta fixed points")
    require(-4*(A*A+B*B)+2*A*B*(fixed-2) == -4*p, "graph pairing")

    # Count independently over F_{p^2}. Use r^2=d and test squares by norm.
    d = chi.index(-1)

    def mul(z, w):
        a, b = z
        c, e = w
        return ((a*c+d*b*e) % p, (a*e+b*c) % p)

    def value(z):
        x, y = z
        a, b = mul(z, z)
        u, v = mul(z, (a-s*x+s, b-s*y))
        return chi[(u*u-d*v*v) % p]

    ne, nc = p*p+1, p*p+2
    for i in range(p):
        for j in range(p):
            ne += value((i, j))
            a, b = mul((i, j), (i, j))
            nc += value((a+1, b))
    require((ne, nc) == ((p+1)**2, p*p+1+4*p), "quadratic field counts")

    # Cartier-Manin entries are coefficients of f(x)^m at ip-j, i,j=1,2.
    coeffs = [1]
    for _ in range(m):
        out = [0]*(len(coeffs)+6)
        for j, a in enumerate(coeffs):
            for k, b in enumerate((1, 3-s, 3-s, 1)):
                out[j+2*k] = (out[j+2*k]+a*b) % p
        coeffs = out
    matrix = tuple(coeffs[i*p-j] for i in (1, 2) for j in (1, 2))
    require(not any(matrix), "Cartier-Manin matrix")
    print("p", p, "s", s, "(A,B)", (A, B), "#C_p", len(points),
          "#E_p2", ne, "#C_p2", nc, "#Fix_eta", fixed, "CM", matrix)


if __name__ == "__main__":
    for prime in (17, 97, 113):
        check(prime)
