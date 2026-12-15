"""Independent small calculations for the quartic and the 3-adic representation. Python 3.9+, standard library.

The certificate checks eight modular coefficients and two small number fields.
Extra prime checks following the certificate can be skipped with --finite.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
import sys


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def primes(limit):
    return [p for p in range(5, limit+1, 2)
            if all(p % d for d in range(3, isqrt(p)+1, 2))]


def sign(a, p):
    z = pow(a, (p-1)//2, p)
    return -1 if z == p-1 else z


def poly(coeffs, x):
    v = 0
    for a in coeffs:
        v = v*x+a
    return v


# Lists of polynomial coefficients are in descending order.
CUBIC = (1, 0, -3, -4)
QUARTIC = (1, 0, 0, -16, 12)
LIFT = (1, 2, 2, -4)
NUM = ((0, 0, -1, 0, 2), (0, -2, -1, 0, 26), (0, -1, -2, -6, 4),
       (0, -1, -1, -2, 10), (0, 0, 1, 0, -6))
CHAR = ((1, -2, 3, 2, -1), (1, -2, -21, -26, 1), (1, 8, 6, 8, 4),
        (1, 2, -3, -6, -3), (1, 6, 15, 14, 3))


def roots(f, p):
    return [x for x in range(p) if poly(f, x) % p == 0]


def qmul(a, b):
    """Product in Q[t]/(t^4-16t+12). Basis: 1,t,t^2,t^3."""
    c = [Q(0)]*7
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            c[j+k] += x*y
    for i in range(6, 3, -1):
        c[i-4] -= 12*c[i]
        c[i-3] += 16*c[i]
    return c[:4]


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j*m*determinant([r[:j]+r[j+1:] for r in matrix[1:]])
               for j, m in enumerate(matrix[0]))


def number_fields():
    check(not roots(CUBIC, 5), "cubic irreducibility")
    check(-4*(-3)**3-27*(-4)**2 == -18**2, "cubic discriminant")
    check([poly(CUBIC, j) for j in (-1, 1, 2)] == [-2, -6, -2], "cubic norms")
    for p, r, c1, c2 in ((7, 3, -1, 1), (11, 8, -1, -1)):
        check(roots(CUBIC, p) == [r] and (sign(r, p), sign(2*(r+1), p)) == (c1, c2),
              (p, "projective quadratic classes"))
    check(256*12**3-27*16**4 == -1152**2, "quartic discriminant")
    check(roots(QUARTIC, 5) == [3] and not roots(QUARTIC, 7), "small ideal norms")
    check(poly(QUARTIC, 3) == 45, "norm at 5")
    basis = [[Q(int(i == j)) for i in range(4)] for j in range(4)]
    elts = [[Q(c, 4) for c in reversed(x[-4:])] for x in NUM]
    check(abs(determinant([basis[0], basis[1], elts[0], elts[3]])) == Q(1, 16),
          "integral lattice")
    for j, u in enumerate(elts):
        rows = [qmul(u, e) for e in basis]
        # Five values determine a polynomial of degree four.
        for m in range(5):
            det = determinant([[m*b-a for a, b in zip(r, e)] for r, e in zip(rows, basis)])
            check(det == poly(CHAR[j], m), (j, m, "characteristic polynomial"))
    check(qmul(elts[0], elts[2]) == [Q(c, 4) for c in reversed(LIFT)], "lift product")
    print("FIELDS_OK cubic_disc=-324 quartic_polynomial_disc=-1327104 sublattice_discriminant=-5184")


def eta_mod3(limit, root=1):
    """The expansion in the paper with sqrt(-2)=root in F_3."""
    n = limit//8
    data = ((1, 1, -1, 12, -5), (3, -2*root, 5, 0, 1),
            (5, 4, -5, 12, -1), (7, 8*root, 1, 0, 5))
    out = [0]*(limit+1)
    for shift, scale, u, v, w in data:
        a = [scale % 3]+[0]*n
        for step, power in ((1, u), (2, v), (4, w)):
            for j in range(step, n+1, step):
                for _ in range(abs(power)):
                    sequence = range(n, j-1, -1) if power > 0 else range(j, n+1)
                    for k in sequence:
                        a[k] = (a[k]+(-1 if power > 0 else 1)*a[k-j]) % 3
        for k in range((limit-shift)//8+1):
            out[8*k+shift] = a[k]
    return out


def small_traces():
    a = eta_mod3(37)
    check(a[7] != 0 and a[11] != 0 and a[31] == 0, "cycle types")
    print("p,t,c_mod3,signs_of_the_five_elements,vector_sign")
    candidates = list(product(range(2), repeat=5))
    for p in (5, 13, 17, 29, 37):
        t, = roots(QUARTIC, p)
        signs = [sign(poly(u, t), p) for u in NUM]
        vector_sign = 1 if a[p] == 2 else -1
        check(a[p] != 0 and all(signs), (p, "bad test prime"))
        candidates = [u for u in candidates if
                      (-1)**sum(j for j, s in zip(u, signs) if s == -1) == vector_sign]
        print(p, t, a[p], "".join("+" if x == 1 else "-" for x in signs),
              "+" if vector_sign == 1 else "-", sep=",")
    check(candidates == [(1, 0, 1, 0, 0)], candidates)
    print("MOD3_CERTIFICATE_OK primes=8 lift=e1*e3 ambiguity=sign")


def check_group():
    I = (1, 0, 0, 1)

    def mul(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return ((a*e+b*g) % 3, (a*f+b*h) % 3, (c*e+d*g) % 3, (c*f+d*h) % 3)

    def order(x):
        y = I
        for k in range(1, 49):
            y = mul(y, x)
            if y == I:
                return k
        raise ArithmeticError(x)

    counts = {(d, t): 0 for d in (1, 2) for t in range(3)}
    generators = []
    for x in product(range(3), repeat=4):
        a, b, c, d = x
        det = (a*d-b*c) % 3
        if not det:
            continue
        trace = (a+d) % 3
        counts[det, trace] += 1
        fixed = int(c == 0)+sum((a*y+b-y*(c*y+d)) % 3 == 0 for y in range(3))
        if det == 2:
            check(fixed == (2 if trace == 0 else 0), (x, "odd permutation"))
            if trace:
                check(order(x) == 8, (x, "4-cycle lift"))
        else:
            check((fixed > 0) == (trace != 0), (x, "even permutation"))
            if order(x) == 3:
                generators.append(x)
    groupset = {I}
    while True:
        new = groupset | {mul(x, y) for x in groupset for y in generators}
        if new == groupset:
            break
        groupset = new
    check(len(groupset) == 24, "SL2 generation")
    check([counts[d, t] for d in (1, 2) for t in range(3)] == [6, 9, 9, 12, 6, 6],
          counts)
    print("GL2_OK determinant_one_trace_counts=6,9,9 determinant_minus_one=12,6,6")


def lifts():
    count = [1, 9]
    for j in range(1, 5):
        m = 3**j
        if j >= 2:
            count.append(8*3**(2*j-2)+27*count[j-2])
        direct = sum((x*x+y*z)%m == 0 for x,y,z in product(range(m), repeat=3))
        check(count[j]==direct, ("quadratic cone",j))
        check(8*3**(j-1)*direct == (4*3**(j//2)-1)*24*3**(3*j-3-j//2),
              ("density",j))
        print("TRACE_TWO",j,direct,24*3**(3*j-3),sep=",")


def extra(limit=8544):
    a, b = eta_mod3(limit), eta_mod3(limit, -1)
    tested = positive = negative = absent = 0
    for p in primes(limit):
        r = roots(QUARTIC, p)
        if p % 4 == 1:
            check((len(r) > 0) == (a[p] != 0), (p, "even roots"))
            vals = {sign(-3*poly(LIFT, t), p) for t in r}
            expected = ({1} if a[p] == (2*p) % 3 else
                        {-1} if a[p] == (-2*p) % 3 else set())
            check(vals == expected and a[p] == b[p], (p, vals, expected))
            positive += int(vals == {1})
            negative += int(vals == {-1})
            absent += int(not vals)
        else:
            check(len(r) == (2 if a[p] == 0 else 0) and (a[p]+b[p]) % 3 == 0,
                  (p, "odd roots"))
        tested += 1
    print(f"MOD3_EXTRA_OK limit={limit} primes={tested} split_counts={positive},{negative},{absent}")


if __name__ == "__main__":
    number_fields()
    small_traces()
    check_group()
    lifts()
    if "--finite" not in sys.argv[1:]:
        extra()
