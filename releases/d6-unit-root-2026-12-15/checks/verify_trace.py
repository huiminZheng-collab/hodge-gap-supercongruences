"""Independent finite tests for the proposed d=6 trace comparison. Python 3.9+."""
from fractions import Fraction
from itertools import product
from math import comb


def check(ok, details):
    if not ok:
        raise ArithmeticError(details)


def multiple(n, p):
    if not n:
        raise ArithmeticError("an exact zero needs separate handling")
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v, n


def character_list(p, r):
    # Find a monic polynomial for which X traverses ALL q-1 nonzero vectors.
    # This proves the quotient is a field and X generates its units.
    q = p**r
    one = (1,) + (0,)*(r-1)
    zero = (0,)*r
    for poly in product(range(p), repeat=r):
        if not poly[0]:
            continue
        x, log = one, {}
        while x not in log and x != zero:
            log[x] = len(log)
            x = tuple((a - x[-1]*b) % p for a, b in zip((0,)+x[:-1], poly))
        if len(log) == q-1 and x == one:
            break
    else:
        raise ArithmeticError("no primitive polynomial")
    values = []
    for x in log:
        y = tuple((a-b) % p for a,b in zip(one,x))
        values.append(0 if y == zero else (-1)**log[y])
    check(sum(values) == -1, (p,r,"quadratic character"))
    return values, poly


def hypergeom(values):
    # Integer cyclic convolution. Count products of six elements equal to 1.
    n = len(values)
    def step(a):
        b = [0]*n
        for i, u in enumerate(a):
            for j, v in enumerate(values):
                b[(i+j) % n] += u*v
        return b
    triple = step(step(values))
    return -sum(a*triple[-j] for j,a in enumerate(triple))


def eta(p, terms, shift):
    n = p-shift
    c = [1]+[0]*n
    for step, mult in terms:
        for k in range(step, n+1, step):
            for _ in range(mult):
                for j in range(n,k-1,-1):
                    c[j] -= c[j-k]
    return c[n]


def traces(p, r):
    def power_sum(a, det):
        x, y = 2, a
        for _ in range(r):
            x, y = y, a*y-det*x
        return x
    a = eta(p,[(2,12)],1) + 32*eta(p,[(2,4),(8,8)],3)
    b = eta(p,[(2,4),(4,4)],1)
    q = p**r
    return a, power_sum(a,p**5) + q*power_sum(b,p**3) + (-1)**((q-1)//2)*q*q


def cycle_ratios(p, r):
    # Evaluate alpha_((q+1)k) / alpha_k without inverting p. No gamma factors.
    q = p**r
    val, unit, initial, ratios = 0, 1, [(0,1)], [1]
    for i in range(1, q*q):
        vi, a = multiple(2*i-1,p)
        vj, b = multiple(2*i,p)
        val += vi-vj
        unit = unit*a*pow(b,-1,q) % q
        if i < q:
            initial.append((val,unit))
        if i % (q+1) == 0:
            v0,u0 = initial[i//(q+1)]
            check(val >= v0, (p,r,i,"nonintegral"))
            ratios.append(p**(val-v0)*unit*pow(u0,-1,q) % q)
    check(len(ratios) == q and ratios[-1] == 0, (p,r,"endpoint"))
    return ratios


def jacobi_check(p, r, values, poly, ratios):
    # Work in (Z/qZ)[X]/poly with the same primitive residue element.
    # X^q is its Teichmueller lift since q=p^r and p is odd.
    q = p**r
    one = (1,)+(0,)*(r-1)
    x = (0,1)+(0,)*(r-2) if r>1 else ((-poly[0]) % q,)
    def mul(a,b):
        c = [0]*(2*r-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b):
                c[i+j] += u*v
        for i in range(2*r-2,r-1,-1):
            for j,u in enumerate(poly):
                c[i-r+j] -= u*c[i]
        return tuple(v % q for v in c[:r])
    w = one
    for _ in range(q):
        w = mul(w,x)
    powers = [one]
    for _ in range(q-1):
        powers.append(mul(powers[-1],w))
    check(powers.pop()==one, (p,r,"Teichmueller"))
    for k in range(q-1):
        J = tuple(sum(c*powers[-k*j % (q-1)][i] for j,c in enumerate(values)) % q
                  for i in range(r))
        J3 = mul(J,mul(J,J))
        check(mul(J3,J3) == (pow(ratios[k],6,q),)+(0,)*(r-1), (p,r,k,"Jacobi"))
    return q-1


def truncation(n, mod):
    return sum(pow(comb(2*k,k)*pow(4,-k,mod),6,mod) for k in range(n)) % mod


def residual_examples():
    for p, a, s, m, expected in [(5,-74,1,1,10),(5,-74,2,1,16),
                                 (7,-24,1,1,11),(7,-24,1,4,17),
                                 (7,-24,1,5,19),(7,-24,2,1,17)]:
        t = m*p**(s-1)
        def F(n):
            return sum(Fraction(comb(2*k,k),4**k)**6 for k in range(n))
        R = F(p*p*t)-a*F(p*t)+p**5*F(t)
        v, u = multiple(R.numerator,p)
        check(v == expected and R.denominator % p != 0,(p,s,m,v))
        print(f"RESIDUAL p={p} s={s} m={m} v={v} unit={u*pow(R.denominator,-1,p)%p} target={6*s+5}")


def main():
    rows = ordinary = terms = 0
    for p, height in [(3,5),(5,4),(7,3),(11,2),(13,2),(17,2),(19,2),(23,2),
                      (29,1),(31,1),(37,1),(41,1),(43,1)]:
        for r in range(1,height+1):
            q = p**r
            values, poly = character_list(p,r)
            H = hypergeom(values)
            a, predicted = traces(p,r)
            check(H == predicted,(p,r,H,predicted))
            ratios = cycle_ratios(p,r)
            C = sum(pow(t,6,q) for t in ratios) % q
            check(C == H % q,(p,r,C,H))
            terms += jacobi_check(p,r,values,poly,ratios)
            if a % p:
                quotient = truncation(q,q)*pow(truncation(q//p,q),-1,q) % q
                check(pow(quotient,r,q)==C,(p,r,"quotient"))
                ordinary += 1
            print(f"TRACE p={p} r={r} H={H} Cmodq={C} ordinary={bool(a%p)}")
            rows += 1
    residual_examples()
    print(f"OK fields={rows} ordinary_fields={ordinary} jacobi_terms={terms} residuals=6")


if __name__ == "__main__":
    main()
