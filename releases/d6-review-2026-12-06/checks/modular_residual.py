"""Finite modular-interface checks; no candidate-proof imports or floating point.

Python uses exact central binomial integers and a finite eta product. The GP
companion independently uses p-unit tracking and Euler's pentagonal series.
Passing these checks does not prove the modular identification at all layers.
"""
from fractions import Fraction as Q
from math import comb

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def vp(n, p, cap):
    if n == 0:
        return cap
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v

def eta_product(spec, degree):
    c = [1] + [0] * degree
    for m, exponent in spec:
        for n in range(1, degree // m + 1):
            for _ in range(exponent):
                for k in range(degree, m*n-1, -1):
                    c[k] -= c[k-m*n]
    return c

def full_layers(p, S, N):
    mod = p**N
    central = denom = total = 1
    inverse = pow(4096, -1, mod)
    values, boundary = [1], p
    for k in range(1, p**S):
        numerator = central*2*(2*k-1)
        require(numerator % k == 0, 'Nonintegral binomial recurrence')
        central = numerator // k
        denom = denom*inverse % mod
        total = (total + pow(central, 6, mod)*denom) % mod
        if k+1 == boundary:
            values.append(total)
            boundary *= p
    require(len(values) == S+1, 'Missing layer')
    return values

def certificate_checks():
    def alpha(k):
        return Q(comb(2*k, k), 4**k)
    def w(k):
        return k*(1+2*k)
    def residue(x, modulus):
        return x.numerator*pow(x.denominator, -1, modulus) % modulus
    for p, expected in [(3, 486), (5, 9375)]:
        def H(i):
            return sum((w(p*i+t)**2+Q(7,16)*w(p*i+t))
                       * (alpha(p*i+t)/alpha(i))**6
                       for t in range((p-1)//2+1))
        c, g = H(0), (3*H(2)-10*H(1)+7*H(0))/210
        require(residue(c, p*p) == p, 'Small-prime initial moment')
        require(residue(g, p**6) == expected, 'Small-prime projected coefficient')
        print(f'SMALL_CERT,{p},{residue(c,p*p)},{residue(g,p**6)}')
    tail = sum(alpha(r)**6 for r in range(13,25))
    require(residue(tail, 5**7) == 2*5**6, 'Half-truncation counterexample')
    print('HALF_TAIL,p=5,s=2,valuation=6,unit_mod_p=2')

def main():
    certificate_checks()
    plan = [(3,8),(5,6),(7,5),(11,4),(13,4),(17,3),(19,3),
            (23,2),(29,3),(31,3),(37,2),(41,2),(43,2)]
    degree = 43
    e1 = eta_product([(2,12)], degree-1)
    e2 = eta_product([(2,4),(8,8)], degree-3)
    ap = lambda p: e1[p-1]+32*e2[p-3]
    require([ap(p) for p in (3,5,7)] == [20,-74,-24], 'Eta normalization')
    roots = residuals = 0
    for p,S in plan:
        N = 5*S+2
        mod = p**N
        F = full_layers(p,S,N)
        a = ap(p)
        require((F[1]-a) % p == 0, 'Ordinarity comparison')
        if a % p == 0:
            require(p == 23, 'Unexpected nonordinary prime')
            e = (F[2]-F[1]*F[1]) % (p**6)
            require(e % (p**5) == 0, 'Nonordinary first layer')
            print(f'NONORDINARY,{p},E2_mod_p6={e}')
            continue
        gamma = a % mod
        for _ in range((N+1).bit_length()+1):
            gamma = (gamma-(gamma*gamma-a*gamma+p**5)
                     *pow(2*gamma-a,-1,mod)) % mod
        require((gamma*gamma-a*gamma+p**5) % mod == 0, 'Hensel root')
        for s in range(1,S+1):
            err = (F[s]-gamma*F[s-1]) % mod
            v = vp(err,p,N)
            require(v >= 5*s, 'Finite modular-root congruence failed')
            print(f'ROOT,{p},{s},{N},{a},{v},{int(err==0)}')
            roots += 1
        for s in range(1,S):
            R = (F[s+1]-a*F[s]+p**5*F[s-1]) % mod
            v = vp(R,p,N)
            require(v >= 5*(s+1), 'Finite modular residual failed')
            print(f'RESIDUAL,{p},{s},{N},{v},{int(R==0)}')
            residuals += 1
    require((roots,residuals) == (45,33), 'Unexpected finite coverage')
    print(f'MODULAR_ROOT_ROWS={roots} MODULAR_RESIDUAL_ROWS={residuals}')
    print('MODULAR_INTERFACE_FINITE_CHECKS=OK UNIVERSAL_IDENTIFICATION=UNPROVED')

if __name__ == '__main__':
    main()
