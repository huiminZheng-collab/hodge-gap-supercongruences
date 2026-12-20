"""Independent checks at two. Python 3.10+ standard library. No files written."""
from fractions import Fraction as Fr
from functools import lru_cache
from math import comb, factorial, prod, gcd


def check(b, info):
    if not b:
        raise ArithmeticError(info)


def v2(x):
    return (x & -x).bit_length() - 1 if x else 100000


def rem(x, modulus):
    check(x.denominator % 2, x)
    return x.numerator * pow(x.denominator, -1, modulus) % modulus


def mult(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i+j] += x*y
    return r


@lru_cache(None)
def falling(i):
    if not i:
        return (1,)
    return tuple(mult(falling(i-1), [1-i, 1]))


def first_terms(alpha, n):
    a = [Fr(1)]
    for i in range(1, n):
        a.append(a[-1] * prod((x+i-1)/i for x in alpha))
    return a


def audit(D):
    alpha = [Fr(i, m) for m in D for i in range(1, m) if gcd(i, m)==1]
    d = len(alpha)
    e, w = d//2, d-1
    check(d==2*e and d>=4, D)
    n = d+16
    big = 2**(n+v2(factorial(n-1)))
    a = first_terms(alpha, max(2*n, 33))
    check(all(v2(x.numerator)>=e for x in a[1:]), 'positive terms')
    weights = [[rem(a[2*i+j]/a[i], big) for j in range(2)] for i in range(n)]

    # Compute the rational polynomial remainders Pi(z^i) by descending degree.
    Q = [1]
    for x in alpha:
        Q = mult(Q, [x, 1])
    projections = [[Fr(j==i) for j in range(w)] for i in range(w)]
    for i in range(w, n):
        k = i-w
        relation = [-c for c in mult(Q, [comb(k,j) for j in range(k+1)])]
        relation[-1] += 1
        check(relation[-1]==0 and relation[-2]==-k-e, 'leading')
        v = [sum(relation[t]*projections[t][j] for t in range(i))/(k+e)
             for j in range(w)]
        check(max(v2(x.denominator) for x in v) <= (i-e+1).bit_length()-1, 'loss')
        projections.append(v)

    # Input interpolation precision n. A term of degree i>=n has valuation >=i,
    # and loses at most floor(log_2(i-e+1)) under projection.
    prec = n-((n-e+1).bit_length()-1)
    md = 2**prec
    def column(j):
        # Interpolate the remainder modulo the monic product of the node factors.
        values = [sum(weights[i][k]*pow(2*i+k,j,big) for k in range(2))%big
                  for i in range(n)]
        col = [0]*n
        for i in range(n):
            fi = factorial(i)
            t = v2(fi)
            check(values[0]%(2**t)==0, 'difference')
            u = (values[0]>>t)*pow(fi>>t, -1, 2**n)
            for k, v in enumerate(falling(i)):
                col[k] = (col[k]+u*v) % (2**n)
            values = [(y-x)%big for x, y in zip(values, values[1:])]
        for i, x in enumerate(col):
            check(v2(x)>=i, 'row')
            if i<e:
                check((x>>i)%2==int(i==j), 'low rows')
            if j==e:
                check((x>>i)%2==0, 'zero column')
        return [rem(sum(x*y for x, y in zip(col, row)), md)
                for row in zip(*projections)]

    B = [column(j) for j in range(w)]
    u = B[0]
    v = [sum(x*y for x, y in zip(u,row))%md for row in zip(*B)]
    # Rank-two stability would force the nonconstant parts to be collinear.
    minimum = min(v2((u[i]*v[j]-v[i]*u[j])%md)
                  for i in range(1,w) for j in range(1,i))
    if d==4:
        check(minimum>=prec, 'rank two control')
        # Direct integer sums for s=1..5. Consecutive cross-products eliminate gamma.
        seq = first_terms(alpha, 2**6*3)
        mod = 2**18
        sums = [0]
        for t in seq:
            sums.append((sums[-1]+rem(t,mod))%mod)
        for s in range(1,6):
            for N in (1,2,3):
                z = sums[N*2**s]*sums[2**s]-sums[2**(s+1)]*sums[N*2**(s-1)]
                check(v2(z)>=3*s, 'positive recurrence')
    else:
        check(minimum<prec, ('undetermined', D, prec))
    print(d, D, 'precision', prec, 'minimum minor valuation',
          minimum if minimum<prec else '>=precision')


def main():
    # phi(m)^2 >= m/2 and each upper orbit contributes phi(m) parameters.
    choices = [[] for _ in range(11)]
    choices[0] = [()]
    for m in range(3, 201, 2):
        r = sum(gcd(m,j)==1 for j in range(1,m))
        for d in range(r, 11):
            choices[d].extend(D+(m,) for D in choices[d-r])
    print('complete counts', [(d,len(choices[d])) for d in (4,6,8,10)])
    cases = [x for d in (4,6,8,10) for x in sorted(choices[d])]
    cases += [(3,)*k for k in range(6,11)]
    cases += [(13,), (3,3,3,7), (3,5,7), (17,), (19,), (21,)]
    for D in cases:
        audit(D)
    print('passed', len(cases), 'matrices, 30 positive cross-products')


if __name__ == '__main__':
    main()
