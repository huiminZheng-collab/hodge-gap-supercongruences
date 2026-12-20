"""Projection tests at five. Standard library, Python 3.10 or newer.

The inputs are all complementary residue multisets, including multisets
which might not be realized by complete rational orbits. No Frobenius
matrix or data file is read.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb


def require(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def kernel(n, rows, p):
    """A basis with identity in the free columns, eliminating left to right."""
    pivots = {}
    for row in rows:
        require(len(row) == n, 'width')
        for i in sorted(pivots):
            if row[i]:
                row = [(a-row[i]*b) % p for a,b in zip(row, pivots[i])]
        j = next((i for i,v in enumerate(row) if v), None)
        if j is not None:
            m = pow(row[j], -1, p)
            pivots[j] = [x*m % p for x in row]
        if len(pivots) == n:
            return []
    ans = []
    for j in range(n):
        if j in pivots:
            continue
        t = [0]*n
        t[j] = 1
        for i in sorted(pivots, reverse=True):
            t[i] = -sum(v*b for v,b in zip(t, pivots[i])) % p
        ans.append(t)
    return ans


def times_linear(poly, a, b, p):
    return [(a*x+b*y) % p for x,y in zip(poly+[0], [0]+poly)]


def low_rows(params, p):
    """Return U by columns, indexed by the actual (possibly skipped) degrees."""
    d = len(params)
    D, g = d-2, (d-1)//2
    F, Q = [1], [1]
    for a in params:
        Q = times_linear(Q, a, 1, p)
        for j in range(1, (a-1) % p+1):
            F = times_linear(F, 1, pow(j,-1,p), p)
    require(len(F) == d*(p-1)//2+1, 'orbit degree')
    # Sum translates by the power sums in the prime field.
    n = p-1
    T = [[-sum(F[b]*comb(b+j,i) for b in range(i+n-j,len(F),n) if b >= 0) % p
          for j in range(D+1)] for i in range(g)]
    # Restore the prefactor (1-X^(p-1))^(-d/2).
    c = Fraction(1)
    raw = [row.copy() for row in T]
    for k in range(1, (g-1)//n+1):
        c *= Fraction(d+2*k-2, 2*k)
        scalar = c.numerator*pow(c.denominator, -1, p) % p
        for i in range(n*k, g):
            raw[i] = [(x+scalar*y) % p for x,y in zip(raw[i], T[i-n*k])]
    U = {j:[row[j] for row in raw] for j in range(g)}
    for j in range(d//2, D+1):
        # b_j(z) is [y^(D-j)] C(z,y) in the polynomial kernel.
        t = D-j
        col = [-sum(Q[t+k+1]*(-1)**k*comb(k,b)
                    for k in range(b,j+2)) % p for b in range(j+1)]
        require(col[j] == (-1)**j*(j+1-d*pow(2,-1,p)) % p, 'leading term')
        U[j] = [sum(x*y for x,y in zip(row,col)) % p for row in raw]
    require(not kernel(g, U.values(), p), 'full row rank', params)
    return U


def possible(gap, p):
    q = (gap+p-2)//(p-1)
    a, t = 0, q
    while t >= p:
        a += 1
        t //= p
    return q*(p-1)-a <= gap+1


@lru_cache(None)
def strip(d, p):
    g, D = (d-1)//2, d-2
    return [(x,y) for x in range(g) for y in range(x+int(d%2==0), g)
            if possible(D-x-y,p)]


def first_system(d, p, U):
    eta, D = (-1)**(d-1), d-2
    variables = strip(d,p)
    def equations():
        for i,u in U.items():
            for j,v in U.items():
                if i > j or i+j > D:
                    continue
                yield [((u[x]*v[y]+eta*u[y]*v[x]) if x!=y else u[x]*v[y]) % p
                       for x,y in variables]
    return kernel(len(variables), equations(), p)


@lru_cache(None)
def lead(d,p,i,k):
    """The shear coefficient divided by p^(i-k) on the indicated strips."""
    D, g, n = d-2, (d-1)//2, p-1
    if not (d//2 <= i <= D and 0 <= k < g) or (i-k) % n:
        return 0
    q = (i-k)//n
    if not 1 <= q < p:
        return 0
    total = 0
    for r in range(1,q+1):
        j = i-r*n
        if j < g:
            alpha = j+1-d*pow(2,-1,p)
            total += ((-1)**(i+r)*pow(r,-1,p)*comb((alpha-1)%p,r-1)
                      *comb((alpha+q-r-1)%p,q-r))
    return total % p


def last_system(d,p,U,basis):
    D, g, eta, n = d-2, (d-1)//2, (-1)**(d-1), p-1
    require(p >= 5, 'use the stated strips at p>=5')
    def act(row):
        Z = [[0]*g for _ in range(g)]
        for (x,y),z in zip(strip(d,p),row):
            Z[x][y] = z
            Z[y][x] = eta*z % p
        def entry(i,j):
            return sum(U[i][x]*sum(w*b for w,b in zip(Z[x],U[j])) for x in range(g)) % p
        N = {i:(eta if i<g else 1)*entry(D-i,i+1) % p for i in U if i+1 in U}
        return Z,N
    tab = [act(x) for x in basis]
    def diag(i):
        return [int(m==min(i,D-i)) for m in range(g)]
    def beta(i,j):
        return lead(d,p,i,j)
    def equations():
        for i in range(d//2,D+1):
            for k in range(g):
                x, a = D-i, i-k
                if a >= p*n-1:
                    continue
                if a % n == 0:
                    c = beta(i,k)
                    yield [z[x][k] for z,_ in tab]+[(c*(u-v))%p for u,v in zip(diag(k),diag(i))]
                if (a+1) % n == 0:
                    yield [(z[x][k]-s.get(i,0)*beta(i+1,k)+s.get(k-1,0)*beta(i,k-1)
                            +beta(i,g-1)*s.get(g-1,0)*beta(g,k)) % p for z,s in tab]+[0]*g
    mat = list(equations())
    z = len(tab)
    require(not kernel(z, (row[:z] for row in mat), p), 'denominator at least two', d)
    return kernel(z+g, mat, p)


def certify(d,p,a,b):
    # The residues are 0/1, 2/4 and 3 at p=5.
    require(p == 5 and 2*(a+b) <= d, 'residues')
    U = low_rows([0,1]*a+[2,4]*b+[3]*(d-2*(a+b)),p)
    g = (d-1)//2
    cols = g-int(d%2==0)
    nullity = len(kernel(cols, zip(*(U[j] for j in range(cols))), p))
    # The first two counts are independent of the following test.
    stats = [int(not U[0][0]), int(nullity > 0), 0, 0, 0, 0]
    first = first_system(d,p,U)
    if not first:
        stats[2] = 1
        return stats
    z = len(first)
    sol = last_system(d,p,U,first)
    if not any(any(row[:z]) for row in sol):
        stats[3] = 1
        return stats
    if a or not U[0][0]:
        stats[5] = 1
        return stats
    # The pure z-system has trivial kernel, so every free column is
    # a pivot indicator. All binary choices of the free columns suffice.
    for v in product((0,1), repeat=len(sol)):
        x = [sum(t*k for t,k in zip(v,row)) % p for row in zip(*sol)]
        require(not any(x[:z]) or any(b>1 for b in x[z:]), 'binary solution', d,a,b,x)
    stats[4] = 1
    if (d,a,b) == (25,0,1):
        require(nullity == 5 and z == 9 and len(sol)==6, 'example dimensions')
        require(U[0][0:2] == [2,2] and U[1]==[3*t%5 for t in U[0]], 'linear kernel')
        for x in sol:
            pi = x[z:]
            require(pi[3] == 3*(pi[8]+pi[11]) % p, 'binary example')
            require(x[:z] == [t*(pi[8]-pi[11])%p for t in (3,0,0,2,0,0,1,0,0)],
                    'example direction')
        print('d=25 a=0 b=1: old nullity=5 first=9 second=6 binary obstruction verified')
    return stats


if __name__ == '__main__':
    print('d cases nonordinary old-kernel support linear binary one-digit-only')
    total = [0]*7
    for d in range(7,32):
        rows = [certify(d,5,a,b) for a in range(d//2+1) for b in range(d//2-a+1)]
        values = [len(rows)]+[sum(t) for t in zip(*rows)]
        require(len(rows)==comb(d//2+2,2)==sum(values[3:]), 'count')
        print(d,*values)
        total = [x+y for x,y in zip(total,values)]
    print('total',*total)
