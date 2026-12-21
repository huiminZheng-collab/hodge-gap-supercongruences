"""Two deletions at seven, with at least three entries of residue six.

Uses only the standard library. Rows are unscaled powers of X = 7z.
Run without -O so that all finite claims are checked.
"""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import comb, factorial, gcd, prod

M = 343
N = 11                       # indices 0 through 10
ONE = (1,) + (0,)*(N-1)
ZERO = (0,)*5
UNITS = tuple(tuple(int(i==j) for i in range(5)) for j in range(5))


@cache
def nums(m):
    return tuple(i for i in range(1,m) if gcd(m,i)==1)


@cache
def orbit(m):
    return tuple(i*pow(m,-1,M)%M for i in nums(m))


def cost(m):
    return sum(x%7==0 for x in orbit(m))


def types():
    allowed = [m for m in range(8,344) if m%7]
    singles = [m for m in allowed if cost(m)==1]
    doubles = [m for m in allowed if cost(m)==2]
    assert singles==[8,9,10,11,12,13,16,18,20,24,30]
    assert doubles==[15,17,19,22,26,27,32,34,36,40,48,60]
    return list(combinations_with_replacement(singles,2))+[(m,) for m in doubles]


@cache
def digit(m,b):
    # Interpolate in z at 0,...,13 with one guard digit for 13!.
    R = 7**15
    values = []
    for z in range(14):
        numerator = prod(m*j+a for j in range(z,7*z+b) for a in nums(m))
        denominator = prod(m*j for j in range(z+1,7*z+b+1))**len(nums(m))
        g = gcd(numerator,denominator)
        values.append((numerator//g)*pow(denominator//g,-1,R)%R)
    f = [0]*14
    falling = [1]
    for j in range(14):
        a = 7 if j>=7 else 1
        assert values[0]%(a*7**j)==0
        c = values[0]//a*pow(factorial(j)//a,-1,7**14)
        for i,v in enumerate(falling):
            f[i] += c*v
        values = [(y-x)%R for x,y in zip(values,values[1:])]
        falling = [y-j*x for x,y in zip(falling+[0],[0]+falling)]
    assert all(v%7**i==0 for i,v in enumerate(f))
    return tuple(v//7**i%M for i,v in enumerate(f[:N]))


def mul(f,g):
    return tuple(sum(x*y for x,y in zip(f,g[i::-1]))%M for i in range(N))


@cache
def power(m,b,n):
    assert n>=0
    if n==0:
        return ONE
    if n==1:
        return digit(m,b)
    return mul(power(m,b,n//2),power(m,b,n-n//2))


def table(ms,v):
    W = []
    for b in (0,1):
        w = ONE
        for m in ms:
            w = mul(w,digit(m,b))
        for m,n in enumerate(v,2):
            w = mul(w,power(m,b,n))
        W.append(w)
    A,B = W
    assert B[0]%49==0
    q = [(x+y)%M for x,y in zip(A,B)]
    D = [[0]*N for _ in range(N)]
    for i in range(1,N):
        for j in range(1,N):
            D[i][j] = ((A[i-j] if i>=j else 0) +
                       sum(comb(j,l)*B[i-l] for l in range(min(i,j)+1))
                       - B[0]*q[i])%M
    return q,D


def det(D,I):
    # Exact fraction-free Gaussian elimination on integer row representatives.
    n = len(I)
    A = [[D[i][j] for j in I] for i in I]
    sign,den = 1,1
    for h in range(n-1):
        k = next((j for j in range(h,n) if A[j][h]),None)
        if k is None:
            return 0
        if k!=h:
            A[k],A[h] = A[h],A[k]
            sign *= -1
        for i in range(h+1,n):
            for j in range(h+1,n):
                num = A[h][h]*A[i][j]-A[i][h]*A[h][j]
                assert num%den==0
                A[i][j] = num//den
        den = A[h][h]
    return sign*A[-1][-1]


def coefficient(D,i):
    assert 2<=i<=8
    lo = list(range(1,i))
    return (det(D,lo+[i]) + 7*det(D,lo+[i+1])
            + 49*(det(D,lo+[i+2])+det(D,lo[:-1]+[i,i+1])))%M


def representative(ms,base,digit_vector,h):
    H = 7**h
    T,U,K,V,W = z = tuple(x+y*(H//7 if i<3 else H//49)
                           for i,(x,y) in enumerate(zip(base,digit_vector)))
    rr = [x%7 for m in ms for x in orbit(m)]
    t,u,k = [rr.count(j) for j in (2,3,4)]
    x2 = (K-k)%H
    x3 = (U-u-V)%H
    x4 = (T-t-V-W)%H
    x4 += H*(6+(3-t-x4-V-W-2*(k+x2))%6)
    v = (x2,x3,x4,V,W)
    assert (t+x4+V+W+2*(k+x2))%6==3
    assert t+x4+V+W>=49
    return z,v


def solve(A,b):
    R = [[x%7 for x in row]+[z%7] for row,z in zip(A,b)]
    for j in range(5):
        i = next(i for i in range(j,5) if R[i][j])
        R[i],R[j] = R[j],R[i]
        inv = pow(R[j][j],-1,7)
        R[j] = [x*inv%7 for x in R[j]]
        for i in range(5):
            if i!=j:
                R[i] = [(x-R[i][j]*y)%7 for x,y in zip(R[i],R[j])]
    assert [tuple(r[:5]) for r in R]==list(UNITS)
    return tuple(r[-1] for r in R)


def checks(q,D,h):
    assert q[1]%7==0 and q[2]%7==6 and q[3]%7==2
    assert D[1][1]%7==1 and D[1][2]%7==D[1][3]%7==0
    if h==2:
        first = q[1]//7
    else:
        assert q[1]%49==0
        first = q[1]//49 + q[2]*(D[1][2]//7)
    c = [coefficient(D,i) for i in range(3,7)]
    assert all(x%7**(h-1)==0 for x in c)
    return [first%7]+[x//7**(h-1)%7 for x in c]


def lift(ms,base,h):
    def f(x):
        _,v = representative(ms,base,x,h)
        return checks(*table(ms,v),h)
    b = f(ZERO)
    A = [[(x-y)%7 for x,y in zip(col,b)] for col in map(f,UNITS)]
    A = [list(r) for r in zip(*A)]
    assert A==[[2,3,3,1,1],[6,1,6,4,3],[1,4,3,4,2],[4,1,0,1,5],[4,3,6,3,1]]
    x = solve(A,[-y for y in b])
    z,v = representative(ms,base,x,h)
    q,D = table(ms,v)
    assert not any(checks(q,D,h))
    return z,v,q,D


def kappa(q,D):
    assert D[2][2]%7==0 and D[1][2]%7==0
    s = (D[2][2]-D[2][1]*D[1][2]*pow(D[1][1],-1,49))%49
    return (s//7*q[2]+D[2][3]*q[3])%7


def run():
    C = Counter()
    keep = []
    for ms in types():
        z,v,q,D = lift(ms,ZERO,2)
        c2 = coefficient(D,2)
        c7 = coefficient(D,7)
        assert c2%7==c7%7==0
        g = c2//7%7
        chi = (D[4][4]+D[5][4])//7%7
        k = kappa(q,D)
        assert (chi,k,c7//7%7)==(4*g%7,(-g-2)%7,-g%7)
        C[g] += 1
        if g and k:
            continue
        assert chi!=4
        if c7%49:
            continue
        assert not g and k
        assert z[:3]==(0,0,0)
        keep.append((ms,z))
    assert [C[i] for i in range(7)]==[9,11,10,10,15,13,10]
    assert len(keep)==9
    print('counts by g',*(C[i] for i in range(7)))
    print('survivors',len(keep))
    for ms,z in keep:
        Y,v,q,D = lift(ms,z,3)
        c7,c8 = (coefficient(D,i) for i in (7,8))
        assert c7%49==c8%49==0 and (c7 or c8)
        print(ms,Y,c7//49,c8//49)
    print('remaining 0')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    run()
