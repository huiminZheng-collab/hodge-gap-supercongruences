"""One deletion at seven, order greater than 50. Standard library, Python 3.9+."""
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, factorial, gcd, prod

M = 7**4
N = 11
ONE = (1,)+(0,)*(N-1)
ZERO = (0,)*5
UNIT = [tuple(int(i==j) for i in range(5)) for j in range(5)]


@cache
def nums(m):
    return [i for i in range(1,m) if gcd(i,m)==1]


def counts(m):
    v = [j*pow(m,-1,7)%7 for j in nums(m)]
    return tuple(v.count(i) for i in (0,2,3,4))


TYPES = {m:counts(m)[1:] for m in range(8,50) if m%7 and counts(m)[0]==1}


@cache
def digit(m,b):
    R = 7**15
    samples = []
    for z in range(14):
        a = prod(m*j+i for j in range(z,7*z+b) for i in nums(m))
        d = prod(m*j for j in range(z+1,7*z+b+1))**len(nums(m))
        g = gcd(a,d)
        samples.append((a//g)*pow(d//g,-1,R)%R)
    f = [0]*14
    falling = [1]
    for j in range(14):
        guard = 7 if j>=7 else 1
        assert samples[0]%(guard*7**j)==0
        c = (samples[0]//guard)*pow(factorial(j)//guard,-1,7**14)
        for i,v in enumerate(falling):
            f[i] += c*v
        samples = [(y-x)%R for x,y in zip(samples,samples[1:])]
        falling = [y-j*x for x,y in zip(falling+[0],[0]+falling)]
    assert all(x%7**j==0 for j,x in enumerate(f))
    return tuple(x//7**j%M for j,x in enumerate(f[:N]))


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


@cache
def orbit_weight(m,V,W,Z,b):
    return mul(mul(digit(m,b),power(4,b,Z)),mul(power(5,b,V),power(6,b,W)))


@cache
def combined(m,V,W,Z,Y,b):
    return mul(orbit_weight(m,V,W,Z,b),power(3,b,Y))


def matrix(m,v,nd,n=N):
    x,y,z,V,W = v
    U = [[0]*n for _ in range(n)]
    for b in range(nd):
        F = list(mul(combined(m,V,W,z,y,b),power(2,b,x))[:n])
        if not any(F):
            continue
        for j in range(n):
            for i,r in enumerate(F):
                U[i][j] += r
            F = [(b*c+d)%M for c,d in zip(F,[0]+F)]
    q = [r[0]%M for r in U]
    lam = [1]+[0]*(n-1)
    for _ in range(4):
        lam = [sum(7**i*r[j]*lam[i] for i,r in enumerate(U[:4]))%M
               for j in range(n)]
        inv = pow(lam[0],-1,M)
        lam = [x*inv%M for x in lam]
    D = [[(x-r[0]*y)%M for x,y in zip(r,lam)] for r in U]
    return q,D


def det(D,I):
    A = [[D[i][j] for j in I] for i in I]
    n = len(A)
    sign,den = 1,1
    for h in range(n-1):
        k = next((i for i in range(h,n) if A[i][h]),None)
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


@cache
def indices(j,h):
    k = comb(j+1,2)
    return [(I,7**(sum(I)-k)) for I in combinations(range(1,j+h),j)
            if sum(I)<k+h]


def coeff(D,j,h):
    return sum(w*det(D,I) for I,w in indices(j,h))%7**h


def full(A):
    if not A:
        return True
    j = next((i for i,x in enumerate(A[0]) if x%7),None)
    if j is None:
        return False
    return full([[(x*A[0][j]-y*r[j])%7 for x,y in zip(r,A[0])] for r in A[1:]])


def rank_test(A,n):
    if n==3 and A[3][3]%7==A[4][3]%7==0:
        return True
    return full([r[1:n] for r in A[3:n+1]])


def times_linear(f,b,c):
    return tuple((b*x+c*y)%7 for x,y in zip(f,(0,)+f))


@cache
def block(b,x,n):
    f = (1,)+(0,)*6
    for _ in range(n):
        for j in range(1,x+1):
            y = pow(j,-1,7)
            f = times_linear(f,1+b*y,y)
    return f


def times7(f,g):
    return tuple(sum(x*y for x,y in zip(f,g[i::-1]))%7 for i in range(7))


@cache
def initial(b,t,u):
    f = block(b,6,1)
    for j,n in ((1,t),(5,t),(2,u),(4,u)):
        f = times7(f,block(b,j,n))
    return f


def rows(t,u,k):
    A = [[0]*7 for _ in range(7)]
    for b in range(4):
        z = initial(b,t,u)
        if not any(z):
            continue
        f = times7(z,block(b,3,k))
        for j in range(7):
            for i,x in enumerate(f):
                A[i][j] += x
            f = times_linear(f,b,1)
    d = 2+2*t+2*u+k
    A[6] = [x+y*4*d for x,y in zip(A[6],A[0])]
    return [[x%7 for x in r] for r in A]


def screen(t,u,k):
    if t:
        mu = pow(5,t,7)*pow(4,k,7)%7
        if (1+mu)*(2*t+3*u+3*k+mu)%7:
            return None
    A = rows(t,u,k)
    first = next((i for i in range(1,7) if A[i][0]),7)
    Q = 3
    while Q<=6 and rank_test(A,Q):
        Q += 1
    units = [i for i in range(1,7) if full([r[1:i+1] for r in A[1:i+1]])]
    if any(a*(1+j)-comb(a,2)-comb(j+1,2)>first
           for a in range(1,Q+1) for j in units):
        return None
    return Q,units


def initial_large():
    C = Counter()
    for t,u,k in product(range(3,48),range(45),range(42)):
        result = screen(t,u,k)
        if not result:
            C['excluded']+=1
            continue
        data = (t%7,u%7,k%7,(t+2*k)%6)
        if data==(0,0,0,3):
            assert t>=7
            C['primary']+=1
        else:
            assert data==(4,5,6,0) and (t==4 or t>=18)
            assert result[0]==4 and 5 in result[1] and rank_test(rows(t,u,k),5)
            C['secondary']+=1
    print('initial t>=3',C)


def affine(f):
    b = f(ZERO)
    values = [f(u) for u in UNIT]
    return [[(x-y)%7 for x in r]+[-y%7] for r,y in zip(zip(*values),b)]


def solve(A):
    R = [r[:] for r in A]
    piv = []
    for j in range(5):
        h = len(piv)
        i = next((i for i in range(h,len(R)) if R[i][j]),None)
        if i is None:
            continue
        R[i],R[h] = R[h],R[i]
        inv = pow(R[h][j],-1,7)
        R[h] = [x*inv%7 for x in R[h]]
        for i in range(len(R)):
            if i!=h:
                R[i] = [(x-R[i][j]*y)%7 for x,y in zip(R[i],R[h])]
        piv.append(j)
    if any(r[-1] for r in R[len(piv):]):
        return []
    free = [j for j in range(5) if j not in piv]
    out = []
    for t in product(range(7),repeat=len(free)):
        v = [0]*5
        for j,x in zip(free,t):
            v[j] = x
        for j,r in zip(piv,R):
            v[j] = (r[-1]-sum(x*y for x,y in zip(r,v)))%7
        out.append(tuple(v))
    return out


def lift(m,base,X,h,phase):
    H = 7**h
    t,u,k,V,W = Y = tuple(x+y*(H//7 if i<3 else H//49)
                           for i,(x,y) in enumerate(zip(base,X)))
    t0,u0,k0 = TYPES[m]
    x = (k-k0)%H
    y = (u-u0-V)%H
    z = (t-t0-V-W)%H
    z += H*(6+(phase-t0-z-V-W-2*(k0+x))%6)
    q,D = matrix(m,(x,y,z,V,W),2)
    return Y,q,D


def primary():
    keep = []
    for m in TYPES:
        for x in (0,6):
            def equations(v):
                _,q,D = lift(m,ZERO,v,2,3)
                c = [coeff(D,i,2) for i in range(2,6)]
                assert all(y%7==0 for y in c)
                return [(D[1][1]//7-x)%7]+[y//7 for y in c]
            sols = solve(affine(equations))
            assert len(sols)==1 and not any(equations(sols[0]))
            base,q,D = lift(m,ZERO,sols[0],2,3)
            assert D[3][2]%7==D[4][2]%7==0 and D[3][2]%49
            assert (D[3][2]+D[4][2])%49==0
            assert (D[3][3]+D[4][3])%49==(21 if x else 0)
            assert coeff(D,6,2)==(7 if x else 0)
            if not x:
                assert base[:3]==(0,0,0)
                keep.append((m,base))
    print('primary first',len(keep))
    for h in (3,4):
        retained = []
        for m,base in keep:
            def equations(v):
                _,q,D = lift(m,base,v,h,3)
                c = [coeff(D,i,h) for i in range(2,7)]
                assert all(y%7**(h-1)==0 for y in c)
                return [y//7**(h-1) for y in c]
            sols = solve(affine(equations))
            assert len(sols)==1 and not any(equations(sols[0]))
            Y,q,D = lift(m,base,sols[0],h,3)
            c7 = coeff(D,7,h)
            print('primary',h,m,Y,c7)
            if not c7:
                retained.append((m,Y))
        keep = retained
        assert [m for m,Y in keep]==([16] if h==3 else [])


def left4(D):
    b3 = -D[4][1]*pow(D[3][1],-1,7)%7
    g = (D[3][4]*b3+D[4][4])%7
    assert g
    b5 = 7*(D[3][5]*b3+D[4][5])*pow(g,-1,7)%49
    b3 = -(D[4][1]+D[5][1]*b5)*pow(D[3][1],-1,49)%49
    return [(D[3][2]*b3+D[4][2]+D[5][2]*b5)%49,
            (D[3][3]*b3+D[4][3]+D[5][3]*b5-7*g*b3)%49]


def right4(q,D):
    # Remove unknown q1/49 and q2/7 using rows one and two.
    R = [(D[i][3]*q[3]+7*D[i][4]*q[4]-7*q[i])%49 for i in range(5)]
    a,b = D[1][1:3]
    c,d = D[2][1:3]
    inv = pow(a*d-b*c,-1,49)
    y = (b*R[2]-d*R[1])*inv%49
    z = (c*R[1]-a*R[2])*inv%49
    return [(D[i][1]*y+D[i][2]*z+R[i])%49 for i in (3,4)]


def secondary():
    C = Counter()
    for m,(t0,u0,k0) in TYPES.items():
        def equations(v):
            _,q,D = lift(m,(4,5,6,0,0),v,2,0)
            r = [q[1],q[2]+7]+left4(D)
            assert all(y%7==0 for y in r)
            return [y//7%7 for y in r]
        sols = solve(affine(equations))
        assert len(sols)==7
        for v in sols:
            assert not any(equations(v))
            _,q,D = lift(m,(4,5,6,0,0),v,2,0)
            assert any(right4(q,D))
            C['large left']+=1
        for V in range(5-t0):
            for W in range(5-t0-V):
                for i,j in product(range(7),repeat=2):
                    u,k = 5+7*i+294,6+7*j
                    k += 49*((1-k)%3)+294
                    z = 4-t0-V-W
                    q,D = matrix(m,(k-k0,u-u0-V,z,V,W),2,6)
                    if q[1]%49 or q[2]%49!=42:
                        continue
                    for a,b in product(range(2),repeat=2):
                        v = (k-k0+147*a,u-u0-V+49*b,z,V,W)
                        q,D = matrix(m,v,3,6)
                        C['four seed']+=1
                        if any(left4(D)):
                            continue
                        C['four left']+=1
                        assert any(right4(q,D))
    print('secondary',C)
    assert C=={'large left':77,'four seed':468,'four left':8}


def left3(D,h):
    H = 7**h
    b = [0]*len(D)
    b[3] = 1
    g = D[3][3]%H
    for _ in range(h):
        for j in range(4,h+3):
            b[j] = sum(x*r[j] for x,r in zip(b,D))*7**(j-3)*pow(g,-1,H)%H
        g = sum(x*r[3] for x,r in zip(b,D))%H
    return [sum(x*r[j] for x,r in zip(b,D))%H for j in (1,2)]


def valuation(x):
    if not x:
        return 50
    n = 0
    while x%7==0:
        n += 1
        x //= 7
    return n


def test(m,t,u,k,V,W,s,h):
    t0,u0,k0 = TYPES[m]
    q,D = matrix(m,(k-k0+6*7**h,u-u0-V,t-t0-V-W,V,W),4,9)
    H = 7**h
    q = [x%(H if j<7 else H//7) for j,x in enumerate(q)]
    Q = s[0]
    if Q==3:
        assert D[3][1]%7==D[3][2]%7==0
        if D[3][3]%7==0 and any(D[4][j]%7 for j in (1,2)):
            Q = 4
        if any(D[3][j]%49 and D[4][j]%7==0 for j in (1,2)):
            Q = 4
        if D[3][3]%7 and any(left3(D,h)):
            Q = 4
        while Q<=6 and rank_test(D,Q):
            Q += 1
    if t==0 and u%7==6 and Q==4 and any(left4(D)):
        Q = 5
    if 1 in s[1] and q[2]%7==0 and q[1]%49:
        return 'linear'
    C = [1]+[coeff(D,j,h) for j in range(1,7)]
    def low(l):
        return max(a*(l+j)-comb(a,2)-comb(j+1,2)-valuation(C[j])
                   for a in range(1,Q+1) for j in range(7) if C[j])
    L1,L2 = low(1),low(2)
    if any(valuation(x)+i<L1 for i,x in enumerate(q) if i):
        return 'seed'
    v = [0]+[7**j*q[j] for j in range(1,9)]
    def fail(i,r,start):
        m = min(L2-i,L1+h,9,*[max(L1,j+h-(j>=7))+valuation(r[j]%H)
                              for j in range(start,9)])
        return bool(sum(x*y for x,y in zip(r,v))%7**m)
    for i in range(1,min(8,L2)):
        if fail(i,D[i],1):
            return 'second'
    if D[1][1]%7:
        for i in range(2,min(8,L2)):
            r = [(x-D[i][1]*pow(D[1][1],-1,H)*y)%H for x,y in zip(D[i],D[1])]
            if fail(i,r,2):
                return 'combination'
    return 'kept'


def small():
    B = []
    for t,u,k in product(range(3),range(51),range(42)):
        if t+u==0:
            continue
        s = screen(t,u,k)
        if not s:
            continue
        for m,(t0,u0,k0) in TYPES.items():
            for V in range(t-t0+1):
                if u0+V>u:
                    continue
                for W in range(t-t0-V+1):
                    B.append((m,t,u,k,V,W,s))
    print('initial small',len(B))
    for h in (2,3):
        C = Counter()
        kept = []
        for m,t,u,k,V,W,s in B:
            for a,b in product(range(7) if u>=9 else [0],range(7)):
                U = u+a*6*7**(h-1)
                K = k+b*6*7**(h-1)
                outcome = test(m,t,U,K,V,W,s,h)
                C[outcome]+=1
                if outcome=='kept':
                    kept.append((m,t,U,K,V,W,s))
        print('small',h,C)
        B = kept
        assert len(B)==(28 if h==2 else 0)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    assert list(TYPES)==[8,9,10,11,12,13,16,18,20,24,30]
    initial_large()
    primary()
    secondary()
    small()
