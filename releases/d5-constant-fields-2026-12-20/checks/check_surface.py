"""Point counts on the two-fibre curve, including non-prime constant fields.
Only Python's standard library is used. Checks also run with python -O.
"""
from itertools import product, permutations
from math import isqrt
from collections import Counter
from fractions import Fraction


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def primes(B):
    return [p for p in range(3, B + 1, 2) if all(p % j for j in range(2, isqrt(p)+1))]


def field(p, r):
    """Tables for GF(p)[s]/m. For r=2,3 a monic polynomial without roots suffices."""
    n = p**r
    if r == 1:
        mod = [0]
    elif r == 4:
        require(p == 3, 'check 20')
        mod = [2, 1, 0, 0]  # x^4 + x + 2, field property checked below
    else:
        require(r in (2, 3), 'check 23')
        mod = next(m for m in product(range(p), repeat=r) if
                   all((x**r + sum(c*x**i for i,c in enumerate(m))) % p for x in range(p)))
    # Base-p coding with constant term first.
    add = [[(i+j) % p for j in range(p)] for i in range(p)]
    t = p
    while t < n:
        old = add
        add = [[old[i%t][j%t] + t*((i//t+j//t)%p) for j in range(t*p)] for i in range(t*p)]
        t *= p
    times_s = [(i*p) % n for i in range(n)]
    for i in range(n):
        top = i//(n//p)
        sub = sum((-top*c % p)*p**j for j,c in enumerate(mod))
        times_s[i] = add[times_s[i]][sub]
    mul = [[0]*n]
    for i in range(1,n):
        if i % p:
            mul.append([add[x][j] for j,x in enumerate(mul[i-1])])
        else:
            mul.append([times_s[x] for x in mul[i//p]])
    require(all(len(set(row)) == n for row in mul[1:]), 'check 44')
    return add,mul


def trace(p,r):
    add,mul = field(p,r)
    q = p**r
    neg = mul[p-1]
    sq = [mul[i][i] for i in range(q)]
    chi = [-1]*q
    roots = [[] for _ in range(q)]
    for i,b in enumerate(sq):
        chi[b] = 1
        roots[b].append(i)
    chi[0] = 0
    # Count smooth fibres with (uW)^2=2u(1-2u)(x^2-u)(x+v).
    # At u=1/2 first divide by v^2. At 0 and infinity use local trace zero.
    out = []
    for u in range(1,q):
        s = mul[2][u]
        b = mul[u][add[1][neg[sq[s]]]]
        if not roots[b]:
            continue
        h = mul[s][add[1][neg[s]]] or 1
        first = [chi[add[y][neg[u]]] for y in sq]
        for v in roots[b]:
            out.append(chi[h]*sum(j*chi[k] for j,k in zip(first,add[v])))
    return sum(out), out


# Independent truncated Euler products with the sqrt(-2) coefficient recorded separately.
def eta_coeff(p):
    r = p % 8
    k = p//8
    e = {1:(-1,12,-5),3:(5,0,1),5:(-5,12,-1),7:(1,0,5)}[r]
    c = [1]+[0]*k
    for step,exponent in zip((1,2,4),e):
        for j in range(step,k+1,step):
            for t in range(abs(exponent)):
                if exponent > 0:
                    for i in range(k,j-1,-1):
                        c[i] -= c[i-j]
                else:
                    for i in range(j,k+1):
                        c[i] += c[i-j]
    return {1:1,3:-2,5:4,7:8}[r]*c[k]


def predicted(p,r):
    delta = 1 if p%8 in (1,7) else -1
    eps = 1 if p%4 == 1 else -1
    c = eta_coeff(p)*delta
    a,b = 2,c
    for i in range(2,r+1):
        a,b = b,b*c*(-2 if eps == -1 and i%2 == 0 else 1)-eps*p*p*a
    return b*(1+eps**r)


def det(M):
    n=len(M)
    out=0
    for s in permutations(range(n)):
        val=(-1)**sum(s[i]>s[j] for i in range(n) for j in range(i+1,n))
        for i,j in enumerate(s):
            val*=M[i][j]
        out+=val
    return out


def lattices():
    e,g,f,h = (1,1,0,0),(1,-1,0,0),(0,0,2,0),(0,0,0,2)
    F=lambda x:(x[1],x[0],x[2],-x[3])
    J=lambda x:(x[1],-x[0],-x[3],x[2])
    plus=lambda *v:tuple(map(sum,zip(*v)))
    neg=lambda x:tuple(-y for y in x)
    half=lambda x:tuple(v//2 for v in x)
    dot=lambda x,y:sum(a*b for a,b in zip(x,y))
    require(J(e)==g and J(f)==h, 'check 121')
    base=[e,g,f,h]
    require(abs(det(base))==8, 'check 123')
    a,b=half(plus(e,g,h)),half(plus(f,h))
    require(sum(a)%2==sum(b)%2==0 and abs(det([e,f,a,b]))==2, 'check 125')
    require(det([[dot(x,y) for x in [e,f]] for y in [e,f]])==8, 'check 126')
    require(det([[dot(x,y) for x in [e,f,a,b]] for y in [e,f,a,b]])==4, 'check 127')
    roots=[x for x in product(range(-1,2),repeat=4) if dot(x,x)==2]
    require(len(roots)==24 and sum(F(x)==x for x in roots)==2, 'check 129')
    for x in roots:
        require(F(x) in roots and J(x) in roots, 'check 131')
        require(F(F(x))==x and J(J(x))==neg(x) and F(J(x))==neg(J(F(x))), 'check 132')
    # Unique anti-isometry of the 2-torsion discriminant forms.
    v=[Fraction(1,2),Fraction(1),Fraction(3,2)]
    require([s for s in permutations(range(3)) if all((v[j]+v[s[j]])%2==0 for j in range(3))]==[(2,1,0)], 'check 135')
    def similarity(x):
        return (x[2]+x[3],x[2]-x[3],x[0]+x[1],x[0]-x[1])
    for x in roots:
        require(similarity(J(x))==J(similarity(x)), 'B J')
        require(similarity(F(x))==F(similarity(x)), 'B F')
        require(len({u%2 for u in similarity(x)})==1, 'reduction sublattice')
        require(all(dot(similarity(x),similarity(y))==2*dot(x,y) for y in roots), 'similarity')
    print('D4 roots=24 fixed_roots=2 Gram_determinants=4,8 gluing=unique')


if __name__ == '__main__':
    counts=Counter()
    for r,B in [(1,199),(2,31),(3,7),(4,3)]:
        for p in primes(B):
            t,row=trace(p,r)
            require(t==predicted(p,r), (p,r,t,predicted(p,r)))
            if r==1 and p in (3,5):
                require(sorted(row)==([0,0] if p==3 else [-4,-4]), 'check 146')
            counts[r]+=1
            if r>1 or p<=17 or p==31:
                print(f'p={p:2} r={r} trace={t:5} good_fibres={len(row):4}')
    print('counts_by_degree',dict(counts),'mismatches=0')
    lattices()
