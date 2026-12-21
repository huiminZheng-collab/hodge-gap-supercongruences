"""Quinary even-coefficient obstruction beyond the two moment congruences."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

import quinary_moments as q
from functools import cache
from math import gcd,comb
from pathlib import Path


@cache
def numerators(m):
    return tuple(i for i in range(1,m) if gcd(i,m)==1)


@cache
def residues(m):
    return tuple(i*pow(m,-1,5)%5 for i in numerators(m))


@cache
def root_vector(m):
    return tuple((i//5)*pow(m,-1,5)%5 for i in numerators(m) if i%5==0)


def cheap(a,row):
    r=sum(residues(m).count(4) for m in row)
    if r==0:
        return True
    f=[1]
    for m in row:
        for c in root_vector(m):
            f=[(x*c+y)%5 for x,y in zip(f+[0],[0]+f)]
    assert len(f)==a+1
    return not any(f[2:a:2])


def free(row,M):
    basis=[v[:3] for v in q.FREE]
    rhs=tuple(-sum(z) for z in zip(*(q.vector(m)[:3] for m in row)))
    inv=pow(q.BASEDET,-1,M)
    return tuple(q.determinant(basis[:i]+[rhs]+basis[i+1:])*inv%M for i in range(3))


def multiply(f,g,M):
    return tuple(sum(f[j]*g[i-j] for j in range(i+1))%M for i in range(len(f)))


def power(f,r,M):
    z=(1,)+(0,)*(len(f)-1)
    while r:
        if r%2:
            z=multiply(z,f,M)
        r//=2
        if r:
            f=multiply(f,f,M)
    return z


@cache
def orbit_one(m,a):
    # The positive digit divided by 5^cost, with its nonzero constant units removed.
    M=5**(a-4)
    b=numerators(m)
    f=tuple((-5)**j*comb(len(b)-1+j,j)%M for j in range(a))
    for x in b:
        constant,slope=(x//5*pow(m,-1,M),1) if x%5==0 else (1,5*m*pow(x,-1,M))
        f=tuple((constant*y+slope*z)%M for y,z in zip(f,(0,)+f))
    return f


def deep(a,row):
    x=free(row,5**(a-5))
    r=sum(residues(m).count(4) for m in row)+x[1]+x[2]
    precision=min(r,a-4)
    if precision<1:
        return True,x,r
    M=5**precision
    f=(1,)+(0,)*(a-1)
    for m in row:
        f=multiply(f,orbit_one(m,a),M)
    for m,k in zip((2,3,4),x):
        f=multiply(f,power(orbit_one(m,a),k,M),M)
    return not any(f[j]%5**min(precision,a-j) for j in range(2,a,2)),x,r


if __name__=='__main__':
    items=q.catalog()
    top,count=q.maxima(items)
    tails=q.small(items)
    lines=[]
    print('a both cheap deep')
    for a in range(14,5,-1):
        counts,rows=q.scan(a,items,top,tails,True)
        middle=[r for r in rows if cheap(a,r)]
        n=0
        for row in middle:
            ok,x,r=deep(a,row)
            if ok:
                n+=1
                lines.append(' '.join(map(str,(a,*x,r,*row))))
        print(a,len(rows),len(middle),n,flush=True)
    Path(__file__).with_name('five_even_rows.txt').write_text('\n'.join(lines)+'\n',encoding='ascii')
