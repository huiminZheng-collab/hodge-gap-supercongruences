"""Two more digits of the free solution, including every small exceptional power."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from functools import cache
from math import comb,gcd
from pathlib import Path
import quinary_moments as q
import quinary_even as e


@cache
def factor(m,a,b):
    M=5**(a-2)
    f=(1,)+(0,)*(a-1)
    ns=e.numerators(m)
    for j in range(b):
        for x in ns:
            # Remove one 5 from each zero upper factor of the first digit only.
            c,s=(x//5*pow(m,-1,M),1) if j==0 and x%5==0 else (x*pow(m,-1,M)+j,5)
            f=tuple((c*y+s*z)%M for y,z in zip(f,(0,)+f))
        v=tuple((-5)**i*comb(len(ns)+i-1,i)*pow(j+1,-len(ns)-i,M)%M for i in range(a))
        f=e.multiply(f,v,M)
    return f


@cache
def free_factor(k,m,a,b):
    return e.power(factor(m,a,b),k,5**(a-2))


def correction(a):
    M=5**(a-3)
    basis=[v[:3] for v in q.FREE]
    return tuple(5**(a-5)*q.determinant(basis[:i]+[(0,0,1)]+basis[i+1:])*pow(q.BASEDET,-1,M)%M for i in range(3))


def passing(a,row,x):
    M=5**(a-2)
    period=M//5
    z=(1,)+(0,)*(a-1)
    def term(b,k):
        f=z
        for m in row:
            f=e.multiply(f,factor(m,a,b),M)
        for m,t in zip((2,3,4),k):
            f=e.multiply(f,free_factor(t,m,a,b),M)
        return f
    def ok(f):
        return not any(f[j]%5**(a-j) for j in range(2,a,2))
    # Test the possible large exponents of 3- and 4-orbits. Only b=1 remains.
    one=term(1,x)
    if ok(one):
        yield 'large34',x
    # In the other case x3 and x4 must be exact. Track all four Teichmuller classes of x2.
    r=sum(e.residues(m).count(4) for m in row)+x[1]+x[2]
    if r>=a-2:
        return
    for j in range(4):
        k=(x[0]+j*period,x[1],x[2])
        two=tuple((u+v)%M for u,v in zip(term(1,k),term(2,k)))
        if ok(two):
            yield 'large2',k
    s=r+sum(e.residues(m).count(3) for m in row)+x[0]
    if s<a-2:
        full=[sum(v)%M for v in zip(*(term(j,x) for j in range(1,5)))]
        if ok(full):
            yield 'finite',x


def main():
    items=q.catalog()
    top,count=q.maxima(items)
    tails=q.small(items)
    lines=[]
    for a in (7,6,5):
        counts,rows=q.scan(a,items,top,tails,True)
        step=correction(a)
        accepted=set()
        hits=0
        tested=0
        for row in rows:
            if not e.cheap(a,row):
                continue
            if a>=6 and not e.deep(a,row)[0]:
                continue
            tested+=1
            M=5**(a-3)
            v=e.free(row,M)
            for j in range(25):
                x=tuple((c+j*u)%M for c,u in zip(v,step))
                for typ,k in passing(a,row,x):
                    accepted.add(row)
                    hits+=1
                    lines.append(' '.join(map(str,(a,typ,*k,*row))))
        print(a,'testing rows',tested,'accepted',len(accepted),'classes',hits,flush=True)
    Path(__file__).with_name('five_lift_rows.txt').write_text('\n'.join(lines)+'\n',encoding='ascii')


if __name__=='__main__':
    main()
