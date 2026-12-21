"""Independent moment constants and extremal free branches for quinary-gap.md."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

import sys
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import gcd,prod,factorial
from transfer_check import vp
SIBLING=Path(__file__).resolve().parent
sys.path.insert(0,str(SIBLING))
import quinary_moments as q
import quinary_lift as lift

@cache
def fac(m):
    x=m
    out={}
    for d in range(2,m+1):
        while x%d==0:
            x//=d
            out[d]=out.get(d,0)+1
    return out

def J(m,k):
    n=m**k
    for p in fac(m): n=n//p**k*(p**k-1)
    return n

@cache
def log_unit(p):
    x=p**4-1
    v=F(0)
    for j in range(1,58):
        v+=F((-1)**(j-1)*x**j,5*j)
    return v.numerator*pow(v.denominator,-1,5**47)%5**47

def orbit(m):
    tot=J(m,1)
    log=sum((e*tot+tot//(p-1))*log_unit(p) for p,e in fac(m).items())
    return (log%5**47,*(J(m,k)-tot for k in (3,5,7,9)),tot)

def coefficients():
    # Newton differences of S_j at consecutive integers.
    h=[F(0)]*12
    for j in range(1,6):
        vals=[0]
        for x in range(2*j+1):vals.append(vals[-1]+(x*(x+1))**j)
        f=[1]
        for k in range(2*j+2):
            v=F(vals[0]*(-1)**(j-1)*25**j,j*factorial(k))*(F(1,4**j)+F(1,6**j))
            for i,a in enumerate(f):
                h[i]+=a*v
            f=[y-k*x for x,y in zip(f+[0],[0]+f)]
            vals=[y-x for x,y in zip(vals,vals[1:])]
    res=[vp(h[i].numerator,5)-vp(h[i].denominator,5) for i in (3,5,7,9)]
    assert res==[3,3,7,8]
    print("H",res)

def catalog():
    items=q.catalog()
    mine=[]
    for m in range(2,8001):
        if m%5==0:continue
        a=sum(gcd(i,m)==1 for i in range(1,m//5+1))
        if m>=6:assert J(m,1)<=8*a
        if a<=51:
            assert orbit(m)==q.orbit(m)
            if m>=6:mine.append((a,m))
    assert sorted(mine)==[r[:2] for r in items]
    print("direct catalog and independent scaled log and Jordan checks",len(items))

def residual():
    count={}
    for line in (SIBLING/"five_lift_rows.txt").read_text().splitlines():
        a,typ,*tail=line.split()
        a=int(a)
        x=tuple(int(i) for i in tail[:3])
        row=tuple(int(i) for i in tail[3:])
        seq=list(row)
        for i,b in enumerate(x,2): seq.extend([i]*b)
        def Q1():
            # Exact rational r-th powers, truncated after degree four.
            h=[F(1)]+[F(0)]*4
            for m in seq:
                for j in range(1,m):
                    if gcd(j,m)!=1:continue
                    for r in range(4,-1,-1): h[r]=h[r]*F(j,m)+(5*h[r-1] if r else 0)
                    for r in range(1,5): h[r]-=5*h[r-1]
            return [x/5**a for x in h]
        m=5**(a-2)
        if typ=="large34":
            # Every representative itself already has the required vanishing.
            assert sum((j-4*b)%5==0 and gcd(j,b)==1 for b in seq for j in range(1,b))>=a-2
            values=Q1()
            vv=[vp(f.numerator,5)-vp(f.denominator,5) for f in values]
            assert vv[3]>=1
            assert (a==6 and vv[4]==3) or (a==5 and vv[4] in (1,2))
        else:
            c=sum(orbit(d)[0] for d in row)
            if typ=="finite":
                assert c%625==500
            else:
                k=(-c*pow(orbit(2)[0],-1,625))%625
                j3=sum(orbit(d)[1] for d in row)+k*orbit(2)[1]
                assert (k,j3%125) in [(125,25),(240,75)]
        count[a,typ]=count.get((a,typ),0)+1
    print("residual branches",count)
if __name__=="__main__":
    coefficients()
    catalog()
    residual()
