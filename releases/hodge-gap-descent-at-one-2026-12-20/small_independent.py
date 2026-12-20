"""Independent check by values, not power-basis matrices.
No inputs from the other tests. Integers and standard library only.
"""
from math import comb, prod, gcd
from functools import lru_cache

def check(ok,*args):
    if not ok:
        raise ArithmeticError(args)

def value(D,p,r):
    al=[(j,h) for h in D for j in range(1,h) if gcd(j,h)==1]
    d=len(al)
    layers=2*r-2
    P=r*layers
    mod=p**P
    tmax=min((-j*pow(h,-1,p))%p for j,h in al)
    # Block product of unit factors, followed by the b last quotients.
    weights=[]
    block=1
    for k in range(P):
        t=block
        row=[]
        for b in range(p):
            row.append(t)
            x=k*p+b
            num=prod(j+h*x for j,h in al)
            den=prod(h for j,h in al)
            for j,h in al:
                if (j+h*x)%p:
                    block=block*(j+h*x)*pow(h,-1,mod)%mod
            if b+1<p:
                den*=(x+1)**d
                block=block*pow(x+1,-d,mod)%mod
                t=t*num*pow(den,-1,mod)%mod
        weights.append(row)
    @lru_cache(None)
    def interp(x):
        if x<P:
            return [int(k==x) for k in range(P)]
        return [(-1)**(P-1-k)*comb(x,k)*comb(x-k-1,P-1-k)%mod for k in range(P)]
    # A degree <P polynomial modulo p^P is determined at all nonnegative
    # integer arguments by the integral Lagrange formula on 0,...,P-1.
    transfer=[]
    for k in range(P):
        row=[0]*P
        for b,t in enumerate(weights[k]):
            row=[(u+t*v)%mod for u,v in zip(row,interp(p*k+b))]
        transfer.append(row)
    orbit=[[1]*P]
    for step in range(P):
        orbit.append([sum(x*y for x,y in zip(row,orbit[-1]))%mod for row in transfer])
    mu=orbit[-1][0]*pow(orbit[-2][0],-1,mod)%mod
    powers=[]
    for s in range(1,layers+1):
        J=r*s
        err=[(b-mu*a)%mod for a,b in zip(orbit[s-1],orbit[s])]
        # For each residue t, all n=t+p*k have A_n divisible by
        # p^cost due to the first thresholds alone. A polynomial in
        # k with degree <P has values controlled by its first P values.
        vals=[]
        for t in range(p):
            cost=sum(t>((-j*pow(h,-1,p))%p) for j,h in al)
            minimum=P
            for k in range(P):
                z=sum(u*v for u,v in zip(interp(t+p*k),err))%mod
                if z!=0:
                    v=cost
                    while z%p==0:
                        z//=p
                        v+=1
                    minimum=min(minimum,v)
            check(minimum>=J,D,p,s,t,minimum)
            vals.append(minimum)
        powers.append(min(vals))
    print(D,'p',p,'r',r,'threshold',tmax,'digits',P,'unit',mu,'minima',powers)
    return P*p*layers

if __name__=='__main__':
    cases=[((5,),2,3),((3,3),2,3)]+[(D,3,3) for D in ((5,),(8,),(10,),(4,4),(2,2,4),(2,2,2,2))]+[((2,)*6,p,5) for p in (3,5)]
    print('progression checks',sum(value(*x) for x in cases))
