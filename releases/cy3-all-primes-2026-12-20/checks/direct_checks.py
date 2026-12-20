"""Compute the original rational truncations directly by two separate algorithms."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import prod, lcm
from pathlib import Path
from collections import Counter
import sys
den = [Q(1,i) for i in (2,3,4,6)]
data = [(Q(1,2),a,1-a) for a in den]
data += [(a,1-a,b,1-b) for a,b in list(combinations_with_replacement(den,2))+
         [(Q(1,n),Q(b,n)) for n,b in ((5,2),(8,3),(10,3),(12,5))]]
def require(ok,item):
    if not ok: raise ValueError(item)
def val(x,p):
    if not x: raise ArithmeticError('zero')
    v=0
    while x%p==0: x//=p;v+=1
    return v
def capped(x,p,digits):
    x%=p**digits
    return val(x,p) if x else digits
def factorial(data):
    # All roots of primitive order n give prod_{d|n}((dk)!/d^(dk))^mu(n/d)
    # for (a/n)_k, then divide by k! for each parameter.
    def mu(n):
        a=1
        for j in range(2,n+1):
            if n%(j*j)==0:return 0
            if n%j==0:n//=j;a=-a
        return a
    den=Counter(a.denominator for a in data)
    spec=Counter({1:-len(data)})
    for n,w in den.items():
        e=sum(1 for j in range(1,n+1) if __import__('math').gcd(n,j)==1)
        require(w%e==0,n)
        for d in range(1,n+1):
            if n%d==0:spec[d]+=w//e*mu(n//d)
    return {m:i for m,i in spec.items() if i}
def fact_direct(data,limit,p,prec):
    spec=factorial(data)
    C=prod(Q(d)**(d*i) for d,i in spec.items())
    require(C.denominator==1 and C.numerator%p,C)
    mod=p**prec
    vals=[0];units=[1]
    for j in range(1,max(spec)*limit+1):
        v=val(j,p);vals.append(vals[-1]+v)
        units.append(units[-1]*(j//p**v)%mod)
    inv=pow(int(C),-1,mod)
    power=1
    out=[0]
    for k in range(limit):
        v=sum(i*vals[d*k] for d,i in spec.items())
        require(v>=0,(spec,k))
        x=power*p**v%mod
        for d,i in spec.items():x=x*pow(units[d*k],i,mod)%mod
        out.append((out[-1]+x)%mod)
        power=power*inv%mod
    return out
def step(data,limit,p,prec):
    mod=p**prec
    den=prod(a.denominator for a in data)
    unit=1;v=0
    out=[0]
    for k in range(limit):
        out.append((out[-1]+unit*p**v)%mod)
        top=prod(a.denominator*k+a.numerator for a in data)
        bot=(k+1)**len(data)*den
        i,j=val(top,p),val(bot,p)
        v+=i-j
        require(v>=0,(k,data))
        unit=(unit*(top//p**i)*pow(bot//p**j,-1,mod))%mod
    return out
def run():
    tally=Counter(); eq=Counter(); nvals=0;seen=set()
    for idx,alpha in enumerate(data,1):
        d=len(alpha); r=d-1
        tag=str(d)+'.'+str(idx if d==3 else idx-4)
        for p,smax in ((2,9),(3,6),(5,4),(7,3),(11,2),(13,2)):
            if any(a.denominator%p==0 for a in alpha):continue
            N=r*smax+4;limit=p**(smax+1)
            x=step(alpha,limit,p,N)
            y=fact_direct(alpha,limit,p,N)
            require(x==y,('mismatch',tag,p))
            nvals+=limit
            if not x[p]%p:
                print('nonunit', tag,p)
                continue
            seen.add(tag)
            tally[d,p,'pairs']+=1
            values=[]
            for s in range(1,smax+1):
                t=p**s
                require(x[t]%p,(s,tag,p))
                for m in range(1,min(15,p**(smax+1-s))+1):
                    # Compare with F(p^(s+1))/F(p^s); any m is allowed.
                    z=x[m*t]*x[t]-x[m*(t//p)]*x[t*p]
                    v=capped(z,p,N)
                    require(v>=r*s,(tag,p,m,s,v))
                    tally[d,p,'tests']+=1
                    if v==r*s: eq[d,p]+=1
                    if m==1:values.append(v)
            print('unit', tag,p, 'Hankel valuations (capped at %d)'%N, *values)
    print('degree p pairs comparisons sharp')
    for (d,p,k),n in sorted(tally.items()):
        if k=='pairs':print(d,p,n,tally[d,p,'tests'],eq[d,p])
    print('TOTAL',len(seen),'families with unit cases,',nvals,'partial sums,',
          sum(n for (d,p,k),n in tally.items() if k=='pairs'),'unit pairs,',
          sum(n for (d,p,k),n in tally.items() if k=='tests'),'comparisons,',sum(eq.values()),'sharp')
if __name__=='__main__':run()
