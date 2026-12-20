"""Exact-arithmetic check for the top two rows in the exceptional list."""
from fractions import Fraction as Q
from math import gcd, prod, factorial, comb
def vp(n,p):
    if not n:return 1000000
    k=0
    while n%p==0:n//=p;k+=1
    return k
def need(ok,*why):
    if not ok:raise ArithmeticError(why)
def reduce(x,m):return x.numerator*pow(x.denominator,-1,m)%m

def exclude(D,p,extra=6):
    # Inputs stay in the range 7<=d<=24 and p>=5.
    al=[Q(j,m) for m in D for j in range(1,m) if gcd(j,m)==1]
    d=len(al);w=d-1
    need(7<=d<=24 and p>=5)
    n=w+extra+4;mod=p**n
    target=w+extra
    # Compute U1, Uz at the consecutive nodes using rational unit products.
    G=mod*p**vp(factorial(n-1),p)
    prod_a=Q(1)
    coeff=[Q(1)]
    for k in range(n*p-1):
        prod_a*=prod((a+k)/(k+1) for a in al)
        coeff.append(prod_a)
    f=[];g=[]
    for k in range(n):
        t=[reduce(coeff[p*k+b]/coeff[k],G) for b in range(p)]
        f.append(sum(t)%G)
        g.append(sum((p*k+b)*t[b] for b in range(p))%G)
    need(f[0]%p,'ordinary')
    # Recover only U1 on power basis.
    values=f.copy()
    u=[0]*n; basis=[1]
    for j in range(n):
        v=factorial(j);q=p**vp(v,p)
        need(values[0]%q==0,'guard')
        y=(values[0]//q)*pow(v//q,-1,mod)%mod
        for i,x in enumerate(basis):u[i]=(u[i]+y*x)%mod
        values=[(b-a)%G for a,b in zip(values,values[1:])]
        basis=[x-j*y for x,y in zip([0]+basis,basis+[0])]
    need(all(x%p**i==0 for i,x in enumerate(u)))
    # Recover lambda(z) from normalized *left* iteration. Only extra+2
    # digits are needed. Work in a Lagrange basis on 0,...,L-1.
    L=extra+2;m=p**L
    W=[]
    for i in range(L):
        row=[0]*L
        for b in range(p):
            y=i*p+b; t=reduce(coeff[y]/coeff[i],m)
            if y<L:row[y]+=t
            else:
                for j in range(L):
                    row[j]+=t*(-1)**(L-1-j)*comb(y,j)*comb(y-j-1,L-j-1)
        W.append([x%m for x in row])
    lam=[1]+[0]*(L-1)
    for _ in range(L+1):
        lam=[sum(x*y for x,y in zip(lam,v))%m for v in zip(*W)]
        h=pow(sum(lam),-1,m)
        lam=[x*h%m for x in lam]
    lamz=sum(i*x for i,x in enumerate(lam))%m
    # Descending rational reduction.
    poly=[Q(1)]
    for a in al:poly=[x+a*y for x,y in zip([0]+poly,poly+[0])]
    for k in range(n-1,w-1,-1):
        j=k-w
        t=Q(u[k])/(-j-Q(d,2))
        for l,a in enumerate(poly):
            for b in range(j+1):
                if l+b<k:u[l+b]+=t*a*comb(j,b)
    A,B=map(lambda z:reduce(z,p**target),u[w-2:w])
    c0=1-Q(d,2)
    c1=Q(d,2)-2
    h10=-poly[w-1]+poly[w]-1
    need(B%p**(w-2)==0,'top')
    v=reduce(c0*A-(h10+c1*lamz)*B,p**target)
    t=vp(v,p)
    return t, (v//(p**t))%p if v else 0
if __name__=='__main__':
    from pathlib import Path
    from ast import literal_eval
    for line in (Path(__file__).parent/'screen.txt').read_text(encoding='utf-8-sig').splitlines():
        if not line.startswith('residual'):continue
        _,p,d,D=line.split(' ',3)
        print(line,exclude(literal_eval(D),int(p)),flush=True)
