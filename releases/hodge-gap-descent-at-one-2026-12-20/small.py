"""All small-prime initial tests needed in ranks 3..12. Python >=3.10.
Also test p=d and nearby large primes by integral row division.
No external data and no calls to a local Euler factor routine.
"""
from math import factorial, prod, gcd, comb
from fractions import Fraction as Q
from itertools import combinations_with_replacement as multisets
from functools import lru_cache

def need(ok,*msg):
    if not ok:
        raise ArithmeticError(msg)

def vp(a,p):
    if a==0:
        return 10**7
    n=0
    while a%p==0:
        n+=1
        a//=p
    return n

def alphas(D):
    return [Q(i,m) for m in D for i in range(1,m) if gcd(i,m)==1]

def rank4():
    for k in range(1,5):
        for D in multisets([2,3,4,5,6,8,10,12],k):
            if len(alphas(D))==4:
                yield D

def mat(alpha,p,n):
    # U modulo p^n on rows/columns 0..n-1 by integer node interpolation.
    M=p**n
    G=M*p**vp(factorial(n-1),p)
    A=[Q(1)]
    for k in range(n*p-1):
        A.append(A[-1]*prod((a+k)/(k+1) for a in alpha))
    values=[[0]*n for _ in range(n)]
    for i in range(n):
        for b in range(p):
            z=p*i+b
            f=A[z]/A[i]
            t=f.numerator*pow(f.denominator,-1,G)%G
            for col in values:
                col[i]=(col[i]+t)%G
                t=t*z%G
    U=[[0]*n for _ in range(n)]
    basis=[1]
    for j in range(n):
        f=factorial(j)
        D=p**vp(f,p)
        inv=pow(f//D,-1,M)
        for k,col in enumerate(values):
            need(col[0]%D==0,'Newton guard')
            coeff=(col[0]//D)*inv%M
            for i,u in enumerate(basis):
                U[i][k]=(U[i][k]+coeff*u)%M
            values[k]=[(b-a)%G for a,b in zip(col,col[1:])]
        basis=[a-j*b for a,b in zip([0]+basis,basis+[0])]
    need(all(v%p**i==0 for i,row in enumerate(U) for v in row),'row divisibility')
    return U

def table(alpha,p,J):
    # cost n -> v_p(A_n). The exact residual counts terminate.
    @lru_cache(None)
    def weight(n):
        if n==0:
            return 0
        val=0
        for a in alpha:
            q=p
            while q<=a.numerator+a.denominator*n:
                b=-a.numerator*pow(a.denominator,-1,q)%q
                val+=int(n%q>b)
                q*=p
        return val
    selected=[]
    costs=[]
    for k in range(J):
        # In the low-digit tree choose the smallest unoccupied child at
        # each occupied prefix. Its least extension dominates the whole
        # set of unoccupied children of the same prefix.
        todo=[(0,1,selected)]
        cand=set()
        while todo:
            t,q,match=todo.pop()
            if q>=p**J:
                continue
            groups={}
            for x in match:
                groups.setdefault(x//q%p,[]).append(x)
            for a,part in groups.items():
                todo.append((t+a*q,p*q,part))
            for a in range(p):
                if a not in groups:
                    cand.add(t+a*q)
                    break
        score,x=min((weight(i)+sum(vp(i-y,p) for y in selected),i) for i in cand)
        selected.append(x)
        costs.append(weight(x))
    return list(zip(selected,costs))

def evaluate(g,x,m):
    y=0
    for t in reversed(g):
        y=(x*y+t)%m
    return y

def tests(D,p,r):
    alpha=alphas(D)
    L=2*r-2
    n=L*r+2
    m=p**n
    U=mat(alpha,p,n)
    if U[0][0]%p==0:
        print('nonordinary',D,'p',p)
        return (0,0,0)
    orbit=[[1]+[0]*(n-1)]
    for i in range(n+1):
        v=orbit[-1]
        orbit.append([sum(a*b for a,b in zip(row,v))%m for row in U])
    mu=orbit[n][0]*pow(orbit[n-1][0],-1,m)%m
    need(mu==orbit[n+1][0]*pow(orbit[n][0],-1,m)%m,'unit root')
    samples=table(alpha,p,n)
    bounds=[]
    total=0
    for s in range(1,L+1):
        J=r*s
        g=[(a-mu*b)%m for a,b in zip(orbit[s],orbit[s-1])]
        need(all(x%p**J==0 for x in g[J:]),'tail')
        scores=[min(n,vp(evaluate(g,x,m),p)+val) for x,val in samples[:J]]
        need(min(scores)>=J,D,p,s,J,min(scores))
        total+=J
        bounds.append(min(scores))
    # Directly sum the first two layers, independently of the digit matrix.
    c=Q(1)
    v=1
    for j in range(1,p**2):
        c*=prod((a+j-1)/j for a in alpha)
        v=(v+c.numerator*pow(c.denominator,-1,m))%m
        if j in [p-1,p**2-1]:
            need(v==orbit[1 if j==p-1 else 2][0],'direct',D,p,j)
    print('ordinary',D,'p',p,'r',r,'prec',n,'unit',mu,'test minima',bounds,'nodes',total)
    return (1,L,total)

def check_rows(D,p):
    alpha=alphas(D)
    d=len(alpha)
    e=d//2
    w=d-1
    n=2*d+6
    U=mat(alpha,p,n)
    Qpoly=[Q(1)]
    for a in alpha:
        Qpoly=[x+a*y for x,y in zip([0]+Qpoly,Qpoly+[0])]
    block=[[Q(t) for t in row[:w]] for row in U]
    for k in range(n-1,w-1,-1):
        j=k-w
        co=[Q(0)]*(k+2)
        co[-1]=1
        for a,x in enumerate(Qpoly):
            for b in range(j+1):
                co[a+b]-=x*comb(j,b)
        need(co[-1]==0 and co[-2]==-j-Q(d,2),'degree')
        quot=[z/co[-2] for z in block[k]]
        need(all(vp(t.numerator,p)-vp(t.denominator,p)>=w for t in quot),'quotient',D,p,k)
        for i in range(k+1):
            block[i]=[x-co[i]*y for x,y in zip(block[i],quot)]
    R=[]
    for j,row in enumerate(block[:w]):
        h=j+int(j>=e)
        need(all(vp(t.numerator,p)-vp(t.denominator,p)>=h for t in row),'remainder',D,p,j)
        vals=[t/(p**h) for t in row]
        R.append([v.numerator*pow(v.denominator,-1,p)%p for v in vals])
    for j in range(w):
        i=next((k for k in range(j,w) if R[k][j]),None)
        need(i is not None,'normalized determinant',D,p,j)
        R[i],R[j]=R[j],R[i]
        for k in range(j+1,w):
            c=R[k][j]*pow(R[j][j],-1,p)%p
            R[k]=[(a-c*b)%p for a,b in zip(R[k],R[j])]

def main():
    D4=list(rank4())
    need(len(D4)==14,'CY3 enumeration')
    stats=[tests(D,p,3) for D in D4 for p in (2,3) if all(m%p for m in D)]
    stats+=[tests((2,)*6,p,5) for p in (3,5)]
    print('initial tests: eligible, ordinary, layers, weighted nodes',len(stats),*[sum(s) for s in zip(*stats)])
    groups=[(2,)*d for d in range(3,14)]+D4+[(2,3),(2,4),(2,6),(2,3,4),(2,3,3,4),(3,3,4),(3,5),(2,5,8),(2,3,5,8),(3,4,5,8)]
    n=ends=0
    for D in groups:
        d=len(alphas(D))
        for p in (3,5,7,11,13,17):
            if d<=p and gcd(prod(D),p)==1:
                check_rows(D,p)
                n+=1
                ends+=int(d==p)
    print('normalized row checks',n,'endpoint p=d',ends)
if __name__=='__main__':
    main()
