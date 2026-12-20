"""Cross-check (11) using the ungrouped trace coefficients. Python 3.10+."""
from functools import lru_cache
from itertools import combinations

def check(condition,*obj):
    if not condition:raise ArithmeticError(obj)

@lru_cache(None)
def binomial(z,j,p):
    # j<p, including z with negative integer representatives
    y=1
    for k in range(j):
        y=y*(z-k)*pow(k+1,-1,p)%p
    return y

def formula(p,d,i,k):
    n=p-1
    if (i-k)%n:return 0
    g=(d-1)//2;a=k+(g-1-k)//n*n
    s=(i-a)//n-1;t=(a-k)//n
    z=(a+1-d*pow(2,-1,p))%p
    return ((-1)**(i+1+s)*binomial(z+t-1,t,p)*binomial(z-1,s,p)
            *pow(s+t+1,-1,p))%p

def from_trace(p,d,i,k):
    n=p-1
    g=(d-1)//2
    res=0
    for a in range(k,g,n):
        if (i-a)%n: continue
        r=(i-a)//n; u=(a-k)//n
        z=(a+1-d*pow(2,-1,p))%p
        coeff=binomial(z+u-1,u,p)
        res+=(-1)**(i+r)*coeff*binomial(z-1,r-1,p)*pow(r,-1,p)
    return res%p

def nonsingular(A,p):
    m=len(A)
    for j in range(m):
        k=next((i for i in range(j,m) if A[i][j]),None)
        if k is None:return False
        A[j],A[k]=A[k],A[j]
        inv=pow(A[j][j],-1,p)
        for i in range(j+1,m):
            b=A[i][j]*inv
            A[i]=[(x-b*y)%p for x,y in zip(A[i],A[j])]
    return True

def test(p):
    n=p-1
    count=blocks=entries=minors=0
    for d in range(3,p*n+1):
        count+=1;g=(d-1)//2;e=d//2;D=d-2
        for a in range(n):
            K=list(range(a,g,n));I=[i for i in range(e,D+1) if i%n==a]
            if not I or not K:continue
            B={}
            for i in I:
                for k in K:
                    x=from_trace(p,d,i,k)
                    check(x==formula(p,d,i,k),'entry',p,d,i,k)
                    check((x+(-1)**(d-1)*formula(p,d,D-k,D-i))%p==0,
                          'opposite',p,d,i,k)
                    B[i,k]=x; entries+=1
            I1=[i for i in I if any(B[i,k] for k in K)]
            K1=[k for k in K if any(B[i,k] for i in I)]
            if not I1:continue
            blocks+=1
            for h in range(1,min(len(I1),len(K1))+1):
                for rows in combinations(I1,h):
                    for cols in combinations(K1,h):
                        A=[[B[i,k] for k in cols] for i in rows]
                        check(nonsingular(A,p),'minor',p,d,rows,cols)
                        minors+=1
    print(p,count,blocks,entries,minors,flush=True)
    return count,blocks,entries,minors

if __name__=='__main__':
    print('p dimensions active_blocks entries minors')
    t=[test(p) for p in [3,5,7,11,13]]
    print('total',*(sum(row) for row in zip(*t)))
