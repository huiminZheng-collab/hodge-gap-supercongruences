"""A common integer solution to three mixed rows, followed by a digital obstruction."""
from cuts import CUT, coeff, determinant, test, v, J
from math import gcd, comb

if not __debug__:raise RuntimeError("Enable assertions")
CASES=[(23,4),(84,4),(88,2),(132,2),(164,1),(176,1),(258,1),(294,1)]
U=(0,3,5)
P=5**10

def cramer(m,k):
    passing=[B for B in CUT if test(B,((m,1),),16,k)]
    assert passing and all(all(dict(B).get(u,100)<=4 for u in U) for B in passing)
    d=determinant(U,(2,3,4))
    assert v(d)==2
    values=[]
    for i in (2,3,4):
        q=-k*determinant(U,tuple(m if j==i else j for j in (2,3,4)))
        assert q%25==0
        values.append((q//25)*pow(d//25,-1,P)%P)
    for u in U:
        assert (k*coeff(m,u)+sum(t*coeff(j,u) for j,t in enumerate(values,2)))%P==0
    return len(passing),values[0],sum(values[1:])%P


def det(rows):
    a=[row[:] for row in rows]
    d=1
    for j in range(len(a)):
        i=next(i for i in range(j,len(a)) if a[i][j])
        if i!=j:
            d=-d
            a[i],a[j]=a[j],a[i]
        r=a[j]
        d=d*r[j]%5
        t=pow(r[j],-1,5)
        for l in range(j+1,len(a)):
            s=a[l][j]*t%5
            if s:
                a[l][j:]=[(x-y*s)%5 for x,y in zip(a[l][j:],r[j:])]
    return d%5


def mul(A,B):
    n=len(A)
    C=[0]*n
    for j,t in enumerate(B):
        if t:
            for i in range(n-j):
                C[i+j]+=A[i]*t
    return [t%5 for t in C]


def jet(m,k,x,w,b,n):
    # Product over the four linear factors. Use ordinary binomial coefficients.
    counts=[0]*5
    for u,t in [(m,k),(2,x),(4,w)]:
        for i in range(1,u):
            if gcd(i,u)==1:
                r=(i*pow(u,-1,5)-1)%5
                for j in range(1,r+1):
                    counts[j]+=t
    assert counts[4]==16
    out=[1]+[0]*(n-1)
    for j,h in enumerate(counts[1:],1):
        coeffs=[comb(h,i)*pow(j+b,h-i,5)*pow(j,-h,5)%5 for i in range(min(n,h+1))]
        out=mul(out,coeffs)
    d=x+2*w+k*J(m,1)
    e=(-d*pow(2,-1,625))%625
    unit=[comb(e,j//4)*(-1)**(j//4)%5 if j%4==0 else 0 for j in range(n)]
    return mul(out,unit)


def witness(m,k,X,W,phase,n):
    assert min(X,W)>=n and (X+2*W+k*J(m,1)-1)//2>=n
    x=X%625
    w=W%625+625*((phase-x-W%625)%4)
    assert (x+w)%4==phase and (x-X)%625==(w-W)%625==0
    f,g=[jet(m,k,x,w,b,n) for b in (0,1)]
    cols=[]
    for j in range(n):
        cols.append([(a+b)%5 for a,b in zip(f,g)])
        f=[0]+f[:-1]
        g=[(a+b)%5 for a,b in zip(g,[0]+g)]
    assert (cols[0][0],cols[1][0])==(1,0)
    i=next(i for i in range(n) if cols[0][i] and cols[1][i])
    return n,det(cols),i


def main():
    for m,k in CASES:
        branches,x,w=cramer(m,k)
        answer=[]
        for phase in range(4):
            special=0 if m in (258,294) else 2
            n={132:316,164:26}.get(m,66) if phase==special else 17
            answer.append(witness(m,k,x,w,phase,n))
        print(m,k,"branches",branches,"X,W",x,w,"size,det,row",answer,flush=True)
    print("PASS")


if __name__=="__main__":main()
