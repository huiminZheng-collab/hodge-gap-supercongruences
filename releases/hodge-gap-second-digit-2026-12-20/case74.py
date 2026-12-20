"""Testing the first singular sizes of the second-digit matrix at three."""

from math import comb
from fractions import Fraction
from functools import lru_cache

def require(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def kernel(n, rows, p):
    """A basis with identity in the free columns, eliminating left to right."""
    pivots = {}
    for row in rows:
        require(len(row) == n, 'width')
        for i in sorted(pivots):
            if row[i]:
                row = [(a-row[i]*b) % p for a,b in zip(row, pivots[i])]
        j = next((i for i,v in enumerate(row) if v), None)
        if j is not None:
            m = pow(row[j], -1, p)
            pivots[j] = [x*m % p for x in row]
        if len(pivots) == n:
            return []
    ans = []
    for j in range(n):
        if j in pivots:
            continue
        t = [0]*n
        t[j] = 1
        for i in sorted(pivots, reverse=True):
            t[i] = -sum(v*b for v,b in zip(t, pivots[i])) % p
        ans.append(t)
    return ans


def mul(u,v,t,m):
    return [sum(u[j]*v[i-j] for j in range(i+1))%m for i in range(t)]
def binom(m,j):
    y=Fraction(1)
    for k in range(j):y*=Fraction(m-k,k+1)
    return y
def mod(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p
def Uplus(d,p,params):
    g=(d-1)//2; D=d-2
    m=p*p
    c=[1]+[0]*(g-1)
    for a in params:
        for j in range(1,(a-1)%p+1):
            c=[(x+y*pow(j,-1,p))%m for x,y in zip(c,[0]+c)]
    pref=[0]*g
    for j in range((g-1)//(p-1)+1):
        pref[j*(p-1)]=(-1)**j*mod(binom(Fraction(-d,2),j),p)%p
    c=mul(c,pref,g,m)
    # The normalized series at b=0 is needed only modulo p.
    digit=[]
    for b in range(p):
        row=[c]
        for j in range(D):
            row.append([(b*x+y)%m for x,y in zip(row[-1],[0]+row[-1])])
        digit.append(row)
        if b<p-1:
            for a in params:c=[((a+b)*x+y)%m for x,y in zip(c,[0]+c)]
            inv=[(-1)**j*comb(d+j-1,j)*pow(b+1,-d-j,m)%m for j in range(g)]
            c=mul(c,inv,g,m)
    V=[[sum(W[i][r] for W in digit)%m for r in range(g)] for i in range(D+1)]
    Q=[1]
    for a in params:Q=[(b+c*a)%m for b,c in zip([0]+Q,Q+[0])]
    out=V[:g]
    for j in range(d//2,D+1):
        t=D-j
        col=[-sum(Q[t+k+1]*(-1)**k*comb(k,b) for k in range(b,j+2))*(pow(2,-1,m) if b<g else 1)%m for b in range(j+1)]
        out.append([sum(x*y for x,y in zip(row,col))%m for row in zip(*V)])
    return out
def digits(p,d,counts,lifts):
    params=[pow(2,-1,p*p)]*(d-2*sum(counts))
    for j,(a,l) in enumerate(zip(counts,lifts)):
        if a:
            x=-j
            params+=[x,1-x]*(a-1)+[x+p*l,1-x-p*l]
    V=Uplus(d,p,params)
    U={i:[x%p for x in y] for i,y in zip(list(range((d-1)//2))+list(range(d//2,d-1)),V)}
    return V,U
def spanlow(d,p,U):
    # U pivot rows in coordinate basis
    g=(d-1)//2
    D=d-2; eta=(-1)**(d-1)
    A=list(map(list,zip(*U.values())))
    B=[[int(i==j) for j in range(g)] for i in range(g)]
    piv=[]
    for j in range(2*g):
        l=len(piv)
        r=next((k for k in range(l,g) if A[k][j]),None)
        if r is None:continue
        inv=pow(A[r][j],-1,p)
        for M in [A,B]:
            M[l],M[r]=M[r],M[l]
            M[l]=[x*inv%p for x in M[l]]
        for k in range(g):
            if k!=l and A[k][j]:
                q=A[k][j]
                for M in [A,B]:
                    M[k]=[(x-q*y)%p for x,y in zip(M[k],M[l])]
        piv.append(j)
    require(len(piv)==g,"rank")
    pairs=[(i,j) for i in range(g) for j in range(i+(eta==-1),g) if piv[i]+piv[j]>=2*g]
    return A,B,piv,pairs
def modular_kernel(n, mat, p, b):
    # Row reduction without discarding higher congruences prematurely.
    rows=[list(v) for v in mat]
    have=[]
    q=p**(b+1)
    while q>1 and rows:
        non=[]
        while rows:
            v=rows.pop()
            j=next((i for i,x in enumerate(v) if x%p), None)
            if j is None:
                if any(v):non.append(v)
                continue
            f=pow(v[j],-1,q)
            v=[t*f%q for t in v]
            have.append([t%p for t in v])
            if len(have)==n:return []
            # Eliminate this variable from all unpivoted rows including nonunits.
            for t,r in enumerate(rows):
                if r[j]:rows[t]=[(x-r[j]*y)%q for x,y in zip(r,v)]
            for t,r in enumerate(non):
                if r[j]:non[t]=[(x-r[j]*y)%q for x,y in zip(r,v)]
        rows=[[x//p for x in v] for v in non]
        q//=p
    return kernel(n,have,p)



from collections import Counter

def second(d,p,counts,lifts,info=False):
    V,U=digits(p,d,counts,lifts)
    A,B,piv,pairs=spanlow(d,p,U)
    m=len(pairs);g=(d-1)//2;n=2*g;D=d-2;eta=(-1)**(d-1)
    require(m>0)
    # K on the support only.
    K={}
    for j,b in enumerate(piv):
        if b<g:continue
        f=[eta*a%p for a in A[j][::-1][:g]]
        val=[sum(x*y for x,y in zip(f,row))%(p*p) for row in zip(*V[:g])]
        require(all(x%p==0 for x in val))
        val=[x//p for x in val]
        for i,a in enumerate(piv):
            if a+b<n:continue
            z=sum(x*y for x,y in zip(B[i],val))%p
            require((i,j) not in K or z==K[i,j],"K",d,p,i,j,z,K.get((i,j)))
            K[i,j]=z
            K[j,i]=-eta*z%p
    if info:
        print(d,p,counts,piv,'free',m,'K nonzeros',sum(z!=0 for z in K.values()))
    # triples (column,index,coefficient)
    zvars=[[] for k in range(g)]
    for t,(i,j) in enumerate(pairs):
        zvars[j].append((i,t,1))
        if i!=j:zvars[i].append((j,t,eta))
    def N(i,j):
        v=Counter()
        for k in range(g):
            if A[k][j]:
                for h,t,z in zvars[k]:
                    v[t]+=eta*A[h][n-1-i]*z*A[k][j]
        return [(t,s%p) for t,s in v.items() if s%p]
    S=[N(i,i+1) for i in range(g-1)]
    def eqs():
        for k,b in enumerate(piv):
            col=V[b]
            pivt=min(b,n-1-b)
            for i in range(k,g):
                row=[0]*m+[x*y%p for x,y in zip(B[i],col)]
                if i==k:row[m+pivt]-=1
                for l in range(g-1):
                    for t,h in S[l]:
                        row[t]+=h*B[i][l]*col[l+1]
                for j,t,h in zvars[k]:row[t]-=h*K[i,j]
                yield [x%p for x in row]
    sol=kernel(g+m,eqs(),p)
    rank=m-len(kernel(m,[x[:m] for x in sol],p))
    if info:print('residual',rank,'total dimension',len(sol))
    return A,B,N,pairs,sol

def extended(d,p=3):
    require(d%2==0 and p==3)
    g=(d-1)//2
    D=d-2
    b=2
    while d-1+b >= (p-1)*p**(b+1):b+=1
    t=1
    while p**t<=D+2*t:
        if t==1 and d%p==0:
            require(d%9!=0 and d==78)
        else:
            require((D+2*t)%p**t!=0,"outside",t)
        t+=1
    A,B,N,pairs,sol=second(d,p,(0,),(0,))
    m=len(pairs)
    print("order",d,"cutoff",b,"pairs",m,"solution",len(sol),"Z rank",m-len(kernel(m,[v[:m] for v in sol],p)),flush=True)
    modulus=p**(b+1)
    def f(i,j):
        x,y=g-i,g-j
        if (x+y)%2:return 0
        q=(x+y)//2
        return mod(Fraction(-(-1)**g*p**b*comb(x+y,x),q),modulus)
    F=[[f(i,j) for j in range(g)] for i in range(g)]
    require(F==list(map(list,zip(*F))))
    w=[1]+[0]*b
    for _ in range(d//2):
        h=[(x+y)%p for x,y in zip(w,[0]+w)]
        for i in range(1,b+1):h[i]=(h[i]+h[i-1])%p
        w=h
    v=[(-1)**i*x%p for i,x in enumerate(w)]
    @lru_cache(None)
    def raw(i,j):return N(i,j)
    @lru_cache(None)
    def changed(i,j):
        if i==j:return [a[m+i] for a in sol]
        co=Counter()
        for k in range(i,j):
            for l in range(k+1,j+1):
                for h,z in raw(k,l):
                    co[h]+=w[k-i]*z*v[j-l]
        return [sum(row[h]*z for h,z in co.items())%p for row in sol]
    extra={(i,j):n+len(sol) for n,(i,j) in enumerate((i,j) for j in range(g)
                for i in range(max(0,j-b),j+1))}
    width=len(extra)+len(sol)+int(d==78)
    def eqs():
        for i in range(g):
            for j in range(i+1,g):
                z=[(B[x][i]*B[y][j]-B[y][i]*B[x][j])%p for x,y in pairs]
                row=[-p**b*(sum(a*c for a,c in zip(u,z))%p) for u in sol]+[0]*(width-len(sol))
                if d==78 and i==0:row[-1]=p*f(-1,j)
                for a,h,sign in ((i,j,1),(j,i,-1)):
                    for k in range(max(0,a-b-1),a+1):
                        term=sign*p**max(0,a-k-1)*F[k][h]
                        if term%modulus:
                            for l,x in enumerate(changed(k,a)):
                                row[l]+=term*x
                            if (k,a) in extra:row[extra[k,a]]+=term*p
                yield [x%modulus for x in row]
    K=modular_kernel(width,eqs(),p,b)
    proj=[[sum(x*y for x,y in zip(col,k))%p for col in zip(*sol)] for k in K]
    print('final dimension',m+g-len(kernel(m+g,proj,p)),'Z rank',m-len(kernel(m,[r[:m] for r in proj],p)),flush=True)
    require(not any(any(r[:m]) for r in proj),'survivor')

if __name__=='__main__':
    f=[5,2,7,5,7,2,0,1,2,3,3,1,4,6,0,5,3,2,0,3,4,4,1,1,4,7,6,6,6,4,1,1]
    for i in range(36):
        first=sum(x*comb(74,i-j) for j,x in enumerate(f) if j<=i)
        second_sum=sum(x*comb(j,l)*comb(74,i-l)*pow(5,74-i+l,9)
                       for j,x in enumerate(f) for l in range(min(i,j)+1))
        require((first+second_sum)%9==0,"witness",i)
    print("order 74: explicit primitive mod 9 kernel witness verified")
    for d in (74,76,78,80):extended(d)
