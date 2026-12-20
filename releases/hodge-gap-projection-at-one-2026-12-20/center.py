"""Tests on the central indices. Only the standard library is required."""
from itertools import product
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
def modular_kernel(n, mat, p):
    # Row reduction without discarding higher congruences prematurely.
    rows=[list(v) for v in mat]
    have=[]
    q=p**3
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


@lru_cache(None)
def block(p,x,y):
    # Twice the two positive arguments are x and y.
    if (x+y)%(2*(p-1)):return 0
    q=(x+y)//(2*(p-1))
    b=sum((-1)**u*comb(q,u)*binom(Fraction(-x,2)+p*u-1,q-1)
          for u in range((x-1)//(2*(p-1))+1))
    return mod(Fraction((-1)**q*p*p,q)*b,p**3)

@lru_cache(None)
def liftF(p,d,P1):
    # Extend down to index -3. We only read entries with one index nonnegative.
    g,D=(d-1)//2,d-2
    P=[1,P1,P1*P1*pow(2,-1,p)%p]
    def entry(i,j):
        return (-1)**(D-i)*sum((-p)**a*p**b*P[a]*P[b]*
                    block(p,D-2*i+2*a,D-2*j+2*b)
                    for a in range(3) for b in range(3-a) if a+b+max(0,-i,-j)<=2) %p**3
    return {(i,j):entry(i,j) for i in range(-3,g) for j in range(-3,g) if i>=0 or j>=0}

def compressed(d,p,U):
    A,B,piv,pairs=spanlow(d,p,U)
    g=(d-1)//2; n=g*2
    eta=(-1)**(d-1)
    def shape(i,j,x,y,M):
        return (M[x][i]*M[y][j]+(eta*M[y][i]*M[x][j] if x!=y else 0))%p
    # Inverse change from pivot coordinates to the low rows of the output.
    Z={(i,j):[shape(i,j,x,y,B) for x,y in pairs] for i in range(g) for j in range(g)}
    # The first g rows include the low block and the cross terms.
    @lru_cache(None)
    def N(i,j):
        return [eta*shape(n-1-i,j,x,y,A)%p for x,y in pairs]
    return Z,N,pairs

def shear_system(d,p,U,P1,outer=False):
    g,D=(d-1)//2,d-2
    Z,N,pairs=compressed(d,p,U)
    m=len(pairs)
    if m==0:return m,[],N
    F=liftF(p,d,P1)
    low=-2 if outer else 0
    # Extra digits in the first two superdiagonals, including omitted inputs.
    ext={(i,j):m+g+l for l,(i,j) in enumerate((i,j) for j in range(g)
                        for i in range(max(low,j-2),j))}
    width=m+g+len(ext)
    def equation(i,j):
        r=[-p*p*x for x in Z[i,j]]+[0]*(width-m)
        r[m+i]+=F[i,j]
        r[m+j]-=F[i,j]
        for h in (1,2,3):
            for a,b,z in ((i-h,i,F[i-h,j]),(j-h,j,-F[i,j-h])):
                if a<low:continue
                if a>=0 and z:
                    for l,x in enumerate(N(a,b)):r[l]+=p**(h-1)*z*x
                if h<3:r[ext[a,b]]+=p**h*z
        if d%2:
            for x in range(max(0,g-3),g):
                for y in range(max(0,g-3),g):
                    c=F[i,x]*p**(g-1-x)
                    t=F[y,j]*p**(g-1-y)
                    require(c%(p*p)==t%(p*p)==0,'cross')
                    z=(c//(p*p))*(t//(p*p))%p
                    if z:
                        for l,v in enumerate(N(x,2*g-1-y)):r[l]-=p*p*z*v
        return [t%(p**3) for t in r]
    # One triangle suffices by symmetry.
    mat=[equation(i,j) for i in range(g) for j in range(i+(d%2==0),g)]
    K=modular_kernel(width,mat,p)
    # Project the solution space to the first m+g variables.
    basis=kernel(m+g,kernel(m+g,(x[:m+g] for x in K),p),p)
    return m,basis,N

def residual(d,p,U,V,N,m,row):
    g=(d-1)//2
    pi=row[m:]
    def n(i,j):
        return sum(x*y for x,y in zip(row,N(i,j)))%p
    s=[n(i,i+1) for i in range(g-1)]
    res=[]; piv={}
    def red(x):
        for b in sorted(piv,reverse=True):
            if x[b]:x=[(a-x[b]*y)%p for a,y in zip(x,piv[b])]
        return x
    for j in range(g):
        col=[n(i,j) for i in range(j)]
        t=[sum(V[i][k]*v for i,v in enumerate(col))%(p*p) for k in range(g-1)]
        require(all(v%p==0 for v in t),'not in kernel')
        b=U[j]
        r=[((pi[i]-pi[j])*b[i]+s[i]*b[i+1]-t[i]//p)%p for i in range(g-1)]
        res+=red(r)
        v=red(b[:-1])
        if any(v):
            k=max(i for i,t in enumerate(v) if t)
            piv[k]=[x*pow(v[k],-1,p)%p for x in v]
    return res

@lru_cache(None)
def power_table(g,p):
    return tuple(tuple((i+k,comb(i+k,i)%p) for k in range(p-1,(g+1)*(p-1)+g,p-1)
                       if comb(i+k,i)%p) for i in range(g))

def low_rank(d,p,c):
    g=(d-1)//2
    data=[pow(2,-1,p)]*(d-2*sum(c))
    for j,a in enumerate(c):
        data+=[-j,1+j]*a
    F=[1]
    for a in data:
        for j in range(1,(a-1)%p+1):
            t=pow(j,-1,p)
            F=[(x+t*y)%p for x,y in zip(F+[0],[0]+F)]
    require(len(F)==1+d*(p-1)//2,'degree')
    return not kernel(g,([sum(F[b-j]*v for b,v in pairs if 0<=b-j<len(F))%p
                          for j in range(g)] for pairs in power_table(g,p)),p)

def test(d,p,c,outer=False):
    g=(d-1)//2
    require(5<=d and d+1<(p-1)*p**3 and 2*sum(c)<=d and len(c)==p//2, "range")
    # Quick test from the first g monomials using ordinary translates.
    if p>=5 and low_rank(d,p,c):
        return (0,0,0)
    V,U=digits(p,d,c,(0,)*len(c))
    # P1 mod p
    delta=Fraction(d,2)
    params=[pow(2,-1,p)]*(d-2*sum(c))
    for j,a in enumerate(c):params+=[-j,1+j]*a
    q2=sum(a*b for i,a in enumerate(params) for b in params[:i])
    t=mod(binom(delta,2)-q2,p)
    aggregate=[]; nv=0
    for P1 in range(t,p*p,p):
        m,K,N=shear_system(d,p,U,P1,outer)
        aggregate+=K
        if d-2+2< p**2*(p-1):
            # A change of P1 by p contributes zero on all used strips.
            break
    if not aggregate or not any(any(v[:m]) for v in aggregate):return (0,0,0)
    basis=kernel(m+g,kernel(m+g,aggregate,p),p)
    remain=0;dim=0
    for lifts in product(*(range(p if t else 1) for t in c)):
        nv+=1
        V,Y=digits(p,d,c,lifts)
        require(Y==U,'lifts')
        rows=[residual(d,p,U,V,N,m,v) for v in basis]
        sol=kernel(len(basis),zip(*rows),p)
        for v in sol:
            if any(sum(a*b for a,b in zip(v,r))%p for r in list(zip(*basis))[:m]):
                remain+=1;break
        dim=max(dim,len(sol))
    return (nv,remain,dim)

def patterns(size, slots):
    if not slots:
        yield ()
    else:
        for a in range(size+1):
            for tail in patterns(size-a,slots-1):
                yield (a,)+tail

def run(p):
    totals=[0]*4
    print("p h patterns entering-second-digit lifts retained-pair",flush=True)
    for h in range(5,51):
        counts=[0]*4
        for z in patterns(h//2,p//2-1):
            data=(0,)+z
            pad=int(not any(z) and (h==p*p or (p==3 and h==27)))
            if pad:
                # The unpadded choice is nonordinary. Keep one of the deleted pairs.
                require(digits(p,h,data,(0,)*len(data))[1][0][0]==0,"nonordinary")
            n,remain,dim=test(h+2*pad,p,(pad,)+z,True)
            require(not remain,"unresolved",p,h,z,n,remain,dim)
            counts=[x+y for x,y in zip(counts,(1,int(n>0),n,pad))]
        require(counts[0]==comb(h//2+p//2-1,p//2-1),"count")
        print(p,h,*counts,flush=True)
        totals=[x+y for x,y in zip(totals,counts)]
    print(p,"total",*totals,flush=True)
if __name__=="__main__":
    for prime in (3,5,7):
        run(prime)
    q=digits(7,60,(0,0,11),(0,0,0))[1]
    require(q[0][:2]==[1,6] and q[1][:2]==[5,1],"example")
    require(not kernel(29,zip(*(q[i] for i in range(29))),7),"example rank")
    print("p 7 d 60 first two rows 1 5 / 6 1 full low rank 29")
