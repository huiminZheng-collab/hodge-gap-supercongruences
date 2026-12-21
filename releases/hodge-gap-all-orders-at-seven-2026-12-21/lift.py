"""Hensel test on the two remaining large paired classes."""
from mixed_digits import digit,mul,power
from functools import cache
from itertools import product
from collections import Counter

def matvec(C,v,M):
    return [sum(x*y for x,y in zip(r,v))%M for r in C]

def solve(C,U,M):
    n=len(C)
    B=[r+s for r,s in zip(C,U)]
    for i in range(n):
        j=next(j for j in range(i,n) if B[j][i]%7)
        B[i],B[j]=B[j],B[i]
        t=pow(B[i][i],-1,M)
        B[i]=[x*t%M for x in B[i]]
        for k in range(n):
            if i!=k:B[k]=[(u-B[k][i]*v)%M for u,v in zip(B[k],B[i])]
    return [r[n:] for r in B]

@cache
def unit(m,b,h):
    a=digit(m,b,14)
    return tuple(a[i]//7**i%7**h for i in range(h+5))

def raw(x,h,n0=5):
    M=7**h
    n=n0+h
    k,t,u,v,w=x[:5]
    # k, t, u, v, w. Adjust the phase of the digit-one constant.
    L=7**h
    y=[k,(u-v)%L,(t-v-w)%L,v,w]
    y[2]+=L*((target-y[2]-v-w-2*k)%6+6)
    U=[[0]*n for _ in range(n)]
    for b in range(2):
        a=(1,)+(0,)*(n-1)
        for m,e in enumerate(y,2):a=mul(a,power(unit(m,b,n-5)[:n],e,M),M)
        for j in range(n):
            for i in range(n):U[i][j]=(U[i][j]+a[i])%M
            a=tuple((b*t+z)%M for t,z in zip(a,(0,)+a))
    f=[1]+[0]*(n-1)
    for _ in range(h):
        f=[sum(7**i*f[i]*U[i][j] for i in range(n))%M for j in range(n)]
        f=[x*pow(f[0],-1,M)%M for x in f]
    return [[(u-r[0]*w)%M for u,w in zip(r[1:],f[1:])] for r in U[1:]],[r[0] for r in U[1:]]
def compress(x,h,n=5):
    C,q=raw(x,h,n)
    M=7**h
    P=[[0]*(h-1) for _ in range(n)]
    def red(v):
        return [(v[i]+sum(7**(j+n-i)*c*v[n+j] for j,c in enumerate(P[i])))%M for i in range(n)]
    for _ in range(h):
        B=list(map(list,zip(*(red(v) for v in zip(*C)))))
        D=[r[:n] for r in B]
        P=solve(D,[r[n:] for r in B],M)
    return D,red(q)
def eqs(x,h):
    D,q=compress(x,h)
    M=7**h
    u,w=zip(*solve(D,[[q[i],int(i==0)] for i in range(5)],M))
    Ca=matvec(D,[v*7**i for i,v in enumerate(q)],M)
    L,Y=[r[0] for r in solve([[q[0],7**4*u[0]],[q[4],u[4]]],[[Ca[0]],[Ca[4]]],M)]
    out=[(Ca[i]-L*q[i]-7**(4-i)*Y*u[i])%M for i in (1,2,3)]
    H,J=x[5:]
    f=matvec(D,[0,H,1,7*J,0],M)
    V=(w[1]-H*w[2])*pow(w[4],-1,M)%M
    R=(w[3]-7*J*w[2])*pow(w[4],-1,M)%M
    for c in ([r[0] for r in D],f):
        out.extend([(c[1]-7*H*c[2]-343*V*c[4])%M,(c[3]-J*c[2]-7*R*c[4])%M])
    return out

def solve_mod7(cols,rhs):
    t=len(cols)
    B=[list(x)+[b] for x,b in zip(zip(*cols),rhs)]
    piv=[]
    for j in range(t):
        i=len(piv)
        k=next((l for l in range(i,len(B)) if B[l][j]),None)
        if k is None:continue
        B[k],B[i]=B[i],B[k]
        B[i]=[x*pow(B[i][j],-1,7)%7 for x in B[i]]
        for k in range(len(B)):
            if k!=i:B[k]=[(x-B[k][j]*y)%7 for x,y in zip(B[k],B[i])]
        piv.append(j)
    if any(r[-1] for r in B[len(piv):]):return len(piv),[]
    free=[j for j in range(t) if j not in piv]
    z=[]
    for f in product(range(7),repeat=len(free)):
        v=[0]*t
        for j,u in zip(free,f):v[j]=u
        for i,j in enumerate(piv):v[j]=(B[i][-1]-sum(B[i][k]*v[k] for k in free))%7
        z.append(v)
    return len(piv),z
def incr(x,v,h):
    return [y+u*7**(h-2 if i in (3,4) else h-1) for i,(y,u) in enumerate(zip(x,v))]
def search():
    global target
    for t,u,H,J in ((23,6,6,3),(24,5,1,0)):
        target=(t+2)%6
        cases=[[1,t%7,u,0,0,H,J]]
        assert eqs(cases[0],1)==[0]*7
        for h in range(2,4):
            hits=[]
            before=0
            for x in cases:
                def loc(v):
                    z=eqs(incr(x,v,h),h)
                    assert all(y%7**(h-1)==0 for y in z)
                    return [y//7**(h-1) for y in z]
                b=loc([0]*7)
                cols=[[(a-c)%7 for a,c in zip(loc([int(i==j) for i in range(7)]),b)] for j in range(7)]
                rank,S=solve_mod7(cols,[(-c)%7 for c in b])
                before+=len(S)
                for v in S:
                    assert not any(loc(v))
                    z=incr(x,v,h)
                    D,_=compress(z,2,6)
                    if solve(D,[[int(i==0)] for i in range(6)],49)[5][0]:continue
                    hits.append(z)
            print(t,h,rank,before,len(hits),hits[:1])
            cases=hits
            if not cases:break
        assert not cases
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    search()
