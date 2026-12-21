"""Independent tests of the two final no-deletion classes at seven.

No imports from the proposed lift code. The free-orbit digit routine solves
the shifted weight equation. Compression uses integer powers and rational
row reduction. The Jacobian comes from five truncated logarithms/ratios.
"""
from fractions import Fraction
from itertools import product, permutations, combinations
from collections import defaultdict
from math import prod
from functools import cache
import transfer as raw


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mv(A,x):
    return [dot(r,x) for r in A]


def mm(A,B):
    return [[dot(r,c) for c in zip(*B)] for r in A]


def ident(N):
    return [[int(i==j) for j in range(N)] for i in range(N)]


def inverse(A):
    n = len(A)
    B = [list(map(Fraction,r+s)) for r,s in zip(A,ident(n))]
    for i in range(n):
        j = next(j for j in range(i,n) if B[j][i])
        B[i],B[j] = B[j],B[i]
        B[i] = [a/B[i][i] for a in B[i]]
        for j in range(n):
            if i!=j:
                B[j] = [a-B[j][i]*b for a,b in zip(B[j],B[i])]
    return [r[n:] for r in B]


def mod(x,M):
    return x.numerator*pow(x.denominator,-1,M)%M


def inv(A,M):
    return [[mod(x,M) for x in r] for r in inverse(A)]


def det(A,M):
    n=len(A)
    return sum((-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])*
               prod(A[i][j] for i,j in enumerate(p)) for p in permutations(range(n)))%M


def actual(tag,x,h,alt):
    k,t,u,V,W,H,J = x
    L = 7**h
    if alt:
        V += L//7
        W += 2*L//7
    t += L*(6+(tag+2-t-2*k)%6)
    k += L*(6 if alt else 12)
    u += L*(10 if alt else 9)
    counts = (k,u-V,t-V-W,V,W)
    assert min(counts)>=0
    assert (t+2*k-tag-2)%6==0 and t>=9
    return counts


@cache
def data(v):
    U=raw.matrix((),v,7)
    M=7**6
    A=[[7**i*x for x in r] for i,r in enumerate(U)]
    # Normalize a row from evaluation at 1 after six complete applications.
    row=[1]*len(U)
    for _ in range(6):
        row=[dot(row,c)%M for c in zip(*A)]
    row=[x*pow(row[0],-1,M)%M for x in row]
    C=[[(x-r[0]*y)%M for x,y in zip(r[1:],row[1:])] for r in U[1:]]
    q=[r[0]%M for r in U[1:]]
    return C,q


@cache
def head(v,n,h):
    C,q=data(v)
    M=7**h
    S=[[7**i*x for x in r] for i,r in enumerate(C,1)]
    P=S
    for _ in range(4):
        P=mm(P,S)
    L=inverse([r[:n] for r in P[:n]])
    pi=mm(L,P[:n])
    assert all(x.denominator%7 for r in pi for x in r)
    # D and q come from the low rows after projecting the actual scaled map.
    projected=mm(pi,[a[:n]+[7**j*q[j-1]] for j,a in enumerate(S,1)])
    Z=[[mod(x/7**i,M) for x in row] for i,row in enumerate(projected,1)]
    return [r[:-1] for r in Z],[r[-1] for r in Z]


def equations(D,q,H,J,M):
    B=inv(D,M)
    y=mv(B,q)
    w=[r[0] for r in B]
    assert q[0]%7 and y[4]%7 and w[4]%7
    a=[7**i*x for i,x in enumerate(q)]
    z=[0,H,1,7*J,0]
    c=mv(D,a)
    R=[[q[i],7**(4-i)*y[i],c[i]] for i in range(5)]
    out=[det([R[0],R[i],R[4]],M) for i in (1,2,3)]
    for b in (ident(5)[0],z):
        r=mv(D,b)
        X=[[w[i],z[i],7**(i+1)*r[i]] for i in range(5)]
        for indices,e in (((1,2,4),2),((2,3,4),4)):
            d=det([X[i] for i in indices],M*7**e)
            assert not d%7**e
            out.append(d//7**e)
    return out


def mul(a,b,M):
    return [dot(a,b[i::-1])%M for i in range(6)]


def div(a,b,M):
    y=[]
    for i,v in enumerate(a):
        y.append((v-dot(b[1:i+1],y[::-1]))*pow(b[0],-1,M)%M)
    return y


def derivative(b,i):
    wt={m:list(raw.wt(m)[b][:6]) for m in range(2,7)}
    if i in (3,4):
        d=div(wt[5],mul(wt[3],wt[4],49),49) if i==3 else div(wt[6],wt[4],49)
        assert [x%7 for x in d]==[1,0,0,0,0,0]
        d[0]-=1
        return [x//7 for x in d]
    g=wt[(2,4,3)[i]]
    g=[0]+[x*pow(g[0],-1,7)%7 for x in g[1:]]
    f=[1]+[0]*5
    L=[0]*6
    for j in range(1,6):
        f=mul(f,g,7)
        L=[(x+(-1)**(j-1)*pow(j,-1,7)*y)%7 for x,y in zip(L,f)]
    return L


def differential(tag,i):
    v=(1,6 if tag==23 else 5,tag,0,0)
    U=raw.matrix((),v,2)
    F=[[0]*6 for j in range(6)]
    for b in range(2):
        f=derivative(b,i)
        for m,n in enumerate(v,2):
            f=mul(f,list(raw.power(m,n,b)[:6]),7)
        for j in range(6):
            for r,z in enumerate(f):
                F[r][j]+=z
            f=[(b*x+y)%7 for x,y in zip(f,[0]+f)]
    d=[[0]*5 for _ in range(5)]
    for j in range(1,6):
        lam=U[0][j]*pow(U[0][0],-1,7)%7
        dl=(F[0][j]-lam*F[0][0])*pow(U[0][0],-1,7)%7
        for r in range(1,6):
            d[r-1][j-1]=(F[r][j]-lam*F[r][0]-dl*U[r][0])%7
    return d,[r[0]%7 for r in F[1:]]


def candidates(cols,b):
    buckets=defaultdict(list)
    for x in product(range(7),repeat=3):
        key=tuple(dot(x,r)%7 for r in zip(*cols[:3]))
        buckets[key].append(x)
    for y in product(range(7),repeat=4):
        key=tuple((-v-dot(y,r))%7 for v,r in zip(b,zip(*cols[3:])))
        for x in buckets[key]:
            yield x+y


def residue_span(V):
    return {tuple(x%7 for x in mv(list(zip(*V)),a)) for a in product(range(7),repeat=len(V))}


def pivots(V,right):
    d=len(V)
    minors=[a for a in combinations(range(5),d)
            if det([[v[i] for i in a] for v in V],7)]
    return tuple(i+1 for i in (max if right else min)(minors))


def residual_spaces(tag,base):
    v=actual(tag,base,1,False)
    C,q=head(v,5,1)
    e=ident(5)[0]
    E=inv(C,7)
    u=[x%7 for x in mv(E,q)]
    w=[r[0] for r in E]
    c=C[4][0]
    assert c*q[0]*w[4]*u[4]%7 and not any(r[0] for r in C[:4])
    for z in [u,w]:
        assert pivots([e,z],1)==pivots([mv(C,e),mv(C,z)],0)==(1,5)
    alpha=(u[3]*pow(u[4],-1,7)-w[3]*pow(w[4],-1,7))%7
    beta=q[1]*pow(c*q[0],-1,7)%7
    test=tuple((alpha*r[3]-beta*(i==1))%7 for i,r in enumerate(E))
    common=residue_span([e,u,w])
    assert len(common)==343
    def trial(z):
        # e,z are normalized by the first and last coordinates. Use all
        # projective representatives supported in the middle three rows.
        for t in product(range(7),repeat=3):
            if next((a for a in t if a),0)!=1:
                continue
            f=(0,*t,0)
            L=[e,z,f]
            I=pivots(L,1)
            J=pivots([mv(C,s) for s in L],0)
            if not (sum(I)<=9<=sum(J)) or any(i>j for i,j in zip(I,J)):
                continue
            if any(tuple((x-i*y)%7 for x,y in zip(test,f)) in common for i in range(7)):
                yield f,I,J
    assert not list(trial(u))
    (F,)=list(trial(w))
    f,I,J=F
    b=mv(C,f)
    assert I==J==(1,3,5) and f[2] and b[2]%7
    assert (f[1]*pow(f[2],-1,7)%7,b[3]*pow(b[2],-1,7)%7)==base[-2:]
    C6,q6=head(v,6,1)
    E6=inv(C6,7)
    assert C6[5][0]==E6[5][0]==E6[5][4]==0 and E6[5][5] and E6[4][0]
    u6=mv(E6,q6)
    assert q6[0] and u6[-1]%7 and len(residue_span([ident(6)[0],u6,[r[-1] for r in E6]]))==343
    print('class',tag,'difference vector',test,'W pivots',I,'H,J',base[-2:])


def audit(tag,base,h):
    M=7**h
    step=M//7
    v=actual(tag,base,h,False)
    D,q=head(v,5,h)
    H,J=base[-2:]
    E=equations(D,q,H,J,M)
    assert all(not x%step for x in E)
    b=[x//step for x in E]
    cols=[]
    for i in range(7):
        if i<5:
            dQ,dq=differential(tag,i)
            B=[[x+step*y for x,y in zip(r,s)] for r,s in zip(D,dQ)]
            z=[x+step*y for x,y in zip(q,dq)]
        else:
            B,z=D,q
        A=equations(B,z,H+step*(i==5),J+step*(i==6),M)
        cols.append([((x-y)//step)%7 for x,y in zip(A,E)])
    # Check the derivative in seven directions and on simultaneous lifts
    # with redistributed orbit counts, including the inconsistent h=3 test.
    for y in ident(7)+[[6]*7,list(range(7)),[4,0,5,6,4,2,1]]:
        x=tuple(a+t*(step//7 if j in (3,4) else step) for j,(a,t) in enumerate(zip(base,y)))
        D1,q1=head(actual(tag,x,h,True),5,h)
        A=equations(D1,q1,*x[-2:],M)
        assert A==[(a+step*dot(y,d))%M for a,d in zip(E,zip(*cols))]
    sols=list(candidates(cols,b))
    assert len(sols)==(7 if h==2 else 0)
    keep=[]
    p=[]
    for y in sols:
        x=tuple(a+t*(step//7 if j in (3,4) else step) for j,(a,t) in enumerate(zip(base,y)))
        v=actual(tag,x,h,False)
        assert not any(equations(*head(v,5,h),*x[-2:],M))
        for n in (5,6):
            assert head(v,n,h)==head(actual(tag,x,h,True),n,h)
        C,_=head(v,6,2)
        w=inv(C,49)[5][0]
        assert (w==0)==(det([r[:5] for r in C[1:]],49)==0)
        p.append(w)
        if not w:
            keep.append(x)
    print('class',tag,'h',h,'Hensel',len(sols),'w6',sorted(p),'survivors',keep)
    return keep


def boundary(tag,base):
    for h in (2,3):
        L=7**h
        k=8 if tag==23 else 1
        t=9 if tag==23 else 10
        # Restore phase via k only, keeping the minimum possible t.
        k+=7*(((tag+2-t-2*k)%6)//2)
        u=base[2]+49
        assert (t+2*k-tag-2)%6==0
        V,W=2,3
        x=(k,t,u,V,W,base[5],base[6])
        original=(k,u-V,t-V-W,V,W)
        for n,h0 in ((5,h),(6,2)):
            assert head(original,n,h0)==head(actual(tag,x,h,True),n,h0)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    for tag,base in ((23,(1,2,6,0,0,6,3)),(24,(1,3,5,0,0,1,0))):
        boundary(tag,base)
        residual_spaces(tag,base)
        assert not any(equations(*head(actual(tag,base,1,False),5,1),*base[-2:],7))
        k=audit(tag,base,2)
        if tag==23:
            assert not k
        else:
            assert k==[(8,31,19,3,3,15,0)]
            assert not audit(tag,k[0],3)
