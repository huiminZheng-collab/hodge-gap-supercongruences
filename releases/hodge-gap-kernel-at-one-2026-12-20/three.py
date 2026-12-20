"""Three-adic projection certificate, using the same low rows as bands.py.

Standard library, Python 3.10 or newer. All residue patterns are generated.
"""
from fractions import Fraction as Q
from math import comb
from functools import lru_cache
from bands import low_rows, kernel, times_linear, first_system, strip, require

def reduce_num(x,m):
    return x.numerator*pow(x.denominator,-1,m)%m

@lru_cache(None)
def choose(a,n):
    s=Q(1)
    for i in range(n):
        s*=Q(a-i,i+1)
    return s

def data(d,a):
    g,D=(d-1)//2,d-2
    params=[0,1]*a+[2]*(d-2*a)
    U=low_rows(params,3)
    q=[1]
    for j in params:q=times_linear(q,j,1,3)
    delta=Q(d,2)
    p1=reduce_num(choose(delta,2)-q[-3],3)
    p2=reduce_num((choose(delta,3)+p1*(choose(delta-1,2)-q[-3])-q[-4])/2,3)
    # Orthogonal basis of correction note, section 5.
    for i in range(d//2,D+1):
        j=D-i
        v=[sum(q[j+k+1]*(-1)**k*comb(k,b) for k in range(b,D+2-j))%3 for b in range(g)]
        U[i]=[(x+2*sum(c*U[t][l] for t,c in enumerate(v)))%3 for l,x in enumerate(U[i])]
    require(bool(U[0][0]) == bool(a or d%2==0),'ordinarity',d,a)
    return U,p1,p2

@lru_cache(None)
def coeff(d,i,k,m,b):
    g=(d-1)//2
    s=i-k+m+b
    if s%2:return 0
    j=s//2
    t=k-b
    v=(g-1-t)//2
    require(0<=v<j,'range')
    w=sum((-1)**u*comb(j,u)*choose(t-Q(d,2)+3*u,j-1) for u in range(v+1))
    return reduce_num((-1)**(i+j)*Q(9*3**(m+b),j)*w,27)

def correction(d,p1,p2):
    g,e,D=(d-1)//2,d//2,d-2
    P=[1,p1,p2];V=[1,-p1,p1*p1-p2]
    R={(i,k):sum(V[m]*P[b]*coeff(d,i,k,m,b) for m in range(3) for b in range(3-m))%27
            for i in range(e,D+1) for k in range(g)}
    for i,k in R:
        require((R[i,k]+(-1)**(d-1)*R[D-k,D-i])%27==0,'symmetry',d,i,k)
    return R

def modular_kernel(n, mat):
    # Row reduction without discarding higher congruences prematurely.
    rows=[list(v) for v in mat]
    have=[]
    q=27
    while q>1 and rows:
        non=[]
        while rows:
            v=rows.pop()
            j=next((i for i,x in enumerate(v) if x%3), None)
            if j is None:
                if any(v):non.append(v)
                continue
            f=pow(v[j],-1,q)
            v=[t*f%q for t in v]
            have.append([t%3 for t in v])
            if len(have)==n:return []
            # Eliminate this variable from all unpivoted rows including nonunits.
            for t,r in enumerate(rows):
                if r[j]:rows[t]=[(x-r[j]*y)%q for x,y in zip(r,v)]
            for t,r in enumerate(non):
                if r[j]:non[t]=[(x-r[j]*y)%q for x,y in zip(r,v)]
        rows=[[x//3 for x in v] for v in non]
        q//=3
    return kernel(n,have,3)

def actions(d,U,first):
    g,e,D=(d-1)//2,d//2,d-2
    eta=(-1)**(d-1)
    for row in first:
        Z=[[0]*g for _ in range(g)]
        for c,(x,y) in zip(row,strip(d,3)):
            Z[x][y]=c
            Z[y][x]=eta*c%3
        def entry(i,j):
            return sum(U[i][x]*sum(a*b for a,b in zip(t,U[j])) for x,t in enumerate(Z))%3
        A={(j,b):eta*entry(D-j,b)%3 for j in range(g) for b in range(j+1,min(j+4,g))}
        T={(j,h):eta*entry(D-j,h)%3 for j in range(max(0,g-3),g) for h in range(e,min(D+1,g+3))}
        yield Z,A,T

def matrix(d,terms,p1,p2):
    g,e,D=(d-1)//2,d//2,d-2
    R=correction(d,p1,p2)
    # Unknown higher digits on the first two superdiagonals.
    ext=[(j,b) for j in range(g) for b in range(j+1,min(g,j+3))]
    for i in range(e,D+1):
        for k in range(g):
            a={}
            for h in range(1,4):
                if i+h<=D:
                    index=(D-i-h,D-i)
                    a[index]=a.get(index,0)+3**(h-1)*R[i+h,k]
                if k>=h:
                    index=(k-h,k)
                    a[index]=a.get(index,0)-3**(h-1)*R[i,k-h]
            # The two factors exclude the common powers in the mixed term.
            cross={}
            for j in range(max(0,g-3),g):
                for h in range(e,min(D+1,g+3)):
                    left=R[i,j]*3**(g-j-1)
                    right=R[h,k]*3**(h-g)
                    require(left%9==right%9==0,'mixed')
                    cross[j,h]=left//9*(right//9)%3
            row=[]
            for Z,A,T in terms:
                x=sum(a[t]*A[t] for t in a)-9*sum(cross[t]*T[t] for t in cross)-9*Z[D-i][k]
                row.append(x%27)
            row.extend((int(j==D-i)-int(j==k))*R[i,k]%27 for j in range(g))
            row.extend(3*a.get(t,0)%27 for t in ext)
            yield row

def case(d,a):
    g=(d-1)//2
    U,p1,p2=data(d,a)
    if not U[0][0]:return (1,0,0,0,0,0)
    first=first_system(d,3,U)
    if not first:return (0,1,0,0,0,0)
    terms=list(actions(d,U,first))
    nonzero=False
    k=len(first)
    for v in (p1,p1+3,p1+6):
        mat=list(matrix(d,terms,v,p2))
        n=len(mat[0])
        K=modular_kernel(n,mat)
        # Any combination with zero indicators must have zero Z.
        homog=kernel(len(K),zip(*(row[k:k+g] for row in K)),3)
        for t in homog:
            require(all(sum(c*r[i] for c,r in zip(t,K))%3==0 for i in range(k)),
                    'denominator at least two',d,a,v)
        if not any(any(row[:k]) for row in K):continue
        nonzero=True
        if a:continue
        require(d in (24,26),'unexpected exception',d,a,v)
        for row in K:
            require(row[k]==row[k+2],'pivots 0 and 2',d,v)
            for j in (0,1):
                require(sum(c*L[j,2] for c,(_,L,_) in zip(row[:k],terms))%3==0,
                        'column two',d,v)
    if not nonzero:return (0,0,1,0,0,3)
    if a:return (0,0,0,1,0,3)
    return (0,0,0,0,1,3)

if __name__=='__main__':
    print('d cases nonordinary support integral one-digit column-two systems-mod-27')
    total=[0]*7
    for d in range(5,32):
        stats=[case(d,a) for a in range(d//2+1)]
        row=[len(stats)]+[sum(t) for t in zip(*stats)]
        require(row[0]==sum(row[1:6]),'count',d)
        print(d,*row,flush=True)
        total=[u+v for u,v in zip(total,row)]
    print('total',*total)
