from mixed_scan import *

def invmat(A):
    h=len(A)
    M=[r+[int(i==j) for i in range(h)] for j,r in enumerate(A)]
    for j in range(h):
        k=next(i for i in range(j,h) if M[i][j])
        M[k],M[j]=M[j],M[k]
        M[j]=[x*pow(M[j][j],-1,7)%7 for x in M[j]]
        for k in range(h):
            if k!=j:M[k]=[(x-M[k][j]*y)%7 for x,y in zip(M[k],M[j])]
    return [r[h:] for r in M]

def mulmat(A,v):return [sum(x*y for x,y in zip(r,v))%7 for r in A]
def basis(n,i):return [int(j==i) for j in range(n)]
def curve(C,D,v):
    n=len(C)
    for _ in range(6):
        w=[mulmat(C,x) for x in v]
        a=any(x[0] for x in w)
        b=any(x[-1] for x in v)
        u=v+[basis(n,0)]*a+[list(zip(*D))[-1]]*b
        if rank([list(s) for s in u])==rank([list(s) for s in v]):break
        v=[list(s) for s in u]
    return v

def piv(L,rev=False):
    A=[r[::-1] if rev else r[:] for r in L]
    I=[]
    for j in range(len(L[0])):
        i=next((i for i,r in enumerate(A) if r[j]),None)
        if i is None:continue
        v=A.pop(i)
        v=[x*pow(v[j],-1,7)%7 for x in v]
        A=[[(t-r[j]*b)%7 for t,b in zip(r,v)] for r in A]
        I.append(len(v)-j if rev else j+1)
    return sorted(I)
def limits(C,L):
    lo=piv(L,True)
    hi=piv([mulmat(C,r) for r in L])
    return lo,hi
def analyze(C,V):
    n=len(C)
    D=invmat(C)
    W=curve(C,D,[basis(n,0),mulmat(D,basis(n,0))])
    A=curve(C,D,[mulmat(D,V)])
    return A,W
def ext(L,k):
    l=len(L[0])
    dim=rank(L)
    if k==dim:
        yield L
    else:
        assert k==dim+1
        free=[i for i in range(l) if i+1 not in piv(L)]
        for h,i in enumerate(free):
            for x in product(range(7),repeat=len(free)-h-1):
                u=basis(l,i)
                for j,y in zip(free[h+1:],x):u[j]=y
                yield L+[u]
def avail(C,L,k,side):
    vals=set()
    for B in ext(L,k):
        lo,hi=limits(C,B)
        if any(a>b for a,b in zip(lo,hi)):continue
        a=max(sum(lo),k*(k+1)//2+side*k,2*k)
        b=sum(hi)
        vals.update(range(a,b+1))
    return vals
def cut(C,V):
    n=len(C)
    A,W=analyze(C,V)
    res=set()
    for j in range(rank(A),n-rank(W)+1):
        assert j<=rank(A)+1 and n-j<=rank(W)+1
        for h in avail(C,A,j,1):
            if n*(n+1)//2-h in avail(C,W,n-j,0):
                res.add((j,h))
    return res
def third():
    for k,x,y,n in [(1,23,6,5),(1,24,5,5)]:
        U=rows(k,x,y)
        C=[r[1:n+1] for r in center(U)[1:n+1]]
        D=invmat(C)
        A,W=analyze(C,[r[0] for r in U[1:n+1]])
        a,w=A[0],W[1]
        dt=(a[-2]*pow(a[-1],-1,7)-w[-2]*pow(w[-1],-1,7))%7
        v=[(dt*r[-2]-(i==1)*U[2][0]*pow(U[1][0]*C[-1][0],-1,7))%7 for i,r in enumerate(D)]
        def extras(L):
            for B in ext(L,3):
                lo,hi=limits(C,B)
                if sum(lo)<=9<=sum(hi) and all(i<=j for i,j in zip(lo,hi)):
                    if rank(A+W+B+[v])==rank(A+W+B):yield B[-1]
        assert not list(extras(A))
        (b,)=list(extras(W))
        L=W+[b]
        assert limits(C,L)==([1,3,5],[1,3,5])
        b=[(j-b[-1]*pow(w[-1],-1,7)*i)%7 for i,j in zip(w,b)]
        b[0]=0
        b=[t*pow(b[2],-1,7)%7 for t in b]
        a=mulmat(C,b)
        J=a[3]*pow(a[2],-1,7)%7
        assert b==[0,b[1],1,0,0] and (b[1],J)=={23:(6,3),24:(1,0)}[x]
        print('inverse difference',k,x,y,v,'W column',b,'J',J)
        assert C[-1][0] and not any(r[0] for r in C[:-1])
        C=[r[1:] for r in center(U)[1:]]
        D=invmat(C)
        A,W=analyze(C,[r[0] for r in U[1:]])
        assert D[5][4]==0 and D[5][5]
        assert rank(A)>=3 and C[5][0]==0 and W[1][4] and not W[1][5]

def run():
    low=Counter()
    leftover=[]
    empty=[]
    harder=[]
    for k,x,y,s,units,f in test2():
        if len(units)==1:
            empty.append((k,x,y))
            continue
        U=rows(k,x,y)
        trials=[]
        for n in units[1:]:
            C=[r[1:n+1] for r in center(U)[1:n+1]]
            V=[r[0] for r in U[1:n+1]]
            A,W=analyze(C,V)
            if rank(A)+rank(W)>n:
                low[n]+=1
                break
            trials.append((n,C,V,A,W))
        else:
            leftover.append((k,x,y))
            for n,C,V,A,W in trials:
                if n-rank(A)-rank(W)<=1 and not cut(C,V):break
            else:harder.append((k,x,y))
    print('first count',sum(low.values())+len(empty)+len(leftover),'all singular',empty)
    print('rank eliminations',dict(low),'further tests',len(leftover),'left',harder)
    assert empty==[(44,2,1),(45,0,1),(45,0,3),(47,0,1)]
    assert harder==[(1,23,6),(1,24,5),(43,3,0)]
    U=rows(43,3,0)
    C=[r[1:] for r in center(U)[1:]]
    A,W=analyze(C,[r[0] for r in U[1:]])
    assert A[0][4] and W[1][4] and not A[0][5] and not W[1][5]
    assert U[1][0] and C[3][0] and not any(r[0] for r in C[:3])
    print('fifth pivot obstruction',A[0],W[1])
    third()

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
