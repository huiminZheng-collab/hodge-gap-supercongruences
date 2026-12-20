if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")

# Python 3, standard library. Direct character sums over F_{13^e}.
from itertools import product
from math import gcd

def logs(e):
    # x^e - 2 irreducible: 2 generates F13^*. In degree 1 use F13 itself.
    assert [pow(2,k,13) for k in (4,6,12)] == [3,12,1]
    def mul(a,b):
        z=[0]*e
        for i in range(e):
            for j in range(e):
                z[(i+j)%e]+=a[i]*b[j]*(2 if i+j>=e else 1)
        return tuple(x%13 for x in z)
    for g in product(range(13),repeat=e):
        if not any(g): continue
        x=(1,)+(0,)*(e-1)
        log={}
        while x not in log:
            log[x]=len(log)
            x=mul(x,g)
        if len(log)==13**e-1:
            print(f"e={e} primitive generator={g}, low coefficient first")
            return [log.get(((1-a[0])%13,)+tuple((-i)%13 for i in a[1:]),None) for a in log]
    raise AssertionError("primitive element not found")

def pair(L,m):
    # Multiply each conjugate-pair convolution by 2, taking twice its real part.
    n=len(L)
    table={2:[2,-2],3:[2,-1,-1],4:[2,0,-2,0]}[m]
    tab=[table[j%m] for j in range(-n,n)]
    R=[]
    for k in range(n):
        # i=0, j=0 give zero and are skipped
        s=sum(tab[L[i]-L[k-i]] for i in range(1,n) if i!=k)
        assert not s%2
        R.append(s//2)
    return R

def tripletrace(a,b,t):
    n=len(a)
    C=[sum(x*a[k-i] for i,x in enumerate(a)) for k in range(n)]
    return -sum(x*b[((n//2 if t==-1 else 0)-i)%n] for i,x in enumerate(C))

def polynomial(T,rank):
    # rank 4 or 6, in both cases T contains 3 traces
    a=[1]
    for i in range(1,4):
        x=-sum(a[i-j]*T[j-1] for j in range(1,i+1))
        assert not x%i
        a.append(x//i)
    if rank==4:
        if a[3]!=13**5*a[1]: return None
        return a+[13**10]
    return a+[13**5*a[2],13**10*a[1],13**15]

def modmul(a,b,f,p):
    n=len(f)-1
    out=[0]*(2*n-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    for k in range(n*2-2,n-1,-1):
        c=out[k]*pow(f[-1],-1,p)
        for j,v in enumerate(f):
            out[j+k-n]=(out[j+k-n]-c*v)%p
    return [x%p for x in out[:n]]

def pgcd(a,b,p):
    a,b=a[:],b[:]
    while True:
        while a and not a[-1]: a.pop()
        while b and not b[-1]: b.pop()
        if not b or not a: return max(len(a),len(b))-1
        if len(a)<len(b):
            a,b=b,a
        u=a[-1]*pow(b[-1],-1,p)
        for j,x in enumerate(b):
            a[j+len(a)-len(b)]=(a[j+len(a)-len(b)]-u*x)%p

def verify(f,p):
    n=len(f)-1
    f=[x%p for x in f]
    assert f[-1]
    x=[0,1]+[0]*(n-2)
    y=x
    report=[]
    for i in range(1,n+1):
        z=y
        for _ in range(p-1): z=modmul(z,y,f,p)
        y=z
        if i<=n//2:
            diff=[(u-v)%p for u,v in zip(y,x)]
            d=pgcd(f,diff,p)
            report.append(d)
            assert d==0
    assert y==x
    print(f"mod {p} coefficients={f} gcd degrees={report}, Frobenius^{n} fixes x")

def main():
    traces=[[],[]]
    for e in range(1,4):
        L=logs(e)
        a,b,c=pair(L,2),pair(L,3),pair(L,4)
        traces[0].append(tripletrace(b,c,-1))
        traces[1].append(tripletrace(a,b,1))
    print("full traces for tau=-1,1 respectively",traces)
    P=polynomial(traces[0],6)
    print("tau=-1 pure polynomial",P)
    verify(P,43)
    ok=[]
    for s in (1,-1):
        T=[t-(s*13**2)**i for i,t in enumerate(traces[1],1)]
        Q=polynomial(T,4)
        print(f"tau=1, Tate sign {s}, pure traces",T,"reciprocal check",Q is not None)
        if Q is not None: ok.append(Q)
    assert len(ok)==1
    print("tau=1 pure polynomial",ok[0])
    verify(ok[0],43)

if __name__=="__main__": main()
