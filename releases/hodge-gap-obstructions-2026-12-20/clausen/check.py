"""Integer checks for (1). No use of a predicted value of c in the recurrence."""
from fractions import Fraction as Q
from math import comb, factorial

def check(v,*tag):
    if not v:
        raise ArithmeticError(tag)

def stripped(x,p):
    check(x>0,x,p)
    k=0
    while x%p==0:
        x//=p
        k+=1
    return x,k

def ordp(x,p,E):
    x%=p**E
    return E if not x else stripped(x,p)[1]

def nxt(u,p):
    b=-u.numerator*pow(u.denominator,-1,p)%p
    return (u+b)/p,min(b,p-1-b)

def coeffs(u,p,n,M):
    a,b=u.numerator,u.denominator
    unit,ex=[1],[0]
    for i in range(1,n):
        t,k=stripped((a+b*(i-1))*(b*i-a),p)
        v,j=stripped(2*(b*i)**2,p)
        unit.append(unit[-1]*t*pow(v,-1,M)%M)
        ex.append(ex[-1]+k-j)
    return unit,ex

def frobenius(u,v,p,q,D,E):
    # g(x) = sum_{b<q} a_{qx+b}(u) / a_x(v), v=u^(r).
    # At integer nodes compute both factors with p-powers separated.
    M=p**E
    check(D-(D-1)//(p-1)>=E)
    T=M*p**stripped(factorial(D-1),p)[1]
    au,eu=coeffs(u,p,q*D,T)
    av,ev=coeffs(v,p,D,T)
    y=[]
    for i in range(D):
        check(min(eu[q*i:q*(i+1)])>=ev[i])
        y.append(sum(au[j]*p**(eu[j]-ev[i]) for j in range(q*i,q*(i+1)))*pow(av[i],-1,T)%T)
    # Newton at 0,...,D-1: high monomials leave integral remainders.
    rem=[0]*D
    fall=[1]
    for j in range(D):
        fac,k=stripped(factorial(j),p)
        x,res=divmod(y[0],p**k)
        check(res==0)
        for i,a in enumerate(fall):
            rem[i]=(rem[i]+x*pow(fac,-1,M)*a)%M
        y=[(t-s)%T for s,t in zip(y,y[1:])]
        fall=[(a-j*b)%M for a,b in zip([0]+fall,fall+[0])]
    # Eliminate D_v f = x^2 f(x) - (x^2+x+nu)/2 f(x+1)
    nu=v*(1-v)
    n=nu.numerator*pow(nu.denominator,-1,M)%M
    for i in range(D-3,-1,-1):
        f=rem[i+2]%M
        rem[i+2]-=2*f
        for j in range(i+1):
            b=f*comb(i,j)
            rem[j+2]+=b
            rem[j+1]+=b
            rem[j]+=b*n
    check(all(a%M==0 for a in rem[1:]),'nonconstant transfer',u,p)
    return rem[0]%M

def sums(u,p,N,M):
    units,ex=coeffs(u,p,N,M)
    v=[a*p**d%M for a,d in zip(units,ex)]
    pref=[0]
    for a in v:
        pref.append((a+pref[-1])%M)
    return lambda n:sum(v[i]*pref[n-i] for i in range(n))%M

def run(a,b,p,L,E=21):
    u=Q(a,b)
    v,h=nxt(u,p)
    r=1
    if h%2==1:
        v,h1=nxt(v,p)
        if h1%2==0: return
        r=2
    w=u
    hs=[]
    while True:
        w,d=nxt(w,p)
        hs.append(d)
        if w==u:break
    q=p**r
    M=p**E
    c=frobenius(u,v,p,q,32,E)
    check(ordp(c,p,E)==r-1,'wrong multiplier valuation')
    if r==2 and v in (u,1-u) and nxt(u,p)[0] in (u,1-u):
        check(c==M-p,'wrong stationary multiplier')
    lens=[1,2,3,4,p]
    A=sums(u,p,max(lens)*p**L,M)
    B=sums(v,p,max(lens)*p**(L-r),M)
    vals=[]
    for s in range(r,L+1):
        err=[(A(m*p**s)-c*c*B(m*p**(s-r)))%M for m in lens]
        vals.append(min(ordp(t,p,E) for t in err))
        check(vals[-1]>=3*s+1-r,u,v,p,s,vals)
    print(f'p={p}, u={u}, digits={hs}, r={r}, u_r={v}, c mod p^5={c%p**5}, min ord (s={r}..{L})={vals}',flush=True)

if __name__=='__main__':
    # Includes nontrivial parameter cycles and transitions with a zero threshold.
    for p in [5,7,11,13]:
        L={5:5,7:4,11:3,13:3}[p]
        H=(p-1)//2
        for d in sorted({2,3,4,6,p-1,p+1}):
            if d%p: run(1,d,p,L)
        for ds in dict.fromkeys([(1,1,0),(1,1,p-2),(0,1,1),(2,1,0),(1,1,2),(1,1,H),(H,H,1),(0,H,H),(1,1,H,H)]):
            run(sum(d*p**i for i,d in enumerate(ds)),p**len(ds)-1,p,L)
