"""Direct finite-field twisted traces versus digit reduction. Python 3.10+."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial
from functools import lru_cache

def check(b, msg):
    if not b:
        raise ValueError(msg)

def vp(x,p):
    if x==0:
        return 10**9
    n=0
    while x%p==0:
        x//=p
        n+=1
    return n

def scalar(a,mod):
    return a.numerator * pow(a.denominator,-1,mod) % mod

def mm(A,B,mod):
    return [[sum(a*b for a,b in zip(x,y))%mod for y in zip(*B)] for x in A]

def field(p,f):
    # X has order p^(2f)-1, which proves that the ring is a field.
    N=2*f
    order=p**N-1
    one=(1,)+(0,)*(N-1)
    for a in product(range(p),repeat=N):
        if not a[0]:
            continue
        T={one:0}
        v=one
        for j in range(1,order+1):
            v=tuple((x-v[-1]*y)%p for x,y in zip((0,)+v,a))
            if v in T:
                break
            T[v]=j
        if j==order and v==one:
            break
    else:
        raise ArithmeticError('no primitive polynomial')
    def sub1(x):
        return tuple((a-b)%p for a,b in zip(one,x))
    return [None if j==0 else T[sub1(x)] for x,j in T.items()]

@lru_cache(None)
def weights(p,f):
    # h=X^(q-1) generates the norm-one torus. rho=X^((q-1)/2).
    q=p**f
    z=field(p,f)
    ordinary=[0]+[(-1)**(z[k*(q+1)]//(q+1)) for k in range(1,q-1)]
    twisted=[0]
    for k in range(1,q+1):
        a=(z[k*(q-1)]+k-(q+1)//2)%(2*(q+1))
        check(a in (0,q+1),(p,f,k,a))
        twisted.append((-1)**(a//(q+1)))
    return tuple(ordinary),tuple(twisted)

def conv(A,B,sign):
    N=len(A)
    out=[0]*(2*N-1)
    for i,a in enumerate(A):
        for j,b in enumerate(B):
            out[i+j]+=a*b
    for i in range(N-1):
        out[i]+=sign*out[i+N]
    return tuple(out[:N])

@lru_cache(None)
def power(A,n,sign):
    if n==1:
        return A
    if n%2:
        return conv(power(A,n-1,sign),A,sign)
    B=power(A,n//2,sign)
    return conv(B,B,sign)

def traces(p,f,d):
    A,B=weights(p,f)
    return -power(A,d,1)[0],(-1)**(d//2)*power(B,d,-1)[0]

def remainders(N,d):
    # y=z+1/4. D(z-1/4)^k=(y-1/4)^d(y-1/2)^k-(y+1/4)^d(y+1/2)^k.
    R=[]
    for n in range(N):
        if n<d-1:
            R.append([Q(int(i==n)) for i in range(d-1)])
            continue
        k=n+1-d
        terms=[Q(0)]*(n+1)
        for a in range(d+1):
            for b in range(k+1):
                if (a+b)%2:
                    terms[n+1-a-b]-=Q(2*comb(d,a)*comb(k,b),4**a*2**b)
        check(terms[n]==-(d//2+k),'pivot')
        R.append([-sum(c*row[i] for c,row in zip(terms,R) if c)/terms[-1]
                  for i in range(d-1)])
    return R

def digit(p,d,prec):
    e=d//2
    N=max(prec+4,d)
    check(p**(N-prec+1)>N+1,'tail')
    mod=p**prec
    M=p**N
    big=M*p**vp(factorial(N-1),p)
    R=remainders(N,d)
    H=[[0]*N for _ in range(d-1)]
    for i in range(N):
        for b in range(p):
            k=p*i+b
            a=Q(comb(2*k,k),4**(k-i)*comb(2*i,i))
            v=pow(scalar(a,big),d,big)
            y=scalar(k+Q(1,4),big)
            for row in H:
                row[i]=(row[i]+v)%big
                v=v*y%big
    cols=[]
    for row in H:
        # Interpolate at z=0,...,N-1 in y=z+1/4.
        coeff=[0]*N
        poly=[1]
        for i in range(N):
            m=factorial(i)
            pk=p**vp(m,p)
            check(row[0]%pk==0,'interpolation')
            c=row[0]//pk*pow(m//pk,-1,M)%M
            for j,a in enumerate(poly):
                coeff[j]=(coeff[j]+a*c)%M
            row=[(b-a)%big for a,b in zip(row,row[1:])]
            t=scalar(i+Q(1,4),M)
            poly=[(a-t*b)%M for a,b in zip([0]+poly,poly+[0])]
        check(all(c%p**i==0 for i,c in enumerate(coeff)),'powers of p')
        col=[]
        for i in range(d-1):
            a=sum(c*b for c,b in zip(coeff,(r[i] for r in R)))
            col.append(scalar(a,mod))
        cols.append(col)
    L=list(map(list,zip(*cols)))
    check(all(x==0 for i,row in enumerate(L) for j,x in enumerate(row)
              if (i-j)%2),('parity',p,d))
    return L

def main():
    checks=ordinary=0
    for p,fmax in [(3,4),(5,3),(7,2),(11,2),(13,1),(17,1),(19,1),(23,1),(29,1)]:
        for d in range(4,17,2):
            prec=d+9
            mod=p**prec
            L=digit(p,d,prec)
            ordinary+=int(L[0][0]%p!=0)
            T=L
            results=[]
            for f in range(1,fmax+1):
                F,G=traces(p,f,d)
                check((F+G)%2==0,'halves')
                plus=sum(T[i][i] for i in range(0,d-1,2))
                minus=sum(T[i][i] for i in range(1,d-1,2))
                check((plus+minus-F)%mod==0,('trace',p,d,f,plus,minus,F))
                check((plus-minus-G)%mod==0,('twisted',p,d,f,plus,minus,G))
                results.append((F,G))
                checks+=1
                T=mm(T,L,mod)
            print('p',p,'d',d,'prec',prec,'pairs',results)
    print('matched pairs',checks,'ordinary matrices',ordinary)
if __name__=='__main__':
    main()
