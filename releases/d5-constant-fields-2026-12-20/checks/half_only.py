"""Independent half-length computation for the boundary series.
No imports from the project. Central binomial numbers are exact integers.
"""
from math import prod


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def solve(M, p, mod):
    n = len(M)
    for j in range(n):
        i = next(i for i in range(j,n) if M[i][j] % p)
        M[j], M[i] = M[i], M[j]
        inv = pow(M[j][j],-1,mod)
        M[j] = [a*inv % mod for a in M[j]]
        for i in range(n):
            if i != j:
                M[i] = [(a-M[i][j]*b) % mod for a,b in zip(M[i], M[j])]
    return [u[n] for u in M], [u[n+1] for u in M]


def unitratio(x,y,p,mod):
    while y % p == 0:
        require(y and x % p == 0, 'check 22')
        y //= p
        x //= p
    return x*pow(y,-1,mod) % mod


def check(p,P,kappa,exceptional):
    n=p
    mod=p**n
    high=mod*p**(kappa+12)
    mlist=range(1,2*n,2)
    wants={m*p**e for m in mlist for e in range(len(P))}
    F={}
    b={}
    acc=0
    binom=1
    inv=1
    ratio=pow(-1024,-1,high)
    for j in range((max(wants)+1)//2):
        a=pow(binom,5,high)*inv % high
        acc=(acc+a) % high
        m=2*j+1
        if m in wants:
            F[m]=acc
            b[m]=a*pow(m,5,high)*pow(32,-1,high)%high
        inv=inv*ratio%high
        binom=binom*(4*j+2)//(j+1)
    M=[]
    for m in mlist:
        x=-m*pow(2,-1,mod)%mod
        u=unitratio(b[m*p],b[m]*p**5,p,mod)
        z=unitratio(-sum(c*F[m*p**i] for i,c in enumerate(P)),p**kappa*b[m],p,mod)
        M.append([pow(x,j,mod) for j in range(n)]+[u,z])
    U,Z=solve(M,p,mod)
    require(U[0]==1, 'check 56')
    # Solve U(z)B(z)=B(pz) for B=1/J. Multiply by Z.
    B=[1]
    for j in range(1,n):
        B.append(sum(U[j-i]*B[i] for i in range(j))*pow(p**j-1,-1,mod)%mod)
    R=[sum(Z[j-i]*B[i] for i in range(j+1))%mod for j in range(n)]
    require(all(v%p**j==0 for j,v in enumerate(R)), 'check 62')
    r=[v//p**j for j,v in enumerate(R)]
    print(p, 'coefficients', [v%p for v in r])
    require([h for h,v in enumerate(r) if v%p==0]==list(exceptional), 'check 65')
    for h,want in exceptional.items():
        require(n-h-1>=8 and r[h+1]%p, 'check 67')
        C=[(r[h+j]*p**j*prod(1-p**k for k in range(j+1,j+h+1)))//p for j in range(n-h)]
        def val(x,precision):
            return sum(y*x**i for i,y in enumerate(C)) % precision
        x=0
        for e in range(8):
            lifts=[x+p**e*d for d in range(p) if val(x+p**e*d,p**(e+1))==0]
            require(len(lifts)==1, 'check 74')
            x=lifts[0]
        print('root',p,h,x,'mod',p**8)
        require(x==want, 'check 77')
    # X P for m=1 half length fits when m=p is among the nodes.
    actual=sum(c*F[p**(1+i)] for i,c in enumerate(P))
    est=-b[p]*p**kappa*sum(v*pow(-p*pow(2,-1,mod)%mod,i,mod) for i,v in enumerate(Z))
    require((actual-est)%(mod*p**(kappa+5))==0, 'check 81')


if __name__=='__main__':
    check(31,[-31**4,0,1],9,{6:776164285766,13:700604036665})
    for p,E,nu,exc in [(13,-231,-1,{0:414062055}),(7,-79,-1,{})]:
        check(p,[-nu*p**6,nu*p*p*E,-E,1],11,exc)
    print("independent half-length checks passed")
