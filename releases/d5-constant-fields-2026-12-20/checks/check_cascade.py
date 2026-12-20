"""Exact low-cost checks of the fifth-power filtered differences.
No third-party packages.  p=31 uses direct partial sums through p^3.
For an arbitrary odd prime with known E_p, use the cubic Q instead.
"""
from math import comb

def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ordp(x,p):
    if x==0: return 10**6
    v=0
    while x%p==0:
        x//=p
        v+=1
    return v

def interp(y,p,N):
    # interpolate consecutive nodes 1,...,N modulo p^N, N<=p
    mod=p**N
    d=y.copy()
    u=[0]*N
    f=[1]
    for j in range(N):
        for k,a in enumerate(f):
            u[k]=(u[k]+a*d[0])%mod
        if j+1==N:break
        inv=pow(j+1,-1,mod)
        d=[(b-a)*inv%mod for a,b in zip(d,d[1:])]
        f=[(a-(j+1)*b)%mod for a,b in zip([0]+f,f+[0])]
    for x,b in enumerate(y,1):
        require((sum(a*x**k for k,a in enumerate(u))-b)%mod==0, 'check 29')
    return u

def sample(kmax,p,mod,targets):
    # terms a_k=(-1)^k alpha_k^5 computed by stripping p before division
    targets=set(targets)
    unit=1
    v=0
    s=0
    out={}
    for k in range(kmax+1):
        a=pow(unit,5,mod)*p**(5*v)%mod
        if k in targets:
            out[k]=(s,unit,v)
        s=(s+a)%mod
        u,t=1+2*k,2+2*k
        while u%p==0:
            v+=1
            u//=p
        while t%p==0:
            v-=1
            t//=p
        require(v>=0, 'check 51')
        unit=-unit*u*pow(t,-1,mod)%mod
    return out

def check(p,coef,offset,N):
    # coef ordered by ascending powers, offset=9 or 11
    n=len(coef)-1
    mod=p**N
    hi=p**(offset+N+10)
    targets={i*p**j for i in range(1,N+1) for j in range(n+1)}
    targets|={(k-1)//2+1 for k in targets if k%2}
    data=sample(max(targets),p,hi,targets)
    y=[]
    z=[]
    for i in range(1,N+1):
        _,u,v=data[i]
        _,t,w=data[p*i]
        require(v==w, 'check 68')
        require((u*p**v - comb(2*i,i)*pow(-4,-i,hi))%hi==0, 'check 69')
        require((t*p**w - comb(2*p*i,p*i)*pow(-4,-p*i,hi))%hi==0, 'check 70')
        # U_0^5 evaluated using adjacent digit ratios
        y.append(pow(t*pow(u,-1,mod),5,mod))
        L=sum(c*data[i*p**j][0] for j,c in enumerate(coef))
        power=p**(offset+5*v+5*ordp(i,p))
        require(L%power==0, 'check 75')
        b=pow(u*(i//p**ordp(i,p)),5,mod)
        z.append(-(L//power)*pow(b,-1,mod)%mod)
    U=interp(y,p,N)
    Z=interp(z,p,N)
    require(U[0]==1, 'check 80')
    # Vh = p^5 U h(pz), J=U J(pz), R=(Z_P/p^offset)/J
    J=[1]
    R=[Z[0]]
    for k in range(1,N):
        J.append(sum(U[k-i]*J[i]*p**i for i in range(k))*pow(1-p**k,-1,mod)%mod)
        R.append((Z[k]-sum(J[k-i]*R[i] for i in range(k)))%mod)
    for f in (U,Z,J,R):
        require(all(v%p**i==0 for i,v in enumerate(f)), 'check 88')
    # test half endpoints without reusing interpolation values as ordinates
    for i in range(1,N+1,2):
        a=(i-1)//2
        unit=comb(2*a,a)*pow(-4,-a,hi)%hi
        val=ordp(i,p)+ordp(unit,p)
        k=p**(offset+N+5*val)
        L=sum(c*data[(i*p**j+1)//2][0] for j,c in enumerate(coef))
        t=-i*pow(2,-1,k)%k
        b=pow(-unit*t,5,k)
        require((L+b*p**offset*sum(r*t**j for j,r in enumerate(Z)))%k==0, 'check 98')
    print(f'p={p} P={coef} offset={offset} terms={max(targets)} interpolation_nodes={N} half_checks={(N+1)//2}')
    print('R[n]/p^n mod p =', [r//p**i%p for i,r in enumerate(R)])
    print('extra ords =', ['>='+str(N-i) if r==0 else ordp(r,p)-i for i,r in enumerate(R)])
    for h in range(N-1):
        if R[h]%(p**(h+1)):
            continue
        # C_h/p modulo p^L by cancellation of the explicit p-powers.
        L=min(8,N-h-1)
        modzero=p**L
        coeff=[]
        for j in range(L+1):
            v=R[h+j]//p**(h+1)
            for k in range(j+1,j+h+1):
                v*=1-p**k
            coeff.append(v%modzero)
        require(coeff[1]%p and all(c%p==0 for c in coeff[2:]), 'check 114')
        xi=0
        for k in range(L):
            roots=[xi+a*p**k for a in range(p) if
                   sum(c*(xi+a*p**k)**i for i,c in enumerate(coeff))%p**(k+1)==0]
            require(len(roots)==1, 'check 119')
            xi=roots[0]
        print(f'h={h} (C_h/p) mod p: {coeff[0]%p}+{coeff[1]%p}x, xi={xi} mod {p}^{L} ord(xi)={ordp(xi,p)}')
        if (p,h)==(13,0): require(xi==414062055, 'check 122')
    return R

if __name__=='__main__':
    check(31,[-31**4,0,1],9,31)
    # ordinary p=7, eps=-1, delta=1, nu=-1, D=-30, E=-79
    check(7,[7**6,(-7**2)*(-79),79,1],11,7)
    # ordinary p=13, eps=1, delta=-1, nu=-1, E=-231
    check(13,[13**6,39039,231,1],11,13)
