"""Check both polarizations of the Clausen congruence, including alternating digit transitions."""
from fractions import Fraction as Q
from math import comb, factorial
from check import check, stripped, nxt, coeffs, ordp

def matrix_columns(u,p,E,D):
    v,h=nxt(u,p)
    M=p**E
    check(D-(D-1)//(p-1)>=E)
    T=M*p**stripped(factorial(D-1),p)[1]
    A,va=coeffs(u,p,p*D,T)
    B,vb=coeffs(v,p,D,T)
    nu=v*(1-v)
    nu=nu.numerator*pow(nu.denominator,-1,M)%M
    def column(i):
        y=[]
        for n in range(D):
            check(min(va[p*n:p*(n+1)])>=vb[n])
            y.append(sum(A[j]*p**(va[j]-vb[n])*j**i for j in range(p*n,p*(n+1)))*pow(B[n],-1,T)%T)
        # Ascending Newton interpolation via finite differences.
        R=[0]*D
        fall=[1]
        for j in range(D):
            d,k=stripped(factorial(j),p)
            f,res=divmod(y[0],p**k)
            check(res==0)
            for e,a in enumerate(fall):
                R[e]=(R[e]+a*f*pow(d,-1,M))%M
            fall=[(a-j*b)%M for a,b in zip([0]+fall,fall+[0])]
            y=[(b-a)%T for a,b in zip(y,y[1:])]
        for j in range(D-3,-1,-1):
            x=R[j+2]%M
            R[j+2]-=2*x
            for e in range(j+1):
                b=x*comb(j,e)
                R[e]+=b*nu
                R[e+1]+=b
                R[e+2]+=b
        m=(h+i)%2
        check(all(r%M==0 for k,r in enumerate(R) if k!=m),p,u,i,'support')
        check(ordp(R[m],p,E)==m,p,u,i,'valuation')
        return R[m]%M
    a,b=column(0),column(1)
    check((a*b-(-1)**h*p)%M==0,p,u,'determinant')
    return a,b

def values(u,p,N,M):
    # Prefix moments of 1,n,n^2. Independently compare the high-derivative formula
    # with the actual boundary K_M(B+B).
    unit,ex=coeffs(u,p,N,M)
    w=[a*p**e%M for a,e in zip(unit,ex)]
    nu=u*(1-u)
    nu=nu.numerator*pow(nu.denominator,-1,M)%M
    half=pow(2,-1,M)
    pref=[[0] for _ in range(3)]
    for i,a in enumerate(w):
        for j in range(3):
            pref[j].append((pref[j][-1]+a*i**j)%M)
    def Z(n):
        L=K=L1=L2=0
        for i,x in enumerate(w[:n]):
            j=n-1-i
            L+=x*pref[0][n-i]
            L1+=x*i*pref[1][n-i]
            K+=x*w[j]*((i*i+i+j*j+j+2*nu)*half%M)
            L2+=x*((i*i-i-2*nu)*pref[0][n-i]+(2*i-1)*pref[1][n-i]+pref[2][n-i])
        check((L1-K-half*L2)%M==0,u,p,n,'boundary')
        return L%M,(L1-K)%M
    return Z

def run(u,p,L,E=18):
    v,h=nxt(u,p)
    M=p**E
    ab=matrix_columns(u,p,E,28)
    check(ab==matrix_columns(u,p,E,32))
    mult=(1,2,p)
    X=values(u,p,p**L*max(mult),M)
    Y=values(v,p,p**(L-1)*max(mult),M)
    logs=[]
    for s in range(1,L+1):
        row=[E,E]
        for m in mult:
            z=X(m*p**s)
            zz=Y(m*p**(s-1))
            for i in [0,1]:
                j=(i+h)%2
                e=ordp(z[i]-ab[i]**2*zz[j],p,E)
                check(e>=3*s,p,u,v,s,m,i,j,e)
                row[i]=min(row[i],e)
        logs.append(tuple(row))
    print(f"p={p} u={u} u'={v} h={h} c mod p^5={tuple(x%p**5 for x in ab)} min ord pairs={logs}")

if __name__=="__main__":
    for p,L in [(5,5),(7,4),(11,3)]:
        H=(p-1)//2
        d={Q(1,k) for k in (2,3,4,6,p+1)}
        for a,b,c in [(1,0,1),(1,H,0),(1,2,1),(0,H,H),(H,H,1),(H,0,1),(1,1,H)]:
            d.add(Q(a+b*p+c*p*p,p**3-1))
        for u in sorted(d):
            run(u,p,L)
