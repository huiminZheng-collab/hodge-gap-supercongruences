"""Adversarial off-center checks for the full rank-four reflection, not only its fixed point."""
from fractions import Fraction as Q
from math import comb, factorial
from check import check, stripped, nxt, coeffs

def test(p,u,z,D=34,E=24):
    M=p**E
    T=M*p**stripped(factorial(D-1),p)[1]
    check(D-(D-1)//(p-1)>=E)
    new,h=nxt(u,p)
    check((new.numerator*2-new.denominator)%p)
    a=new.numerator*pow(new.denominator,-1,M)%M
    b=1-a
    k=(pow(2,-1,M)-a)%M
    kin=(pow(2,-1,M)-u.numerator*pow(u.denominator,-1,M))%M
    C=(z**p+(1-z)**p)
    t=z**p*pow(C,-1,M)%M
    rho=z*pow(1-z,-1,M)%M
    r=t*pow(1-t,-1,M)%M
    au,eu=coeffs(u,p,p*D,T)
    av,ev=coeffs(new,p,D,T)
    # Basis transformation on the three vectors (1, x, 1+x);
    # x and 1+x map to -rho*x and 1-rho*x.
    def value(P,x):
        y=0
        for j in reversed(P):y=(y*x+j)%M
        return y
    def derivative(P,x):
        return value([j*P[j] for j in range(1,len(P))],x)
    def interp(y):
        P=[0]*D
        fall=[1]
        for j in range(D):
            fac,s=stripped(factorial(j),p)
            x,res=divmod(y[0],p**s)
            check(res==0)
            for i,c in enumerate(fall):P[i]=(P[i]+x*pow(fac,-1,M)*c)%M
            y=[(t-s)%T for s,t in zip(y,y[1:])]
            fall=[(a-j*b)%M for a,b in zip([0]+fall,fall+[0])]
        return P
    def matrix(z,t,s):
        # s determines the source vector e0+s*x, or s*x.
        iv=pow(1-t,-1,M)
        phi=[]
        for d in range(p):
            # coeffs() contains powers of 1/2, cancel before inserting z and C.
            W=[]
            for n in range(D):
                m=p*n+d
                W.append(au[m]*pow(av[n],-1,T)*p**(eu[m]-ev[n])*pow(2,m-n,T)*pow(z,d,T)*pow(C,n,T)%T)
            phi.append(interp(W))
        def column(I,J):
            # Weight for g(x)=S(I+J*x)
            w=[]
            for d,Qd in enumerate(phi):
                w.append([(x*(I+J*d)+y*J*p)%M for x,y in zip(Qd,[0]+Qd)])
            g=[sum(q)%M for q in zip(*w)]
            rem=g[:]
            f=[0]*(D-2)
            for j in range(D-3,-1,-1):
                fj=f[j]=iv*rem[j+2]%M
                rem[j+2]-=fj
                for i in range(j+1):
                    q=t*comb(j,i)*fj
                    rem[i+2]+=q
                    rem[i+1]+=q
                    rem[i]+=q*a*b
            A,B=rem[0]%M,rem[1]%M
            check(all(x%M==0 for x in rem[2:]))
            def carry(x,y,deriv=False):
                left=[value(P,x) for P in w]
                right=[(derivative if deriv else value)(P,y) for P in w]
                return sum(left[i]*right[j] for i in range(p) for j in range(p-i,p))%M
            half=pow(2,-1,M)
            # For H(x,-1-x), interpolate with no further losses by working
            # polynomially mod p^E, then exact division by B_t.
            def add(P,Q):
                return [(x+y)%M for x,y in zip(P+[0]*(len(Q)-len(P)),Q+[0]*(len(P)-len(Q)))]
            def mul(P,Q):
                H=[0]*(len(P)+len(Q)-1)
                for i,x in enumerate(P):
                    for j,y in enumerate(Q):H[i+j]=(H[i+j]+x*y)%M
                return H
            def change(P,alpha,beta):
                H=[0]
                for a0 in reversed(P):H=add(mul(H,[beta,alpha]),[a0])
                return H
            tail=[0]
            W=[change(P,-1,-1) for P in w]
            for i in range(p):
                for j in range(p-i,p):tail=add(tail,mul(w[i],W[j]))
            J=[0]*(len(tail)-2)
            for j in range(len(J)-1,-1,-1):
                x=J[j]=-tail[j+2]*pow(t,-1,M)%M
                tail[j+2]+=t*x
                tail[j+1]+=t*x
                tail[j]+=t*a*b*x
            check(all(x%M==0 for x in tail),u,p,z,'anti-diagonal remainder')
            plus=add(g,[A,B])
            Q0=mul(change(f,1,1),change(plus,-1,-1))
            J=add(J,[(-x*half)%M for x in add(Q0,change(Q0,-1,-1))])
            diff=[value(J,n) for n in range(len(J))]
            choose=Q(1)
            P=0
            for j in range(1,len(J)+1):
                choose*=(-new+1-j)/j
                P=(P-diff[0]*choose.numerator*pow(choose.denominator,-1,M))%M
                diff=[(t-s)%M for s,t in zip(diff,diff[1:])]
            hy=(-carry(-a,-b,True)-half*t*(1-2*b)*value(f,1-b)*value(plus,-a))%M
            lam=(hy*pow(t*(1-2*b),-1,M)-P)%M
            return A,B,lam
        c0=column(1,0)
        c1=column(0,s)
        c2=column(1,s)
        check((c0[0]*c1[1]-c0[1]*c1[0]-s*p*(1-t)*pow(1-z,-1,M))%M==0,u,z,p,'det')
        return c0,c1,c2
    L=matrix(z,t,1)
    R=matrix(1-z,1-t,-rho)
    for ((A,B,l),(A1,B1,l1)),j in zip(zip(L,R),(0,1,1)):
        eps=(-1)**h
        check((A-eps*A1)%M==0 and (r*B+eps*B1)%M==0,u,z,p,'rank2')
        correction=(k*pow(1-t,-2,M)*B**2-j*kin*pow(1-z,-2,M)*p**2)%M
        check((l+l1+correction)%M==0,u,z,p,'rank4',j)
    return p,u,z,h,L[0][2]%(p**8),R[0][2]%(p**8),(k*pow(1-t,-2,M)*L[0][1]**2)%(p**8)

if __name__=='__main__':
    print('p u z h Lambda0(z) Lambda0(1-z) correction (last three mod p^8, full checks mod p^24)')
    for p in [5,7,11,13]:
        for u in [Q(1,4),Q(1,3),Q(1,p+1),Q(1+p,p**3-1),Q((p-1)//2+p,p**3-1)]:
            for z in [2,3]:
                print(*test(p,u,z))
