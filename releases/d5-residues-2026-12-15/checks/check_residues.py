"""Integer calculations for the eta congruences and the five zero primes."""
from math import comb, factorial, isqrt


def need(test, detail):
    if not test:
        raise ValueError(detail)


def check_sturm():
    N=96
    for r,powers,divisor in [(1,(-1,12,-5),1),(3,(5,0,1),4),
                              (5,(-5,12,-1),-2),(7,(1,0,5),8)]:
        a=[0]*(N+1)
        a[r]=1
        for d,e in zip([8,16,32],powers):
            for j in range(d,N+1,d):
                for _ in range(abs(e)):
                    if e>0:
                        for i in range(N,j-1,-1):
                            a[i]-=a[i-j]
                    else:
                        for i in range(j,N+1):
                            a[i]+=a[i-j]
        row=[]
        for m in range(1,N+1):
            if m%8!=r:
                need(a[m]==0,m)
                continue
            sig=sum(i for i in range(1,m+1) if m%i==0)
            need(sig%divisor==0 and (a[m]-sig//divisor)%4==0,(r,m))
            row.append((a[m]-sig//divisor)//4)
            if r==1:
                # Projection of the two weight-three Eisenstein series.
                A=B=0
                for d in range(1,m+1,2):
                    if m%d==0:
                        t=(-1)**((d-1)//2)*d*d
                        A+=t
                        B+=t*(-1)**((d*d-1)//8+(m-1)//8)
                T=4*sum(isqrt(m-16*y*y)**2==m-16*y*y
                        for y in range(1,isqrt(m)//4+1,2))
                need((a[m]-7*A+6*B-5*T)%32==0,("mod 32",m))
                print("REFINE",m,a[m],A,B,T,sep=",")
        print("STURM",r,*row,sep=",")


def euler(limit):
    a={0:1}
    for i in range(1,isqrt(limit)+2):
        for d in [-1,1]:
            j=i*(3*i+d)//2
            if j<=limit:
                a[j]=(-1)**i
    return a


def seventh(limit):
    # A*C^5 = q^7 P(q^8) P(q^32)^2 P(q^32)^3.
    # Compute P(t)^5 by sparse Euler and Jacobi expansions.
    u=limit//4
    P=euler(u)
    tri={j*(j+1)//2:(-1)**j*(2*j+1) for j in range(isqrt(2*u)+1)}
    a=[0]*(u+1)
    for i,x in P.items():
        for j,y in P.items():
            if i+j<=u:
                a[i+j]+=x*y
    h=[0]*(u+1)
    for i,x in enumerate(a):
        if x:
            for j,y in tri.items():
                if i+j<=u:
                    h[i+j]+=x*y
    A=euler(limit)
    return lambda k:sum(x*h[(k-i)//4] for i,x in A.items() if i<=k and (k-i)%4==0)


def exceptional(p):
    # For k<=6p-1 (<p^2/2), v_p(binomial(2k,k)) is 0 or 1.
    # Compute a_(pj+i)/a_j modulo p^6, where j<6.
    M=p**6
    v=0
    current=1
    table=[]
    for j in range(6):
        base=pow(-1024,j,M)*pow(comb(2*j,j),-5,M)%M
        row=[]
        for i in range(p):
            k=p*j+i
            if k:
                num,den=1-2*k,2*k
                if num%p==0:
                    num//=p
                    v+=1
                if den%p==0:
                    den//=p
                    v-=1
                current=current*num*pow(den,-1,M)%M
            need(v==(i>(p-1)//2),(p,k))
            row.append(pow(current*p**v,5,M)*base%M)
        table.append(row)
    y=[sum(row)%M for row in table]
    need(all(t%p**4==0 for t in y),("mod p^4",p))
    b=[t//p**4%p for t in y]
    # Interpolate the degree-four polynomial by Lagrange products.
    B=[0]*5
    for i in range(5):
        c=[b[i]]
        for j in range(5):
            if i==j:
                continue
            d=pow(i-j,-1,p)
            c=[(v-j*u)*d%p for u,v in zip(c+[0],[0]+c)]
        B=[(s+t)%p for s,t in zip(B,c)]
    def at(x):
        return (((B[4]*x+B[3])*x+B[2])*x+B[1])*x+B[0]
    need(at(5)%p==b[5],("sample 5",p))
    delta=sum((-1)**(5-j)*comb(5,j)*sum(t*at(p*j+i) for i,t in enumerate(row))
              for j,row in enumerate(table))%M
    need(delta%p**5==0,("fifth difference",p))
    z=delta//p**5*pow(2*factorial(5),-1,p)%p
    print("ZERO",p,b[0],z,sep=",")
    need(b[0] and z,("zero initial digit",p))


def main():
    check_sturm()
    d7=seventh(200000//8)
    primes=[p for p in range(31,200000,32) if all(p%j for j in range(3,isqrt(p)+1,2))]
    extra=[p for p in primes if not d7(p//8)]
    need(extra==[31,2111,14591,44159,160319],extra)
    for p in extra:
        exceptional(p)
    print("ETA_AND_ENDPOINTS_OK",48,len(primes),len(extra),sep=",")


if __name__=="__main__":
    main()
