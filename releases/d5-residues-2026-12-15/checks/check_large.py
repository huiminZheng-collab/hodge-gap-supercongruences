"""Optional streaming verification at two larger primes. No large arrays."""
from math import comb,isqrt


def need(cond,label):
    if not cond:
        raise ArithmeticError(label)


def check(p,expect):
    need(p%32==31 and all(p%d for d in range(2,isqrt(p)+1)),p)
    M=p**6
    moments=[]
    # start is a_(pj) / a_j. Each block uses one common denominator.
    start=1
    for j in range(6):
        k=p*j
        den=1
        num=start
        t0=num
        t1=t0*k%M
        t2=t1*k%M
        t3=t2*k%M
        t4=t3*k%M
        for x in range(k+1,k+p):
            mul=(2*x)**5
            den=den*mul%M
            num=-num*(2*x-1)**5%M
            t0=(t0*mul+num)%M
            v=num*x
            t1=(t1*mul+v)%M
            v*=x
            t2=(t2*mul+v)%M
            v*=x
            t3=(t3*mul+v)%M
            t4=(t4*mul+v*x)%M
        inv=pow(den,-1,M)
        moments.append([t*inv%M for t in (t0,t1,t2,t3,t4)])
        if j!=5:
            # The cancelled p^5 in the last step needs a fresh unit product.
            # Instead compute the next start as a direct product of p-units.
            # Reuse the current denominator and put the missing numerator
            # factor back by the product of the odd units in the block.
            top=1
            for y in range(2*k+1,2*k+2*p,2):
                if y%p:
                    top=top*y%M
            start=start*pow(top,5,M)*inv%M
    ys=[row[0] for row in moments]
    need(all(y%p**4==0 for y in ys),"first estimate")
    b=[y//p**4%p for y in ys]
    # Newton interpolation of Le/p^4.
    v=b[:]
    B=[0]*5
    basis=[1]
    for h in range(5):
        for i,x in enumerate(basis):
            B[i]=(B[i]+x*v[0])%p
        basis=[(x-h*y)*pow(h+1,-1,p)%p for x,y in zip([0]+basis,basis+[0])]
        v=[(y-x)%p for x,y in zip(v,v[1:])]
    need(v==[0],"sixth point")
    diff=sum((-1)**(5-j)*comb(5,j)*sum(u*w for u,w in zip(row,B))
             for j,row in enumerate(moments))%M
    need(diff%p**5==0,"difference")
    z=diff//p**5*pow(240,-1,p)%p
    print("LARGE",p,b[0],z,sep=",",flush=True)
    need((b[0],z)==expect,"unexpected residue")


if __name__=="__main__":
    check(202751,(195266,11193))
    check(2648351,(2496256,1865395))
    print("LARGE_OK,2")
