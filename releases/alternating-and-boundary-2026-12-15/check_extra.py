"""Use the first two positive inputs to certify special fifth-power valuations."""
from math import comb


def parts(x,p):
    if not x:
        raise ArithmeticError("increase precision")
    v=0
    while x%p==0:
        x//=p
        v+=1
    return v,x


def run(p):
    M=p**14
    N=p*p
    indices={1,2,(N+1)//2,N,2*N}
    v=0
    a=1
    total=0
    sums={}
    for j in range(1,2*N+1):
        total=(total+(4*j-3)*pow(a,5,M)*pow(p,5*v,M))%M
        if j in indices:
            sums[j]=total
        r,b=parts(2*j-1,p)
        s,c=parts(2*j,p)
        a=-a*b*pow(c,-1,M)%M
        v+=r-s
    if (32*sums[2]-27)%M:
        raise ArithmeticError("first weighted pair")
    digits=[]
    for m in (1,2):
        r=(sums[N*m]-p**4*sums[m])%M
        den=(-1)**(m+1)*pow(m*comb(2*m,m)*pow(4,-m,M),5,M)
        z=r*pow(den,-1,M)%M
        if z%p**9:
            raise ValueError((p,m,"expected extra power"))
        digits.append(z//p**9%p)
    z=32*(sums[(N+1)//2]-p**4)%M
    slope=(digits[1]-digits[0])%p
    intercept=(digits[0]-slope)%p
    if (z-p**9*(intercept-slope*pow(2,-1,p)))%p**10:
        raise ValueError((p,"half digit"))
    root=(-intercept*pow(slope,-1,p))%p if slope else "none"
    expected={359:(112,302,281,190,110,186),659:(526,253,140,386,85,606)}
    if (*digits,intercept,slope,root,z//p**9%p)!=expected[p]:
        raise ArithmeticError("independent data mismatch")
    print("EXTRA",p,*digits,intercept,slope,root,parts(z,p)[0],sep=",")


if __name__=="__main__":
    for p in (359,659):
        run(p)
    print("EXTRA_OK,2")
