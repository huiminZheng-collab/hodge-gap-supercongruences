"""Independent exact test of the denominator correction and the L recursion."""
from fractions import Fraction as Q
from math import comb
def need(ok, why):
    if not ok:
        raise ArithmeticError(why)

def rat(x,mod):
    return x.numerator*pow(x.denominator,-1,mod)%mod

def run(p):
    mod=p**7
    n=p**2
    b=Q(3,4)
    a1=Q(1,4)-n*b
    a2=b-n*b
    c=1-n*b
    d=t=Q(1)
    d0=[]
    d1=[]
    K=int((n-1)*b)
    for j in range(n):
        d0.append(rat(d,mod))
        d1.append(rat(d*t,mod))
        d*=(a1+j)*(a2+j)/(2*(c+j)*(1+j))
        t*=(j+1)/(c+j)
    def upper(w):
        partial=[0]
        for x in w:
            partial.append((partial[-1]+x)%mod)
        return sum(v*(partial[n]-partial[n-i]) for i,v in enumerate(w))%mod
    x,y=upper(d0),upper(d1)
    need(x%p**5==y%p**5==0,(p,x,y))
    if p==5:
        need((x//p**5%p,y//p**5%p)==(4,3),'order at five')
    h=Q(1)
    lower=0
    for i in range(K+1):
        w=sum((-1)**j*comb(i,j)*pow(2,i-j,mod) for j in range(min(i,n-1-i)+1))
        lower=(lower+rat(h,mod)*w)%mod
        h*=(a1+i)*(a2+i)*((a1+a2)/2+i)/((a1+a2+i)*(c+i)*(i+1))
    need((sum(d0)**2-x-lower)%mod==0,('Clausen',p))
    print('p',p,'standard, actual upper sums / p^5 mod p^2',x//p**5,y//p**5)
    first=(p+sum(comb(2*k,k)*comb(4*k,2*k)*pow(128,-k,p**4)
                 for k in range(n)))%p**4
    expected={5:2,7:2,13:11,23:12,29:24,31:11}
    need(first==p**3*expected[p],('rank two',p,first))
    print('rank two',p,'(A2+p)/p^3 mod p',first//p**3)

def original(p,depth):
    m=p**(3*depth+4)
    g,prev=1,0
    z=1
    ell={-1:0}
    sm=0
    power=1
    inv=pow(128,-1,m)
    level=0
    for i in range(p**depth):
        if i:
            new,r=divmod((32*i*(i-1)+12)*g-256*(i-1)**2*prev,i*i)
            need(r==0,'recurrence')
            prev,g=g,new
            power=power*inv%m
            z,zrem=divmod(z*2*(2*i-1),i)
            need(zrem==0,'central')
        if i<65:
            need(g==sum(4**j*comb(2*j,j)*comb(2*i-2*j,i-j)**2 for j in range(i+1)),'def')
        sm=(sm+g*z*power)%m
        if i+1==p**level:
            ell[level]=sm
            level+=1
    E={s:(ell[s]-p*p*ell[s-2])%m for s in range(1,depth+1)}
    need(all(E[s]%p**(2*s+1)==0 for s in range(2,depth+1)),('new bound',p))
    print('original',p,'L mod p^(3s_max+4)',list(ell.values())[1:])
    if p==7:
        v=(E[3]-p**3*E[2])%p**9
        need(v==5*p**8,'counterexample')
        print('p=7 m=1 s=3 four term error mod 7^9',v,'= 5 * 7^8')
if __name__=='__main__':
    for p in (5,7,13,23,29,31):
        run(p)
    for p in (5,7):
        original(p,4)
