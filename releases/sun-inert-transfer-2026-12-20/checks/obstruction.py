"""Compute the obstruction, including its discrete primitive, by integer interpolation."""
from math import comb, factorial
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor
def ok(v,*m):
    if not v:raise ArithmeticError(m)

def strip(n,p):
    if not n:
        raise ArithmeticError('zero has no unit part')
    e=0
    while n%p==0:
        n//=p
        e+=1
    return n,e

def test(pair):
    p,D=pair
    q=p*p
    prec=D-(D-1)//(p-1)
    mod=p**prec
    work=mod*p**strip(factorial(D-1),p)[1]
    u=pow(4,-1,mod)
    v=3*u%mod
    h=pow(2,-1,mod)
    def B(x):return (x+u)*(x+v)*h%mod
    def val(C,x):
        t=0
        for a in reversed(C):
            t=(t*x+a)%mod
        return t
    def deriv(C,x):
        t=0
        for j in range(len(C)-1,0,-1):
            t=(t*x+j*C[j])%mod
        return t
    unit=[1]
    expo=[0]
    for n in range(1,q*D):
        b,r=strip((4*n-3)*(4*n-1),p)
        d,s=strip(32*n*n,p)
        unit.append(unit[-1]*b*pow(d,-1,work)%work)
        expo.append(expo[-1]+r-s)
    samples=[]
    for i in range(D):
        inv=pow(unit[i],-1,work)
        samples.append([unit[t]*inv*p**(expo[t]-expo[i])%work for t in range(q*i,q*(i+1))])
    # Each monomial x^j, j>=D, has integral remainder modulo (x)_D falling.
    # Hence interpolation of the exact samples loses precision only from v_p((D-1)!)
    # on the sample errors. The tail is zero modulo p^prec by the coefficient bound.
    falls=[[1]]
    for i in range(D):
        f=falls[-1]
        falls.append([(x-i*y)%mod for x,y in zip([0]+f,f+[0])])
    layers=[]
    for k in range(D):
        t,s=strip(factorial(k),p)
        layers.append((p**s,pow(t,-1,mod),[(-1)**(k-i)*comb(k,i) for i in range(k+1)]))
    def interpolate(y):
        z=[0]*D
        for k,(d,inv,diff) in enumerate(layers):
            x,r=divmod(sum(a*b for a,b in zip(y,diff)),d)
            ok(r==0,p,k,'integrality')
            x=x*inv%mod
            for i,c in enumerate(falls[k]):
                z[i]+=c*x
        return [t%mod for t in z]
    eta=interpolate([sum(r) for r in samples])
    # eta+p=D f, all leading pivots equal 1/2.
    rem=eta[:]
    rem[0]=(rem[0]+p)%mod
    f=[0]*(D-2)
    for j in range(D-3,-1,-1):
        a=f[j]=rem[j+2]*2%mod
        rem[j+2]-=a
        for k in range(j+1):
            r=a*h*comb(j,k)%mod
            rem[k]+=r*u*v
            rem[k+1]+=r
            rem[k+2]+=r
    ok(all(x%mod==0 for x in rem),p,'D remainder')
    ok(all(x%p**3==0 for x in f),p,'f')
    wminus=[[] for i in range(D)]
    wr=[]
    wr1=[]
    for b in range(q):
        c=interpolate([r[b] for r in samples])
        wr.append(val(c,-u))
        wr1.append(deriv(c,-v))
        for i in range(D):
            wminus[i].append(val(c,-1-i))
    def carry(x,y):
        ans=t=0
        for i in range(1,q):
            t+=y[q-i]
            ans+=x[i]*t
        return ans%mod
    def edge(x):
        y=-1-x
        return (-carry(samples[x],wminus[x])-B(x)*h*(val(f,x+1)*(val(eta,y)-p)+val(f,y+1)*(val(eta,x)-p)))%mod
    # Evaluate H(x,-1-x) at the nodes and divide pointwise by B(x).
    # Record the exact loss at nonunit nodes before taking differences.
    line=[edge(i) for i in range(D)]
    ok(all(x%p**5==0 for x in line),p,'H')
    vals=[]
    for i,t in enumerate(line):
        d,s=strip(B(i),p)
        ok(s<prec and t%p**s==0,p,'quotient')
        vals.append((t//p**s*pow(d,-1,mod)%mod,prec-s))
    guaranteed=min(t for _,t in vals)
    # binom(-1/4,k) integral for every odd p. For k>=D the omitted
    # monomials of J have valuation >=2+zeta(k+2); primitive loses
    # at most floor(log_p(k+1)). We use only 30 digits of H/p^5.
    ok(guaranteed>=35 and prec>=41,p,prec,guaranteed)
    diff=[a for a,_ in vals]
    P=0
    z=Fraction(1)
    for k in range(1,D+1):
        z*=Fraction(3-4*k,4*k)
        P=(P-diff[0]*z.numerator*pow(z.denominator,-1,mod))%mod
        diff=[(y-x)%mod for x,y in zip(diff,diff[1:])]
    bprime=(h-v)%mod
    hy=(-carry(wr,wr1)-bprime*h*val(f,1-v)*(val(eta,-u)-p))%mod
    scale=p**5
    obs=(hy*pow(bprime,-1,mod)-P)%(p**35)
    ok(obs%scale==0,p,'divisibility')
    return (p,D,prec,line[0]%p**10,hy%p**10,obs//scale)
if __name__=='__main__':
    print('p degree_cutoff interpolation_precision H(0,-1) Hy(-u,-v) [mod p^10] Lambda(H/p^5) mod p^30')
    with ProcessPoolExecutor(3) as pool:
        for result in pool.map(test,[(p,54) for p in (5,7,13,23,29,31,37,47)]+[(p,61) for p in (5,7,13)]):
            print(*result,flush=True)
