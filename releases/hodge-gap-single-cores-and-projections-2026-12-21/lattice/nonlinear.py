"""Real nonlinear edge certificate, including a tail-sensitive class."""
from twist import *

def lower(F):
    return [F[1][0],F[2][0],F[2][1]]

def example(t,extra=None):
    A=[0,0,0,1,0,2,0,167,0,0,0,112,0]
    return [(m,156*t*A[m]+(extra or {}).get(m,0)) for m in range(2,13) if A[m] or m in (extra or {})]

def main():
    p=13
    for t in [1,2,3,4,6,13,26,169,13**3]:
        e=val(p,t)
        N=max(4,e+4)
        D,sigma,P,F=evaluate(p,3,N,example(t))
        need(sigma==(0,1,2))
        need((D,sigma,P,F)==evaluate(p,3,N,example(t),extra=2))
        need((D,sigma,P,F)==evaluate(p,3,N,example(t,{m:12*p**N*(m-1) for m in range(2,13)})))
        b,c,d=lower(F)
        need(b%p**3==0 and c%p**3==(-169*t*t)%p**3 and d%p**3==(3*169*t)%p**3)
        if e:need(b%p**(e+4)==p**(e+3)*(t//p**e%p))
        need(any(0 in s and 1 in s for s in blocks(F,p,N)))
        print('t',t,'N',N,'lower',lower(F),'P',P[0][1],P[0][2],P[1][2])
        if t==6:
            R=[r[:3] for r in norm_u(p,3,3,example(t))[:3]]
            _,_,A=form(R,p,3)
            need(lower(A)==[0,0,845])
            print('without the tail at t=6 mod 13^3',lower(A))
    print('PASS')
if __name__=='__main__':main()
