"""Full polynomial products modulo (T^q-T)^n, followed by power sums."""
from math import comb,gcd
from functools import lru_cache
from flint import nmod_poly as poly,nmod_mat
if not __debug__:raise RuntimeError('enable assertions')

@lru_cache(None)
def orbit(q,n,m,k):
    T=poly([0,1],q)
    M=(T**q-T)**n
    v=poly([1],q)
    for u in range(1,m):
        if gcd(u,m)!=1:continue
        h=next(i for i in range(q) if ((i+1)*m-u)%q==0)
        for j in range(1,h+1):v*=1+T*pow(j,-1,q)
    return v.pow_mod(k,M)

def calc(q,n,x,y,z):
    T=poly([0,1],q)
    g=(orbit(q,n,2,x)*orbit(q,n,3,y)*orbit(q,n,4,z))%((T**q-T)**n)
    return [[-sum(comb(t,i)*int(g[t-j]) for t in range(i+q-1,len(g)+j,q-1))%q
          for j in range(n)] for i in range(n)]

def fails(H,q,n):
    for k in range(2,n+1):
        if not int(nmod_mat([r[:k] for r in H[:k]],q).det()):continue
        if H[1][0] or (H[0][0]==0 and H[0][1]):return True
        for u in H[:k]:
            for v in H[:k]:
                if u[0]*v[0]!=0 and (u[0]*v[1]-v[0]*u[1])%q:return True
    return False

def run():
    checked=0
    for x in range(24):
        for w in range(1,24):
            if (x+w)%4!=2 or gcd(gcd(x,w),5)>1:continue
            H=calc(5,4,x,w,0)
            assert H[0][0]==0 and H[0][1]==4
            if x+2*w>=5:assert fails(H,5,min(4,(x+2*w-1)//2))
            else:assert (x,w) in [(0,2),(1,1)]
            checked+=1
    print('five',checked)
    H={pow(5,i,110) for i in range(1,20)}
    assert {5*h%110 for h in H}==H
    def rep(u):return u if u<6 else (u-6)%110+6
    for X,W in ((0,2),(1,1)):
        # Increase a representative of P by complete periods so all live
        # split classes occur, including the small classes at each end.
        cases={(rep(X*(h+330)),rep(y),rep(W*(h+330)-y))
               for h in H for y in range(W*(h+330)+1)}
        print('large cases',len(cases))
        cases.update((5*X,y,5*W-y) for y in range(5*W+1))
        for x,y,z in cases:assert fails(calc(11,6,x,y,z),11,6),(x,y,z)
        print('eleven',X,W,'tested',len(cases),'remaining 0')
    print('PASS')

if __name__=='__main__':run()
