"""The rank-one branch of the nonlinear test, via powers of a row functional."""
from singular import p,Z,raw,plus,predicted,rows
from twist import need,mul

def line(u,N,extra=0):
    M=p**N
    V=raw(u,N,extra)
    n=len(V)
    r=[1]+[0]*(n-1)
    for _ in range(N+3):
        q=mul([r],V,M*p)[0]
        r=[x*pow(q[0],-1,M*p)%(M*p) for x in q]
    def normalized(i,j):
        t=(V[i][j]-V[i][0]*r[j])*p**int(j>=3)
        d=p**(2+int(i>=3))
        need(t%d==0)
        return (t//d)%M
    S=[[normalized(i,j) for j in range(1,n)] for i in range(1,n)]
    B=mul(S,S,M)
    x,y,z,a,d,w=predicted(u)
    need(d==11 and a==9 and B[0][0]%p==6)
    need(all(not a%p for r in B[3:] for a in r))
    need(all((9*s+2*t)%p==0 and (9*v+4*t)%p==0 for t,s,v in zip(*B[:3])))
    r=[1]+[0]*(n-2)
    for _ in range(N+1):
        q=mul([r],B,M)[0]
        r=[x*pow(q[0],-1,M)%M for x in q]
    q=mul([r],B,M)[0]
    need(q==[x*q[0]%M for x in r])
    v=[V[i][0]//p**(2+int(i>=3))%M for i in range(1,n)]
    y=sum(a*b for a,b in zip(r,v))%M
    need(y%p==x)
    return y

if __name__=='__main__':
    u=plus(Z,1,7)
    for s in (1,2,3,4):
        y=line(u,s+1)
        need(y==line(u,s+1,extra=2) and y%p**s==0)
        for j in range(11):
            t=line(plus(u,j,p**s),s+1)
            need((t-y-rows[0][j]*p**s)%p**(s+1)==0)
        print('passes',s,'digits',u,'Y mod',p**(s+1),y)
        u=plus(u,0,p**s*((-y//p**s)*pow(rows[0][0],-1,p)%p))
    print('PASS')
