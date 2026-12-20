"""Local blackboard check of the gap-2 cofactor test.
No assumptions on unknown geometric gaps. Use just the two determinant
coefficient bounds needed to compare the first two layers.
"""
from itertools import combinations_with_replacement
from math import prod
from collections import Counter
from small import alphas, mat, need

def det(u,v,w):
    x,y,z=u
    a,b,c=v
    d,e,f=w
    return x*(b*f-c*e)+y*(c*d-a*f)+z*(a*e-d*b)

def direct(alpha,p):
    m=p**4
    val=0
    unit=1
    sums=[]
    s=0
    for k in range(2*p*p):
        need(val>=0,'negative valuation')
        s=(s+unit*pow(p,val,m))%m
        if k+1 in (1,2,p,2*p,p*p,2*p*p):
            sums.append(s)
        for a in alpha:
            x=a.numerator+a.denominator*k
            y=a.denominator*(1+k)
            while x%p==0:
                val+=1
                x//=p
            while y%p==0:
                val-=1
                y//=p
            unit=unit*x*pow(y,-1,m)%m
    return sums

def check(D,p,cnt):
    alpha=alphas(D)
    if not 3<=len(alpha)<=24:
        return
    cnt['all']+=1
    m=p**4
    u=mat(alpha,p,4)
    if u[0][0]%p==0:
        return
    cnt['ordinary']+=1
    v=[1,0,0,0]
    for _ in range(4):
        b=v[0]
        v=[sum(a*x for a,x in zip(row,v))%m for row in u]
    g=v[0]*pow(b,-1,m)%m
    c1=g-sum(u[i][i] for i in range(4))
    c2=g*c1+sum(u[i][i]*u[j][j]-u[i][j]*u[j][i] for i in range(4) for j in range(i))
    if c1%p**2 or c2%m:
        return
    cnt['two_bounds']+=1
    q=[[x//p**i%p for x in row[:3]] for i,row in enumerate(u[:3])]
    x,y,z=q[0]
    a,b,c=q[1]
    d,e,f=q[2]
    need((x*b-y*a)%p==det(*q)%p==0,'minor',D,p,q)
    one=b==0 and c*e%p==0
    two=one and a==0 and c*d%p==0
    s=direct(alpha,p)
    got=[(s[j+2]-g*s[j])%p**2==0 and (s[j+4]-g*s[j+2])%m==0 for j in (0,1)]
    need(got[0]==one and all(got)==two and (not y or one==two),'test',D,p,q,got)
    cnt['nonzero_q01']+=bool(y)
    cnt['pass_one']+=one
    cnt['pass_both']+=two
    cnt['pass_one_only']+=one and not two
    t='one_only' if one and not two else 'both' if two else 'fail_one'
    if t not in examples:
        examples[t]=(D,p,q)
    if all(k==2 for k in D) and len(alpha)%2==0 and len(alpha)>=6:
        cnt['even_half']+=1
        need(two,'all-half',D,p)
if __name__=='__main__':
    examples={}
    total=Counter()
    for p in (3,5,7,11,13):
        cnt=Counter()
        data={(2,)*n for n in range(3,25)}
        if p==13:
            data.add((2,2,2,2,4))
        for h in range(1,5):
            data.update(combinations_with_replacement(range(2,min(9,p)),h))
        for D in sorted(data):
            check(D,p,cnt)
        print(p,dict(cnt),flush=True)
        total.update(cnt)
    print('total',dict(total))
    for t,x in examples.items():
        print(t,*x)
    p=13
    D=(2,2,2,2,4)
    alpha=alphas(D)
    sums=direct(alpha,p)
    print('p=13 D=',D,'N=1,2 terms ordered F(1),F(2),F(p),F(2p),F(p^2),F(2p^2) mod p^4',sums)
    print('N=2 cross difference mod p^2',(sums[3]-sums[1]*sums[2])%(p*p))
