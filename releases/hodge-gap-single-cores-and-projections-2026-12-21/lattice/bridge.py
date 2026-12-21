"""From truncated digit transfer to the spanning hypothesis of the denominator formula."""
from pivots import pivot,low,orbits
from twist import evaluate, blocks, need
def rank(rows,p):
    B={}
    for r in rows:pivot(r,B,p)
    return len(B)

def check(p,k,orbit):
    L=[a for a,b in orbit for _ in range(b)]
    M=orbits(p,L);Q=low(p,M);g=len(Q)
    B={}
    for j,v in enumerate(zip(*Q)):
        if not pivot(v,B,p):break
    else:raise ValueError('wanted a singular square')
    t=j
    r=rank([x[:t] for x in Q[k:]],p)
    need(r==g-k)
    need(rank([x[:k] for x in Q[:k]],p)==k)
    print('p',p,orbit,'k',k,'g',g,'t',t,'rank',rank(Q,p),'tail rank',r)
    V=evaluate(p,k,4,orbit)
    D,sigma,Y,F=V
    need(V==evaluate(p,k,4,orbit,extra=2))
    need([[x%p for x in r] for r in D]==[x[:k] for x in Q[:k]])
    H=[blocks([[x%p**i for x in row] for row in F],p,i) for i in (1,2,3,4)]
    need(len(H[0])>1 and len(H[-1])==1)
    print('normalized',F,'components',H)
    return H

if __name__=='__main__':
    check(5,3,[(2,17),(3,3)])
    H=check(5,2,[(2,35),(4,1)])
    need(len(H[1])>1 and len(H[2])==1)
    check(7,3,[(2,47),(3,5)])
    check(11,3,[(2,107),(4,3)])
    print('PASS')
