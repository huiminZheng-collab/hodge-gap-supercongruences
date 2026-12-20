"""Moving Clausen parameters. Direct triangular sums with p-parts kept separately."""
from collections import Counter
from math import gcd, prod

def need(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

def sums(p,h,d,r,mod):
    # q_k / 2^k and c_k use different ratios. Neither recurrence
    # discards the unit when an intermediate term is zero modulo mod.
    def split(a):
        v=0
        while a%p==0:
            v+=1
            a//=p
        return v,a
    w=t=0
    a=b=1
    c=0
    qs=[1]
    pref=[0,1]
    total=1
    next_cut=p
    data={}
    for k in range(1,p**r):
        i,num=split((d*(k-1)+h)*(d*k-h))
        j,den=split(2*d*d*k*k)
        z=num*pow(den,-1,mod)%mod
        w+=i-j
        a=a*z%mod
        i0,odd=split(2*k-1)
        j0,k0=split(k)
        t+=i-j+i0-j0
        b=b*z*odd*pow(k0,-1,mod)%mod
        need(min(w,t)>=0,('integrality',p,h,d,k))
        qs.append(a*pow(p,w,mod)%mod)
        pref.append((pref[-1]+qs[-1])%mod)
        term=b*pow(p,t,mod)%mod
        total=(total+term)%mod
        if k<p:
            c=(c+k*term)%p
        if k+1==next_cut:
            low=sum(qs[i]*pref[next_cut-i] for i in range(next_cut))%mod
            data[len(data)+1]=(total,low,(low-total)%mod)
            next_cut*=p
    return c,data

def run():
    count=Counter()
    for p,r in [(3,7),(5,5),(7,4),(11,3),(13,3),(17,2),(19,2)]:
        for d in list(range(2,14))+([20] if p==11 else []):
            if d%p==0:
                continue
            depth=5 if d==20 else r
            mod=p**(2*depth+3)
            hs=[h for h in range(1,d) if gcd(h,d)==1]
            S={h:sums(p,h,d,depth,mod) for h in hs}
            C={h:S[h][0] for h in hs}
            def get(h,s):
                return S[h][1][s]
            for start in hs:
                orbit=[start]
                for _ in range(depth-1):
                    orbit.append(orbit[-1]*pow(p,-1,d)%d)
                def odd(h):
                    b=-h*pow(d,-1,p)%p
                    return min(b,p-1-b)%2
                for s in range(1,depth+1):
                    word=orbit[:s]
                    flags=list(map(odd,word))
                    key=(p,d,word)
                    B,L,D=get(start,s)
                    end=word[-1]
                    delta=get(end,1)[2]
                    need(delta%p**3==0,key)
                    need((D-delta*prod(get(i,1)[0] for i in word[:-1]))%p**5==0,key)
                    count['propagation']+=1
                    if s>1:
                        B1,L1,_=get(word[1],s-1)
                        X=L*B1-B*L1
                        n=sum(flags[1:])
                        need(X%p**min(s+3+n,2*s+1)==0,('det',key))
                        if not any(flags):
                            need(B1*L1%p!=0,key)
                            count['ordinary quotients']+=1
                        elif not all(flags):
                            count['mixed determinants']+=1
                        else:
                            lead=(-1)**(s-1)*(delta//p**3)*C[end]
                            need((C[start]*X-p**(2*s+1)*lead)%p**(2*s+2)==0,key)
                            need(C[start]!=0,key)
                            count['nonordinary determinant residues']+=1
                    if all(flags):
                        need(D%p**(3+2*(s//2))==0,key)
                        count['nonordinary bounds']+=1
                        if s%2:
                            ratio=prod(C[word[i+1]]*pow(C[word[i]],-1,p) for i in range(0,s-1,2))
                            need((D//p**(s+2)-delta//p**3*ratio)%p==0,key)
                            if (p,start,d)==(11,3,20):
                                print('11 3/20',s,D//p**(s+2)%p)
                    if (p,s,start)==(13,2,1) and d in (5,10):
                        print('13 1/'+str(d),'B2/p^2',B//p**2%p)
    for k,v in sorted(count.items()):
        print(k,v)
if __name__=='__main__':
    run()
