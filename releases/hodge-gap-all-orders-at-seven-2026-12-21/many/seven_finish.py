"""Independent polynomial multiplication for the seven-adic last rows and t=0."""
if not __debug__:
    raise RuntimeError("Enable assertions, or use replay.py")

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from seven_catalog import local, moment, price, ROOT


@cache
def pi(m,mod):
    f=[1]
    for x in local(m)[0]:
        if x%7==0:
            c=x//7*pow(m,-1,mod)%mod
            f=[(u+c*v)%mod for u,v in zip([0]+f,f+[0])]
    return tuple(f)


def polynomial(row,mod):
    f=[1]
    for m in row:
        g=pi(m,mod)
        h=[0]*(len(f)+len(g)-1)
        for i,x in enumerate(f):
            for j,y in enumerate(g):
                h[i+j]+=x*y
        f=[x%mod for x in h]
    return f


def two(a,row):
    z=polynomial(row,49)
    assert len(z)==a+1
    return all((z[i]-7*a*z[i-1])%49==0 for i in range(2,a,2))


def mul(f,g,M):
    return tuple(sum(f[j]*g[i-j] for j in range(i+1))%M for i in range(len(f)))


@cache
def fact(m,b,k,M):
    z=[1]+[0]*(k-1)
    for x in local(m)[0]:
        for j in range(b):
            s,u=(1,x//7) if j==0 and x%7==0 else (7,x)
            c=(j+u*pow(m,-1,M))%M
            inv=pow(j+1,-1,M)
            nxt=[]
            for i in range(k):
                h=z[i]*c
                if i:
                    h+=s*z[i-1]-7*nxt[-1]
                nxt.append(h*inv%M)
            z=nxt
    return tuple(z)


def power(f,n,M):
    g=(1,)+(0,)*(len(f)-1)
    while n:
        if n%2:
            g=mul(f,g,M)
        f=mul(f,f,M)
        n//=2
    return g


def Q(row,x,b,k,M):
    f=(1,)+(0,)*(k-1)
    for m in row:
        f=mul(f,fact(m,b,k,M),M)
    for m,e in enumerate(x,2):
        if e:
            f=mul(f,power(fact(m,b,k,M),e,M),M)
    return f


def zero(a):
    A,B=moment(2),moment(3)
    det=A[0]*B[1]-B[0]*A[1]
    H=7**(a-3)
    M=7*H
    count=0
    result=[]
    for row in combinations_with_replacement((8,10,12),a):
        z=tuple(map(sum,zip(*map(moment,row))))
        u=(B[0]*z[1]-B[1]*z[0])*pow(det,-1,H)%H
        v=(A[1]*z[0]-A[0]*z[1])*pow(det,-1,H)%H
        if (z[2]+u*A[2]+v*B[2])%7**max(a-5,0):
            continue
        count+=1
        for x in ((u,v),(u+H,v)):
            f=[sum(w)%M for w in zip(Q(row,x,1,a,M),Q(row,x,2,a,M))]
            if all(f[j]%7**(a-j)==0 for j in range(2,a,2)):
                result.append((row,x))
    return count,result


def finish():
    lens=Counter()
    rows=set()
    accepted=[]
    for s in (ROOT/'two_rows.txt').read_text('ascii').splitlines():
        a,*r=map(int,s.split())
        row=tuple(sorted(r))
        assert sum(price(m) for m in row)==a and two(a,row)
        assert row not in rows
        rows.add(row)
        lens[a]+=1
        z=polynomial(row,343)
        for c in range((-a)%7,49,7):
            if all((z[j]+7*c*z[j-1]+49*(a*(a+1)//2)*z[j-2])%343==0
                   for j in range(2,a-1,2)):
                accepted.append((a,row,c,z))
    print('two-digit counts',sorted(lens.items()))
    assert lens==Counter({6:10,7:8,8:17,10:1,11:12,12:3,13:6})
    assert len(accepted)==2
    for a,row,c,z in sorted(accepted):
        print('three-digit row',a,row,'s1 mod 49',c,'Pi* mod 343',z)
        if a==6:
            assert row==(9,15,15,30) and c==15
            e1=(c+a-7*z[5])%49
            assert e1==21
            print('E1 mod 49',e1)
        else:
            assert a==7 and row==(9,24,68) and c==0
            Q6=(z[6]+7*c*z[5]+49*28*z[4])%343
            assert z[5]%7==0 and Q6==49
            print('Q5/A mod 7',z[5]%7,'Q6/A mod 343',Q6)


def main():
    assert [local(m)[1][5] for m in (8,10,12)]==[1,1,1]
    assert [local(m)[1][6] for m in (2,3,4,5,6)]==[0,0,1,1,1]
    hits=[]
    for a in range(6,50):
        count,survivors=zero(a)
        if count:
            hits.append((a,count))
        assert not survivors
    assert hits==[(6,28),(7,6)]
    print('t=0: costs and counts after L5',hits,'after two phases 0')
    finish()


if __name__=='__main__':
    main()
