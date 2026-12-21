"""Low-row tests at five with three or four deletions. All arithmetic is exact."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from functools import cache
from collections import Counter
from math import gcd,prod
import quinary_moments as q


@cache
def local(m):
    ys=[b*pow(m,-1,625)%625 for b in range(1,m) if gcd(m,b)==1]
    retained=[y for y in ys if y%5 in (2,3,4)]
    deleted=[y for y in ys if y%5==0]
    t= sum(y%5==4 for y in retained)
    k= sum(y%5==3 for y in retained)
    E=[sum(pow(y,-j,625)-1 for y in retained)+
       sum(pow(1-y,-j,625)+pow(1+y,-j,625)-2 for y in deleted)
       for j in range(1,5)]
    C,L3=q.orbit(m)[:2]
    return (k,t,prod(retained)%125,C%625,L3%625,*[x%625 for x in E])


def combine(row,free=(0,0,0)):
    terms=[(m,1) for m in row]+list(zip((2,3,4),free))
    return tuple((prod(pow(local(m)[j],e,125) for m,e in terms)%125 if j==2
                  else sum(local(m)[j]*e for m,e in terms)) for j in range(9))


def polynomial(row,a):
    z=[1]
    for m in row:
        for b in range(1,m//5+1):
            if gcd(b,m)==1:
                c=b*pow(m,-1,125)%125
                z=[(v*c+u)%125 for v,u in zip(z+[0],[0]+z)]
    assert len(z)==a+1
    return z


def phase(k,t,mu):
    # Correct for the missing exponent of the Teichmuller unit of 3.
    return mu*pow(3,25*((2-t-k)%4),125)%125


def early(row,a):
    z=polynomial(row,a)
    return (z[2]+(-5*a+25*z[a-1])*z[1]+25*(a*(a+1)//2)*z[0])%5**(a-1)==0


def candidates(row,a):
    k,t=combine(row)[:2]
    for x2 in range((-k)%5,25,5):
        for x3 in range(5):
            for x4 in range((-t-x3)%5,25,5):
                x=(x2,x3,x4)
                K,T,mu,C,L3,E1,E2,E3,E4=combine(row,x)
                if C%25 or (a==4 and L3%5) or E1%25 or E2%25:
                    continue
                assert K%25==T%25==0 and phase(K,T,mu)%25==24
                assert E3%25==E4%25==0
                yield x


def lifted(row,a,x):
    for dx in range(5):
        for ds in range(5):
            for dt in range(5):
                y=(x[0]+25*dx,x[1]+5*ds,(x[2]-5*ds+25*dt)%125)
                K,T,mu,C,L3,E1,E2,E3,E4=combine(row,y)
                if E1%125 or E2%125 or E3%125:
                    continue
                if a==4:
                    if C%125: continue
                elif (C+25*polynomial(row,a)[1])%125:
                    continue
                yield y


def main():
    items=q.catalog()
    cap,count=q.maxima(items)
    for a in (3,4):
        rows=q.scan(a,items,cap,q.small(items),True)[1]
        short=[row for row in rows if early(row,a)]
        pairs=[(row,x) for row in short for x in candidates(row,a)]
        result=[(r,y) for r,x in pairs for y in lifted(r,a,x)]
        print('a',a,'rows',len(rows),'even test',len(short),'base classes',len(pairs),'lifted',result)
        if a==4:
            assert result==[]
        else:
            assert result==[((9,14,18),(98,7,13))]
            row,x=result[0]
            K,T,mu,*rest=combine(row,x)
            z=polynomial(row,a)
            nu=[5*pow(m,-1,125)%125 for m in row]
            g=(1+phase(K,T,mu)*prod(1-y*y for y in nu))%125
            t2=(-(z[2]+(-15+25*z[2])*z[1]+150*z[0]))%125
            assert (K,T,phase(K,T,mu),g,t2)==(100,25,24,50,100)
            print('remaining root polynomial',z,'G0',g,'Q2',t2)


if __name__=='__main__':
    main()
