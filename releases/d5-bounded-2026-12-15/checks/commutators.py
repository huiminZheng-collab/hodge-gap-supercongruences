"""Verify the optimality certificate at depth 16, then sample the uniform laws.

No installation needed. Each element is a pair (quaternion, flag), written
with the involution s on the right. All checks remain active with -O.
"""
from collections import Counter
from itertools import combinations


def check(x, error):
    if not x:
        raise ValueError(error)


def twist(q, b):
    a,x,y,z = q
    return (a,y,x,-z) if b else q


class Group:
    def __init__(self, bits, d, w):
        self.m = m = 2**bits
        check((25*(w*w+2*d*d+2)-21) % (2*m) == 0, "norm")
        self.one = ((1,0,0,0),0)
        self.s = ((1,0,0,0),1)
        self.x = ((2*pow(5,-1,m)%m,(d+1)%m,(d-1)%m,w%m),0)

    def mul(self, r, s):
        m = self.m
        q,i = r
        p,j = s
        a,b,c,d = q
        e,f,g,h = twist(p,i)
        z = ((a*e-b*f-c*g-d*h)%m,(a*f+b*e+c*h-d*g)%m,
             (a*g-b*h+c*e+d*f)%m,(a*h+b*g-c*f+d*e)%m)
        return z,i^j

    def inv(self, r):
        (a,b,c,d),i = r
        return tuple(x%self.m for x in twist((a,-b,-c,-d),i)),i

    def conjugate(self, r, s):
        return self.mul(self.mul(r,s),self.inv(r))

    def bracket(self, r, s):
        return self.mul(self.conjugate(r,s),self.inv(s))

    def power(self, r, k):
        t = self.one
        while k:
            if k & 1:
                t = self.mul(t,r)
            r = self.mul(r,r)
            k //= 2
        return t

    def derived(self):
        u = self.mul(self.x,self.s)
        v = self.conjugate(self.s,u)
        gens = (self.mul(u,u),v,self.conjugate(u,v))
        # Enumerate the conjugacy orbits first.
        orbit = [self.bracket(g,h) for g,h in combinations(gens,2)]
        seen = set(orbit)
        for g in orbit:
            for h in gens:
                a = self.conjugate(h,g)
                if a not in seen:
                    seen.add(a)
                    orbit.append(a)
        # Add orbit representatives to the subgroup only when necessary.
        steps = []
        out = {self.one}
        for g in orbit:
            if g in out:
                continue
            steps.append(g)
            queue = list(out)
            for a in queue:
                for b in steps:
                    c = self.mul(a,b)
                    if c not in out:
                        out.add(c)
                        queue.append(c)
        return out


def finite():
    ans = Counter()
    for d in range(1,256,2):
        for w in range(1,256,2):
            if (25*(w*w+2*d*d+2)-21)%512:
                continue
            G = Group(8,d,w)
            D = G.derived()
            check(all(t==0 for q,t in D), (d,w,"determinant"))
            bits = tuple(sorted(tuple(x//128 for x in q[1:]) for q,t in D
                                if tuple(x%128 for x in q)==G.one[0]))
            ans[len(D),bits] += 1
    expected = ((0,0,0),(0,0,1),(1,1,0),(1,1,1))
    check(ans=={(256,expected):256},ans)
    print("DEPTH16_OK parameters=256 order=256 bits=000,001,110,111")


def lift(bits,d):
    w = 1
    for j in range(3,bits+1):
        if (25*(w*w+2*d*d+2)-21) % (2<<j):
            w += 1<<(j-1)
    return w


def sample():
    count = 0
    for a in range(1,17):
        e = 2**a
        bits = 2*a+7
        for d in (1,3,5,7,9,11,13,15):
            for sign in (-1,1):
                g = Group(bits,d,sign*lift(bits,d))
                x,s = g.x,g.s
                z = g.mul(x,s)
                X,Z = g.power(x,e),g.power(z,e)
                w1 = g.bracket(X,Z)
                def vector(u,n):
                    (b,c,f,h),flag = u
                    check(flag==0 and (b-1)%2**(n+1)==0,(a,d,"scalar"))
                    check(all(t%2**n==0 for t in (c,f,h)), (a,d,n))
                    return tuple((t//2**n)%2 for t in (c,f,h))
                check(vector(w1,2*a+2)==(1,1,0),"first")
                if a==1:
                    continue
                w2 = g.bracket(g.power(z,e//2),g.bracket(s,Z))
                w3 = g.bracket(g.power(x,e//2),g.bracket(s,X))
                check(vector(w2,2*a+3)==(1,1,1),"second")
                check(vector(w3,2*a+3)==(1,1,0),"third")
                u = g.mul(w3,g.inv(g.power(w1,2)))
                j,k,_ = vector(u,2*a+4)
                check(j!=k,"last direction")
                count += 1
    print("WORD_SAMPLES_OK first=256 triples="+str(count))


if __name__=="__main__":
    finite()
    sample()
