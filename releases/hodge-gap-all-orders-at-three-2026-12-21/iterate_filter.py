"""Direct sum checks for the necessary centered-iterate divisibilities.

Run with python -B iterate_filter.py after jordan_filter.py. All arithmetic
is integer modular arithmetic. No eigenvectors or infinite series are used.
"""

if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from functools import lru_cache
from math import gcd, prod
from jordan_filter import row,find


PREC = 34
MOD = 3**PREC
SAMPLE = (1,2,3,4)


def strip(n):
    e = 0
    while n%3 == 0:
        e += 1
        n //= 3
    return e,n


@lru_cache(None)
def nums(m):
    return [i for i in range(1,m) if gcd(i,m)==1]


tables = {}


def coefficient(m,n):
    values = tables.setdefault(m,[(0,1)])
    while len(values)<=n:
        j = len(values)-1
        v,u = values[-1]
        a,x = strip((j+1)*m)
        v -= len(nums(m))*a
        u = u*pow(x,-len(nums(m)),MOD) % MOD
        for i in nums(m):
            a,x = strip(j*m+i)
            v += a
            u = u*x % MOD
        assert v>=0
        values.append((v,u))
    return values[n]


@lru_cache(None)
def weight(m,n,b):
    v,u = coefficient(m,3*n+b)
    d,w = coefficient(m,n)
    assert v>=d
    return u * pow(w,-1,MOD) * pow(3,v-d,MOD) % MOD


def scan(a,seq,layers):
    h0 = sum(len(nums(m)) for m in seq)-2*a
    assert h0>=0 and a*(layers+1)<=PREC

    @lru_cache(None)
    def base(n,b):
        return prod(weight(m,n,b) for m in seq)%MOD

    @lru_cache(None)
    def W(k,i,n,last):
        if i==0:
            return 1
        def U(t):
            return sum(base(t,b)*pow(weight(2,t,b),k,MOD)*
                       W(k,i-1,3*t+b,last) for b in range(last+1))%MOD
        return (U(n)-U(0))%MOD

    # For h < a*layers we use the full operator.
    for k in range(max(0,a*layers-h0)):
        if all(W(k,i,3*z,2)%3**((i+1)*a)==0
               for i in range(1,layers+1) for z in SAMPLE):
            yield 'finite',k

    # Else dropping digit 2 is exact to the precision of every test.
    for parity in (0,1):
        k = parity
        r = 0
        for i in range(1,layers+1):
            for j in range(r,(i+1)*(a-1)):
                # The next condition is checked on all three possible lifts.
                lifts = [k+2*x*3**j for x in (0,1,2)]
                ok = [t for t in lifts if W(t,i,3,1)%3**(i+2+j)==0]
                if not ok:
                    break
                assert len(ok)==1
                k = ok[0]
            else:
                if all(W(k,i,3*z,1)%3**((i+1)*a)==0 for z in SAMPLE):
                    r = (i+1)*(a-1)
                    continue
            break
        else:
            yield 'residue',k
    W.cache_clear()
    base.cache_clear()


def main():
    # jordan_filter.py checks that no m above 350 is needed here.
    rows = [row(m) for m in range(4,351) if m%3]
    print('a  i  input_orbit_lists  passing_finite  passing_residues  modulus')
    for a in range(3,18):
        seqs = [seq for seq,d,e in find(rows,a)]
        for i in range(1,6):
            assert a*(i+1)<=PREC
            hits = [(seq,t,k) for seq in seqs for t,k in scan(a,seq,i)]
            small = sum(t=='finite' for _,t,_ in hits)
            print(a,i,len(seqs),small,len(hits)-small,2*3**((i+1)*(a-1)))
            if 0<len(hits)<=6:
                print(' ',hits)
            if not hits:
                break
            seqs = sorted(set(seq for seq,t,k in hits))
        assert not hits


if __name__=='__main__':
    main()
