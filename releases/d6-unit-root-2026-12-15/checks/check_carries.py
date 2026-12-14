"""Signed, high-precision tests of cyclic digit weights for odd p.

All arithmetic is integral.  No output files, external packages or other
project scripts are used.  Run with Python 3.9 or later.
"""
from itertools import product
from math import prod


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def jacobi_values(p, r, N):
    """Yield J(omega^(-k), phi) in the unramified ring modulo p^N."""
    q, M = p**r, p**N
    one = (1,) + (0,)*(r-1)
    # Search for a monic h, stored low to high without its leading 1.
    # Traversing all nonzero vectors proves that X is a primitive element.
    for h in product(range(p), repeat=r):
        if not h[0]:
            continue
        x, logs = one, {}
        while x not in logs:
            logs[x] = len(logs)
            x = tuple((a-x[-1]*b) % p for a,b in zip((0,)+x[:-1],h))
        if x == one and len(logs) == q-1:
            break
    else:
        raise ArithmeticError("primitive polynomial search failed")
    weights = [0]*(q-1)
    for x,j in logs.items():
        if j:
            weights[j] = (-1)**logs[tuple((a-b) % p for a,b in zip(one,x))]
    require(sum(weights) == -1, (p,r,"quadratic character"))

    def mul(a,b):
        c = [0]*(2*r-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                c[i+j] += x*y
        for i in range(2*r-2,r-1,-1):
            for j,y in enumerate(h):
                c[i-r+j] -= c[i]*y
        return tuple(z % M for z in c[:r])

    # Raising a lift to q^L fixes its Teichmueller part and kills the
    # principal-unit part modulo p^(1+rL).  Check the order independently.
    x = ((-h[0]) % M,) if r == 1 else (0,1)+(0,)*(r-2)
    w, exponent = one, q**((N+r-2)//r)
    while exponent:
        if exponent % 2:
            w = mul(w,x)
        x = mul(x,x)
        exponent //= 2
    powers = [one]
    for _ in range(q-1):
        powers.append(mul(powers[-1],w))
    require(powers.pop() == one and len(set(powers)) == q-1, (p,r,"lift"))
    columns = list(zip(*powers))
    for k in range(q-1):
        indices = [(-k*j) % (q-1) for j in range(q-1)]
        J = [sum(v*col[i] for v,i in zip(weights,indices)) % M for col in columns]
        require(not any(J[1:]), (p,r,k,"nonscalar Jacobi sum"))
        yield J[0]


def weight_function(p, r, N):
    """Compute W_k by a long repeated block of digits, without p-adic gamma."""
    q, M = p**r, p**N
    units = [1]
    for i in range(1,M):
        units.append(units[-1]*i % M if i % p else units[-1])
    require(units[-1] == M-1, (p,"complete unit block"))

    def factorial(n):
        # v_p(n!) and n!/p^v modulo M.  Each complete block has product -1.
        v, u = 0, 1
        while n:
            a,b = divmod(n,M)
            u = u*units[b]*(-1 if a % 2 else 1) % M
            n //= p
            v += n
        return v,u

    def alpha(n):
        v,u = factorial(2*n)
        d,w = factorial(n)
        return v-2*d, u*pow(w*w*pow(4,n,M),-1,M) % M

    # b = k*(1+q+...+q^(L-1)) agrees with k/(1-q) modulo p^N.
    repeat = (q**((N+r-1)//r)-1)//(q-1)
    def weight(k):
        b = repeat*k
        v,u = alpha(q*b+k)
        d,w = alpha(b)
        require(0 <= v-d <= r, (p,r,k,"valuation"))
        return v-d, p**(v-d)*u*pow(w,-1,M) % M
    return weight


def carry_counts(p,r,k):
    """Check the rational carry product after clearing all denominators."""
    n, D = (p-1)//2, p**r-1
    t, a = k, k
    left, right = [], []
    count = 0
    for _ in range(r):
        t,digit = divmod(t,p)
        b,rem = divmod(a+digit*D,p)
        require(not rem, (p,r,k,"rotation"))
        if digit > n:
            left.append(2*b-D)
        if 2*a > D:
            count += 1
            if digit != n:
                right.append(2*a-D)
        a = b
    require(a == k and t == 0, (p,r,k,"period"))
    require(len(left) == len(right) and
            p**len(left)*prod(left) == p**count*prod(right), (p,r,k,"product"))
    return count,len(left)


def run(p,r):
    N = r+3  # at least three digits of each unit after stripping carries
    q, M = p**r, p**N
    weight = weight_function(p,r,N)
    carried = propagated = terms = 0
    for k,J in enumerate(jacobi_values(p,r,N)):
        v,W = weight(k)
        c,d = carry_counts(p,r,k)
        require(v == c and (J+W) % M == 0, (p,r,k,"signed comparison"))
        require(W % p**(v+1) != 0, (p,r,k,"unit"))
        if k == 0:
            require(W == 1, (p,r,k,"zero word"))
        if k == (q-1)//2:
            require((W-(-1)**((q-1)//2)) % M == 0, (p,r,k,"middle word"))
        if r > 1 and k == (q+1)//2:
            # Low digit n+1 followed by r-1 middle digits n.
            require((v,d) == (r,1), (p,r,k,"long carry"))
            print(f"LONG p={p} r={r} k={k} v={v} Wunit={W//q} minusJunit={(-J)%M//q}")
        carried += v > 0
        propagated += v > d
        terms += 1
    require(terms == q-1 and weight(q-1) == (r,q), (p,r,"extra word"))
    return terms,carried,propagated


if __name__ == "__main__":
    rows = [run(p,r) for p,h in [(3,7),(5,4),(7,3),(11,2)] for r in range(1,h+1)]
    terms,carried,propagated = map(sum,zip(*rows))
    print(f"OK fields={len(rows)} terms={terms} carried={carried} propagated={propagated}")
