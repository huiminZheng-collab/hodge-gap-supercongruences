"""Multi-orbit cores of weight 13 through 15 in the long-label branch.
Run with two_rows.py in the same directory.
"""
from collections import defaultdict
from math import gcd
from two_rows import check, v, det, make_table, tails, h_value, FREE


def mixed(items,a):
    # Force a second, strictly later denominator after all copies of the first.
    bound = 5
    groups = tails(items,bound)
    mod = 5**(a-10)
    aux = 5**(a-6)
    short = []
    for group in groups:
        lookup = defaultdict(list)
        for i,d,s,part in group:
            lookup[d%mod].append((i,s,part))
        short.append(lookup)
    options = [[(i,z,d,s) for i,(_,z,d,s) in enumerate(items) if z<=t] for t in range(a+1)]
    start = [[sum(i<j for i,*_ in bag) for j in range(len(items)+1)] for bag in options]
    saved = []
    prefix = []
    positives = 0
    def walk(j,t,d,s):
        nonlocal positives
        if t<=bound:
            for i,q,part in short[t].get((-d)%mod,()):
                if i>=j:
                    positives += 1
                    if (s+q)%aux==0:
                        core = tuple(sorted(items[k][0] for k in prefix+list(part)))
                        check(len(set(core))>=2)
                        saved.append(core)
            return
        for k in range(start[t][j],len(options[t])):
            i,z,x,y = options[t][k]
            prefix.append(i)
            walk(i,t-z,d+x,s+y)
            prefix.pop()

    for i,(_,z,d,s) in enumerate(items):
        for k in range(1,(a-1)//z+1):
            prefix = [i]*k
            walk(i+1,a-k*z,k*d,k*s)
    print("a",a,"positive",positives,"saved",len(saved))
    return saved


def check_minor(core,a,h):
    # No refined first-digit formula is used here.
    delta = int(h%2==0)
    for step,cost in ((7,7),(9,8),(11,11)):
        if step+delta<=h:
            value = sum(det((0,3,5,step),(m,)+FREE) for m in core)
            if v(value)<a-delta-cost+2:
                return False
    return True


def digit_bounds(core):
    # Cramer's rule modulo 5^8, giving six determined base-five digits.
    steps = (0,3,5)
    denom = det(steps,FREE)
    check(denom%125==100)
    inv = pow(denom//25,-1,5**6)
    residues = []
    for i in range(3):
        num = -sum(det(steps,FREE[:i]+(m,)+FREE[i+1:]) for m in core)
        check(num%25==0)
        residues.append((num//25)*inv%5**6)
    counts = [0]*5
    for m in core:
        for i in range(1,m):
            if gcd(i,m)==1:
                counts[i*pow(m,-1,5)%5] += 1
    check(counts[0]==counts[1]==13 and counts[2]==counts[4])
    X = residues[0]+counts[3]
    W = residues[1]+residues[2]+counts[2]
    q = 5**v(X)
    check(13<q<5**6 and W%q==0 and W>=2*q)
    print(core,"x,y,z",residues,"n3,n2",counts[3],counts[2],
          "X,W lower bounds",X,W,"q",q,"large size",13+2*q)


def main():
    data = make_table()
    for a,expected in [(15,(3,0,0,0)),(14,(83,21,0,0)),(13,(1094,226,102,5))]:
        hits = mixed(data,a)
        check(len(hits)==len(set(hits)))
        stages = [0]*4
        for core in hits:
            h,q = h_value(core)
            if h<9:
                continue
            stages[0] += 1
            if q[2]:
                continue
            stages[1] += 1
            if any(q[i] and (h+i)%2 for i in range(3,h+1)):
                continue
            stages[2] += 1
            if not check_minor(core,a,h):
                continue
            stages[3] += 1
            check(a==13)
            digit_bounds(core)
        print("a",a,"long, Q2, parity, minors",stages)
        check(tuple(stages)==expected)
    print("PASS")


if __name__=='__main__':
    main()
