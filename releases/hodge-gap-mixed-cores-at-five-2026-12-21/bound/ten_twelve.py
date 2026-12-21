"""Long-label branch at weights 10,11,12 for multiple high denominators."""
from mixed_low import *
from collections import Counter


def residues(core,a,h):
    delta=int(h%2==0)
    M=5**(a-delta-5)
    steps=(0,3,5)
    den=det(steps,FREE)
    inv=pow(den//25,-1,M)
    residues=[]
    for i in range(3):
        num=-sum(det(steps,FREE[:i]+(m,)+FREE[i+1:]) for m in core)
        if num%25:
            return None
        residues.append(num//25*inv%M)
    counts=[0]*5
    for m in core:
        for j in range(1,m):
            if gcd(j,m)==1:
                counts[j*pow(m,-1,5)%5]+=1
    check(counts[0]==counts[1]==a and counts[2]==counts[4])
    X=residues[0]+counts[3]
    W=residues[1]+residues[2]+counts[2]
    return X,W,M


def main():
    data=make_table()
    for a in (12,11,10):
        hist=Counter()
        failures=[]
        for core in mixed(data,a):
            h,Q=h_value(core)
            if h<9 or Q[2] or any(Q[i] and (i+h)%2 for i in range(3,h+1)):
                continue
            if not check_minor(core,a,h):
                continue
            box=residues(core,a,h)
            if box is None:
                hist['cramer']+=1
                continue
            X,W,M=box
            r=min(v(X),v(W),v(M))
            q=5**r
            s=2 if v(X)==r else 3
            hist[h,q,s]+=1
            if q>=M or W<s*q or (W==s*q and not X) or q<=a:
                failures.append((core,h,X,W,M,q,s))
        print("a",a,"counts by (h,q,s)",sorted(hist.items()),"exceptions",len(failures))
        check(not failures)
        check(dict(hist)=={10:{},11:{(9,25,2):389,(9,125,2):104,(9,125,3):20},12:{(10,25,2):7}}[a])
    print("PASS")


if __name__=='__main__':
    main()
