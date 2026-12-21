# Three distinct orbits of deletion weight one

Use the notation and hypotheses of [the two-orbit theorem, §1](README.md) at 5 and 11. Replace the fixed core there by
$$
        C=O_m+O_n+O_l,\qquad m<n<l,\qquad m,n,l\in\mathcal M
        =\{6,7,8,9,12,14,18,24\}.
$$
Both primes are coprime to all denominators. The order is now $d=x+2w+|C|$, with $w=y+z$ and $G=\lfloor(d-1)/2\rfloor$. As before, $x,y,z$ are arbitrary nonnegative integers, the argument is $+1$ and the lower entries are one.

**Theorem.** Under the stated comparisons for the actual stable polarized extreme summand, all 56 such cores have $r=1$.

## The shared phase at five

Assume $w\ge10$. Count the residues $[\alpha-1]_5$ in the core in order from 0 to 4. Complementarity gives $(3,s,t,s,3)$. Set $X=x+t,W=w+s,N'=X+W$. As in §2 of the two-orbit proof, each deleted pair contributes the normalized weights $1,T/(1+T)$ on shifts 0 and 1. Thus the weights $f,g$ of that proof are changed only by replacing the factor $T^2/(1+T)^2$ in $g$ by $T^3/(1+T)^3$. Shifts $b\ge2$ vanish through degree seven since $W\ge10$. Here $d\ge30$ and $G\ge14$.

For a square of size at most $q$, with $q=5$ or 25, the weights modulo $T^q$ on the two shifts depend only on $(X\bmod q,N'\bmod4q)$. Indeed the variable series after extracting $3^{N'}$ have constant one, so raising each to its $q$-th power gives one modulo $T^q$. The only other exponent dependence is $W\bmod q$, determined by the displayed pair.

Use the flag test of §1 on the largest invertible leading square of size between two and the chosen cutoff. The direct diagonal enumeration in [three.py](three.py) also checks every eligible size up to that cutoff for each of the following phases.

| Cutoff | Candidates | Remaining $(X,N')$ |
|---|---:|---|
| 5 | $5\cdot20=100$ | $(0,10),(3,12)$ modulo $(5,20)$ |
| 8 | $2\cdot5^2=50$ | $(5i,10+20j)$ modulo $(25,100)$ for $0\le i,j<5$ |

The second line takes all lifts of both pairs on the first line. To evaluate the universal pairs, the program uses the core $(6,7,8)$ with $(t,s)=(2,2)$, choosing $x\equiv X-2\bmod q$ and $w\ge10$ with $x+w+4\equiv N'\bmod4q$. Formula (1) therefore has the same entries at every tested size as for the actual input. There is no comparison assumption on representative lists. These two finite checks give
$$
               x\equiv-t\bmod5,\qquad x+y+z\equiv10-s-t\bmod20.
$$

## Coverage and counts

The arguments of [§3 of the two-orbit proof](README.md) use only the variable orbit shifts and periods and the dimension bound. They apply unchanged with three fixed orbits, retaining every core factor in (1). The small range $w<10$ uses $x=0,\ldots,9$ exactly and $10,\ldots,229$ periodically, every split $y+z=w$, and only the leading sizes fitting the representative. Of $56\cdot230\cdot55=708,400$ trials, 13,043 survive the test at five. None survives at eleven.

For $w\ge10$ take $x,y$ modulo 110 and $z=0,\ldots,9$ exactly or $10,\ldots,119$ periodically. Retain the indicated class of $x$ modulo five and of $x+y+z$ modulo ten. Choose $y\ge110$ in its class when $z<10$. For each core this gives $22\cdot120\cdot11=29,040$ trials at eleven. The 1,626,240 trials leave 219,840, 23,937 and 2,617 under successive two-column checks at sizes 2, 4 and 6. The full flag test through size ten leaves none. This completes the proof. $\square$

Run `python -B three.py` with Python 3.10 or later and NumPy in the directory containing [scan.py](scan.py), [sieve.py](sieve.py) and [direct.py](direct.py). [The transcript](three.txt) records each phase and the finite counts. Both proofs are conditional on the geometric inputs of §1.
