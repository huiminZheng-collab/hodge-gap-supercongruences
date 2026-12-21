# Mixed cores of deletion weight four at five

Let $O_m$ be the complete primitive orbit of denominator $m$. At argument $+1$ with all lower parameters one take
$$
\mathcal A=xO_2+yO_3+zO_4+C,\qquad
C=\sum_{m>5,\ 5\nmid m} k_m O_m,\qquad
a_m=\#\{1\le j<m/5:(j,m)=1\}.
$$
Assume nonnegative integer multiplicities, at least two distinct denominators in $C$ and $\sum k_ma_m=4$. Put $d=|\mathcal A|$, $G=\lfloor(d-1)/2\rfloor$, $w=y+z$. In $C$ the counts of residues $0,1,2,3,4$ are $(4,4,s,t,s)$ by complementation. Thus
$$
      X=x+t,\qquad W=w+s,\qquad d=8+2W+X .
$$

**Theorem.** Under the filtered comparison, pairing, degree flag and actual polarized endpoint summand hypotheses of [the two-deletion calculation, §1](../small/README.md), with the additional transfer precision in §1 below, the first positive Hodge grade is $r=1$. Use 5 and, where required, 11. The sole core needing 13 in place of 11 is $O_7+O_9+O_{11}$. Every prime used must have good reduction, and comparisons use the same Hodge grades. The enumeration checks coprimality of each auxiliary prime with all denominators on which it is used.

## 1. A second digit of the quadratic constraint

Suppose $W\ge2$ and $r\ge2$. Define the integral polynomial and unit
$$
 Q(T)=\prod_{\alpha\equiv0\bmod5}(T+\alpha/5),\qquad
 Q_i=[T^i]Q,\qquad \beta=\prod_{\alpha\not\equiv0\bmod5}\alpha .
$$
Here the coefficients of $Q$ must be retained modulo **25**. We shall prove
$$
                         Q_2-20Q_1\equiv0\pmod{25}.                   \tag{1}
$$

Use the finite comparison at five with $B-U$ in $5^6$ on integral polynomial inputs. This precision follows from the usual transfer division bound since $d\ge12$. For degree $d-1+j$ the lower bound
$$
d-1+j-\sum_{i=0}^j v_5(d+2i)
\ \ge\ d-5/4-\log_5 d+j(3/4-\log_5(7/5))>6
$$
follows by counting multiples of each power of five and using $d+2j\le d(7/5)^j$. Write the original transfer as
$$
 (Uf)(T)=P(T)\sum_{b=0}^4
     \prod_{\alpha\in\mathcal A}\frac{(5T+\alpha)_b}{(5T+1)_b}\,f(5T+b).
$$
Here $P$ is the product, with multiplicities, of the zero-digit series $P_m$ determined by
$P_m(n)=A_m(5n)/A_m(n)$, $A_m(n)=\prod_{\alpha\in O_m}((\alpha)_n/n!)$. Each series has constant one and its coefficient of $T^i$ is in $5^i$. With $p_i=[T^i]P$ one has
$$
                        2p_2\equiv p_1^2\pmod{5^6}.                 \tag{2}
$$
One can use the reciprocal identity of the zero-digit series. A separate finite verification in [four.py](four.py) uses all 26 possible individual orbits, including 2, 3 and 4. Lagrange interpolation at $0,\ldots,7$ loses at most $v_5(7!)=1$ digit from the discarded tail of order eight. The resulting individual quadratic identities multiply since all constant coefficients are one.

**The compressed matrix.** Split $B$ after four coordinates, using indices from zero. The leading square after row scaling is lower unitriangular modulo five because every nonzero shift costs at least four digits. Put $R=\operatorname{diag}(1,5,25,125)$ and $M=R^{-1}B_{11}$. The integral quotient $(I,L)$ of the uncentered lemma satisfies
$$
 LM_{\rm tail}=B_{11}L-B_{12},\quad M_{\rm tail}=B_{22}-B_{21}L,\qquad
 S=B_{11}+LB_{21}.
$$
In fact row $i$ of $L$ is in $5^{4-i}$. The equation gives this bound for $ML$, since $B_{12}$ and the tail rows are in $5^4$. The matrix $M$ preserves the lattice with these row orders because its entries above the diagonal in row $i$ are in $5^{4-i}$. Its determinant is a unit, so its inverse preserves that lattice as well. Thus row $i$ of $LB_{21}$ has order at least $8-i$.

In shift one the four deleted factors contribute $5^4 Q(T)$. Every higher shift costs at least $4+W\ge6$. For $0\le i,j<4$ we get
$$
 S_{ij}\equiv5^jp_{i-j}+5^4\beta Q_i\pmod{5^5},
 \qquad p_v=0\quad(v<0).                                           \tag{3}
$$
The integral upper triangular projection $F$ on this quotient commutes with $S$ and has diagonal $(1,0,\chi_2,\chi_3)$. For $j>i$, $v_5(F_{ij})\ge4-i$. To see this, induct on $i$ and take a minimum $v<4-i$ in row $i$ at column $j>i$. In $(SF)_{ij}$ the diagonal term $S_{ii}F_{ij}$ has order $i+v$. Earlier indices cost at least $i+4-l$ for index $l<i$, and later ones at least four by (3). In $(FS)_{ij}$ all terms have order at least $\min(4,v+i+1)$, a contradiction.

**Row two.** The entry $(1,0)$ of commutation gives $S_{10}=F_{12}S_{20}+F_{13}S_{30}\equiv0\bmod5^5$. Thus
$$
                p_1\equiv-5^4\beta Q_1\pmod{5^5},\qquad
                p_2\equiv0\pmod{5^6}
$$
by (3) and (2). Since $(\chi_0,\chi_1)=(1,0)$, take $j=\chi_2$. Then $\chi_j=1-\chi_2$ and the labels at 2 and $j$ differ. In $(SF-FS)_{2j}$ the off-diagonal terms involve only $F_{23}S_{3j}$ and, for $j=1$, $S_{20}F_{01}$. They have order at least five. Hence $5^5\mid S_{2j}$ and (3) gives $5\mid Q_2$.

Now $5^5\mid S_{23}$ by (3). At position $(2,3)$ in the commutation equation all terms except $S_{22}F_{23}$ have order at least five. In particular $F_{23}S_{33}$ already costs five. Since $v_5(S_{22})=2$, we obtain $5^3\mid F_{23}$. Returning to the same crossing $(2,j)$ gives $5^6\mid S_{2j}$.

The tail correction costs six digits in row two. In shift one the remaining unit after extracting $5^4\beta Q(T)$ is
$$
 P(T)(1+5T)^{j-d}\prod_{\alpha\not\equiv0}(1+5T/\alpha)
   \equiv 1+5T(j-4+X)\pmod{25},
$$
because $\sum_{\alpha\not\equiv0}\alpha^{-1}-d\equiv-4+X\bmod5$ by the five residue counts. The zero shift contributes $p_2$ for $j=0$ and $5p_1$ for $j=1$, cancelling the term $5jQ_1$ after division by $5^4\beta$. This proves
$$
                    Q_2+5(X-4)Q_1\equiv0\pmod{25}.                 \tag{4}
$$

**Eliminating $X$.** If $Q_3\not\equiv0\bmod5$, then $\chi_3=0$. Otherwise $S_{31}=S_{30}F_{01}$, impossible by (3) and the bound on $p_2$. Thus $S_{30}=0$, forcing $5^4\mid p_3$. In the normalized reduction at five the zero-shift weight is
$$
 f(T)=(1-T^4)^{-X/2}((1+T)(1+T/2))^X
                    ((1+T)/(1-T))^W .
$$
The coefficients of degrees 1 and 3 vanish, since these are $p_1/5,p_3/125$ on reduction. The corresponding logarithmic coefficients are $4X+2W$ and $X+4W$ modulo five. Both vanish, so $5\mid X,W$.

If $Q_3\equiv0\bmod5$, write the four factors modulo five as $T+u_i$. Since $Q_2$ also vanishes, $\sum u_i=\sum u_i^2=0$. The numbers of $u_i$ in $\{\pm1\}$ and in $\{\pm2\}$ must agree. They cannot both be zero because $j=1$ occurs among the deleted numerators $5j$ of each orbit. One of each is impossible by the zero sum. With two of each the signed sum is even of absolute value at most six, so it must be zero as an integer, requiring one of each nonzero residue. Hence $Q\equiv T^4-1$ and $5\mid Q_1$. Either case reduces (4) to (1).

## 2. All finite covers

**Cores and boundary.** Every $a_m$ is positive. Mixed weight four requires $a_m\le3$. For $m>625$ the numerators $1,5,25,125$ already give four. [The census](census.py) uses a common range extending through 3,124 and stops counting at five. It generates sorted multisets by subtracting the weight of each successive denominator and removes the single-denominator cases. The inventory of weights $1,2,3$ has respectively $8,5,10$ elements. There are 592 mixed cores.

For $W<2$, exactly 18 cores with $s<2$ need checking. Keep all splits $y+z<2-s$, and represent $x=0,\ldots,9$ exactly followed by $10,\ldots,229$ periodically modulo 220. The leading-square tests at 5 and 11 below exclude all 5,520 representatives. This part uses no quadratic obstruction.

For $W\ge2$, the condition $5\mid Q_2$ leaves 35 cores with $5\mid Q_3$ and 52 with $5\nmid Q_3$. Condition (1) leaves 6 and 10 respectively. The 16 all have $s\ge2$. Only $(7,9,11)$ among them requires 13.

**One common phase.** For $w\ge10$, all shifts above one have degree at least $4+W$ at five. With $N'=X+W$ the normalized operator in the first nine rows is $f(T)b(T)+g(T)b(T+1)$ on an input $b$, where
$$
 \frac{g(T)}{f(T)}
 =3^{N'}\left(\frac{T}{1+T}\right)^4(1+Y)^X(1+Y^2)^W,
 \qquad Y=T/(1+T).
$$
This follows by taking the digit-one ratio of the translated orbit products. Through a cutoff $k\le q$ for $q=5,25$, Frobenius makes the two weights depend only on $(X\bmod q,N'\bmod4q)$. Test these universal pairs on $(6,6,6,12)$, with $t=2,s=0$, choosing $x,w$ in the required classes with $w\ge10$. All nine rows fit the actual flag. The normalized flag test of [the two-deletion proof](../small/README.md) gives

| Cutoff | Tested | Remaining pairs reduced modulo $(5,20)$ |
|---:|---:|---|
| 5 | 100 | $(0,10),(1,14),(1,19),(2,18),(3,2),(3,12),(4,1),(4,6)$ |
| 6 | 200 | $(0,10),(3,12)$ with 50 lifts in total |
| 9 | 50 | $(0,10)$ with 25 lifts |

The second line tests every lift modulo $(25,100)$ of the first line. Thus $x\equiv-t\bmod5$ and $x+y+z\equiv10-t-s\bmod20$ are necessary.

**Final tests.** Use the residue covers at 11 and 13 of [the mixed weight-three argument, §3](../small/MIXED.md). For $w<10$ keep every split, with $x<10$ exact and $x\ge10$ periodic modulo 220 or 780. At five use up to five rows, and at the second prime up to ten, always bounded by the representative's $G$. Its order is at most that of the actual list. The exponent periods follow from the order of a nonzero constant and Frobenius. Nonunit shifts vanish at and above the relevant cutoff. The small-range tests at five leave 15,304 and 3,570 inputs for 11 and 13 respectively, with none surviving the second prime.

For $w\ge10$ write $P=p(p-1)$ at the second prime. Take $x,y\bmod P$, $z<10$ exact or $10\le z<10+P$ periodic, increasing $y$ by $P$ for the small $z$ representatives. Shifts above 3 at 11 or above 4 at 13 vanish to order $w$. Among the other shifts only the last one is a nonunit for the quarter factor and all are units for the half and third factors. Keep $x\bmod5$ and $x+y+z\bmod10$ as prescribed at 11. At 13 keep just $x+y+z\bmod4$. This covers the actual inputs since $\gcd(20,110)=10$ and $\gcd(20,156)=4$. The successive counts are

| Prime | Trials | After size 2 | After size 4 | After size 6 | After full flag through 10 |
|---|---:|---:|---:|---:|---:|
| 11 | 435,600 | 47,520 | 10,138 | 1,177 | 0 |
| 13 | 1,009,944 | 143,424 | 13,644 | 1,201 | 0 |

Each exclusion has an invertible leading square of the actual allowed size. This proves the theorem. $\square$

Run `python -B four.py` with Python 3.10 or later and NumPy. It uses [census.py](census.py), [sieve.py](../small/sieve.py) and [scan.py](../small/scan.py). The latter two modules may instead be placed alongside the driver. [The transcript](four.txt) includes the inventory, individual zero-shift coefficients modulo $5^6$, each surviving core and the counts.
