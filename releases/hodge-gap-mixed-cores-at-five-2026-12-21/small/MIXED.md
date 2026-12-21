# All mixed cores of deletion weight three at five

Take lower entries one and argument $+1$, with upper list
$$
\mathcal A=xO_2+yO_3+zO_4+C,\qquad
C=\sum_{\substack{m>5\\5\nmid m}}k_mO_m,\qquad
a=\sum_m k_m a_m,\quad
a_m=\#\{1\le j<m/5:(j,m)=1\}.
$$
All multiplicities are nonnegative integers. A mixed core has at least two distinct denominators above five with positive multiplicity. Use $w=y+z$, $d=x+2w+|C|$, $G=\lfloor(d-1)/2\rfloor$.

**Theorem.** Suppose $a=3$ and $C$ is mixed. Assume the good reduction, filtered comparisons, degree flags and actual stable polarized extreme summand of [the two-deletion proof, §1](README.md) at the primes used below, with the same Hodge grades. At five use the transfer comparison through the precision in §1 below. Then the first positive grade is $r=1$.

The primes used are 5, and 11 when a second test is needed, except for the four pairs $(7,22),(8,11),(12,22),(18,11)$ where the second prime is 13. Every prime so used is coprime to every denominator of its list. In particular no comparison at 11 is used on a list with a denominator divisible by 11.

Each $a_m$ is positive. For $m>125$ the entries $j=1,5,25$ already give three. Counting below 125 gives the two relevant sets
$$
 \mathcal M_1=\{6,7,8,9,12,14,18,24\},\qquad
 \mathcal M_2=\{11,13,16,22,42\}
$$
of denominators contributing one and two respectively. The 56 triples of distinct elements of $\mathcal M_1$ are covered by [the three-orbit proof](THREE.md). There remain $8\cdot7$ cores $2O_m+O_n$ with distinct $m,n\in\mathcal M_1$ and $8\cdot5$ cores $O_m+O_n$ with $m\in\mathcal M_1,n\in\mathcal M_2$. These 96 cases are treated here.

## 1. The quadratic coefficient of the deleted factors

Put $s=\#\{\alpha\in C:[\alpha-1]_5=1\}$, $t=\#\{\alpha\in C:[\alpha-1]_5=2\}$ and $W=w+s$. By complementarity $W$ counts all entries congruent to 4 modulo 5. Define
$$
 Q(T)=\prod_{\alpha\equiv0\bmod5}(T+\overline{\alpha/5}),\quad
 Q_i=[T^i]Q(T),\quad
 \beta=\prod_{\alpha\not\equiv0\bmod5}\bar\alpha\ne0 .
$$
We give the three-row specialization of the first correction from the nonzero digits. For $W>0$ and $d\ge9$, a gap $r\ge2$ forces $Q_2=0$.

At five, use the original polynomial transfer $U$ and the finite transfer $B$ with $B-U\in5^G$ on integral polynomial inputs. In this argument $G\ge4$. For each orbit set
$$
 A_m(n)=\prod_{\alpha\in O_m}\frac{(\alpha)_n}{n!},\qquad
 P_m(n)=A_m(5n)/A_m(n).
$$
Use the usual digit series $P_m(T)$ with constant one and coefficient of $T^j$ divisible by $5^j$. With $P$ their product over the whole list, including multiplicity, the transfer is
$$
 (Uf)(T)=P(T)\sum_{b=0}^4
 \prod_{\alpha\in\mathcal A}\frac{(5T+\alpha)_b}{(5T+1)_b}\, f(5T+b).
$$
These are the extra comparison properties used here. Only four digits are needed. Writing $P_j=[T^j]P(T)$, one has
$$
                          2P_2\equiv P_1^2\pmod{625}.                \tag{1}
$$
For a direct check in this finite family, [low.py](low.py) interpolates each $P_m$ from its six rational samples at $0,\ldots,5$. The omitted terms have order at least six and Lagrange denominators lose at most $v_5(5!)=1$ digit. [The output](low.txt) verifies (1) separately on all 16 individual orbits. The identity passes to products since the constants are one.

The zero shift contributes $5^jP_{i-j}$ in row $i$, column $j$, with $P_v=0$ for $v<0$. Shift one contributes $125\beta Q_i$ modulo 625 because exactly three numerator factors have zero residue. Every larger shift has at least one additional factor of five since $W>0$. The leading square of size three after row scaling is lower unitriangular on reduction, and the scaled upper right block vanishes there. In the quotient construction of [§1 of the two-deletion proof](README.md), this gives $L\equiv0\bmod5$. The tail costs three digits and hence $LB_{21}$ costs four. Thus the compressed operator satisfies
$$
           S_{ij}\equiv 5^jP_{i-j}+125\beta Q_i\pmod{625}
                             \qquad(0\le i,j<3).                  \tag{2}
$$

If $r\ge2$, let the integral commuting projector on this quotient be
$$
 F=\begin{pmatrix}1&u&v\\0&0&t'\\0&0&\chi\end{pmatrix},
 \qquad\chi\in\{0,1\}.
$$
Since $S\bmod5=\operatorname{diag}(1,0,0)$, we have $5\mid u$. The lower entries in the first two columns of $SF=FS$ give
$$
       S_{10}=t'S_{20},\qquad (1-\chi)S_{20}=0,\qquad uS_{20}=\chi S_{21}.
$$
First $25\mid S_{20}$ by row divisibility, so $25\mid P_1$ by the first equality and (2). Equation (1) now gives $625\mid P_2$. Hence $125\mid S_{20}$ and then $125\mid P_1$. It follows that $S_{20}\equiv S_{21}\equiv125\beta Q_2\bmod625$. If $\chi=0$ then $S_{20}=0$, and if $\chi=1$ then $625\mid S_{21}$ since $5\mid u$. Both cases force $Q_2=0$.

## 2. Applying the obstruction and keeping its boundary

Since $Q$ is monic cubic,
$$
             Q_2=\sum_m k_m \sum_{\substack{1\le j<m/5\\(j,m)=1}}
                             j\,m^{-1}\pmod5 .
$$
The cells in each of the last two rows give the contribution of one copy.

| $m$ | 6 | 7 | 8 | 9 | 12 | 14 | 18 | 24 | 11 | 13 | 16 | 22 | 42 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $Q_2$ | 1 | 3 | 2 | 4 | 3 | 4 | 2 | 4 | 3 | 1 | 4 | 2 | 3 |
| $s$ | 0 | 1 | 1 | 1 | 0 | 2 | 2 | 2 | 2 | 3 | 1 | 2 | 2 |

Of the 96 cores, 26 have $Q_2=0$. For the other 70 the only cases outside the preceding argument are as follows.

* If $d<9$, only $2O_6+O_8$ with $x=y=z=0$ occurs among the 70. The leading square of size two at five has determinant one and $H_{10}=2$ by the zero shift. This excludes a gap.
* If $W=0$, only $2O_{12}+O_6$ with $y=z=0$ remains among the 70. Use the 230 representatives for $x$ in [the small range](README.md), with sizes bounded by $G$ at both 5 and 11. Every representative is excluded. The other core supported on 6 and 12, $2O_6+O_{12}$, belongs to the 26 and is included there for all $x,y,z$.

## 3. The remaining 26 cores

The counts $[\alpha-1]_5$ in the core are $(3,s,t,s,3)$. The [shared phase proof](THREE.md) depends only on these counts, even when one orbit contributes two deletions or occurs twice. Its largest size is eight, available for $w\ge10$ since $|C|\ge8$ gives $G\ge13$. Consequently
$$
               x\equiv-t\bmod5,\qquad x+y+z\equiv10-t-s\bmod20
                      \qquad(w\ge10).                            \tag{3}
$$

For 22 cores use the [two-deletion residue covers](README.md) at 5 and 11 without changing any cutoff. For the four cores requiring 13, use the following replacements.

* At 13 use sizes through $\min(10,G)$. The half, third and quarter factors have unit shifts $0,\ldots,6$, $0,\ldots,4$ and $0,\ldots,3$, respectively. The period on unit shifts is $13\cdot12=156$ through degree nine.
* If $w<10$, keep all 55 pairs $(y,z)$ and $x=0,\ldots,9$ exactly, followed by $10,\ldots,789$ periodically modulo $\operatorname{lcm}(20,156)=780$. The representative is at most the actual $x$. Nonunit half shifts vanish in the periodic range. As at 11, every test is restricted to the dimension available at the representative.
* If $w\ge10$, shifts $b\ge5$ vanish through degree nine. At shift four keep $z<10$ exactly and let larger powers vanish. Take $x,y$ modulo 156 and $z=0,\ldots,9$ exactly or $10,\ldots,165$ periodically, increasing $y$ by 156 for the small $z$ representatives. Retain $x+y+z\equiv10-t-s\bmod4$ by $\gcd(20,156)=4$. The condition on $x$ modulo five can be dropped for this cover. There are $156\cdot166\cdot39=1,009,944$ trials per core.

The small-range counts after screening at five are 5,424 for the 22 cores and 3,153 for the four. All fail at their second prime. The large-range counts are

| Second prime | Trials | After size 2 | After size 4 | After size 6 | After flag through size 10 |
|---|---:|---:|---:|---:|---:|
| 11 | 638,880 | 85,200 | 10,392 | 1,129 | 0 |
| 13 | 4,039,776 | 609,552 | 55,557 | 4,965 | 0 |

This proves the theorem for every mixed core with $a=3$. $\square$

Run `python -B low.py`, `python -B three.py` and `python -B mixed.py` with Python 3.10 or later and NumPy. [The final calculation](mixed.py) uses the same finite tests from [scan.py](scan.py) and [sieve.py](sieve.py). [Its transcript](mixed.txt) lists the 26 cores, the auxiliary prime, the phase, the small-range count reaching that prime, the small survivors, the five successive large-range counts and the large survivors. No geometric existence claim is made from these tests.
