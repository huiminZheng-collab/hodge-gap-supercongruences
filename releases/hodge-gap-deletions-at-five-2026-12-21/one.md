# Every core with one deletion at five

Use the setting of [the projection test](six.md), replacing the fixed orbit by any $C=\sum_{m>5}k_m O_m$ with $5\nmid m$. The first positive grade $r$ refers to the compatible actual stable polarized extreme factor of the list
$$
  \mathcal A=xO_2+yO_3+zO_4+C,\qquad
  w=y+z,\qquad N=x+w,\qquad d=x+2w+|C|\ge5.
$$
The multiplicities are arbitrary nonnegative integers. Set $a_m=\#\{0<j<m/5:(j,m)=1\}$ and $a=\sum_{m>5}k_m a_m$.

**Theorem.** If $a=1$ then $r=1$ under the indicated comparisons. Use 5 and 11, with 7, 13, 23 only as specified below. No assumption at a prime dividing a denominator is used.

Every $a_m$ here is positive. If $m>25$ then 1 and 5 both contribute. For $6\le m\le24$ prime to five a direct count gives precisely
$$
           C=O_m,\qquad m\in\{6,7,8,9,12,14,18,24\}.
$$
For $m=6$ the result follows from [the complete sixth-orbit calculation](six.md). We give a uniform enumeration also including that case.

## 1. Two simultaneous tests

Use (1) of the sixth-orbit calculation with $D_{p,6}$ replaced by $D_{p,m}$ and $d=x+2w+\varphi(m)$. For $w\ge10$ use the leading five rows at 5 and ten rows at 11. For small $w$ impose the same cutoffs truncated to $G=\lfloor(d-1)/2\rfloor$. The period and range arguments in [§§2–3 there](six.md) use only the variable orbits. The extra factor is fixed, all its nonunit translates are included, and $d$ has increased by a constant from the sixth-orbit case. In particular the output factor at five still depends only on $x\bmod5,N\bmod20$ in the first five rows.

For $w\ge10$ take all 100 pairs $(x\bmod5,N\bmod20)$. Each survivor $(x_0,s)$ requires at eleven
$$
        x\equiv x_0\bmod 5,\qquad x+y+z\equiv s\bmod10.
$$
Choose $x,y$ modulo 110, and $z$ exactly from 0 through 9 or from 10 through 119 periodically modulo 110. When $z<10$ we may choose $y$ at least 110, preserving the test for the actual $w\ge10$. Each row of the table tests $2\cdot22\cdot110\cdot12=58080$ triples. The last column is a separate calculation with $w<10$, using $x=0,\ldots,229$ as in [§3](six.md) and dropping all triples with $d<5$.

| $m$ | $w\ge10$, pairs left at 5 | left at 11 | $w<10$, triples left after 5 and 11 |
|---|---|---:|---|
| 6 | $(0,10),(3,10)$ | 0 | $(1,0,1),(222,0,0)$ |
| 7 | $(1,7),(3,7)$ | 0 | none |
| 8 | $(0,9),(3,9)$ | 0 | $(1,0,0)$ |
| 9 | $(1,7),(3,7)$ | 0 | none |
| 12 | $(1,8),(3,8)$ | 0 | $(1,1,0)$ |
| 14 | $(0,8),(3,8)$ | 8 | $(0,0,0)$ |
| 18 | $(0,8),(3,8)$ | 0 | none |
| 24 | $(1,6),(3,6)$ | 8 | none |

In the last column, $x<10$ means an exact integer. For $m=6,8,12$ the isolated triples with $x=1$ are excluded by a leading square of size two at 7. For $m=14$ the isolated triple is excluded by size two at 13. The only periodic triple, $(222,0,0)$ at $m=6$, is excluded in [§3 of the sixth-orbit proof](six.md) using the seventh row and the actual digit difference modulo 125. This proves the result for $w<10$.

## 2. The last sixteen triples

When $m=14$ the eight representatives at eleven are
$$
\begin{array}{rrrr}
 (0,21,87)&(0,76,32)&(33,10,65)&(33,98,87)\\
 (55,21,32)&(55,76,87)&(88,43,87)&(88,65,65).
\end{array}
$$
For $m=24$ subtract two from $x$ modulo 110. In both cases the true $z$ is at least 32. Use 23 as a third prime with ten rows. Since the quarter orbit has unit shifts $0,\ldots,5$, all larger shifts have order at least $z$. On those six shifts the other variable factors are units too. Indeed their unit shifts are $0,\ldots,11$ and $0,\ldots,7$ for the half and third orbits respectively. Thus the period in each exponent is $23\cdot22=506$ and the output unit is 1 to this precision.

Since $\gcd(110,506)=22$, the required residues for $m=14$ reduce to
$$
                    (0,10,10),\ (0,21,21),\ (11,10,21),\ (11,21,10)
                    \pmod {22}.
$$
For $m=24$ shift the first coordinate by $-2$ modulo 22. Test all $23^3$ lifts modulo 506 of each triple. We may represent $z$ by any member of its class at least ten. This tests a superset of the possibilities even if other simultaneous congruences were to restrict some lifts further. The first contradictory sizes are as follows.

| $m$ | trials | 2 | 3 | 4 | 5 | 6 | 7 | left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 48,668 | 44,528 | 3,791 | 315 | 31 | 2 | 1 | 0 |
| 24 | 48,668 | 46,552 | 1,852 | 234 | 26 | 2 | 2 | 0 |

This accounts for every remaining triple. $\square$

## 3. Two finite implementations

[The first calculation](check_one.py) first forms the orbit polynomials then translates by the binomial formula. It uses positive integer representatives of the four truncated factors of each weight, packing consecutive coefficients in base $2^{80}$. Before reducing modulo the prime, every coefficient of the sum of products times $(X+b)^j$ has size at most
$$
                    23\cdot10^3\cdot22^4\cdot23^9<2^{80}.
$$
Indeed there are at most $10^3$ products of four entries at a fixed degree and the coefficient sum for $(X+b)^j$ is at most $23^9$. Hence no carries affect the result. After unpacking the output factor is applied. Through degree nine only indices 0, 1 and 2 of its binomial expansion can contribute, so the exponent modulo $p$ suffices.

The elimination subtracts earlier pivot columns in their insertion order. A later pivot column vanishes at all earlier pivot positions. If the first $k$ distinct pivot rows are inside the first $k$ rows this proves the leading minor is nonzero. Only such witnessed contradictions are used. See [the transcript](check_one.txt).

[The second calculation](o6/one.py) uses FLINT polynomial powers, translates the linear factors directly and computes each required determinant on the transpose. It rechecks the large range for the seven additional cores, including all the tests at 23. See [the FLINT transcript](o6/one.txt) and [the separate sixth-orbit check](check_six.py).
