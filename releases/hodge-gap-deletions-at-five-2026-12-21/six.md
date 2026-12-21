# All multiplicities with one additional primitive orbit of denominator six

Adopt the [uncentered quotient assumptions](framework.md) at 5 and 11, and at 7 only in the indicated small case. Let
$$
       \mathcal A=xO_2+yO_3+zO_4+O_6,\quad w=y+z,\quad N=x+w,
       \quad d=x+2w+2\ge5,\qquad G=\lfloor(d-1)/2\rfloor .
$$
All three multiplicities are arbitrary nonnegative integers. Work at $+1$, with lower entries one, and a common first positive Hodge grade $r$ of the actual stable polarized extreme factor.

**Theorem.** $r=1$. The only case using 7 is $(x,y,z)=(1,0,1)$. This includes $w=0$. The deletion count is one, so the logarithmic depth row in the [preliminary sieve](snf/AUDIT.md) alone is vacuous.

## 1. A test with an explicit dimension restriction

At a good prime $p$ put
$$
 D_{p,m}(X)=\prod_{\alpha\in O_m}\prod_{j=1}^{[\alpha-1]_p}(1+X/j),
 \quad D=D_{p,2}^xD_{p,3}^yD_{p,4}^zD_{p,6}.
$$
The digit reduction, with the output unit included, is
$$
 H_{ij}=[X^i](1-X^{p-1})^{-d/2}\sum_{b=0}^{p-1}D(X+b)(X+b)^j .
$$
Use the first $n$ rows and columns only when $n\le G$. If $r\ge2$, every invertible leading square of size $2\le k\le n$ forces
$$
 H_{10}=0,\qquad H_{00}=0\ \Rightarrow\ H_{01}=0,\qquad
 \#\{H_{i1}/H_{i0}: i<k,\ H_{i0}\ne0\}\le1 .                      \tag{1}
$$
This follows from the first two columns of the normalized projection equation as in [the two-orbit proof](side/two-orbits.md). The [standard-library code](check_six.py) constructs all translates. It skips a shift only when a variable power kills it modulo $X^n$. It computes the output exponent modulo a power of $p$ at least $n$, which suffices by Frobenius, and checks each required determinant by elimination. It uses the first contradiction size whenever one exists. See [the exact output](check_six.txt).

## 2. The range $w\ge10$

At five take $n=5$. Only shifts zero and one matter because both paired factors vanish at the other shifts and $y+z\ge10$. The two paired polynomials coincide. All three variable factors have constants 1 and 3 at these two shifts. Their fifth powers there are the constants through degree four. The output exponent depends only on $d\bmod 5$. Hence the test depends only on $(x\bmod5,N\bmod20)$. Among 100 pairs it leaves
$$
                         (0,10),\qquad(3,10).
$$
One may use $x=0,\ldots,4$, $w=20+s-x$, $y=w$ for $s=0,\ldots,19$.

At eleven take $n=10$, valid already at $d=22$. The output unit does not affect these rows. From the defining factors, the shifts at which the variable factors are units are
$$
             0,\ldots,5\quad(m=2),\qquad
             0,\ldots,3\quad(m=3),\qquad
             0,\ldots,2\quad(m=4).
$$
Shifts $b\ge4$ vanish to order at least $w$. At $b\le3$ the half and third factors are units and have period 110 in each exponent modulo $X^{10}$. For the quarter factor at $b=3$ keep $z$ exactly if $z<10$ and omit the shift otherwise. Keep the fixed sixth factor even on shifts where it has zero constant. Thus take
$$
 x=0,\ldots,109,\quad z=0,\ldots,9\ \text{or}\ 10,\ldots,119,
 \quad y\bmod110.
$$
For $z<10$ choose $y$ at least 110 in its class. This keeps the required $w$ and dimension bounds without changing the test for any actual list in the range. At eleven it suffices to impose $x\bmod5$ as above and $x+y+z\equiv10\bmod10$, which are necessary by reduction. The cells below give the first failures of (1).

| $z$ represented | trials | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | remaining |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0,\ldots,9$ | 4,840 | 4,040 | 616 | 138 | 34 | 9 | 1 | 0 | 2 | 0 |
| $10,\ldots,119$ | 53,240 | 44,440 | 7,392 | 1,086 | 258 | 44 | 14 | 4 | 2 | 0 |

The totals are $2\cdot22\cdot11$ times the respective numbers of representatives for $z$. This is a complete cover. No sample-based exclusion is used.

## 3. The range $0\le w<10$

Use $n=\min(5,G)$ at 5 and $n=\min(10,G)$ at 11. The half exponent has periods 20 and 110 on its unit shifts, respectively. For $x\ge10$ all nonunit half shifts vanish to the required order. The output unit has the same periods in $x$ within these cutoffs. Represent the half exponent by $0,\ldots,9$ exactly and $10,\ldots,229$ periodically modulo 220. In the latter range the representative is no larger than the true $x$, so each witnessed size is available.

Over all splits $0\le y\le w$, discard the five triples of order below five. Of 12,645 tests, 12,307 fail first at five and 336 more at eleven. The two survivors are
$$
                 (1,0,1),\qquad (222,0,0).
$$
At $(1,0,1)$ the matrix at seven has leading square $\left(\begin{smallmatrix}3&2\\6&2\end{smallmatrix}\right)$ of determinant $1\bmod7$. Its entry $H_{10}$ is nonzero.

The second case represents $x\equiv2\bmod220$, $x\ge222$, $y=z=0$. At five now use $n=10$. The half exponent has period 100 on unit shifts through degree nine by Frobenius, and the output exponent is also periodic with this period. For $x\equiv2,42,62,82\bmod100$ there is a contradiction in size seven. The remaining class $x\equiv22\bmod100$ has a unit leading square of size two and $H_{10}=H_{20}=0$.

To handle this class set
$$
 A(j)=\left(\binom{2j}{j}/4^j\right)^x
       \prod_{i=0}^{j-1}\frac{(6i+1)(6i+5)}{36(i+1)^2},\quad
 V(n)=\sum_{b=0}^4 A(5n+b)/A(n).
$$
The series $V(T)=U1$ has row $i$ in $5^i$, and its quadratic coefficient vanishes modulo $125$ since $H_{20}=0$. Reduction costs at least $G$ digits. The integral tail map in the quotient of size two contributes zero modulo $125$. If $r\ge2$, the induced projector in size two has image the constant line, hence the linear entry of $S1$ vanishes. It follows that $V(1)-V(0)=0\bmod125$. But the difference is $25\bmod125$ by direct rational evaluation at $x=122$. This representative works because each half-orbit digit at $0,1$ is integral, its unit powers have period 100 modulo 125, and its nonunit powers vanish at these exponents. This proves the theorem. $\square$

The [audit of the smaller screens](o6/README.md) explains the 44 simultaneous survivors of the earlier filters and independently eliminates them for $z\ge10$. Those survivors belong to a system of necessary conditions. They give no geometric counterexample.
