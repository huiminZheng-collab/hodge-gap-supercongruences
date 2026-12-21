# Small paired multiplicity without the auxiliary prime 197

Use the actual extreme factor and [the uncentered criterion](../framework.md), with the same Hodge degrees at the indicated primes. Let
$$
  \mathcal A=xO_2+yO_3+zO_4,\qquad x,y,z\ge0,\qquad
  1\le w=y+z\le5,\qquad d=x+2w\ge5,\qquad G=\lfloor(d-1)/2\rfloor .
$$

**Theorem.** With the comparisons at $5,7,11,13$, one has $r=1$. For $x\ge49$ only $5,7,13$ are needed. This proof does not require ordinarity.

## 1. Determinant and ratio tests

At an indicated prime $p$ use the normalized matrix
$$
 H_{ij}=[X^i](1-X^{p-1})^{-d/2}
 \sum_{b\in\mathbf F_p} (X+b)^j\prod_{m=2}^4D_{m,p}(X+b)^{n_m},
 \qquad(n_2,n_3,n_4)=(x,y,z),
$$
with $D_{m,p}$ and test (1) as in [the two-orbit note](two-orbits.md). For each invertible leading square up to size $\min(G,n_p)$ apply all three conditions, where $n_5=25$ and $n_p=6$ at the other primes. In particular the output factor **is included** in the two columns tested at five. For the output unit it suffices to take the exponent modulo 25 at five and modulo $p$ elsewhere. The code allows any higher power as well. The choice is valid by Frobenius, since the power used is at least $n_p$. All shifts are included.

At $0\le x<49$ there are 971 input triples. Testing the primes in the order $5,7,13,11$ gives the first exclusion at these primes for $916,52,2,1$ triples respectively.

At $x\ge49$ all cutoffs are allowed. The inactive half shifts vanish to order at least 49. For the other shifts a half weight is a unit and its power of exponent $(p-1)Q$ is 1 through degree $Q-1$, where $Q=25$ at five and $Q=p$ at the other primes. Changing $x$ by $(p-1)Q$ also leaves the output factor unchanged in that range. Use a representative at least 49 when calculating all shifts.

At five use representatives $100,\ldots,199$. The two paired orbits have identical digit polynomials. The remaining residues of $x\bmod100$ are
$$
\begin{array}{c|l}
 w& x\bmod100\\\hline
 1&22,23,24,82,83,84\\
 2,3&\varnothing\\
 4&17\\
 5&10,15,20,35.
\end{array}
$$
For $w=4$ use the 21 odd classes of $x$ modulo 42 at seven, and for $w=5$ use all 42 classes. None of the 357 tests including all splits passes. When $w=1$ the two odd residues in the table are $3\bmod4$. For $y=0$ use all 21 odd classes at seven and for $y=1$ all 39 classes $3\bmod4$ modulo 156 at thirteen. All are excluded.

## 2. The four even residues

Suppose $w=1$, $x\equiv22,24,82,84\bmod100$ and $x\ge49$. At five the leading square of size two is invertible and $H_{10}=H_{20}=0$. Let
$$
 A(j)=\prod_{\alpha\in\mathcal A}\frac{(\alpha)_j}{j!},\qquad
 V(n)=\sum_{b=0}^4 A(5n+b)/A(n).
$$
For the [actual analytic digit transfer](../framework.md), $V(T)$ is the output on $1$. Its coefficient of degree $j$ has valuation at least $j$, and after division by $5^j$ its reduction is $H_{j0}$ for $j<G$. Thus its terms of degree at least two are zero modulo 125, since $H_{20}=0$.

The finite transfer agrees with that output modulo $5^G$. Its quotient of dimension two is obtained by applying $(I,H')$ with an integral tail map $H'$. In particular the second entry of the quotient output on $1$ is $[T]V(T)$ modulo 125 because of the vanishing of the tail. If $r\ge2$ this entry vanishes by the invariance of the constant line in that quotient. We conclude
$$
                         V(1)-V(0)\equiv0\pmod{125}.
$$
The exact residues of this difference are
$$
\begin{array}{c|rr}
 x\bmod100&y=0&y=1\\\hline
 22&25&25\\
 24&25&75\\
 82&100&100\\
 84&100&25
\end{array}
$$
All contradict the necessary condition. For these two samples the half-orbit ratios are 5-integral, and raising to the power $x$ is periodic modulo 125 with period 100 for units. Nonunits disappear since $x\ge49$. Thus the same representatives as above apply. $\square$

[The standard-library check](few.py) calculates all tests. At each column of elimination the pivot of least original row index among available nonzero entries is used. A selected leading square is certified invertible because each pivot lies in that square and uses only earlier pivots to perform the elimination. Exclusions need only such positive witnesses. The integer sample calculation uses
$$
 A_2(j)=\binom{2j}j/4^j,\qquad
 A_3(j)=\binom{2j}j\binom{3j}j/27^j,\qquad
 A_4(j)=\binom{2j}j\binom{4j}{2j}/64^j .
$$
See [the transcript](few.txt).
