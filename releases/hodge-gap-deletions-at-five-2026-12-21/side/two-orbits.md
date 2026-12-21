# A uniform two-orbit exclusion at 5 and 7

Assume the hypotheses of [the uncentered quotient criterion](../framework.md) at both 5 and 7, for a common first positive grade $r$ of the actual stable polarized extreme factor. Upper parameters are $yO_3+zO_4$ with $y,z\ge0$, $w=y+z\ge3$. Lower entries are one and the parameter is $+1$.

**Theorem.** $r=1$. No auxiliary prime besides 5 and 7, ordinarity assumption, or bound on a projection denominator is used.

The short test at 7 is a test with no divided derivative. The lifting starts with [the common-power block](../phase.md). The extra step is to use the entries of the first two columns at rows that are multiples of the large power. Their ratio detects the first digit after a possibly long string of zero digits. A translation operator of cokernel dimension two controls the growing square needed at that digit.

## 1. Low quotients

For prime $p$ put
$$
 D_{m,p}(T)=\prod_{\alpha\in O_m}\prod_{i=1}^{[\alpha-1]_p}(1+T/i),\qquad
 D=D_{3,p}^yD_{4,p}^z.
$$
The normalized low matrix is
$$
 H_{ij}=[T^i](1-T^{p-1})^{-w}\sum_{b\in\mathbf F_p} D(T+b)(T+b)^j .
$$
If $2\le k\le w-1$ and the leading square of size $k$ is invertible, a gap $r\ge2$ requires
$$
 H_{10}=0,\qquad H_{00}=0\ \Longrightarrow\ H_{01}=0,\qquad
 \#\{H_{i1}/H_{i0}:i<k,\,H_{i0}\ne0\}\le1.                            \tag{1}
$$
Indeed the induced projector fixes $1$ and maps $T$ to $\lambda 1$. Commutation after row normalization gives $(1-\chi_i)H_{i0}=0$ and $\chi_i H_{i1}=\lambda H_{i0}$ with $\chi_0=1$, $\chi_1=0$. This uses neither a lift of the projector from a shorter list nor a unit-root assumption. The common output unit can be omitted for determinants, and for all entries in sizes $k\le p-1$.

At 7 test all $2\le k\le\min(6,w-1)$. Exponents at least six can be represented by $6,\dots,47$ in their classes modulo $42$ because the 42nd power of a unit shift is 1 through degree five and all inactive shifts vanish through that degree. Smaller exponents are exact. Test on the representatives with their own dimension restriction, which is at least as strong as needed. Among the 2,298 pairs with $y+z\ge3$ the first contradiction sizes $2,3,4,5,6$ occur respectively 1,722, 378, 101, 39, 10 times. The 48 remaining pairs have both entries divisible by 7, so $7\mid w$ is necessary.

At 5 the two orbit polynomials agree. With cutoff four the period is 20 from exponent four on. On $w=3,\dots,23$ with $k\le w-1$ only $5,10,15,20$ remain. Hence $5\mid w$.

## 2. The lifted row

Write $P=5^{v_5(w)}$, $W=w/P$. Then $P\ge5$, $5\nmid W$, $7\mid W$, so $W\ge7$. Put
$$
 D_{3,5}=D_{4,5}=D_*(T)=(1+T)^2(1+T/2)(1+T/3).
$$
For $k<W$ the leading square of size $kP$ is available. Before the output factor, the transfer on $T^j f(T^P)$ for $0\le j<P$ is
$$
                  \sum_b (T+b)^j D_*(T^P+b)^W f(T^P+b).
$$
Grouping by residues modulo $P$ gives a block triangular matrix whose diagonal blocks are the leading $k$ square at exponent $W$. Thus nonsingularity lifts. In rows $iP$ the first two columns now have entries
$$
 A_i=[X^i](1-X^4)^{-W}\sum_b D_*(X+b)^W,\qquad
 C_i=[X^i](1-X^4)^{-W}\sum_b bD_*(X+b)^W.                       \tag{2}
$$
In the second column only the constant term $b$ of $T+b$ contributes because $P>1$. This is the distinction from the original shorter matrix. By (1), a unit leading square of size $k$ contradicts a gap if $A_0=0$, $C_0\ne0$, or if some $0<i<k$ gives
$$
                 A_i(A_0C_i-C_0A_i)\ne0.                             \tag{3}
$$

For $W\ge4$ represent $W$ by the corresponding integer from $4,\ldots,23$ modulo 20 and test $k\le\min(4,W_{\rm rep}-1)$. These indices do not see the output factor. The complete test for $5\nmid W$ is

| $W_{\rm rep}$ | $k$ | $i$ |
|---|---:|---:|
| 4,7,8,12,13,17,19,21 | 3 | 2 |
| 11 | 4 | 2 |
| 9,23 | 4 | 3 |
| 6,14,18,22 | 3 | 0 |
| 16 | open at this cutoff | |

Here $i=0$ denotes the first alternative above. All finite entries of both tables are verified in [shadow.py](shadow.py) using only prime-field arithmetic. See [the transcript](shadow.txt).

## 3. The entire exceptional class

If $W\equiv16\bmod20$, write $Q=5^{v_5(W-1)}$ and $W=1+QU$. Then $Q\ge5$, $5\nmid U$ and $U\equiv3\bmod4$. In particular $k=Q+2<W$. The only active shifts below degree $k$ are $b=0,1$. In $\mathbf F_5[[X]]$ put
$$
 \alpha=(1+X)/(1-X),\qquad\beta=(1+X/2)/(1+X).
$$
The first weight after the output unit is $\alpha^W$, and the second is $3^W\beta^W=\beta^W$ because $D_*(X+1)/(1-X^4)=-2\beta$. Both $\alpha,\beta$ have linear coefficient 2. Thus through degree $Q+1$ their $W$th powers equal the original functions multiplied by the same unit $1+2U X^Q$. At index $Q+1$, which is even, their coefficients are $2+4U$ and $-2+4U$, respectively. Hence $A_0=2,C_0=1$, $A_{Q+1}=8U\ne0$ and $2C_{Q+1}-A_{Q+1}=-4\ne0$.

It remains to verify the leading determinant for every $Q$. Removing the common unit and multiplying the output by $1-X^2$ reduces the square to the operator
$$
 E f(X)=a(X) f(X)+b(X) f(X+1),\qquad
 a=(1+X)^2,\qquad b=(1+X/2)(1-X).
$$
This raises every nonzero degree by two, since the sum of the two leading coefficients is 3. Its cokernel on polynomials has dimension two. Set $Y=X^5-X$. We have
$$
                          Y^2\mathbf F_5[X]\subseteq\mathrm{im}(E).   \tag{4}
$$
Indeed write the five equations for $Ef(X+j)$ cyclically in the unknowns $f(X+j)$. The determinant is $\prod_j a(X+j)+\prod_j b(X+j)=3Y^2$. For arbitrary polynomial $H$, use the adjugate to solve with right side $3Y^2(H(X+j))_j$. The polynomial solution is unique over the rational function field, so translation $X\mapsto X+1$ cyclically permutes the components. It therefore arises from a single polynomial $f$.

The square of size $k$ is invertible exactly when the classes of $X^k,X^{k+1}$ in this cokernel are independent. Indeed a nonzero linear combination in the image comes from a polynomial of degree $<k$, and conversely a kernel vector would give just such a combination. By (4), $X^Q\equiv X^5\bmod Y^2$ for every power $Q\ge5$ (iterate the fifth power). Thus it suffices to use $k=7$. Direct expansion on monomials gives determinant 1 modulo 5. This proves (3) throughout the exceptional class and finishes the proof. $\square$
