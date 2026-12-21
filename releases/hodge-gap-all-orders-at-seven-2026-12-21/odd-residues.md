# Two restrictions on multiplicities at odd primes

Use the complete orbit hypotheses, lower entries one and argument $+1$ of [large-deletions.md](large-deletions.md). Let $a\ge1$ count the entries with residue zero. Delete their complementary pairs. Write $n_x$ for the **number of individual retained entries** with residue $x$, $2\le x\le p-1$, so $n_x=n_{1-x}$ with indices taken modulo $p$. Put $t=n_{p-1}$ and $m=(p-1)/2$.

## 1. An arbitrary power of the prime

**Proposition.** Under the asymptotic hypothesis in large-deletions.md put $L=\min(a,r)$. If
$$
                       L>(p-2)p^{b-1}\qquad (b\ge1),
$$
then $p^b\mid n_x$ for every retained residue. In particular the total retained order is divisible by $p^b$.

Indeed the centered estimates there give $\phi_0(pz)\equiv1\bmod p^L$. In the unscaled variable $X$, [the digit formula](../hodge-gap-descent-at-one-2026-12-20/descent.md) (8) gives
$$
 \bar\phi_0(X)=\prod_{x=2}^{p-1}
 \left((1-X^{p-1})^{-1/2}\prod_{h=1}^{x-1}(1+X/h)\right)^{n_x}
                         \equiv1\bmod X^L.                      \tag{1}
$$
Each deleted pair has canceled in the product. The half power means the unique square root with constant one in odd characteristic.

If $L>p-2$, logarithmic differentiation through degree $p-3$ gives
$$
 \mathcal H_j(n)=\sum_x n_x\sum_{i=1}^{x-1} i^{-j}=0\quad
                    (j=1,3,\ldots,p-2)
$$
in $\mathbf F_p$. For such $j$ the harmonic sum is unchanged by replacing $x$ by $p+1-x$, by complementing the summation interval. Group the entries at $x=2,\ldots,m+1$ with their partners, counting the central residue once. The columns of the resulting matrix are the successive partial sums of the columns $(i^{-j})_j$, $i=1,\ldots,m$. The latter form a Vandermonde matrix on the distinct $i^{-2}$ times nonzero column factors. Hence all counts vanish modulo $p$. Divide the counts by $p$ in (1) and use Frobenius to replace the order $L$ by $\lceil L/p\rceil$. Iteration proves the assertion.

## 2. An obstruction with fewer deleted pairs

For this part use the **geometric** hypotheses of [left-spectrum.md](../hodge-gap-all-orders-at-five-2026-12-21/left-spectrum.md). Assume $a$ is even and $r>a$. Set
$$
 d_0=\min(r-a,t-1,p-1),\qquad
 \mu=\prod_x x^{n_x},\qquad
 \mathcal E_j(n)=\sum_x n_x(x^{-j}-1)\in\mathbf F_p .
$$
If $t\ge1$, then
$$
             \mu=-1,\qquad \mathcal E_j(n)=0\quad(1\le j\le d_0).       \tag{2}
$$
Consequently if $d_0\ge m$, every $n_x$ is divisible by $p$. For $d_0=m-1$ there is just one possible direction before applying the harmonic conditions below.

To see this, the logarithm of $\phi_0(pz)$ is odd in $z$. In the block formula of large-deletions.md §1 the normalized product $f(i)=\prod_{v=1}^{p-1}(1+pi/v)$ satisfies $f(-1-i)=f(i)$ by pairing the units. The analytic sum $H_p$ is zero at zero and has difference $\log f$. Thus $-H_p(-z)$ and $H_p(z)$ have the same difference and initial value. They agree by continuity. Hence $\phi_0(pz)\phi_0(-pz)=1$. As the series is $1$ modulo $p^a$, its even nonconstant coefficients vanish modulo $p^{2a}$ by multiplying the two series. In particular the coefficient of $X^a$ of $\bar\phi_0(X)$ vanishes since $a$ is even.

In the unscaled variable every positive digit has a factor of order at least $a$ modulo $p$, and every digit beyond one has order at least $a+t$. The degree-$a$ seed is therefore $\mu$, nonzero. Thus $\operatorname{ord}Y_1=a$ and $\bar\phi_0\equiv1\bmod X^{a+1}$.

For $a\le j\le a+d_0$ the initial normalized principal minor $m_j$ must be zero. If it were a unit, its first $j$ positive slopes would sum to $H_j$ by the row bound. At $Q=\min(j+1,r)$ their contribution to $\ell_Q$ would be at least $Qj-H_j=\binom Q2$. Formula (2) of left-spectrum.md would force $\operatorname{ord}Y_1\ge Q>a$. This also covers $j=r$.

Set $R(X)=\prod_x((X+x)/(1+X))^{n_x}$. In the determinant for $j=a+l$ remove the first $a$ rows and columns, a unit triangular block with zero upper right rectangle. Divide the remaining output by $X^a\bar\phi_0$, using the initial shift of the row indices and a triangular operation of determinant one. The columns through degree $l$ are
$$
                  X^i+R(X)(1+X)^i,\qquad 0\le i\le l .
$$
Indeed each deleted pair contributes $X/(1+X)$ to the ratio of digit one to digit zero. At $l=0$ this forces $\mu=-1$. If $1+R$ vanishes through degree $l-1$, the column zero is supported on row $l$. In the first $l$ rows the remaining columns are $X^i-(1+X)^i$ with leading coefficients $-i$ in degree $i-1$. Since $l<p$, the determinant condition forces the degree $l$ term as well. Taking the logarithmic derivative of $R$ proves (2).

## 3. The remaining line and a failed strengthening

The space of symmetric count vectors has dimension $m$. Under pairing of residues use coordinates $s=1/(x(1-x))$ on its $m$ distinct pairs, counting the central entry with half weight in pair notation. The polynomials
$$
     P_j(s)=x^{-j}+(1-x)^{-j},\qquad
     P_0=2,\quad P_1=s,\quad P_j=s(P_{j-1}-P_{j-2})
$$
are monic of degree $j$ for $j\ge1$. Therefore $\mathcal E_1,\ldots,\mathcal E_{m-1}$ are independent by evaluating $P_j-2$ at the $m$ distinct values of $s$.

Their common kernel is spanned by the following **individual** counts:
$$
 W_x=1-(x(x-1))^m,\qquad x=2,\ldots,p-1 .
$$
Indeed extend by zero at $0,1$ via the polynomial
$$
             W(X)=X^{p-1}+(1-X)^{p-1}-1-(X(X-1))^m .
$$
Its coefficient in degree $p-1$ is one, those in positive degrees below $m$ are one, and that in degree $m$ is $1-(-1)^m$. Summing over $\mathbf F_p^\times$ gives $\mathcal E_j(W)=0$ for $1\le j<m$ and $\mathcal E_m(W)=(-1)^m\ne0$. This proves the divisibility statement after (2).

When $r>a$ and $a$ is even, (1) supplies every odd harmonic row of index $j<a$ with $j\le p-2$, including $\mathcal H_1$. For $d_0=m-1$ just one of these nonzero on $W$ suffices. At seven, $a\ge2$ even, $t\ge3$, $r\ge a+2$ imply $7\mid n_x$ for every $x$, since $\mathcal H_1(W)=5$. The three rows $\mathcal H_1,\mathcal E_1,\mathcal E_2$ in coordinates $(n_2,n_3,n_4)$ form
$$
           \begin{pmatrix}2&3&3\\1&6&1\\1&4&3\end{pmatrix}
                         \quad(\det=2\bmod7).
$$

It is tempting to conjecture that adding just $\mathcal H_1$ always kills the remaining line. **This linear-algebra assertion fails at $p=59$.** The displayed vector $W$ is nonzero, has $\mathcal E_1=\cdots=\mathcal E_{28}=\mathcal H_1=0$, and $\mathcal H_3=14$. Thus the cubic harmonic row repairs that test when available. These counts belong to a finite-field linear test. They do not certify a complete orbit list with a stable geometric factor or give a counterexample to the Hodge-gap conjecture. See [the direct arithmetic test](odd_residues.py) and [output](odd_residues.txt).
