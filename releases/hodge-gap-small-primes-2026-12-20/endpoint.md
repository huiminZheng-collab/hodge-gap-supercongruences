# The endpoint via Cauchy sums

Here $p$ is odd, $d=p+1$, $n=(p-1)/2$, and the hypotheses of the two-dimensional note are in force. In particular $w=p$ and $F(p)$ is a unit. Work over $\mathbf F_p$ unless specified. Put
$$
 q=\min_{v\in\alpha}[-v]_p,\qquad
 D(X)=\prod_{v\in\alpha}\binom{X+[v-1]_p}{[v-1]_p},\qquad
 Q(X)=\prod_{v\in\alpha}(X+v),\qquad A_b=D(b)\quad(0\le b<p).
$$
The thresholds $[-v]_p$ occur in pairs summing to $p-1$. Thus $q\le n$, and $A_b\ne0$ precisely for $0\le b\le q$. We have $A_0=1$ and $(b+1)^d A_{b+1}=Q(b) A_b$ for $0\le b<p-1$.

**Conclusion.** At this endpoint the congruence of precision $ws$ for every multiplier and every layer is equivalent to
$$
             A_b=(-1)^b\binom qb\binom{q+b}b\qquad (0\le b\le q).        \tag{1}
$$
In particular it holds if $q=0$, or if at most two complementary pairs of upper parameters have reduction different from $1/2$. We will show that precisely two such pairs are impossible when $q>0$ under the hypotheses.

## 1. Reduction to Cauchy sums

In the notation of the two-dimensional note $a=C\lambda^t$. Since $w=p$ and $\delta=(p+1)/2$, the top coefficient of $a$ is a unit. By (2)–(4) of that note, $h=p-1$ and the translation polynomial $\sum_{t\in\mathbf F_p}D(X+t)$ is constant, because its degree in $X^p-X$ is less than $p-1$ and the prefactor $(1-X^{p-1})^{-\delta}$ has no nonconstant terms below degree $p-1$. This also follows directly from §1 there since $p\nmid d$ and $d+2k<p^{k+1}$ for $k\ge1$. Consequently
$$
              [X^{p-1}]\mathcal H_1(X)=\delta F(p)\ne0\bmod p.
$$
Thus $v_p(\beta)=w-1$ by the top coefficient of $(B-\gamma)1=\beta a$ and $R_0 1\in p^w\mathcal T^0$. Since $a^*\equiv a\bmod p$ in (7) and $g_0\in p^w\mathcal T^0$, the desired congruence for a fixed $N$ is equivalent to $\mathcal L_N a=0\bmod p$. For all multipliers this is precisely $a(b)=0$ for $0\le b\le q$, by successive differences and the digit identity $A_{pu+b}\equiv A_u A_b\bmod p$.

The left unit covector satisfies
$$
     \lambda(f)=F(p)^{-1}\sum_{j=0}^q A_j f(j)\bmod p
$$
on the polynomial lattice by reduction of $\lambda B=\gamma\lambda$, since $B$ has only its zeroth row modulo $p$. Set
$$
        S_t=\sum_{j=0}^q\frac{A_j}{j+t},\qquad 1\le t\le q .
$$
These fractions have nonzero denominators since $2q\le p-1$. We claim
$$
              F(p)a(b)=-b^d S_b+Q(b)S_{b+1},\qquad 0\le b\le q,       \tag{2}
$$
omitting the first term at $b=0$ and the second at $b=q$.

Indeed the polynomial kernel is
$$
 C(b,j)=\frac{j^d-b^d}{j+b}-\frac{Q(j)-Q(b)}{j+b+1}.
$$
At $b=j=0$ the first polynomial quotient vanishes by homogeneity. Its two separated terms can both be assigned zero at that index. For the second quotient the only possible zero denominator is $b=j=q=n$. In that case all thresholds equal $n$ and $Q(X)=(X-n)^d$. As $Q(-1-X)=Q(X)$, the polynomial quotient there is the divided difference of $Q$ at $j$ and $-1-b$, equal to $Q'(n)=0$. Again the two separated terms can both be assigned zero at that index. With these conventions, summation over $j$ with weights $A_j$ telescopes the terms with numerators $j^d$ and $Q(j)$ by the displayed recurrence and $Q(q)=0$. This proves (2), including $q=0$.

For $q>0$ the successive equations (2) and $Q(b)\ne0$ for $b<q$ give the equivalent conditions $S_t=0$ for $1\le t\le q$. They say that the rational function
$$
       \sum_{j=0}^q\frac{A_j}{Z+j}
         =(-1)^q\frac{\prod_{t=1}^q(Z-t)}{\prod_{j=0}^q(Z+j)}           \tag{3}
$$
has the indicated numerator because its degree is at most $q$, it vanishes at $1,\ldots,q$, and the residue at $0$ is $A_0=1$. Taking residues at all $-b$ now proves (1) and the converse. For $q=0$ formula (2) already proves the conclusion and (3) is automatic.

## 2. At most two pairs away from the half residue

Assume $q>0$. In each pair of thresholds let $r$ be the smaller one, so the pair is $r,p-1-r$ with $q\le r\le n$. For $1\le j\le n$ let $t_j$ count the pairs with $r<j$. Thus $t_j=0$ for $j\le q$ and $t_n$ counts the pairs away from the half residue. The multiset $[v-1]_p$ equals the threshold multiset by complementarity. In the product defining $D$, the multiplicities of the factors $X+j$ and $X-j$ are therefore $p+1-t_j$ and $t_j$ respectively.

Write $G(X)=\prod_{j=1}^n(X+j)$ and
$$
                       D(X)=G(X)^p R(X).
$$
The degree of $R$ at infinity is $n$, since $\deg D=n(p+1)$. Its only possible poles are at $-j$ for $q<j\le n$, with order $t_j-1$ when $t_j>1$. Suppose that $t_n\le2$, so all poles are simple. Write
$$
                R(X)=P(X)+\sum_{j=q+1}^n\frac{r_j}{X+j},
                         \qquad\deg P=n.
$$
Put $Y=X^p-X$. In the translation sum, $G(X+b)^p=G(Y+X+b)$. The polynomial contribution $\sum_b G(Y+X+b)P(X+b)$ is constant, since the polynomial in $X+b$ has degree $2n=p-1$ with constant leading coefficient. For the rational contribution, divide $G(Y+Z)$ by $Z+j$. The polynomial quotient has degree $n-1<p-1$ and its translation sum is zero. The remainder is $G(Y-j)$, and $\sum_b 1/(X+b+j)=-1/Y$. Hence the entire contribution of the poles is
$$
                    -\frac{1}{Y}\sum_{j=q+1}^n r_j G(Y-j).
$$
Since the translation sum is constant by §1, the coefficients of degrees $n,n-1,\ldots,2$ in the numerator must vanish. These give a Vandermonde system of full column rank. Indeed $[Y^{n-k}]G(Y-j)$ is a polynomial in $j$ of degree $k$ with leading coefficient $(-1)^k\binom nk\ne0$ for $0\le k\le n-2$. There are at most $n-1$ distinct indices because $q>0$. Thus every $r_j$ vanishes. For $n=1$ the index set is already empty.

It follows that $R$ is a polynomial, which in particular excludes $t_n=2$. For every $1\le t\le q$ we have $R(-t)=0$, since $t_t=0$ and $D$ has multiplicity $p+1$ at $-t$. We obtain
$$
                  S_t=\sum_{b\in\mathbf F_p}G(b)\frac{R(b)}{b+t}=0 .
$$
Here $R(X)/(X+t)$ is evaluated as a polynomial. The inserted term at $-t$ is zero because $G(-t)=0$, and the other inserted terms vanish by the support of $D$. The polynomial in the sum has degree $2n-1=p-2$, which proves the vanishing. This concludes the stated endpoint result. Higher pole orders do not lead directly to the same Vandermonde argument.
