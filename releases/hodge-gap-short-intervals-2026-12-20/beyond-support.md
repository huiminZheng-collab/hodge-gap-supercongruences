# Completing the low diagonal beyond the third

Use the central reduction and put
$$
   A=3^k,\quad k\ge2,\quad P=3A,\quad b=A+c,\quad 0<c<A/2,\quad
   n=P-2b,\quad g=P+b-1.
$$
Write $D_1=D+B$ where $D=\operatorname{diag}(\tau_i)$ and $B$ has first superdiagonal $s_i$ and all other entries zero. Use the shifted digit columns $v_j=U((z+1)^j)$. By the two translates in growing.md (9) of the second-digit notes,
$$
    v_j(m)=2[m\equiv j\bmod2]\,[X^m]\, (1+X)^b(1-X)^{P-b}(1+X)^j.
                                                                         \tag{1}
$$
Assume the initial conclusions
$$
 \begin{gathered}
      s_i=0\quad(i<b),\qquad
      \tau_i=\theta_{i\bmod2}\quad (i<b\text{ or }i\equiv g\bmod3),\\
      (D_1-\tau_j)v_j\in\operatorname{span}\{v_l:l<j\}\qquad (j<b).
 \end{gathered}                                                           \tag{2}
$$

**Proposition.** Then $B=0$ and $\tau_m=\theta_{m\bmod2}$ for every $m<g$.

## 1. Restriction to the first $b$ rows

On the span of $v_0,\ldots,v_{b-1}$, restriction to the first $b$ rows is injective. Indeed let $S f(X)=f(X+1)$ and $Y=X^3-X$. For the linear combination with polynomial $f$ of degree $<b$, put $R=X^{2b}f$. Its first $b$ entries are the coefficients of
$$
              \frac{(S+S^{-1})R}{(1-X^2)^b}\bmod X^b
$$
by (1), as $b<P$. If these vanish then $R+S R+S^{-1}R$ is divisible by $X^b$. It is translation invariant of degree $<3b$, so it vanishes by the same multiplicity at $0,1,-1$. Writing $R$ in the basis $1,X,X^2$ over $\mathbf F_3[Y]$, the trace of $X^2$ is $-1$ and the other two traces vanish. Thus $R=C(Y)+XG(Y)$ with $\deg C,\deg G<b$.

Set $J(Y)=\sum_{r=0}^k Y^{3^r}$, so $X=X^P-J(Y)$. The polynomial $C-JG$ has degree $<b+A<2b$ in $Y$, and after composition with $Y=X^3-X$ it vanishes to order at least $2b$ at zero because $P>2b$. Since $Y$ has order one, $C-JG=0$. We have proved $R=X^P G(Y)$ with $\deg G<b-A=c$ by the degree bound on $R$. Thus the original combination comes from the kernel input $(1+z)^n G(z^3-z)$ by single-entry.md (9) of the second-digit notes, and vanishes on all rows.

In (2) the first $b$ entries of $(D_1-\tau_j)v_j$ vanish by parity and the initial conclusions. The injectivity just proved, followed by separation of the two output parities, gives
$$
           Bv_j=0,\qquad (D-\theta_{j\bmod2})v_j=0\qquad (j<b).        \tag{3}
$$

## 2. Rows seen by the first $b$ columns

For $b\le m<g$ with $m\not\equiv g\bmod3$, some $v_j(m)$ with $j<b$ is nonzero. To prove this, write the series in (1) as
$$
         (1-X^{2A}) F_j,\qquad F_j=(1-X)^{A-c}(1+X)^{c+j}.
$$
Here $F_j$ has degree $A+j$. For $m=A+r<2A$ and for $m=3A+r$ with $r\ge0$, take $j=r+1$. It has the required parity and $j<b$ since $r\le A-1$ and $r\le b-2$ in the respective cases. The desired coefficient is, up to sign, the coefficient just below the leading term of $F_j$, namely $(-1)^{A-c}(2c+j-A)$. It is nonzero since $r\not\equiv c-1\bmod3$.

For $m=2A+r$ with $0\le r<A$, take $j$ of parity $r$ and $0\le j\le r$. Then $\deg F_j<2A+r$, so the coefficient needed before the factor $2$ in (1) is
$$
             -[X^r]F_j=-[X^r]\left(\frac{1+X}{1-X}\right)^c(1+X)^j .
$$
At $r=0$ take $j=0$. At $r=1$ we have $c\equiv0$ or $1\bmod3$. The first case uses $j=1$. In the second case take instead $j=A<b$. The same coefficient formula holds since $\deg F_A=2A<2A+1$, and gives $-2c\ne0$.

For $r\ge2$ use the predecessor calculation in short-parity.md §2, equation (4), at row $r$ with parameter $c$. Its proof uses only coefficients in degrees at most $r$ of the displayed series and $r\not\equiv c-1\bmod3$. Equivalently, it can be applied at the original $b$ and $P$ to this series through degree $r<A$, since $b\equiv c\bmod A$ and the proof of (4) does not use $r<n$. If there is no nonzero entry for $j<r$ of the prescribed parity, then $c\equiv0$ or $-1\bmod 3Q$, where $Q\le r<3Q$ is a power of three. With $j=r$ the coefficient is then $-1$ or $1$, respectively. Indeed the series after the minus sign agrees through degree $r$ with $(1+X)^r$ or $(1-X)(1+X)^{r-1}$. This proves the support assertion.

For nonzero $s_i$ the first kernel formula requires $i\equiv n\equiv b\bmod3$, since $i$ is the leading degree of a kernel input. By (2) this would give $m=i+1>b$ with $m\not\equiv g\bmod3$. The support assertion and (3) rule this out. They also give the diagonal values at every $m\ge b$ with $m\not\equiv g\bmod3$. This proves the proposition.

## 3. Finite checks

Run `python -B check_beyond_support.py` in the same directory as `check_super.py` to reproduce `check_beyond_support.txt`. For $A=9,27,81,243$ the check visits every size on the stated interval, constructs the digit columns by direct powers and compares the successive ranks on the first $b$ rows and all $g$ rows. It tests every required row of §2 for a nonzero entry. The totals `columns`, `rank` and `rows` sum $b$, $A$ and $2A$ respectively over these sizes. The proof does not depend on these tests.
