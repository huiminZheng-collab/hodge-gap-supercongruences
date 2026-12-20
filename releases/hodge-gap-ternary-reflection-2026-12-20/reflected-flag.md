# Paired rows and the diagonal in reflected order

Let
$$
 P=3A,\quad A=3^k,\quad k\ge2,\quad 1\le b<P/2,\quad
 d=P-b,\quad n=P-2b,\quad e=P+d,\quad g=e-1 .
$$
Here the retained order is $2e=4P-2b$, and $d$ is an auxiliary integer. Indices are ordinary low indices from zero. Use the second-digit notes, in particular second.md (3), for the central reduction of a putative denominator after deleting any number of residue pairs $(0,1)$. Write $U$ for the low output matrix over $\mathbf F_3$ and $U^+$ for the lift. Let $N_j$ denote column $j$ of the strictly upper triangular reduction, and put $D_1=D+B$ with $D=\operatorname{diag}(\tau_i)$ and $B$ supported on the superdiagonal with entries $s_i=N_{i,i+1}$. Set $v_j=U((z+1)^j)$.

**Proposition.** Suppose $\tau_i$ is constant on each parity among $0\le i<g$ with $i\equiv g\bmod3$. Then $N_j=0$ for $0\le j\le d$ and $\tau_i$ is constant on each parity on the entire low block. Moreover, for $d\le i<g$ with $i\not\equiv g\bmod3$ there is a column $v_j$ with $v_j(i)\ne0$, where $j\le b-1$ for $i<P$ and $j=i-P+1$ for $i\ge P$.

The hypothesis on $i\equiv g\bmod3$ comes from the diagonal comparisons in the pole calculation. We prove the proposition without assuming that any one-step entry $s_i$ vanishes beyond the initial range forced by the first kernel.

## 1. Reflected inputs

Write $T(X)=X^3-X$. By the first kernel formula in hankel.md §3 of the short-interval notes and $UN=0$,
$$
 N_j\in\operatorname{span}\{f_m:2n+3m<j,\ 0\le m<b\},\qquad
 f_m(z)=((z+1)^2-1)^n T(z+1)^m,\quad j<g .
$$
In particular $s_i\ne0$ requires $i\equiv 2n\equiv d\bmod3$. In the formulas below, $\widehat f_m$ is the literal polynomial shown here over the integers. The translated cubic is retained in this lift.

Use the unit lift $(1-X^2)^{-e}(1+X)^{2e}$ of second.md §1. The third summand of the digit operator vanishes modulo $(9,X^g)$ by its factor $(X+3/2)^{2e}$, since each retained complementary pair reduces modulo nine as a product to two halves. The first two summands give
$$
 U^+((z+1)^j)\equiv (1-X^2)^{-e}
  \big((1+X)^{2e+j}+(X+1/2)^{2e}(X+2)^j\big) \pmod{9,X^g}.
$$
Modulo three, the second term inside the parentheses is $(-1)^j$ times the first with $X$ replaced by $-X$. Also
$$
 \frac{(1+X)^{2e}}{(1-X^2)^e}
   =\frac{(1+X^P)^2}{(1-X^P)^2}
           \left(\frac{1-X}{1+X}\right)^b
   \equiv (1-X)^b(1+X)^d\pmod{3,X^g},
$$
since $g<2P$ and $4=1$ in the field. Therefore
$$
   v_j(i)=2[i\equiv j\bmod2]\,[X^i]\,(1-X)^b(1+X)^{d+j}.                \tag{1}
$$

## 2. Extending the commutation equation

We prove $N_j=0$ and
$$
           (D+B-\tau_j)v_j\in\operatorname{span}\{v_l:l<j\}
                      \qquad(0\le j\le d).                            \tag{2}
$$
When $b\le A$, the first missing pivot $2n$ is at least $d$. This gives $N_j=0$ throughout the indicated range. Equation (2) follows by a unitriangular change of inputs in second.md (3).

Now let $b=A+c$ with $1\le c<A/2$, so $d=2A-c$, $n=A-2c$, $2n+3c=d$. Put
$$
             R=1-X^{2A},\qquad E=(1-X^2)^c,\qquad T=T(X).
$$
The polynomial in the coefficient extraction in (1) is $R(1-X)^c(1+X)^{A-c+j}$. For $0\le m<c$ put $u=n+m$ and $\beta_m=U^+\widehat f_m/3\bmod3$. We claim
$$
       \beta_m=R E T^u\left(2X^P-\frac e{1-X}-\frac uX\right)
                                                  \pmod {X^g}.          \tag{3}
$$

In fact, putting $T_a=T(X+a)$ and using $2e-n=3P$, the digit formula becomes
$$
 U^+\widehat f_m\equiv(1-X^2)^{-e}
  \left((1+X)^{3P}T_1^u+(X+2)^{3P}
       \left(\frac{X+1/2}{X+2}\right)^{2e} T_2^u\right)
                                                \pmod{9,X^g}.
$$
The ratio to the power $2e$ equals $1-3e/(X-1)$ modulo nine. Here $(X+2)^{3P}\equiv(X-1)^{3P}\bmod9$ and
$$
             (1+X)^{3P}+(X-1)^{3P}\equiv 6X^P\bmod(9,X^g)
$$
by cubing the reductions at exponent $P$. Since $(T_1-T_2)/3\equiv1-X^2=-T/X\bmod3$, and $(X-1)^{3P}\equiv-1\bmod(3,X^g)$, division by three gives (3) using $(1-X^2)^{-e}\equiv (1-X^2)^b=RE\bmod(3,X^g)$.

For $0\le r\le n+c$ let $\ell_r$ add rows $A+r$ and $P+r$. Both lie below $g$. If $\deg p<P$, then $\ell_r(Rp)=0$ as $r\le n+c<A$. In (1) the factor after $R$ has degree $A+j<P$ for $j\le d$. The term after $R$ in (3) without $2X^P$ has degree at most
$$
              2c+3u-1=A+2n+3m-1<P .
$$
Hence
$$
        \ell_r(v_j)=0,\qquad
        \ell_r(\beta_m)=2[X^r]E T^{n+m}\quad (j\le d,\ m<c).            \tag{4}
$$
Taking $r=n,n+1,\ldots,n+c-1$ gives a lower triangular matrix on the $\beta_m$ with diagonal $2(-1)^{n+m}$.

Assume inductively that all earlier $N_l$ vanish and (2) holds at earlier indices. Write $N_j=\sum_{2n+3m<j}a_m f_m$. The same combination of the lifts $\widehat f_m$ using representative coefficients is an admissible lift. The second-digit equation gives
$$
      (D+B-\tau_j)v_j-\sum_{2n+3m<j} a_m\beta_m
                     \in\operatorname{span}\{v_l:l<j\}.               \tag{5}
$$
Indeed the earlier terms in changing to the shifted input are covered by the induction hypothesis.

Fix $m$ with $2n+3m<j$, and take $r=n+m$. We claim
$$
         \tau_{A+r}=\tau_{P+r},\qquad s_{A+r}=s_{P+r}.                 \tag{6}
$$
For the diagonal, when $r\equiv g\bmod3$ use the hypothesis. Otherwise $r+1<j$ and
$$
        v_{r+1}(A+r)=2(-1)^c(A-2c+r+1)\ne0                            \tag{7}
$$
by taking the coefficient just below the leading degree in (1) after extracting $R$. The nonvanishing follows from $g\equiv-c-1\bmod3$. Apply $\ell_r$ to (2) at $r+1$. The superdiagonal term is zero at both rows by parity. The earlier columns and the scalar term vanish under $\ell_r$ by (4), giving the first equality.

For the second equality only $r\equiv d\bmod3$ can matter. We have $r+2<j$ except possibly $n=1,m=0,j=3$, and then $r=1$ while $d\equiv2\bmod3$. Apply $\ell_r$ to (2) at $r+2$. Now the diagonal term vanishes by parity. Use (7) at $r+1$, which is not congruent to $g$ modulo three, and $\ell_{r+1}(v_{r+2})=0$ to obtain the second equality in (6).

Applying all such $\ell_r$ to (5) kills its first term by (4) and (6). The triangular system of (4) gives $a_m=0$ for every index occurring there. This completes the induction and proves (2).

## 3. Determining the diagonal on the first $d$ rows

Divide $v_j$ by two to get $u_j$. Project (2) to the parity of $j$, so that
$$
    (D-\tau_j)u_j\in\operatorname{span}(u_l:l<j,\ l\equiv j\bmod2)
                                                      \quad(j\le d).   \tag{8}
$$
We use §§2–4 of short-parity.md in the short-interval notes, with its parameter $b$ replaced by $d$ and with $\eta=A$. This works beyond the interval of that result for the following reasons. Formula (1) gives exactly the required series, and its parity anchors (3) are our hypothesis. Its predecessor calculation (4) uses only $i<P$, $g\equiv d-1\bmod3$ and the series through degree $i$. Consequently if $2\le i<d$, $i\not\equiv g\bmod3$, and all $u_j(i)$ with $j<i$ vanish, then $d\equiv0$ or $-1\bmod 3Q$ for the power of three $Q\le i<3Q$.

Write $\theta_0=\tau_0$, $\theta_1=\tau_1$. For the links in §3 there we give the range checks and changes explicitly.

* When $d=3m+1$, we have $A<2m+1<2A$. Hence $r=3^{v_3(2m+1)}<A$. The odd row $3r$ of $u_1$ determines the odd value on the anchored residue class. Its even value is $\theta_0$.
* When $d=3m-1$, we have $A\le 2m-1<2A$. If $2m-1>A$, use the even row $3r+1$ of $u_0$ with $r=3^{v_3(2m-1)}<A$ to link to $\theta_0$. At equality $d=(P+1)/2$ and $n=1$. Here $u_0=u_2=(1-X^2)^b$ by (1), while $u_4=(1-X^2)^b(1+X^2+2X^4)$, all truncated at $X^g$. On rows $0,2$ the pairs for $u_0,u_4$ are $(1,-b),(1,0)$ with $b\equiv1\bmod3$. Thus (8) gives $\tau_4=\tau_0$, as needed since $4\equiv g\bmod3$. The odd value is always $\theta_1$.
* Still at $d=3m-1$, take $L=3^{v_3(d+1)}$. The no-predecessor exceptions have $i<L$. The first two blocks of length $L$ used for these exceptions are available when $L\le A$, as are all the odd columns below $L$. The remaining case is $b=1$, $L=P$, $d=P-1$. Here all odd columns below $L$ are again available in (8). The graph relation in §3 of short-parity.md gives ties $\tau_{L+l}=\tau_i$ when $\binom{i+1}{l+1}$ is nonzero, for odd $i<L$ and even $l$ with $L+l<g$. This relation only uses the first block and the specified row of the second block, since the projection of those odd columns on the first block already gives a basis of its odd positions. All required second-block rows are still present, as one only needs $l=0$ or $3^{v_3(i+1)}-1\le A-1$.
* When $3\mid d$, $L=3^{v_3(d)}=3^{v_3(b)}\le A$. The rows through $2L$ and the columns through $\max(L+1,5)$ used in §3 of short-parity.md are all present. Thus the same graph, constant-column and $L=3$ arguments apply.

This proves the parity values on the anchored residue class and on all no-predecessor exceptions. The induction in §4 of short-parity.md now gives the same values at all $i<d$. Indeed once the earlier indices have the prescribed values, $D-\theta_{j\bmod2}$ kills each $u_j$ there by (8) and diagonality. Every nonzero coordinate of those columns gives a further equality. Equivalently, if the operator kills all earlier columns of the same parity, its square kills $u_j$, hence it kills $u_j$.

## 4. Seeing the remaining rows

For $d\le i<P$, $i\not\equiv g\bmod3$, choose $j=b-1$ or $b-2$ of the same parity as $i$. When $b=1$ only $i=P-1$ occurs and $j=0$ works. In degrees below $P$ the series in (1) becomes
$$
                   \frac{(1-X)^b}{(1+X)^{b-j}} .
$$
Its polynomial part has degree $j<i$. The coefficients at $X^i$ of the two possible principal parts at $-1$ are, respectively,
$$
                 2^b(-1)^i,\qquad 2^b(-1)^i(i+1-b/2).
$$
Indeed write $1-X=2-(1+X)$ and expand. The second coefficient is nonzero since $i\not\equiv g\equiv-b-1\bmod3$.

For $i=P+r$ with $0\le r\le d-2$ and $i\not\equiv g\bmod3$, take $j=r+1\le d-1$. This has the required parity. The coefficient just below the leading degree of the polynomial in (1) is $(-1)^b(d+j-b)$, nonzero since $r\not\equiv-b-1\bmod3$. This proves the support assertion. Each column used is killed by $D-\theta_{j\bmod2}$ by §3, so the proposition follows.

## 5. Arithmetic checks

The [flag check](check_reflected_flag.py) expands the two surviving summands of the digit operator modulo nine, compares the lifted columns in (3) and their paired coordinates in (4), and checks the witness rows in (6). It then performs independent column elimination for (8), using only the anchored residue class as additional diagonal constraints. The [output](check_reflected_flag.txt) also checks the promised visibility bounds.
