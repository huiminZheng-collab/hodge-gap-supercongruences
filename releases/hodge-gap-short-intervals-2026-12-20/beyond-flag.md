# Extending the flag beyond one third by paired rows

Let
$$
 P=3A,\qquad A=3^k,\quad k\ge2,\qquad b=A+c,\quad 1\le c<A/2,
 \qquad e=P+b,\quad g=e-1,\quad n=P-2b=A-2c .
$$
Use the central reduction for a putative denominator and the second-digit package, in particular second.md (3) and single-entry.md (9). Allow any number of deleted pairs. Indices here are ordinary row and column indices starting at zero.

**Proposition.** We have $N_j=0$ for $0\le j\le b$. On the low square the first superdiagonal $s_i$ of $D_1$ vanishes for $i<b$. The diagonal $\tau_i$ is constant on each parity on the union of $0\le i<b$ and $0\le i<g,\ i\equiv g\bmod3$.

## 1. Two digit calculations

Write $D_1=D+B$ with $D=\operatorname{diag}(\tau_i)$ and $B_{i,i+1}=s_i=N_{i,i+1}$, all other entries of $B$ zero. The low kernel formula and $UN=0$ give
$$
 N_j\in\operatorname{span}\{f_m:n+3m<j\},\qquad
 f_m(z)=(z+1)^n(z^3-z)^m,\qquad j<g .
$$
In particular $s_i$ can be nonzero only at $i=n+3m$, so $i\equiv c\bmod3$. By §2 of the [triangle proof](triangle.md), at $Q=3<b$ we have
$$
  \tau_i=\tau_{i'}\qquad
  (i\equiv i'\equiv g\bmod3,\quad i\equiv i'\bmod2).                 \tag{1}
$$

Set $R=1-X^{2A}$, $G=(1-X)^{A-c}(1+X)^c$, $E=(1-X^2)^{A-c}$, $T=X^3-X$. Denote the shifted input columns by $v_j=U((z+1)^j)$, with no rescaling. In $\mathbf F_3[X]/X^g$, the translation calculation of [the parity proof](short-parity.md) gives
$$
 v_j=R\,p_j,\qquad
 p_j=G(X)(1+X)^j+(-1)^jG(-X)(1-X)^j .                              \tag{2}
$$
Indeed $(1-X)^{P-b}(1+X)^b=RG$ and $2P>g$. We have $\deg p_j\le A+j-1$ by parity, since $A$ is odd.

For $0\le m<c$ choose the integral lift
$$
      \widehat f_m(z)=(z+1)^n\big((z+1)^3-(z+1)\big)^m
$$
of $f_m$, using translation invariance modulo three. This keeps its degree $n+3m$. Put $\beta_m=U^+\widehat f_m/3\bmod3$. We claim
$$
 \beta_m=R\left(
  2X^{3A} ET^m + E\left(\frac{2c\,T^m}{1-X}-\frac{mT^m}{X}\right)
                    \right)\pmod {X^g}.                             \tag{3}
$$
The term containing $m$ is interpreted as zero at $m=0$. The second term inside parentheses is polynomial of degree at most $2(A-c)+3m-1=A+n+3m-1$.

For the calculation choose the unit lift $(1-X^2)^{-e}(1+X)^{2e}$ allowed by second.md (3). The retained complementary pairs give $(X+1/2)^{2e}$ modulo nine, since the two offsets from $1/2$ in each pair are opposite multiples of three. The third digit term contains $(X+3/2)^{2e}$ and vanishes modulo $(9,X^g)$. Thus with $T_a=(X+a)^3-(X+a)$ we have
$$
 U^+ \widehat f_m\equiv(1-X^2)^{-e}
 \left((1+X)^{9A} T_1^m+
       (X+1/2)^{2e}(X+2)^n T_2^m\right)\pmod{9,X^g}.
$$
Indeed $2e+n=9A$. The polynomial multiplying $T_2^m$ in parentheses is
$$
        (X-1)^{9A}+3(4e+n)(X-1)^{9A-1}\pmod9 ,
$$
using $1/2=-1+6\bmod9$. Here $4e+n\equiv2c\bmod3$ and $(X-1)^{9A-1}=1/(1-X)\bmod(3,X^g)$. Cubing the Frobenius congruence at exponent $3A$ gives
$$
             (1+X)^{9A}+(X-1)^{9A}\equiv 6X^{3A}\pmod{9,X^g}.
$$
Since $(T_1-T_2)/3\equiv 1-X^2=-T/X\bmod3$, and $(1+X)^{9A}$ reduces to one at the required truncation, division by three gives (3) using
$(1-X^2)^{-e}\equiv(1-X^2)^{2A-c}=RE\bmod(3,X^g)$.

## 2. Eliminating the kernel columns

For $0\le r\le c$ let $\ell_r$ add the two rows $A+r$ and $3A+r$. If $p$ has degree below $3A$, then $\ell_r(Rp)=0$. Thus for $j\le b$ and $m<c$, equations (2)–(3) give
$$
          \ell_r(v_j)=0,\qquad
          \ell_r(\beta_m)=2[X^r]ET^m .                               \tag{4}
$$
The second array is lower triangular with diagonal $2(-1)^m$ on the first $c$ rows.

We prove for increasing $j\le b$ that $N_j=0$ and
$$
       (D+B-\tau_j)v_j\in\operatorname{span}\{v_l:l<j\}.              \tag{5}
$$
Assume the result through $j-1$. Write $N_j=\sum_{n+3m<j} a_m f_m$, with $m<c$ since $n+3c=b$. Take the same combination of $\widehat f_m$ as lift with integer representatives of the coefficients. The second-digit equation gives
$$
       (D+B-\tau_j)v_j-\sum_{n+3m<j}a_m\beta_m
                   \in\operatorname{span}\{v_l:l<j\}.                \tag{6}
$$
The change to shifted columns is unitriangular, and the earlier columns satisfy (5) by induction.

For each $r\ge0$ with $n+3r<j$, we show
$$
       \tau_{A+r}=\tau_{3A+r},\qquad s_{A+r}=s_{3A+r}.                \tag{7}
$$
First, if $r\equiv g\bmod3$ use (1). Otherwise, $r+1<j$ and
$$
         v_{r+1}(A+r)=2(-1)^{A-c}(2c+r+1-A)\ne0                      \tag{8}
$$
by the coefficient just below the leading degree in (2). Apply $\ell_r$ to (5) at $r+1$. The superdiagonal is invisible by parity and (4) kills the right side. This proves the first equality.

For the second, only $r\equiv c\bmod3$ needs consideration. Then $r+2<j$, since the only possible exception $n=1,r=0$ has $c\equiv1\bmod3$. Now (8) with $r+1$ in place of $r$ gives a nonzero value at row $A+r+1$. Apply $\ell_r$ to (5) at $r+2$. The diagonal is invisible by parity and $\ell_{r+1}(v_{r+2})=0$. This gives the second equality.

By (7) and (4), applying these $\ell_r$ to (6) annihilates everything except the triangular array on the $\beta_m$. Therefore all $a_m=0$, completing the induction. In particular $s_i=0$ for $i<b$.

## 3. The diagonal on the longer flag

Put $\theta_0=\tau_0$, $\theta_1=\tau_1$. We apply §§2–4 of [the parity proof](short-parity.md) with its column $u_j=v_j/2$. Equation (5), projected to the parity of $j$, gives precisely its equation (2) for all $j\le b$. Its equation (3) is (1) here. The predecessor calculation of its §2 for $2\le i<b$ uses only $i<P$ and $g\equiv b-1\bmod3$, so its conclusion (4) still holds for this range.

We specify the bounds and the one exception to its §3.

* If $b=3m+1$, we have $0<2m+1\le A$. For $2m+1<A$ the same row $3r$, $r=3^{v_3(2m+1)}<A$, gives the odd value in (1). If $2m+1=A$ then $n=1$, $g\equiv0\bmod3$. In this case $v_1=0$ by the kernel formula, while $[X]v_3=2(2b+3)\ne0$ by (2). The odd part of (5) at $j=3$ therefore gives $\tau_1=\tau_3$, which determines the odd value in (1). The even value is always $\tau_0$.
* If $b=3m-1$, we have $0<2m-1<A$ and $L=3^{v_3(b+1)}=3^{v_3(c+1)}\le A/3$. Thus the row $3r+1$ and both length-$L$ blocks used in that proof are available, and all the required odd columns of index below $L$ are covered by (5).
* If $3\mid b$, then $L=3^{v_3(b)}=3^{v_3(c)}\le A/3$. The calculations at columns $L+1$ and $5$ are covered by (5). All the row and coefficient bounds in the two blocks are unchanged.

These links give $\tau_i=\theta_{i\bmod2}$ on the indices in (1) and on the exceptional indices of the predecessor calculation. The induction of §4 of the parity proof now applies through $i<b$, proving the proposition.

## Finite checks

Run `python -B check_beyond_flag.py`. The script forms the original shifted columns modulo nine and evaluates each $\widehat f_m$ by expansion. It checks all coefficients in (3), the paired evaluations in (4), and the earlier columns used in (7). It also computes the constraints of the parity projection of (5) by column elimination using (1). For $P=27,81,243$ it tests all 57 choices of $c$, covering 921 kernel lifts. The elimination gives two parity classes on all rows in these finite examples.
