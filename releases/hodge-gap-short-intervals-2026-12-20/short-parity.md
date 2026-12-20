# Parity of the low diagonal at three blocks

Use the earlier second-digit notes, in particular second.md, single-entry.md and growing.md. Write
$$
 P=3\eta,\qquad \eta=3^k,\quad k\ge2,\qquad
 \eta/3<b\le\eta,\qquad n=P-2b,\quad g=P+b-1.
$$
Thus $b\ge4$ and $n\ge\eta$. Assume the central reduction of a denominator. The first $g$ columns are the low ones, with indices from zero. We use the correction equation only to its first integrality threshold.

**Proposition.** The residues $\tau_i$ on the diagonal of $D_1$ are constant on each parity for $0\le i<g$. Also every row $i\ge n$ with $i\not\equiv g\bmod3$ occurs in some column of index below $n$.

## 1. Two constraints

By the first kernel formula, $N_j=0$ for $j\le n$. Change the input columns to $(z+1)^j$, rescaling all by $1/2$, and write $u_j$ for the new columns. For $j<n$ these have entries in $\mathbf F_3$
$$
 u_j(i)=[i\equiv j\bmod 2]\,[X^i] h(X)(1+X)^j,\qquad
 h(X)=(1+X)^b(1-X)^{P-b}.
                                                                         \tag{1}
$$
Indeed this is the parity part of the two translates in growing.md (9), using $1-X^P=(1-X)^P$. The formula holds for every $j<g$. The full low-row commutator applies on all $g$ rows. On the input interval $j<n$ the term involving $N_j$ vanishes. Separate even and odd outputs to get
$$
    (D-\tau_j)u_j\in\operatorname{span}(u_l:l<j,\ l\equiv j\bmod2),
       \qquad D=\operatorname{diag}(\tau_i).
                                                                         \tag{2}
$$
The superdiagonal moves to the other parity and is irrelevant here.

At $b=\eta$, equation (2) also holds up to $j=\eta+1$. In fact the first superdiagonal $B$ of $D_1$ has entries $s_i=N_{i,i+1}$ and therefore vanishes below index $n=\eta$ in the sense that $s_i=0$ for $i<\eta$. The opposite parity in the commutator at $j=2$ gives $Bu_2\in\operatorname{span}(u_1)$. Since $u_1(1)=1$ and $Bu_2$ is zero there, $Bu_2=0$. Here $h(X)=1-X^\eta-X^{2\eta}+X^{3\eta}$, so $u_2(\eta+1)=-2\ne0$. Consequently $s_\eta=0$, and $N_{\eta+1}$ is in the kernel with degree below $\eta$, hence zero. This gives the asserted extension.

We first prove
$$
    \tau_i\text{ is constant on each parity among }i\equiv g\bmod3.       \tag{3}
$$
For positive integers $y=g-i,\ x=g-j$ divisible by three, take $x=3$ or $x=3(1+3^m)$ for $m\ge0$, as long as $x\le g$. With this choice $v_3(x)=1$ and $v_3(x+l)<l$ for every $l>0$. In fact $l=1,2$ are immediate. For $x=3(1+3^m)$ and $l\ge3$ with $l+3<3^{m+1}$ use $v_3(l+3)<l$. Otherwise $x+l\le2(l+3)<3^l$. The case $x=3$ follows from $3+l<3^l$.

Use the untransformed correction equation in single-entry.md (3)–(5), where the quadratic term vanishes on reduction. Group terms by the total shifts $a,l$ on arguments $y,x$ respectively, including the triangular multiplier distance. A shift of positive size $s$ has weight at least $s-1$ even without any vanishing of the first superdiagonal. If $l>0$, the bound just proved makes the term integral. If $l=0,\ a>0$, use $v_3(x)=1$ for $a\ge2$, and $v_3(y+1)=0$ for $a=1$. Thus only the zero-shift term can have a pole. It is the diagonal difference times the unshifted kernel entry. By symmetry and the integral-index formula for the logarithmic kernel, the latter has valuation $-1$ whenever $x,y$ have the same parity and
$$
                     \binom{x+y-1}y\ne0\bmod3,
$$
equivalently the sum $(x-1)+y$ is carry-free. Integrality therefore forces $\tau_{g-x}=\tau_{g-y}$ in that case.

For odd $y$ use $x=3$. For even $y$ take $m=v_3(y/3+1)$ and $x=3(1+3^m)$. Since $y\le g<4\eta$, $3^{m+1}\le P$ and $x\le P+3\le g$. The digit of $y/3$ in position $m$ is less than two, so $x-1=2+3^{m+1}$ gives the required sum. Each such $x$ is either $6$ or is connected to $6$ by the same test on $y=6$, since $m>0$ gives no carry. This proves (3).

## 2. Locating the rows without predecessors

Suppose $2\le i<n$ and $i\not\equiv g\bmod3$. We show that
$$
 \left.
 \begin{gathered}
   u_j(i)=0\quad(0\le j<i),\\
   Q\le i<3Q,\qquad Q\text{ a power of three}
 \end{gathered}
 \right\}\Longrightarrow
             b\equiv0\text{ or }-1\bmod 3Q.                             \tag{4}
$$
For $i=2$, the constant column has coefficient $2b^2$, and $3\nmid b$ by the residue condition. Take $Q\ge3$. In (1) modulo degree $P$ the factor $(1-X)^P$ can be omitted. Put $D_0=b-i-1$, a unit modulo three. For $j=i-2-2l\ge0$, the coefficient in question is
$$
   [T^i]\,(1+T)^{-b}(1-T)^{1+2l}
$$
using $T=X/(1+X)$, or the binomial identity
$[X^i]\,(1+X)^{i-1}f(X)=[T^i] f(T/(1-T))$ verified on monomials. Replacing the powers of $(1-T)^2$ by powers of $(1-T)^2-1=T(1+T)$ is an invertible triangular change. Thus if the row has no predecessors, for every integer $\lceil(i+2)/2\rceil\le m\le i$ (with $l=i-m$) we have
$$
 \begin{aligned}
 0&=[T^m]\,(1+T)^{-m-D_0-1}(1-T)\\
  &=(-1)^m\left(\binom{2m+D_0-1}m-\binom{2m+D_0-1}{m-1}\right).
 \end{aligned}                                                         \tag{5}
$$
In the last equality the two contributions, after removal of the sign, are $\binom{2m+D_0}m$ and $\binom{2m+D_0-1}{m-1}$. Apply Pascal's rule and $2=-1$ in the field.
If $3\mid m$, the parenthesis equals $D_0\binom{2m+D_0}m/(2m+D_0)$, with unit multiplier. If $3\nmid m$, it equals $D_0\binom{2m+D_0-1}{m-1}/m$. These identities also follow just by multiplying out the integer binomial identities and reducing at the indicated units.

Consequently it suffices to find $m$ in this interval for which the addition
$$
              (m-[3\nmid m])+(D_0+m)                                   \tag{6}
$$
has no carry in the digits below $3Q$. This criterion applies to negative arguments as well. Indeed the lower binomial argument is less than $3Q$, so reduce all upper arguments modulo $3Q$ by the series identity $(1+X)^{3Q}=1+X^{3Q}$ over the field.

Write $D_0\equiv cQ+d\bmod3Q$ with $0\le c<3$, $1\le d<Q$, $3\nmid d$. Suppose $b$ avoids the two residues in (4). We give the choices explicitly.

* If $i=Q+s$ with $0\le s<Q$ and $c\ne1$, take $m=Q$ for $s\le Q-2$. The top digit of $D_0+m$ is then one or zero. For $s=Q-1$ take $m=Q+1$. Its first summand in (6) is $Q$. The only possible top-digit obstruction is $c=0,\ d=Q-1$, which gives $b\equiv-1\bmod 3Q$.
* If $i=2Q+s$ with $0\le s<Q$ and $c=1$, take $m=2Q$. The top digit of $D_0+m$ is zero.
* In the cases $i=Q+s,\ c=1$ and $i=2Q+s,\ c=0$, write $i=uQ+s$ with $u=1,2$. Since $b\equiv 2Q+s+d+1\bmod3Q$, we have either $s+d\ge Q$ or $s+d\le Q-3$. In the first case take $m=(u+1)Q-d$. Then $D_0+m\equiv0\bmod3Q$. In the second take $z=(u-1)Q+d$, $l=\lceil z/2\rceil$, $m=uQ-l$.
* In the last case $i=2Q+s,\ c=2$, take $z=d$, $l=\lceil z/2\rceil$, $m=2Q-l$.

For the choices involving $z$, we have $0<l<Q$ and $2l+s\le uQ-2$ with $u=2$ in the last case. Thus $m$ is in the required interval. The top digit of $D_0+m$ is two when $u=1$ and one when $u=2$, and its lower part is $z-l$. The top digit of the first summand in (6) is $u-1$. If $3\nmid l$, the lower part of this first summand is $Q-1-l$. The number $z-l$ equals $l$ or $l-1$, whose digits are bounded by those of $l$ since $l$ is a unit. If $3\mid l$, the lower part is $Q-l$, and $z-l=l-1$ since $z$ is a unit. Thus no digit carries occur. All choices contradict (5), proving (4).

## 3. Linking the small rows

Put $\theta_0=\tau_0$ and $\theta_1=\tau_1$. We prove that (3) has these parity values, and that the rows allowed in (4) already have these values as well.

For $b=3m+1$, the residue in (3) is zero. Its even value is $\theta_0$. In $u_1$ the coefficients of index $3r$ with $r$ odd, $r<\eta$, are the coefficients of degree $r$ in
$$
               \left(\frac{1+T}{1-T}\right)^m/(1-T).
$$
Indeed the subsequence at multiples of three in $(1+X)^2/(1-X)$ has generating series $1/(1-T)$. Take $r=3^{v_3(2m+1)}<\eta$. The coefficient is nonzero, as the quotient of this series by its value at $-T$ equals $((1+T)/(1-T))^{2m+1}$ and first differs from one in degree $r$. Thus (2) at $j=1$ gives the odd value $\theta_1$. There are no exceptions in (4).

For $b=3m-1$, the residue in (3) is one with odd value $\theta_1$. In $u_0$ the coefficients of index $3r+1$ with $r$ odd, $r<\eta$, are the coefficients at degree $r$ of $-2((1+T)/(1-T))^m/(1+T)$. Taking $r=3^{v_3(2m-1)}<\eta$ gives the even value $\theta_0$ by the same argument. To treat (4) let $L=3^{v_3(b+1)}\le\eta$. Only indices $i<L$ are at issue. We have
$$
       h(X)=H(X^L)\frac{1-X}{1+X},\qquad
       H(T)=(1+T)^{(b+1)/L}(1-T)^{(P-b-1)/L}.
$$
In particular $h_1'=[T]H(T)\ne0$. All even rows below $L$ occur in $u_0$. For odd $1\le j<L$, form the odd and even parts $A,B$ of
$$
               p_j=(1-X)(1+X)^{j-1}.
$$
The first $L$ output positions of $u_j$ are $A$, and the next $L$ are $h_1' B$. For any linear combination, $p=(1-X)f(1+X)$ with $f$ even. By substitution and $f(-X)=f(X)$,
$$
 B=A(X-1)-A(X+1)-\frac{A(X-1)+A(X+1)}X .
$$
Here the division is polynomial since $A$ is odd. Equivalently, for even $l$ one has
$$
            [X^l]B=\sum_{i<L,\ i\ {\rm odd}}\binom{i+1}{l+1}[X^i]A.
$$
The parts $A$ run through all odd polynomials of degree below $L$ by triangularity. By (2), the diagonal preserves their graph, so $\tau_{L+l}=\tau_i$ whenever the indicated coefficient is nonzero. At $l=0$ this connects all odd $i$ with $3\nmid i+1$ to $1$. For the others take $l=3^{v_3(i+1)}-1$ and use the nonzero coefficients at both $i$ and $l+1$. This proves the assertion at $i<L$.

Finally suppose $3\mid b$ and let $L=3^{v_3(b)}$. Then $3L\le\eta$ or $L=b=\eta$, and
$$
 h(X)=H(X^L),\qquad H(T)=(1+T)^{b/L}(1-T)^{(P-b)/L}.
$$
Write $h_j'=[T^j]H$, so $h_1'\ne0$ and $h_2'=2(b/L)^2\ne0$. For $j<L$ the first two blocks of length $L$ of $u_j$ are the same-parity and opposite-parity binomial columns, the latter times $h_1'$. On polynomials of degree below $L$ these two maps without the scalar are $A=(S+S^{-1})/2$ and $B=(S-S^{-1})/2$ with $Sf(X)=f(X+1)$. Here $A$ is invertible and $BA=B$ since $S^3=1$. Thus the relation between the two blocks is $h_1'B$. By (2) again,
$$
       \tau_{L+i}=\tau_j\qquad
       (0\le i,j<L,\ i+j\text{ odd},\ \binom ji\ne0\bmod3).
$$
Taking $i=0$ connects all odd $j<L$. Taking $i=1$ connects all even $j$ prime to three to $2$. Each positive even $j<L$ divisible by three connects to $3^{v_3(j)}+1$ by taking $i=3^{v_3(j)}$, which also connects it to $2$. In particular $\tau_{L+1}=\tau_2$. To join $0$, the column $u_0$ gives $\tau_{2L}=\tau_0$. Rows $0,2L$ are proportional with ratio $h_2'$ in all columns below $L+1$, whereas in column $L+1$ they have values $1,h_2'+h_1'$. Equation (2), using its extension in the endpoint case, gives $\tau_{L+1}=\tau_0$. This treats all indices in (4).

The residue class of (3) now contains $2,5$. If $L>3$ both were covered. If $L=3$, then $u_1$ is nonzero at $1,7$, so these rows have common value $\theta_1$. On these rows $u_1,u_3,u_5$ have respective value pairs
$$
               (1,h_2'),\qquad(0,0),\qquad(-1,-h_2'-h_1').
$$
Thus (2) forces $\tau_5=\theta_1$, as required.

## 4. Finishing the flag

Proceed by induction on $i<n$. The residues in (3) and the exceptions in (4) have the claimed parity values. For every other $i$ choose $j<i$ with $u_j(i)\ne0$. If $\tau_l=\theta_{l\bmod2}$ for $l<i$, then
$$
               (D-\theta_{j\bmod2})u_j=0 .
$$
Indeed the span of all earlier columns of that parity is annihilated by $D-\theta_{j\bmod2}$ by induction on the column index in (2). Thus $(D-\theta_{j\bmod2})^2 u_j=0$, which implies the displayed equality since $D$ is diagonal. At row $i$ we get the new diagonal value. This proves parity for all $i<n$, and (2) by the same reasoning gives it on every row occurring in these columns.

## 5. Rows at and above $n$

We give explicit support checks for $i\ge n$ with $i\not\equiv g\bmod3$. Put $a=\eta-b\ge0$, so $n=\eta+2a$. In characteristic three
$$
 h(X)(1+X)^j=(1+X^\eta+X^{2\eta})(1-X)^a(1+X)^{\eta-a+j}.
$$
For $i=\eta+r$ with $0\le r<\eta$, necessarily $r\ge2a$. Use $j=r+1\le\eta$. This is below $n$ also when $a=0$, since then $r\not\equiv2\bmod3$. Removing a factor $1+X^\eta$ from the last power gives
$$
    (1-X^\eta-X^{2\eta}+X^{3\eta})(1-X)^a(1+X)^{j-a}.
$$
Consequently the desired coefficient is $-(-1)^a(j-2a)$, nonzero since $r\not\equiv g\equiv 2a-1\bmod3$.

For $i=3\eta+r$ with $0\le r\le b-2$ take $j=r+1$. In the first formula of this section only $X^{2\eta}$ contributes, giving the coefficient $(-1)^a(\eta+j-2a)\ne0$.

For $i=2\eta+r$ with $0\le r<\eta$, take $j=r$ if $r\ge a$. The second formula gives $-(-1)^a$. Suppose $r<a$. For any $j<r$ the first formula yields $u_j(2\eta+r)=u_j(r)$. Thus a predecessor of $r$ suffices. If $r\ge2$ and there is none, (4) implies $r<L$ in one of the two cases with $L\ge3$ from §3. This conclusion holds for $r=0$ as well, since $r\not\equiv b-1\bmod3$. At $r=1$ the only extra case is $b\equiv1\bmod3$, in which $u_1(1)=1+2b=0$ and $u_1(2\eta+1)=(-1)^a\ne0$ by the first formula.

It remains to treat $r<L$. We use the following coefficient identities for the polynomial $H(T)$ in §3, with $R=\eta/L$ and $m=b/L$ or $(b+1)/L$, respectively:
$$
 [T^{2R}]H=1-(-1)^m,\qquad
 [T^{2R-1}]H=(-1)^{R-m}2m\ne0 .
$$
They follow by comparing the top two coefficients on the right in
$$
      (1-T^{2R})H(T)\equiv(1-T^2)^{R-m}(1+T)^{2m}\pmod{T^{3R}}.
$$
For $L\mid b$ take $j=r$ if $[T^{2R}]H\ne0$. Otherwise $L<\eta$, so take $j=L+r+1\le2L<\eta$. The coefficient is $(r+1)[T^{2R-1}]H$, which is nonzero because $r\not\equiv2\bmod3$.

For $L\mid b+1$ and $r\ge1$, take $j=r$ when $[T^{2R}]H\ne0$, since the leading coefficient of $(1-X)(1+X)^{r-1}$ is $-1$. Otherwise again $L<\eta$, and $j=L+r+1$ gives the coefficient $(1-r)[T^{2R-1}]H$, nonzero since $r\not\equiv1\bmod3$. Finally at $r=0$ use $j=2$ when $[T^{2R}]H\ne0$, because $(1-X)(1+X)=1-X^2$. If that coefficient of $H$ vanishes then $m$ is even, $b$ odd, and $j=0$ gives $[X^{2\eta}]h=1-(-1)^b\ne0$ by the same coefficient identity with $R=\eta$, $m=b$.

This proves the support assertion and completes the proof of the proposition.

## Finite checks

Run `python -B check_short_parity.py` for every allowed $b$ at $P=27,81,243$. The script multiplies the factors of (1) directly, checks (4) and the support conclusion, and combines the links verified in §1 with the diagonal equalities from column reduction in flag order. Each of the 78 cases gives exactly two parity classes. These checks are independent of the case analysis in §§2–5.
