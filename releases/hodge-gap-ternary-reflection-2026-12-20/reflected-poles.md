# Pole cancellation for the reflected orders

Use the even central reduction at three with
$$
 h=4P-2b,\qquad 1\le b<P/2,\qquad
 P=3^t=3A,\quad t=k+1\ge2,\qquad g=2P-b-1 .
$$
The number of deleted pairs is arbitrary. We refer to triangle.md, reduction.md, dual.md, short-pole.md and extension.md of the short-interval notes. Our positive arguments $y=g-i,\ x=g-j$ range from 1 to $g$. Put $d_y=L_{ii}$, so $d_y\bmod3=\tau_i$.

**Proposition.** Suppose there is a denominator and use its matrices $Z,N,L,D_1$. For $1\le q\le t-1$, among arguments divisible by $Q=3^q$, the values $d_y$ are constant on each parity modulo $Q$. Also
$$
           Z(y,x)=0\qquad (1\le y,x<P,\ x+y>P).
$$
These two conclusions need no parity hypothesis on $D_1$. If $D_1$ is diagonal and constant on each parity on the whole low square, the correction and second digit force $Z=0$, a contradiction.

## 1. The argument range and the initial diagonal

Here $P+A\le g<2P$. With $v=v_3$ and $f(y,x)=F^\circ_{g-y,g-x}$ as in triangle.md §1, we have the same even correction equations. The symmetric kernel $f$ is zero at opposite parities, always has valuation at least $-\min(v(y),v(x))$, and at equal parities satisfies
$$
       3^q f(y,x)\equiv-(-1)^{g+x}\,\frac{2\cdot3^q}{y}\binom{-y}x
                        \pmod3,\qquad q=v(y).                          \tag{1}
$$
For $y<P$ use the one-sided equation
$$
 Z(y,x)\equiv\sum_{l\ge0}B_l(d_y,j) f(y,x+l)+
        \sum_{a>0,l\ge0}\Lambda_{y,a}3^l P_l f(y+a,x+l)
                           \pmod{3\mathbf Z_3}.                       \tag{2}
$$
Here $P_l,B_l,\Lambda_{y,a}$ have exactly the formulas in triangle.md (2), with the argument names interchanged. In particular $B_0(d_y,j)=d_y-d_x$, and both multipliers for a positive shift have valuation at least the shift minus one. The series on the right is integral. For $x,y<P$ the two-sided equation is
$$
 Z(y,x)\equiv(d_y-d_x)f(y,x)
              +\sum_{a>0}\Lambda_{y,a} f(y+a,x)
              -\sum_{a>0}\Lambda_{x,a} f(y,x+a)
                              \pmod{3\mathbf Z_3}.                    \tag{3}
$$
Indeed the quadratic term vanishes in even order, and each inverted Laurent convolution uses only a side of argument $y<P$ or $x<P$. The corresponding ordinary index is at least $g-P+1=P-b>t$, so all omitted shifts $s$ beyond that index satisfy $P+s<3^s$ as required there. Exterior multipliers remain in (2). The weight at shift one improves to one or more when the unshifted argument is not $1\bmod3$. In fact $N_{u-1,u}\ne0$ forces $u-1=2(P-2b)+3m$ by the reflected first kernel and strict upper triangularity, whence $g-u\equiv1\bmod3$.

Fix $Q=3^q$ as in the proposition, $H=P/Q$ and $u=Qw\le g$. We compare to a test argument
$$
               Y\in\{Q,2Q\}\cup\{Q+3^m:q<m\le t\}
$$
where the first two options are always included. By triangle.md §2, $v(Y)=q$ and $v(Y+l)<l$ for $l>0$. Each test is available since $P+Q\le g$. When $u<P$ use (2) with row $u$, column $Y$. Every positive column shift gives an integral term by $v(Y+l)<l$. At $l=0$ use $v(u+a)=v(a)\le a-1$ for $0<a<Q$, and the column bound $q\le a-1$ otherwise. When $Y<P$ we may instead use row $Y$, column $u$, interchanging the estimates. In both cases $v(f(Y,u))=-q$ forces $d_Y\equiv d_u\bmod Q$ by integrality.

The tests in triangle.md §2 still connect all these arguments, now with $1\le w<2H$. For odd $w$ use $Q$, since $\binom{-Q}u=(-1)^w$ in the field. For even $w\not\equiv2\bmod3$ use $2Q$ by $\binom{-2Q}u=(-1)^w(w+1)$. For the remaining even $w$ choose a higher nonzero digit of $-w$ at position $j$, $1\le j\le t-q$, and use $Y=Q(1+3^j)$. Indeed $H-(w\bmod H)$ has last digit one. If it is greater than one, choose a higher digit below the $H$ place. Otherwise $w=H-1$, since $2H-1$ is odd, so $u<P$ and the digit of $-w$ at the $H$ place is two. In either case (1) gives the required valuation using $\binom{-u}Y$, and $Y$ is already connected to $2Q$. This proves the unconditional diagonal assertion, including the comparison of $\tau_i$ for $i\equiv g\bmod3$.

**A further diagonal comparison for larger orders.** Let the actual even central reduction have $G$ low rows, with $P=3^t$, $t\ge2$, and
$$
                       2P\le G\le3P-4 .
$$
Use ordinary indices $G-y$ and the same notation $d_y$ for this reduction. Then the $\tau_i$ on $i\equiv G\bmod3$ are constant on each parity, without assuming anything about $D_1$ beyond the central reduction.

Take $Q=3$, $H=3P/Q=P$, $u=Qw\le G$. The comparisons just used now require only $Y=Q,2Q,Q(1+3^j)$ with $1\le j\le t-1$. Indeed $H-w>1$ so in the last case the required nonzero higher digit of $-w$ can always be taken below the $H$ place. These tests are at most $P+3\le G$ and still satisfy $v(Y+l)<l$ for $l>0$.

To compare at arguments outside the earlier range use the original equation before Laurent inversion, as in general-pole.md (2) of the second-digit notes. Group contributions by total shifts $a,l$ in $u,Y$, respectively, including the distances to the diagonal in the triangular factors. The product multiplier for either positive shift has valuation at least the shift minus one. For $l>0$ the estimate $v(Y+l)<l$ gives integrality. For $l=0$ and $a>0$, use $v(u+a)=0$ at $a=1,2$ and use the column bound $v(Y)=1$ otherwise. The unshifted term therefore forces $d_u\equiv d_Y\bmod3$ whenever $v(f(u,Y))=-1$. This proves the stated comparison.

## 2. An inner and an outer triangle

For $1\le y<P$ we have
$$
                     v(\Lambda_{y,a})\ge v(y+a)\qquad(a>0).             \tag{4}
$$
Here is the application of triangle.md §3. For $m_a=v(y+a)\ge\max(1,a-1)$ the old size and separation estimates use only $y<P$ and $t\ge3$. They give
$$
  y+a\le P,\qquad a\le m_a+1\le t+1,\qquad m_a>v(y),\qquad
  a'\ge a+3^{m_a}\quad(a'\ne a,\ m_{a'}\ge m_a).
$$
For $t=2$ the same displayed bounds follow directly. At $a\ge4$ one has $9+a<3^{a-1}$. The only remaining possibilities are $a=1,2$ with $y+a=3,6,9$ or $a=3$ with $y=6$. In this last case the original shift weight $a-1=2$ already suffices.

In increasing order of $m_a$ apply (2) at row $y$ and a test column for $u=y+a$ at $q=m_a$. If $u=P$ take $Y=P$ itself. Otherwise the tests from §1 work with no exception at $2A$, since $P+A\le g$. They have $v(f(u,Y))=-m_a$. The diagonal term is integral by §1 applied at $v(y)$ when positive and the parities agree. The positive column shifts are integral by $v(Y+l)<l$. Earlier shifts satisfy (4) already and later ones have weight at least $m_a$. Thus the indicated shift must itself give an integral term, proving (4).

For $x,y<P$ with $x+y>P$, the diagonal difference in (3) has valuation at least $\min(v(y),v(x))$ at matching parity. Evaluate (1) first on the argument of smaller valuation. The binomial vanishes modulo three since $\binom{-y}x=\binom{P-y}x$ in the field, and similarly in reverse. Every shift with $y+a\le P$ also vanishes on reduction by (4) and (1), since $x>P-y-a$. When $y+a>P$ the weight $a-1$ already exceeds $v(y+a)$ by the same size estimates. Interchange the arguments for the other sum. This proves the inner triangle.

We claim the following outer triangle:
$$
     Z(P-\delta,P+s)=0\qquad
           (1\le\delta\le b,\quad \delta<s\le P-b-1).                 \tag{5}
$$
Put $y=P-\delta,\ x=P+s,\ q=v(y)=v(\delta)$. The second sum in (2) disappears. Indeed $l>0$ gives an extra factor of three after (4). At $l=0$ and $y+a\le P$ use
$$
               \binom{-(y+a)}{P+s}\equiv-\binom{\delta-a}s=0
                      \pmod3
$$
by expanding $(1+z)^{-(y+a)}=(1+z)^{\delta-a}/(1+z^P)$ in the field. For $y+a>P$ the weight suffices as above.

For the first sum write $X=x+l$. On the parity of $y$ we claim
$$
                v(B_l(d_y,j))\ge\min(q,v(X)).                          \tag{6}
$$
As in short-pole.md §4, work successively through $1\le r\le q$. It suffices to raise the precision from $r-1$ to $r$ for $3^r\mid X$. Only one $0\le l\le r$ can qualify, and larger shifts have the required weight. The bound
$$
               q+1\le3^q\le\delta\le b
$$
ensures $X<2P$ even for $l\le q+1$, including a shift beyond the available column range. For this $X>P$ we can choose a test **row** $Y<P$ with matching parity, $v(Y)=r$ and $v(f(Y,X))=-r$, by §1. Indeed the only case requiring $Y=P+3^r$ there has $X=P-3^r$. Apply (2) at row $Y$ and the original column $x$. The second sum is integral by (4). We may replace $d_Y$ by $d_y$ for integrality in the first sum, by §1 modulo $3^r$. Every term except the selected one is integral by induction or its shift weight. This proves (6).

Only $l\le q+1$ can matter at row $y$. Write $X=P+s'$ with $\delta<s'<P$. In (1) use $\binom{-y}X=-\binom{\delta}{s'}=0$ in the field if $q\le v(X)$, or interchange the arguments and use $\binom{-X}y=\binom{P-s'}y=0$ otherwise. Thus (6) kills every contribution, proving (5). The bound by $2P$ rather than $P+A$ is needed for the reflected order.

## 3. The zero square

Assume henceforth that $D_1$ is diagonal and constant on each parity. Let $H$ be the image of the retained low square in the low output space $E$, and $W=H^\perp$ its annihilator. The shifted input columns have definite parity since the digit numerator is $(1+X)^h$ and $h$ is even. Thus $D_1 H\subset H$. The low commutation equation and the symmetry of the paired Bockstein give
$$
                   ZH\subset\mathcal R\subset W,
$$
where $\mathcal R$ annihilates the Bockstein image. In detail, $N_j$ is a low kernel vector for each low input column $j$. The equation modulo $H$ gives $\partial N_j=0$ for the Bockstein $\partial$. The map $w\mapsto C_*U^t w$ identifies $W$ with the low kernel, and sends $Z U_j$ to $N_j$. The symmetry from singular.md §1 of the second-digit notes uses only even order, isotropy and the intersecting flags, including after deleting pairs. Hence $ZU_j$ annihilates the image of $\partial$.

By the reflected interpolation calculation, $W$ has coordinates $a_m$ for $0\le m<b$, with $\mathcal R$ represented by $\ker K_b$. The evaluation at $P-\delta$ for $1\le\delta<P$ is, up to a fixed unit, precisely
$$
        (-1)^{l-P}\left(\sum_{\substack{0\le m<b\\ m\equiv l\ (2)}}
                    a_m\binom lm+a_l\right),\qquad l=\delta-1,         \tag{7}
$$
where $a_l=0$ for $l\ge b$. Put $J=[P-b,P-1]$. This gives $E=H\oplus E_J$ by triangularity, and the inner triangle gives $Z_{J,J}=0$. Write $e_x=u_x+v_x$ with $u_x\in H$, $v_x\in E_J$. Then
$$
           Z_{J,x}=\lambda_x|_J,\qquad \lambda_x=Zu_x\in\mathcal R .
$$
In particular $Z_{J,x}=0$ implies $\lambda_x=0$, and any two such columns pair to zero by alternation and $Z_{J,J}=0$. This settles all $b$ for which $K_b$ is invertible, including powers of three and all $b$ at $P=9$ by nullity.md of the second-digit notes. Thus $t\ge3$ in every remaining case.

In the remaining cases define the following set of arguments:
$$
 \mathcal D=
 \begin{cases}
 [b+1,P-1]\cup[P+b+1,g], & b<A,\\
 [A,P-1]\cup[P+A,g], & b>A .
 \end{cases}
$$
For $b<A$ both triangles give $Z_{J,x}=0$ for $x\in\mathcal D$. For $b>A$ they give vanishing on the first $A-1$ tests $P-\delta$, $1\le\delta<A$, in $J$. These tests are injective on $\mathcal R$ by extension.md §1, which uses only (7), $K_b$ and $0<b-A<A/2$. Hence again $\lambda_x=0$ on these columns. In both cases $J\subset\mathcal D$ and
$$
                 Z_{\mathcal D,\mathcal D}=0,\qquad
                 Z_{\mathcal D,x}=\lambda_x|_{\mathcal D}
                                     \quad\text{for every }x.          \tag{8}
$$
In particular the test column $P+A$ belongs to the zero square even for $b<A$.

## 4. From the zero square to the last columns

Fix $x\notin\mathcal D$. We have $1\le x<A$ or $P\le x<P+A$. Write $x=x_0$ or $P+x_0$ accordingly. Consider rows $y=2A-\delta$, $1\le\delta<A$ with layer index $q=v(\delta)$ and $Q=3^q$. The column test of short-pole.md (1) holds as follows. On either parity of $y$ the entries are zero for $q=0$. If the entries of that parity are zero on all lower layers, those at layer $q\ge1$ have the form
$$
                  c\,\binom ds/d,\qquad d=\delta/Q,\quad
                  0\le s<A/Q.                                         \tag{9}
$$
Here $c,s$ are fixed on the given parity and layer. A nonzero value with $s>0$ comes from a single shift with
$$
                         Qs=x_0+l,\qquad 0\le l\le q+1<Q.              \tag{10}
$$

We check the transfer of the column test. The comparisons of short-pole.md §1 take place entirely in $[A,P-1]$, contained in $\mathcal D$. All positive multipliers have valuation at least the maximum of one and their shift minus one, since the first superdiagonal vanishes. In addition (4) holds without exception. Thus (3) there holds with $\sigma_{\mathrm{odd},q}=d_A$, $\sigma_{\mathrm{even},q}=d_{A+Q}$. For the row shifts follow extension.md §3. First treat $m_a=v(y+a)<k$ in increasing order as there, using the same test columns $A,A+3^{m_a},A+3^{m_a}+3^r$ when necessary. The shift to $2A$ disappears in these tests by (4) or opposite parity at $A$. Finally at the column $P+A$ use $v(f(2A,P+A))=-k$. Its diagonal has the required even precision by comparing against row $A+Q$ at $q>0$, using $\binom{2A-Q}A\ne0$ in the field. Hence the weight at a shift to $2A$ improves to $k+1$. These arguments require (8) on the listed tests and no upper bound on other available arguments.

This proves short-pole.md (5), also with common coefficients at the lower layers of each parity. The induction on column shifts in its §3 now uses only $x\in[1,A-1]\cup[P,P+A-1]$ and (1). In particular a candidate at level $r$ has $0\le l\le r+1<3^r$ and $3^r\mid x+l$. The only exceptional candidate not visible at a lower level has $x+l=P+A-3^r$ and vanishes at all higher levels by that proof. Thus the induction is unchanged, giving (9)–(10).

**Case $b<A$.** At $y=2A-\delta$ equation (7) has $l=A+\delta-1>b-1$. By (8), removing the sign and a fixed unit gives exactly the samples
$$
                 F(\delta)=\sum_{\substack{m<b\\m\equiv\delta\ (2)}}
                                      a_m\binom{\delta-1}m
$$
for the coordinates of $\lambda_x$. Each parity has a fixed sign. When (10) applies, $Q(s-1)<x_0$. Hence all rows $P-d$ with $1\le d\le\min(b,Q(s-1))$ are zero in this column, by the inner triangle at $x=x_0$ or (5) at $x=P+x_0$. By triangularity of (7), $a_m=0$ for all $m<b$ with $m<Q(s-1)$.

To apply dual.md also at small $b$, take the least power $A_0$ of three greater than $b$. Since the invertible cases were removed, $A_0\ge9$ and $A_0/3<b<A_0\le A$. Restrict (9) to $\delta<A_0$. If a coefficient has $s\ge A_0/Q$ it gives zero on this restriction. The proof of the separation proposition of dual.md uses the samples successively, so we record explicitly how the lower-layer hypothesis is passed between the two intervals. Induct on $q<\log_3 A_0$, starting with layer zero. Given vanishing on **all** lower layers with $\delta<A$, the argument of dual.md §§2–3 at the single current layer with $A_0$ gives $3^{q+1}\mid m+1$ on the remaining support, using (10) as above whenever the restricted samples are nonzero. This implies $F(\delta)=0$ throughout that layer even for $\delta\ge A_0$, by the lower digits of $\delta-1$ in (7). Indeed indices $m\equiv-1\bmod 3^{q+1}$ require all those digits to be two. This proves the induction. The final support is empty and $\lambda_x=0$.

**Case $b>A$.** Apply extension.md §4 to this same $x$. The radical identities there hold by (7) and $\ker K_b$. The rows in $[A,P-1]$ agree with $\lambda_x$ by (8). After layer zero only the positions $w_{\delta-1}$ with $3\mid\delta$ and $\delta\le b-A<A/2$ in that proof can survive. Its upper half tests eliminate each layer with $A/Q\ge9$. For $Q=A/3$ the only remaining odd position would force $x+l=Q$ or $x=P$ using the inner triangle and the single-shift test. At row $A$ the entry is zero and the positive row shifts disappear as there. The same odd coefficients, now tested against $f(A,Q)$ or $f(A,P)$, have excessive valuation for either contribution. These final comparisons use no larger argument than $P+A$ and the estimates already verified above. Hence $\lambda_x=0$ in this case too.

We have proved $Z_{J,x}=0$ for every $x$. Now $Z E_J=0$ by alternation and $Z u_x=\lambda_x=0$ on all columns, so $Z=0$ as asserted.

## 5. An embedded square for iterated reflection

We give a version that does not require the smaller matrix to be a transfer at the smaller order. Let $P=3^t=3A$, $t\ge1$, $1\le b<P/2$, and put
$$
                  g_0\in\{P+b-1,\,2P-b-1\}.
$$
Use the actual even central correction equations with $G\ge\max(g_0,P+A)$ low rows, numbered by arguments $1\le x\le G$ with ordinary index $G-x$. Let $Z_0$ be the restriction of $Z$ to $1\le x,y\le g_0$. Assume the actual $D_1$ is diagonal and constant on each parity. On the space of $g_0$ coordinates suppose there is a subspace $H$ whose annihilator has coordinates $a_0,\ldots,a_{b-1}$ with (7), and suppose $Z_0H$ belongs to the subspace of that annihilator given by $a\in\ker K_b$. Then $Z_0=0$.

For $P=3$ the complement $J$ has size one, so $Z_{J,J}=0$ by alternation. Since $K_1$ is invertible this already suffices by the direct sum in §3. For $P\ge9$, apply §§1–2 in the actual matrix with $g$ replaced by $G$ and the diagonal assertion restricted to $1\le u\le G$, $u<2P$. All comparison arguments remain available, even if $P+A>g_0$. The shift-one bound now follows from the assumed vanishing of the whole first superdiagonal. For $y<P$ the ordinary index is at least $G-P+1\ge A+1>t$. The tests and integrality estimates in §§1–2 use only $u<2P$ for diagonal comparisons and $x\le g_0\le 2P-b-1$ for (5). Thus the inner triangle and the restriction of (5) to $P+s\le g_0$ hold on the smaller square.

Apply §3 to $Z_0$ with $\mathcal D$ truncated at $g_0$. The hypotheses on $H$ give exactly the required inputs, and this settles $P=9$. For $t\ge3$ the tests in §4 apply without change if $P+A\le g_0$. If $P+A>g_0$, then $g_0=P+b-1$ and $b\le A$. Only $b<A$ needs further consideration. Here (4) already makes the shift to $2A$ invisible on the smaller square. Indeed $3^k f(2A,x)\equiv0\bmod3$ for all $1\le x<P+A$, since (1) allows only $x=A,P$ there and both are odd. A simultaneous positive column shift has the extra factor $3^l$, even when the shifted argument exceeds $g_0$. All other tests in §4 for $b<A$ use only rows and columns in the smaller square, with the original multipliers and exterior terms. This proves the embedded assertion.

## 6. Arithmetic checks

Run `python -B check_reflected_poles.py` to reproduce [the table](check_reflected_poles.txt). The [check](check_reflected_poles.py) tests every diagonal comparison for $2\le t\le9$, including shifted outer arguments below $2P$, by factorial valuations. It checks the inner and outer triangle binomial estimates at matching parity exhaustively through $t=6$ and by second-argument sampling thereafter. It separately performs direct elimination on the full parity samples for $1\le b\le A/3$, $A=9,27,81,243$, including the single-binomial tests under the support bound.
