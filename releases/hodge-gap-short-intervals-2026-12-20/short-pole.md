# Column tests on the short interval at three

Use [the vanishing triangle](triangle.md), with
$$
      P=3A,\quad A=3^k,\quad k\ge2,\quad A/3<b<A,
                  \qquad g=P+b-1.
$$
We use its argument coordinates $Z(y,x)$, where the original low indices are $i=g-y$, $j=g-x$. Assume the following additional facts.
* The low diagonal $d_y$ is constant modulo three on each parity, and the low first superdiagonal of $N$ vanishes.
* $Z$ vanishes on the square of arguments $D=\{b+1,\ldots,P-1\}$.

For $0\le q<k$ put $\mathcal Y_q=\{2A-\delta:1\le\delta<A,\ v_3(\delta)=q\}$. These rows belong to $D$.

**Proposition.** Fix $1\le x\le b$ or $P\le x\le P+b-1$ and a parity $\pi$ of $y$. Suppose $Z(y,x)=0$ on all rows of this parity in $\mathcal Y_r$ for $r<q$. On $\mathcal Y_q$ of the same parity the entries are zero for $q=0$. For $1\le q<k$, there exist $c\in\mathbf F_3$ and $0\le s<A/3^q$, independent of the row, such that
$$
          Z(2A-\delta,x)=c\,\frac{\binom{\delta/3^q}s}{\delta/3^q}.
                                                                        \tag{1}
$$

## 1. Diagonal comparisons

We use (2) of the triangle proof with row argument $y$ and column argument $x$. The first superdiagonal condition gives
$$
        v(\Lambda_{y,a})\ge\max(1,a-1),\qquad
        v(B_l(d_y,j))\ge\max(1,l-1)\qquad(a,l>0).
$$
For row shifts that can matter we require $m_a=v(y+a)\ge\max(1,a-1)$. Such shifts have $a\le\delta$. Indeed if $a>\delta$, use $a\le t+1=k+2<A$ from the triangle proof and $v(a-\delta)<\max(1,a-1)$. Thus $m_a\le k$ and $m_a>q$ on $\mathcal Y_q$. The weak bounds of that proof give
$$
       v(\Lambda_{y,a})\ge m_a
       \quad\text{except at }y+a=2A,\quad
       v(\Lambda_{y,a})\ge k-1\ \text{there}.                           \tag{2}
$$

For a row in $\mathcal Y_q$ and a test column $X$ divisible by $Q=3^q$, all positive column shifts in the first sum of the one-sided equation disappear on reduction. Indeed for $q=0$ this follows from the bound just given. For $q>0$ use $v(X+l)=v(l)$ for $1\le l\le q+1<Q$, and the row bound $q$ on the pole order for larger $l$. In the second sum the positive column shifts disappear by (2), with special care only for $y+a=2A,\ l=1$. The test columns we use for $q>0$ are all multiples of three, so $X+1$ is a unit. For $q=0$ we will only use columns divisible by three in these comparisons as well.

For odd parity set $\sigma_{\mathrm{odd},q}=d_A$, and for even parity set $\sigma_{\mathrm{even},q}=d_{A+Q}$. We claim
$$
             d_y\equiv\sigma_{\pi,q}\pmod{3^{q+1}}
             \quad(y\in\mathcal Y_q,\ y\equiv\pi\bmod2).                \tag{3}
$$
At $q=0$ this is assumed. For $q>0$, use the following columns $X$ of matching parity:
$$
 \begin{array}{c|c}
  \delta\text{ even} & A+Q\\
  \delta=Q & A\\
  \delta\text{ odd},\ \delta>Q & A+Q+3^r
 \end{array}                                                           \tag{4}
$$
In the last case $r>q$ is a position with a nonzero ternary digit of $\delta$. It exists because the only other possibility besides $Q$ with no higher digit would be $2Q$, which is even. All columns belong to $D$. In every case the digits of $P-y=A+\delta$ dominate those of $X$, so $v(f(y,X))=-q$. When $X$ has valuation $q$, the positive row shifts have zero contribution by (2) and $m_a>q$. To justify this also for $m_a=k$ when $q=k-1$, the only possible shift to $2A$ is $a=\delta\ge3^{k-1}$, giving $v(\Lambda_{y,a})\ge3^{k-1}-1>k-1$. For $\delta=Q$ the only possible shift is $a=Q$, and $f(2A,A)=0$ by parity. Therefore $Z(y,X)=0$ yields $d_y\equiv d_X\bmod3^{q+1}$.

In the last case of (4), compare $X$ to $A$ using $X$ as row. In fact, for both $X=A+Q$ and $X=A+Q+3^r$ with $q>0$, no positive row shift can matter. For $a<Q$ use $v(X+a)=v(a)$. For $Q\le a\le k+2$, the lower part of $X+a$ is below $A$ since $Q+3^r\le4A/9$ in the two-digit case and $Q\le A/3$ in the other. In the one-digit case, or if $Q+a<3^r$, use $Q+a\le2a<3^{a-1}$. Otherwise $Q+a+3^r\le4a<3^{a-1}$ since $a\ge4$ in that case. For odd $X$ in the last case of (4), $P-X$ has digit one at $A$, so $v(f(X,A))=-q$, proving $d_X\equiv d_A\bmod3^{q+1}$. This proves (3).

Also, $A+3^m$ for $q\le m<k$ has diagonal congruent to $d_{A+Q}$ modulo $3^{q+1}$. For $q>0$ take row $A+Q$ and column $A+3^m$. The row has no positive shift as just proved. The digits of $P-(A+Q)=A+(A-Q)$ support that column. For $q=0$ use the assumed parity diagonal. Consequently the $\sigma_{\pi,q}$ agree with those at every lower level $r$ modulo $3^{r+1}$. For the odd columns in (4) used at a higher level, the comparison to $A$ just shown also gives agreement with $\sigma_{\mathrm{odd},q}$ to this precision.

## 2. Removing the positive row shifts

First take $X=2A$. Here $P-y=A+\delta<2A$, so (1) of the triangle proof gives $v(f(y,X))>-q$. For matching parity $d_y-d_X$ is divisible by $3^q$ by §2 of that proof, since $3^q\le A/3<b$. Thus the diagonal product disappears. For each $y+a<2A$ with $m_a\ge\max(1,a-1)$ the same digit mismatch and (2) kill the shifted term. Since $Z(y,2A)=0$ we obtain
$$
                            v(\Lambda_{y,\delta})\ge k.
$$
Indeed $v(f(2A,2A))=1-k$ since adding $2A-1$ to $2A$ produces exactly one carry, using the integral-index formula of the triangle proof. This shift now disappears for every column. At $x\le g$ the scaled entry $3^k f(2A,x)$ vanishes modulo three since the only positive arguments below $P+A$ permitted by the binomial in (1) of that proof are $A$ and $P$, both odd. For every $l>0$ the extra multiplier $3^l$ suffices even for exterior columns.

For the remaining possible shifts $a$, with $m=m_a<k$, use (4) at $y+a$ with $q,\delta$ replaced by $m,\delta-a$. We prove $v(\Lambda_{y,a})\ge m+1$ in increasing order of $m$ as in the triangle proof. The unshifted product vanishes by parity or by (3) and compatibility of the diagonal comparisons at the higher level. Earlier shifts are already removed, and later ones have multiplier valuation exceeding $m$ by distinctness and separation as in the triangle proof. If the column chosen is $A$, then $\delta-a=3^m$, and a later shift of at least $a+3^m$ can only lead to $2A$, already treated. Otherwise the column has valuation $m$ and the later terms disappear. The remaining entry has valuation $-m$ by construction, so $Z(y,X)=0$ gives the required improvement. This removes those terms for arbitrary columns as well.

Consequently, on $\mathcal Y_q$ with parity $\pi$ we have
$$
        Z(y,x)\equiv\sum_{l\ge0} B_l(\sigma_{\pi,q},j)\,f(y,x+l)
                       \pmod{3\mathbf Z_3}.                            \tag{5}
$$
Here $j=g-x$. The same formula with the **same** multipliers holds for lower levels of the same parity by compatibility in §1.

## 3. Matching the lower levels

Put $B_l=B_l(\sigma_{\pi,q},j)$ and $X=x+l$. Only $X$ of parity $\pi$ can contribute. For these indices $v(B_l)\ge1$, including $l=0$ by the parity hypothesis. This proves the proposition when $q=0$.

For $q\ge1$ work through $1\le r\le q$. At the start of step $r$ all shifts with $v(X)\ge r$ have $v(B_l)\ge r$. All shifts with $v(X)<r$ have zero contribution at every level from $r$ through $q$. This holds at $r=1$. At step $r$, a possible contribution has
$$
                     0\le l\le r+1,\qquad 3^r\mid X.                   \tag{6}
$$
There is at most one such $l$ since $r+1<3^r$. We have $X=s'$ or $P+s'$, where $0\le s'\le A$. Indeed the original column is below $A$ or in $[P,P+A)$ and adding less than $3^r$ cannot cross the next multiple of $A$ to a larger multiple of $3^r$.

For $r<q$ we show that the possible term in (6) has $v(B_l)>r$ or already vanishes at every higher level. Write $R=3^r$, $D'=A/R$ and $u=s'/R$. For $y=2A-Rd$ the test of (1) in the triangle proof at $X$ reduces, up to sign, to $\binom{A+Rd}{s'}$. For $s'=A$ the binomial is one, so any unit $1\le d<D'$ of the required parity suffices. Otherwise it equals $\binom du$.

For even $X$, choose $d=D'-1$ so all digits are two. For odd $X$ we need an odd unit $d$ that dominates $u$ digit by digit. For odd $u$ take $u$ if a unit or $u+2$ otherwise. For even $u$ with last digit zero or one take $u+1$. For even $u$ with last digit two, increase a higher digit below two by one, when possible. Each such choice is odd, is a unit, and stays below $D'$. In all these cases $v(f(y,X))=-r$ and the assumed vanishing at level $r$ forces $v(B_l)>r$ by (5).

The only uncovered case is odd $X$ and $u=D'-1$, so $X=P+A-R$ and $v(X)=r$. At a higher level $y=2A-\delta'$ with $3R\mid\delta'$, interchange the arguments of the test. Now $\binom{-X}y=\binom{2A+R}y$ in the field since $y<P$. This is zero since $y=A+(A-\delta')$ and $A-\delta'\ge3R$. Therefore $v(f(y,X))>-r$, and $v(B_l)\ge r$ removes the term at every higher level. This proves the step assertion, since longer shifts already have $v(B_l)\ge r+1$.

At $r=q$ only (6) can contribute. If it occurs, (1) of the triangle proof gives a row-independent scalar times $\binom ds/d$ with $d=\delta/3^q$ and $s=s'/3^q$ if $s'<A$. This uses $y/3^q\equiv-d\bmod3$. When $s'=A$ use $s=0$ instead. This proves (1).

## 4. A zero region against the outer columns

**Lemma.** For $0<\delta<s<b$ one has $Z(P-\delta,P+s)=0$. In fact this conclusion needs only the hypotheses of the triangle proof with $A/3<b<A$.

Put $y=P-\delta,\ x=P+s,\ j=g-x,\ q=v(y)<k$. In the second sum of (2) of the triangle proof, each positive row shift satisfies $v(\Lambda_{y,a})\ge v(y+a)$ by that proof, including the case of zero valuation. The possible exception at $2A$ cannot occur since $y>2A$. Thus all terms with $l>0$ there vanish on reduction. For $y+a\le P$ the binomial $\binom{-(y+a)}{P+s}$ reduces to $-\binom{\delta-a}s=0$, so the term with $l=0$ also vanishes. For $y+a>P$, we have $a>\delta$. If $2\le a\le t+1$, $v(y+a)=v(a-\delta)<a-1$, and larger shifts disappear by the size bound. This leaves only the first sum.

Write $B_l=B_l(d_y,j)$ and $X=x+l$. For $X$ of the parity of $y$ we claim
$$
                       v(B_l)\ge\min(q,v(X)).                           \tag{7}
$$
To prove this weak precision, proceed through $1\le r\le q$. It suffices to upgrade the terms with $v(X)\ge r$ from $r-1$ to $r$. Those with $l>r$ already have this precision. At most one $0\le l\le r$ has $R=3^r$ dividing $X$. If there is such a shift of the required parity, then $X=P+s'$ with $0<s'\le A$ by $l<R$. Choose a row argument $Y<P$ of valuation $r$ and the same parity as $X$ with $v(f(Y,X))=-r$. This is the test of §2 of the triangle proof, valid also when $X$ extends beyond $g$. Indeed for odd $X/R$ use $R$, for even $X/R\not\equiv2\bmod3$ use $2R$, and otherwise choose $R+3^m<P$ using a nonzero higher digit of $(P-s')/R$ as in that proof. Such a digit exists since $(P-s')/R\ge2A/R$.

The entire one-sided equation on this row and the original column $x$ is integral. All positive row shifts give integral terms by the weak bounds of §3 of the triangle proof. In its exceptional case $Y+a=2A$ the possible loss of one digit is harmless. For $l=0$, $3^k f(2A,x)$ vanishes modulo three since $\binom A s=0$ for $0<s<A$, and for $l>0$ there is an extra factor of three. In the first sum we can replace $d_Y$ by $d_y$ for integrality, by §2 of the triangle proof to precision $3^r$. Every term except the selected one is integral by induction or by its shift weight. This proves (7).

Finally only $l\le q+1$ could matter by the row bound, so $X=P+s'$ with $\delta<s'<P$. When $v(X)\ge q$ the binomial at $y$ reduces to $-\binom{\delta}{s'}=0$. When $v(X)<q$ interchange the arguments, giving $\binom{-X}y=\binom{P-s'}y=0$ in the field since $y=P-\delta$. Hence $v(f(y,X))>-\min(q,v(X))$ and (7) proves the lemma.


## 5. Arithmetic checks

Run `python -B check_triangle.py` to reproduce [the table](check_triangle.txt). The [check](check_triangle.py) computes valuations using factorials. For $2\le k\le8$ it tests all diagonal comparisons over the maximal interval of the triangle proof, its exceptional shifts, the selected columns for (3) and the matching of lower levels, including the argument $P+A-3^r$. These tests check numerical identities used in the proofs, which do not depend on the program.
