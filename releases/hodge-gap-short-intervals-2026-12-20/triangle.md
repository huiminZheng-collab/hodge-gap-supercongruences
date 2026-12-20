# A vanishing triangle from integrality alone

Use the paired central reduction at three in even retained order
$$
 h=2P+2b,\quad P=3^t,\quad t\ge3,\quad P/9<b<P/2,\qquad
 g=P+b-1,\quad A=P/3.
$$
Delete all residue pairs $(0,1)$ as in the preceding projection notes. For the low indices use arguments $x=g-i$, $y=g-j$, running from $1$ to $g$, and write $Z(x,y)=Z_{ij}$. We refer to the earlier second-digit package, especially general-pole.md §§1–2 and single-entry.md §2. Assume a denominator and use its matrices. No parity condition on the diagonal is assumed.

**Proposition.** If $1\le x,y<P$ and $x+y>P$, then $Z(x,y)=0$, with at most the following exceptions when $b\le A$:
$$
                  \{x,y\}=\{2A,2A-a\},\qquad 1\le a\le t.
$$
In particular $Z$ vanishes on the entire square $P-b\le x,y<P$.

## 1. Entry bounds and preparation

Write $v=v_3$ and $f(x,y)=F^\circ_{g-x,g-y}$ as in the preceding pole argument. Thus $f$ is symmetric, zero at opposite parities, with
$$
 v(f(x,y))\ge-\min(v(x),v(y)).
$$
When the parities agree and $q=v(x)$, that argument's (5) gives
$$
             3^q f(x,y)\equiv
             -(-1)^{g+y}\frac{2\cdot3^q}{x}\binom{-x}y \pmod3.          \tag{1}
$$
All binomials are reduced after evaluation. For $0<x\le P$ and $0<y<P$ the binomial reduces to $\binom{P-x}y$. For $y=P+s$ with $0\le s<P$ it reduces to $-\binom{P-x}s$, by $(1+z)^{-x}=(1+z)^{P-x}/(1+z^P)$.

Write $d_x=L_{ii}$ for $i=g-x$. For $1\le x<P$ the one-sided formula (3) of the preceding pole argument gives
$$
 Z(x,y)\equiv\sum_{l\ge0}B_l(d_x,j) f(x,y+l)
       +\sum_{a>0,l\ge0}\Lambda_{x,a}\,3^l P_l f(x+a,y+l)
                                      \pmod{3\mathbf Z_3}.             \tag{2}
$$
The right side is integral. With $P_l$ the original Laurent coefficients and $Q_r$ those of their reciprocal,
$$
 \begin{aligned}
 B_l(d_x,j)&=3^lP_l(d_x-d_y)-\sum_{u=1}^l3^{l-u}P_{l-u} L_{j-u,j},\\
 \Lambda_{x,a}&=\sum_{\substack{r,m\ge0\\r\le i,\ r+m\le a}}
     3^{r+m}Q_rP_m L_{i-a+m,i-r}.
 \end{aligned}
$$
Missing exterior multipliers are zero. Indeed the row operation with weights $3^r Q_r$ uses only low rows $i-r\ge0$. The convolution remainder has shift $s>i\ge b>t$, whence $x+s<P+s<3^s$, so the omitted terms vanish after reduction.

In a low input column $u$, the reduced entry $N_{u-1,u}$ can be nonzero only for $g-u\equiv1\bmod3$. In fact it would be the leading coefficient of a low kernel vector, hence $u-1\equiv P-2b\equiv g+1\bmod3$ by the earlier low kernel formula. Thus for $a,l>0$
$$
 \begin{aligned}
 v(\Lambda_{x,a})&\ge a-1,\qquad v(B_l(d_x,j))\ge l-1,\\
 v(\Lambda_{x,1})&\ge1\quad(x\not\equiv1\bmod3),\qquad
 v(B_1(d_x,j))\ge1\quad(y\not\equiv1\bmod3).
 \end{aligned}                                                       \tag{3}
$$
Here we used the distance weights of the central reduction, including the stronger exterior bound. For $x,y<P$ apply the same operations on both sides, obtaining
$$
 Z(x,y)\equiv (d_x-d_y)f(x,y)+
 \sum_{a>0}\Lambda_{x,a}f(x+a,y)-
 \sum_{a>0}\Lambda_{y,a}f(x,y+a)\pmod{3\mathbf Z_3}.                    \tag{4}
$$
In both sums the remaining convolution shifts beyond the opposite input index disappear by the same estimate as in (2). All series converge by the linear increase in the shift weights and logarithmic growth of the pole bounds.

## 2. Diagonal precision from integrality

For $1\le q\le t-1$ with $Q=3^q<b$, put $H=P/Q$. Among arguments divisible by $Q$, the diagonal values $d_x$ are constant modulo $Q$ on each parity.

To see this, compare a positive multiple $u$ of $Q$ to a test argument $Y$ of valuation $q$ chosen from
$$
                Q,\quad 2Q,\quad Q+3^m\ (q<m\le t).
$$
Each test argument satisfies $v(Y+l)<l$ for $l>0$. For $l<Q$ use $v(l)$. For $l\ge Q$ the first two cases follow from $Y+l\le3l<3^l$. In the third case use $v(Q+l)$ if $Q+l<3^m$, and otherwise $Y+l\le4l<3^l$.

Suppose at least one of $Y,u$ is below $P$. If $u<P$, use (2) with $x=u,\ y=Y$. Every term other than the diagonal product is integral. Indeed each positive column shift uses $v(Y+l)<l$ and (3). For $l=0$ the positive row shifts $a<Q$ have $v(x+a)=v(a)\le a-1$, and those with $a\ge Q$ have $a-1\ge q$. If $Y<P$ one can instead use $x=Y,\ y=u$. Then all terms with $l>0$ in the first sum are integral by $v(u+l)=v(l)$ for $l<Q$, and the row bound $v(Y)=q$ otherwise. In the second sum $v(Y+a)<a$ suffices. Therefore $d_u\equiv d_Y\bmod Q$ whenever $f(u,Y)$ has valuation $-q$.

Put $u=Qw$. Every odd $w$ connects to $Q$ by $\binom{-Q}u=(-1)^w$ in the field, using (1). Every even $w\not\equiv2\bmod3$ connects to $2Q$ by $\binom{-2Q}u=(-1)^w(w+1)$. For an even $w\equiv2\bmod3$ choose $Y=Q(1+3^j)$ with $1\le j\le t-q$ so that the digit of $-w$ at $j$ is nonzero. Indeed $H-(w\bmod H)$ is positive with units digit one. If it exceeds one, choose a nonzero higher digit below the $H$ place. Otherwise $w=H-1$ since $w<3H/2$ and $H\ge3$, and the digit at $H$ of $-w$ is two. These choices give $Y\le P+Q\le g$ with at least one of $Y,u$ below $P$. Then $\binom{-u}Y\ne0$ by digitwise expansion, and $Y/Q\equiv1\bmod3$ is even, so $Y$ already connects to $2Q$. This proves the assertion.

## 3. Positive shifts

For $x=P-\delta$, $1\le\delta<P$, consider positive shifts $a$ with
$$
                   m_a=v(x+a)\ge\max(1,a-1).
$$
These are the only shifts at which the multiplier estimate (3) can fail to give strict divisibility, apart from $a=1$, $x\equiv1\bmod3$ with $m_a=0$. In the latter case $x+1<P$, and (1) gives $f(x+1,y)\equiv0\bmod3$ whenever $y<P$ and $x+y>P$.

The indicated shifts satisfy
$$
         a\le\delta,\qquad a\le m_a+1\le t+1,\qquad m_a>v(x).
$$
Indeed $a\ge t+2$ is impossible by $P+a<3^{a-1}$. For $a>\delta$, $a-\delta$ is positive below $P$ and has valuation below $a-1$. For $v(x)=q\ge1$, shifts $0<a<3^q$ are excluded by $v(x+a)=v(a)$, so $m_a\ge3^q-1>q$. In fact $v(x)\le t-2$ for every indicated shift since $3^{t-1}>t+1$. The $m_a$ are distinct. If $a'\ne a$ with $m_{a'}\ge m_a$, then $a'\equiv a\bmod3^{m_a}$ and $a\le m_a+1<3^{m_a}$, whence $a'\ge a+3^{m_a}$.

We claim
$$
                      v(\Lambda_{x,a})\ge m_a                         \tag{5}
$$
except when $b\le A$ and $x+a=2A$, in which case the bound is $m_a-1$. To prove this, process the shifts in increasing order of $m=m_a$. For $x+a=P$ use $Y=P$ in the column of (2). Then $f(x+a,Y)$ has valuation $-t$ by (1). When $x+a<P$, choose $Y$ by the comparisons of §2 with $u=x+a$, $Q=3^m$. We require matching parity and a pole of order $m$, which the same choices supply even if $Q\ge b$ unless $u=P-Q$ with $P+Q>g$. This last case is exactly $Q=A,\ u=2A,\ b\le A$. Use $Y=2A/3$ there. Its valuation is $t-2=m-1$, and $f(2A,2A/3)$ has valuation $-(m-1)$ by (1) with the arguments exchanged. Indeed $\binom{P-2A/3}{2A}$ is a unit by the digits of $7$ and $6$ in base three.

All these tests satisfy $v(Y+l)<l$ for $l>0$ including $Y=P$. Therefore the terms with positive column shift in (2) are integral. Since $v(x)\le t-2$, $v(Y)\ge v(x)$ and $3^{t-2}<b$, §2 makes the diagonal product integral whenever the parities agree. Earlier shifts are integral by (5), and later shifts have multiplier valuation at least $a'-1\ge m$. The one exceptional case has $m=t-1$, so cannot occur before another shift, by $a'\ge a+3^{m}$. The term at $a=1,\ x\equiv1\bmod3$ is always integral. Integrality of the entire right side now proves (5) with the stated exception.

## 4. The triangle

Take $x,y<P$ with $x+y>P$, distinct by alternation. If $q=\min(v(x),v(y))>0$ then $q\le t-2$. Indeed distinct positive multiples of $A$ below $P$ cannot have sum exceeding $P$. Thus when the parities agree, §2 gives $v(d_x-d_y)\ge q$. Formula (1) with the argument of smaller valuation first gives $v(f(x,y))>-q$ since $x+y>P$. This also handles $q=0$. The diagonal product in (4) therefore vanishes on reduction.

Each shift in (5) without exception contributes zero by $x+a\le P$ and $x+a+y>P$, again by (1). For the exception $x+a=2A$ we have $y>A$. If $A\nmid y$, the addition of $2A-1$ and $y$ has at least two ternary carries. The nonzero part of $y$ below the $A$ place produces a carry into that place, which then gives a further carry since the digit of $2A-1$ there is one and that of $y$ is positive. Thus $\binom{2A-1+y}y$ is divisible by nine by the factorial valuation formula. The integral-index logarithmic congruence before (1), namely
$$
       f(2A,y)\equiv -(-1)^g\,\frac{2}{2A}
                       \binom{2A-1+y}y\pmod{3\mathbf Z_3}
$$
at equal parities, gives valuation strictly greater than $-(t-2)$. So even this shift contributes zero unless $y=2A$. The same reasoning for the other sum in (4) proves the proposition.
