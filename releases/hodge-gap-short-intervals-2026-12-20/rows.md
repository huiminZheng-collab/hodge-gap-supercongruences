# The boundary columns at nine times a ternary power

Use the notation of the previous second-digit package, especially (2)–(6) of general-pole.md. Let
$$
 \eta=3^k,\qquad k\ge2,\qquad P=9\eta,\quad 1\le b\le\eta,\quad
 g=P+b-1,\quad n=P-2b,\quad I=\{b,\ldots,n-1\}.
$$
Write $x_j=g-j$. The middle interval consists of $3b\le x_j\le P-1$. Assume the central correction equation with any number of exterior indices. Assume $N_j=0$ for $j\le n$, the first superdiagonal of the low block of $N$ is zero, and $L_{ii}$ modulo three depends only on the parity of $i$. Here $L$ is the shifted triangular block in general-pole.md. Assume $Z_{I,I}=0$.

For $0\le q<k$ take the rows
$$
 \mathcal I_q=\{\,i=g-y:\ y=M\eta-\delta,\quad
  M\in\{4,5\},\quad 0<\delta<\eta,\quad v_3(\delta)=q\,\}.
$$
They belong to $I$ and have $v_3(y)=q$. At each $\delta$ there is exactly one row for each parity of $y$.

**Proposition.** Fix a column $0\le j<g$ with
$$
                1\le x_j<\eta\qquad\text{or}\qquad P\le x_j\le P+b-1.
$$
Fix the parity $\pi$ of $y$ and assume $Z_{ij}=0$ in this column for all rows of that parity in $\mathcal I_r$ with $r<q$. At $q=0$ the entries in question vanish. At $1\le q<k$ put $d=\delta/3^q$. In all rows of this parity in $\mathcal I_q$, the entry $Z_{ij}$ is of one of the following forms over $\mathbf F_3$:
$$
                c\,\binom ds/d\qquad(0\le s<\eta/3^q),
          \qquad\text{or}\qquad c\,(9-M)/d .                           \tag{1}
$$
The choice of form and the parameters $c,s$ are fixed across the indicated rows. In particular $c=0$ is allowed.

## 1. Calibration at the shorter length

Apply the one-sided inversion of general-pole.md §1 to $i\in\mathcal I_q$. In the notation of that note this gives
$$
 Z_{ij}\equiv
    \sum_{l\ge0}B_l(L_{ii},j)F^\circ_{i,j-l}
       +\sum_{a>0,\ l\ge0}\Lambda_{ia}3^lP_l F^\circ_{i-a,j-l}
                       \pmod{3\mathbf Z_3}.                             \tag{2}
$$
Indeed $i\ge4\eta$ and $s>i$ implies $y+s<P+s<3^s$. This is the only size estimate needed to cancel the row convolution through shift $i$. In particular $v_3(\Lambda_{ia})\ge a$ for $a>0$,
$$
 B_0(\sigma,j)=\sigma-L_{jj},\qquad
 B_l(\sigma,j)=3^lP_l(\sigma-L_{jj})-\sum_{h=1}^l3^{l-h}P_{l-h}L_{j-h,j},
$$
and $v_3(B_l)\ge\max(1,l-1)$ for $l>0$, improved to $l$ if $j\in I$. For $j-h$ outside the original extended set, put $L_{j-h,j}=0$.

Recall the pole test of general-pole.md (5). At arguments $Y,X>0$ the entry $F^\circ_{g-Y,g-X}$ is zero for different parities, and otherwise has valuation at least $-\min(v_3(Y),v_3(X))$. At $m=v_3(Y)$ and equal parity,
$$
 3^m F^\circ_{g-Y,g-X}\equiv
      -(-1)^{g+X}\frac{2\cdot3^m}{Y}\binom{-Y}X\pmod 3.                \tag{3}
$$
For $Y\le P$ and $X<P$ the binomial reduces to $\binom{P-Y}X$, which is nonzero exactly when each ternary digit of $X$ is bounded by the corresponding digit of $P-Y$.

In the second sum of (2) the possible positive row shifts satisfy
$$
       m_a=v_3(y+a)\ge a,\qquad 3^q\le a\le m_a\le k,\qquad a\le\delta .
                                                                         \tag{4}
$$
For $a<3^q$ use $v_3(y+a)=v_3(a)<a$. For $a\ge k+2$ we have $3^a>y+a$, first at $k+2$ and then by induction. For $a\le k+1$ we have $3\eta<y+a<6\eta$, so $m_a\le k$. If $a>\delta$ then $v_3(y+a)=v_3(a-\delta)<a$ in this range.

Use the following middle column arguments.
$$
 \begin{array}{c|cc}
    &\pi\text{ even}&\pi\text{ odd}\\ \hline
  X_m^\pi,\ 0\le m<k & 3\eta+3^m &4\eta+3^m\\
  X_k^\pi            &4\eta &3\eta
 \end{array}                                                           \tag{5}
$$
At $X_k^{\rm odd}$ the valuation is $k+1$. In every other case it is $m$. For every such argument $X$ we have $v_3(X+l)<l$ for $1\le l\le k$. Indeed $l<\eta$, and for $m<k$ we have $3^m+l<\eta$. If $l<3^m$ use $v_3(l)<l$ and otherwise use $3^m+l\le2l<3^l$. Thus all positive column shifts in (2) vanish modulo three at these columns. For $l>k$ this follows from $q<k$ and (4).

For a row of parity $\pi$ take $x_j=X_q^\pi$. Every term at a positive row shift vanishes since $a\ge3^q>q=v_3(x_j)$ on (4). The pole test (3) attains valuation $-q$, since
$$
                  P-y=(9-M)\eta+\delta
$$
and both $9-M=5,4$ dominate $3,4$ digit by digit. Using $Z_{I,I}=0$ therefore gives
$$
 L_{ii}\equiv \sigma_{\pi,q}
       :=L_{g-X_q^\pi,g-X_q^\pi}\pmod{3^{q+1}}.                        \tag{6}
$$
For any $0\le r<k$ the row of given parity with
$$
             \delta=\eta-3^r,\qquad y'=(M-1)\eta+3^r                   \tag{7}
$$
has no shift (4), by the estimate following (5). Its digits in $P-y'$ dominate each $X_m^\pi$ of its parity for $m\ge r$ through $k$. Indeed the part below $\eta$ is $\eta-3^r$, and the upper part is $5$ or $4$. Thus
$$
        L_{g-X_m^\pi,g-X_m^\pi}\equiv\sigma_{\pi,r}
                         \pmod{3^{r+1}}\qquad(r\le m\le k).             \tag{8}
$$

## 2. Exceptional shifts

For each shift in (4) we claim
$$
                    \Lambda_{ia}\in3^{m_a+1}\mathbf Z_3 .               \tag{9}
$$
Process them in order of increasing $m_a$. For a different such shift $a'$ with $m_{a'}\ge m_a$ one has $a'\equiv a\bmod 3^{m_a}$ and $a\le m_a<3^{m_a}$. It follows that $a'\ge a+3^{m_a}>m_a$ and equal valuations are impossible.

Use the column $x_j=X_{m_a}^{\pi'}$ for $\pi'$ the parity of $y+a$. The unshifted term in (2) vanishes modulo three by (6) and (8) when $\pi'=\pi$, and by parity otherwise. Earlier exceptional shifts vanish after multiplication by their coefficients by induction. Later ones have coefficient valuation strictly greater than $m_a$, hence vanish by the column bound. In the exceptional case $X_k^{\rm odd}=3\eta$ with valuation $k+1$ there are no later shifts.

The chosen entry at shift $a$ has valuation exactly $-m_a$. In fact $P-y-a=(9-M)\eta+\delta-a$ with $0\le\delta-a<\eta$. When $m_a<k$ the digit in position $m_a$ of $\delta-a$ is nonzero. When $m_a=k$ the high part alone suffices at both choices in (5). This proves (9) from (2) and $Z_{I,I}=0$. It removes the second sum of (2) for every column. These estimates through (9) use no induction on the boundary columns.

## 3. Column induction

Take $j$ as in the proposition and $x=x_j$. Fix $\pi,q$ and put $B_l=B_l(\sigma_{\pi,q},j)$. By (6), (8) and (9), for all rows of parity $\pi$ at levels $0\le r\le q$ we have
$$
                  Z_{ij}\equiv\sum_{l\ge0}B_l F^\circ_{i,j-l}
                                 \pmod{3\mathbf Z_3}.                   \tag{10}
$$
The same coefficients apply at every such level, since changing the diagonal by a multiple of $3^{r+1}$ does not affect (10) on a row of level $r$. Retain only $l$ with $x+l$ of parity $\pi$. For these shifts $B_0$ when present is divisible by three by the parity hypothesis, and every $B_l$ for $l>0$ is divisible by three by its weight. This proves the assertion at $q=0$.

At step $1\le r\le q$ all shifts with $v_3(x+l)<r$ have $v_3(B_l)>v_3(x+l)$, and the others have $v_3(B_l)\ge r$. This holds at $r=1$. At level $r$ a contribution requires
$$
                      l\le r+1,\qquad 3^r\mid x+l.
$$
There is at most one such shift because $r+1<3^r$. Write $X=x+l$ for its argument. It belongs to $[1,\eta]$ or $[P,P+\eta]$ since the upper endpoints are multiples of $3^r$ and $l<3^r$. For $r<q$ use the row of the given parity in (7), on which the fixed column vanishes by hypothesis. At this argument (3) attains valuation $-r$. For $X<\eta$, the digits of $\eta-3^r$ dominate those of $X$. For $X=\eta$, the digit of $9-M$ at the units place is nonzero. For $X=P+u$ with $0\le u\le\eta$ the binomial in (3) is $-\binom{P-y'}u$ by expanding $(1+z)^{-y'}=(1+z)^{P-y'}/(1+z^P)$, so the same digit tests apply. Thus $v_3(B_l)\ge r+1$ at the possible shift. Longer shifts have this bound already. This proves the step assertion for $r+1$.

At $r=q$ use the unique possible shift in (10). If absent the result is zero. Otherwise $y/3^q\equiv-d\bmod3$. Write $u=X$ or $u=X-P$ in the respective ranges. For $u<\eta$ the binomial in (3) is, up to a fixed sign, $\binom{\delta}u\equiv\binom d{u/3^q}$. For $u=\eta$ it is, up to the same sign convention, $9-M$. The remaining multipliers are independent of the row. This proves (1), including both upper endpoints.
