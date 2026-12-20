# Correction rows at each ternary valuation

Use the even-order notation of [the middle argument](middle.md) at three. Take
$$
 12\le b<\eta=3^k,\quad k\ge3,\quad P=3^t,\quad t\ge k+3,\quad
 g=P+b-1,\quad n=P-2b,\quad D=2g,\qquad I=[b,n-1].
$$
Write $x_j=g-j$. We use the central correction equation, $N_j=0$ for $j\le n$, the parity rule $D_1=\operatorname{diag}(\theta_{i\bmod2})$ on the low rows, and $Z_{I,I}=0$. Thus the first superdiagonal of the low block of $N$ vanishes. Arbitrarily many exterior indices are allowed.

For $0\le q<k$, define
$$
 \mathcal I_q=\{\,i=g-y:\ y=3M\eta-\delta,\ M\in\{4,7\},\
       0<\delta<3\eta,\ v_3(\delta)=q\,\}.
$$
Here $v_3(y)=q$. All these indices belong to $I$, since $P\ge27\eta$ and the $x_j$ for $j\in I$ range from $3b$ through $P-1$.

**Proposition.** Suppose all rows of $Z$ indexed by $\mathcal I_r$ with $r<q$ vanish. Fix a low column $j$ outside $I$ and a parity of $y$. On the rows $\mathcal I_q$ of that parity, $Z_{ij}$ is zero for $q=0$. For $q\ge1$ there exist $c\in\mathbf F_3$ and an integer $0\le s<3\eta/3^q$, independent of the row, such that
$$
                    Z_{ij}=c\,\frac{\binom{\delta/3^q}s}{\delta/3^q}.   \tag{1}
$$
All binomials in (1) are taken on integers before reduction. The parity can equivalently be fixed on $i$. We first prove two facts which use no induction hypothesis.

## 1. Changing the row side alone

For arbitrary integers $u,v<g$, including negative indices, put
$$
 F^\circ_{uv}=(-1)^{D-u}H(g-u,g-v).
$$
Use the central Laurent coefficients $P_m$ of [the cutoff argument](cutoff.md), with $P_0=1$. In even order the quadratic term vanishes modulo three. For $0\le h,j<g$ we have
$$
 Z_{hj}\equiv\sum_{a\le h}L_{ah}F_{aj}-\sum_{a\le j}F_{ha}L_{aj}
                 \pmod{3\mathbf Z_3},\qquad
 F_{uv}=\sum_{m,l\ge0}3^{m+l}P_mP_l F^\circ_{u-m,v-l}.               \tag{2}
$$
Here $L$ is the shifted triangular block of the central calculation, with missing exterior multipliers set to zero. The signs from the first shift are included in the row sign of $F^\circ$. The right side giving $Z_{hj}$ is integral before reduction, even when its individual terms have poles. We use
$$
             v_3(F^\circ_{uv})\ge-\min(v_3(g-u),v_3(g-v)).
$$
These estimates ensure convergence in all convolutions below.

Take $i\in\mathcal I_q$ and $y=g-i$. Let $Q_r$ be the coefficients of the reciprocal of $\sum_{m\ge0}P_m T^m$. In (2) sum the rows $h=i-r$, $0\le r\le i$, with weights $3^r Q_r$. This leaves the reduction of $Z_{ij}$ unchanged and gives
$$
 \begin{split}
 Z_{ij}\equiv {}&
    \sum_{l\ge0}B_l(L_{ii},j)F^\circ_{i,j-l}
       +\sum_{a>0,\ l\ge0}\Lambda_{ia}3^lP_l F^\circ_{i-a,j-l}
                       \pmod{3\mathbf Z_3},\\
 B_l(\sigma,j)={}&3^l P_l(\sigma-L_{jj})
                    -\sum_{h=1}^l3^{l-h}P_{l-h}L_{j-h,j},\\
 \Lambda_{ia}={}&
 \sum_{\substack{0\le r\le i,\ m\ge0\\r+m\le a}}
                  3^{r+m}Q_rP_m L_{i-a+m,i-r}.
 \end{split}                                                          \tag{3}
$$
Indeed in the second linear sum of (2), inversion removes all positive row shifts through $i$. Any remaining shift $s>i$ gives zero modulo three since $y+s<P+s<3^s$, using $i\ge P-21\eta\ge6\eta$ and $P\ge27\eta$ (in particular $s>t$). The accompanying multipliers are integral. In the first linear sum of (2), collecting the total row shift gives $\Lambda_{ia}$, with the term of shift zero equal to $L_{ii}$ and already included in $B_l$. This proves (3) without using any correction equation on exterior rows.

For $a>0$ we have $\Lambda_{ia}\in3^a\mathbf Z_3$ since $N_{i-r}=0$ for every column occurring there. Indeed the strict upper multipliers then have valuation at least their distance to the diagonal, including on exterior indices. For integral $\sigma$ and $l>0$ we have
$$
 v_3(B_l(\sigma,j))\ge
 \begin{cases}
   l & j\in I,\\
   \max(1,l-1)&\text{all low }j .
 \end{cases}                                                         \tag{4}
$$
The first bound follows from $N_j=0$ in the middle, and the second uses the vanishing first superdiagonal and the general weight on all larger distances.

## 2. The pole test and the diagonal values

For row argument $y'>0$ with $m=v_3(y')$ and column argument $x'>0$, the unshifted entry vanishes if the parities differ. For equal parity the integral-index logarithmic formula (5) of the preceding projection notes gives
$$
  3^m F^\circ_{g-y',g-x'}\equiv
      -(-1)^{g+x'}\,\frac{2\cdot3^m}{y'}\binom{-y'}{x'}\pmod3 .        \tag{5}
$$
Indeed the unscaled entry is congruent modulo $3\mathbf Z_3$ to $-(-1)^g\binom{x'+y'}{x'}/((x'+y')/2)$. If $y'\le P$ and $0\le x'<P$, the binomial in (5) equals $\binom{P-y'}{x'}$ in the field, by Frobenius. It is nonzero precisely when the ternary digits of $x'$ are bounded by the corresponding digits of $P-y'$, by expanding the binomial digit by digit.

The second sum of (3) vanishes termwise except possibly at positive shifts $a$ with
$$
                         m_a=v_3(y+a)\ge a.                            \tag{6}
$$
These shifts satisfy
$$
                      3^q\le a\le m_a\le k+1,\qquad a\le\delta .
$$
Indeed if $a<3^q$ then $v_3(y+a)=v_3(a)<a$. For $a\ge k+3$ use $y+a<3^a$. For $a\le k+2$, the number $y+a$ is strictly between $9\eta$ and $18\eta$ or strictly between $18\eta$ and $27\eta$, hence has valuation below $k+2$. If $a>\delta$, then $0<a-\delta<3\eta$ and $v_3(y+a)=v_3(a-\delta)<a$. This proves the bounds.

We will use the following middle column arguments of specified parity $\pi$:
$$
 X_m^\pi=
 \begin{cases}
  3\eta+3^m&0\le m\le k,\ \pi\text{ even},\\
  6\eta+3^m&0\le m\le k,\ \pi\text{ odd},\\
  6\eta&m=k+1,\ \pi\text{ even},\\
  3\eta&m=k+1,\ \pi\text{ odd}.
 \end{cases}                                                         \tag{7}
$$
Their valuations are $m$. For each such $X$ and $1\le l\le k+1$ we have $v_3(X+l)<l$. In the last two cases use $l<3\eta$. Otherwise $3^m+l<3\eta$ and the valuation is that of $3^m+l$. For $l<3^m$ it equals $v_3(l)$, and for $l\ge3^m$ use $3^m+l\le2l<3^l$, also at $m=0$. Therefore, in (3) with $x_j=X$, every term with $l>0$ disappears by (4) and the factor $3^l$ in the second sum. For $l>k+1$ this uses $m_a\le k+1$ on (6).

Take $\pi$ the parity of $y$ and $x_j=X_q^\pi$. All terms at (6) disappear even for $l=0$, since $a\ge3^q>q=v_3(x_j)$. The valuation in (5) is attained. Indeed
$$
              P-y=3\eta\big(P/(3\eta)-M\big)+\delta ,
$$
where $P/(3\eta)-M\equiv2\bmod3$ for both $M$. The digit in position $q$ of $\delta$ is nonzero. Thus $X_q^\pi$ is supported by $P-y$ in the digit test. Since $Z_{I,I}=0$, (3) now implies
$$
         L_{ii}\equiv \sigma_{\pi,q}:=
            L_{g-X_q^\pi,g-X_q^\pi}\pmod{3^{q+1}} .                   \tag{8}
$$

There is a row of either parity at each level $r<k$ with
$$
                  \delta=3\eta-3^r,\qquad y=3(M-1)\eta+3^r .           \tag{9}
$$
Here the two choices of $M$ give opposite parities. Such a row has no shift (6), by the same estimate on $3^r+a$ used after (7) for $a\le k+1$. For $m\ge r$ through $k+1$ the digits of $P-y$ dominate $X_m^\pi$ of the row's parity, since $3\eta-3^r$ has all digits two from position $r$ through $k$. Using (3) at these columns gives
$$
            L_{g-X_m^\pi,g-X_m^\pi}\equiv\sigma_{\pi,r}
                          \pmod{3^{r+1}}\qquad(r\le m\le k+1).         \tag{10}
$$
In particular the diagonal values in (8) are compatible as the level varies.

## 3. All positive row shifts disappear

For a given row, process its shifts (6) in increasing order of $m_a$. These valuations are distinct. More precisely, if $a'\ne a$ is another such shift with $m_{a'}\ge m_a$, then $a'\equiv a\bmod3^{m_a}$, so $a'\ge a+3^{m_a}>m_a$ since $a\le m_a$. Equal valuations are impossible.

We prove $\Lambda_{ia}\in3^{m_a+1}\mathbf Z_3$ at each step. Choose $x_j=X_{m_a}^{\pi'}$ with $\pi'$ the parity of $y+a$. In the first sum of (3) only $l=0$ can matter. It vanishes if the parities of $x_j,y$ differ. Otherwise (8) and (10) give $B_0(L_{ii},j)\in3^{q+1}\mathbf Z_3$ since $m_a>q$. In the second sum all $l>0$ vanish as shown after (7). The earlier shifts have been removed by induction and the later ones have multiplier valuation at least $a'>m_a=v_3(x_j)$. For the remaining term, $P-y-a$ has the same high digits as $P-y$ and lower part $\delta-a$. If $m_a\le k$, the digit at $m_a$ of this lower part is nonzero since $v_3(y+a)=m_a$. If $m_a=k+1$, only the digit at the $3\eta$ place is required. Thus (5) gives valuation exactly $-m_a$ at the chosen entry. As $Z_{ij}=0$ in the middle, (3) proves the claimed divisibility.

This removes the entire second sum for every column. From (8) we obtain for $i\in\mathcal I_q$, with $\pi$ the parity of $y$,
$$
        Z_{ij}\equiv\sum_{l\ge0} B_l(\sigma_{\pi,q},j)
                            F^\circ_{i,j-l}\pmod{3\mathbf Z_3}.         \tag{11}
$$
All preceding arguments were independent of the induction hypothesis on lower rows.

## 4. A single column shift at each level

Fix the column $j\notin I$ and $\pi$. Write $x=g-j$ and $B_l=B_l(\sigma_{\pi,q},j)$. Formula (11) uses these **same** coefficients on each $\mathcal I_r$ of parity $\pi$ for $0\le r\le q$, since (10) allows the replacement modulo $3^{r+1}$. Only shifts with $x+l$ of parity $\pi$ need be considered. For these $B_0$ when present is divisible by three, by the parity diagonal assumption, and all $B_l$ for $l>0$ are divisible by three by (4). This proves the zero assertion at $q=0$.

For $1\le r\le q$ consider the remaining shifts with $v_3(x+l)\ge r$. At the start of step $r$ their multipliers have valuation at least $r$, and all shifts with lower argument valuation have been removed, meaning $v_3(B_l)>v_3(x+l)$ there. This holds at $r=1$ by the preceding paragraph. At level $r$ the only possible contribution has
$$
                      0\le l\le r+1,\qquad 3^r\mid x+l .               \tag{12}
$$
Indeed (4) removes longer shifts at this precision. There is at most one such $l$ because $r+1<3^r$.

At $r<q$ use the row (9) of parity $\pi$, which is zero by the induction hypothesis in the proposition. If (12) has a shift of matching parity, its entry has valuation exactly $-r$. To check this, either $1\le x\le3b-1$ or $P\le x\le P+b-1$. In the first case $x+l\le3\eta$, since $x<3\eta$ and $l<3^r$ and both $x+l$ and $3\eta$ are multiples of $3^r$. At equality the digit at $3\eta$ is supported by $P-y$ in (9). Below equality use the lower digits $3\eta-3^r$. In the second case $x+l=P+s'$ with $0\le s'<3\eta$ divisible by $3^r$. The binomial in (5) is $-\binom{P-y}{s'}$ by $(1+z)^{-y}=(1+z)^{P-y}/(1+z^P)$, and again the lower digits give the required test. Thus (11) forces $v_3(B_l)\ge r+1$. This proves the step assertion for $r+1$, including when no shift was present.

Finally at $r=q$ only the shift (12) can contribute. If absent the conclusion follows with $c=0$. Otherwise in (5) we have $y/3^q\equiv-\delta/3^q\bmod3$. If $x+l<3\eta$, the binomial is $\binom{\delta}{x+l}=\binom{\delta/3^q}{(x+l)/3^q}$ in the field. At $x+l=3\eta$ it is the constant two from the common high digit, giving $s=0$. At $x+l=P+s'$ it is $-\binom{\delta/3^q}{s'/3^q}$. Multiplication by $B_l/3^q\bmod3$ and the row-independent signs in (5) now gives (1).
