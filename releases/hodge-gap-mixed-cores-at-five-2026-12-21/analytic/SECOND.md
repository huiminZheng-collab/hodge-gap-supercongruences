# Review of the next digit when the interior coefficients vanish

Assume [the first-correction setting](FIRST.md), $r\ge2$, $a\ge8$, and $h=0$. Write $W$ for the number of parameters of residue 4 and $X$ for the number of residue 3. Here $W>0$. Let
$$
  \widetilde Q(T)=\prod_{\alpha\equiv0}(T+\alpha/5)\in\mathbf Z_5[T],
  \qquad \widetilde\beta=\prod_{\alpha\not\equiv0}\alpha,\qquad
  q_i=[T^i]\widetilde Q .
$$
By hypothesis $5\mid q_i$ for $2\le i<a$. We check the proposed second-digit obstruction, including the last index $a-1$.

## 1. The multiplicities at five

In the first $a$ rows the normalized transfer modulo five is multiplication by the series
$$
 A(T)=\left(\frac{1+T}{1-T}\right)^{W+X/2}
       \left(\frac{1+T/2}{1-T/2}\right)^{X/2}.
$$
This follows by counting the residues and including the output unit. It commutes with the indicator diagonal because (3) in the first-correction argument makes the induced projector diagonal modulo five. Weighting each subdiagonal by its length and multiplying by the inverse shows that multiplication by $TA'/A$ also commutes with that diagonal. Its coefficients of degrees $1,3,7$ are respectively
$$
  2(W+X/2)+X/2,\quad 2(W+X/2)+X/8,\quad 2(W+X/2)+X/128.
$$
The first vanishes by the first two labels. The last two coincide modulo five and must vanish as well, since otherwise the path $0,7,4,1$ is monochromatic. Subtraction gives $5\mid X,W$. In particular $W\ge5$, so $G\ge a+1$. If $5\mid X,W$ is imposed directly, the calculation below works for $a\ge4$.

## 2. Two extra bounds on the compression

Use the size-$a$ quotient. The normalized upper right block $R^{-1}B_{12}$ has order at least two. For rows $i\le a-2$ this is immediate from the absent zero shift in a column of index at least $a$. For row $a-1$ the possible order-$a$ coefficient before scaling vanishes by $q_{a-1}\equiv0\bmod5$. We already have $H\in5$ for the tail part of $\pi=(I,H)$. Thus $R^{-1}H(B_{22}-B_{21}H)\in5^2$ and the fixed point equation gives $H\in5^2$. Consequently $HB_{21}\in5^{a+2}$. The division error also lies in $5^{a+2}$ by the stronger estimate for five.

Next, $v_5(E_{il})\ge a-i+1$ for every $2\le i<l<a$. Indeed $S_{ij}\in5^{a+1}$ whenever $j>i\ge2$ by the first correction. In row $i$ and column $l>i$ of $SE=ES$, terms of $SE$ indexed by $k<i$ cost at least $i+a-k$, and those with $k>i$ at least $a+1$. The term of $ES$ at $k=i$ costs at least $a+1$. Those with $k>i$ cost at least $a-i+k$. The only remaining term is $S_{ii}E_{il}$, giving the bound.

It follows that a crossing $i>j$ with $i\ge2$ forces $S_{ij}\in5^{a+2}$. Indeed in the lower triangle the off-diagonal projector terms of $SE$ cost at least $i+a-k$ for $k<j$, and in $ES$ they cost at least $a-i+1+k$ for $k>i$. Both bounds reach $a+2$.

## 3. The shifted product and its consequences

Shifts two and higher cost at least $a+W$. For the first shift the factor left after extracting $5^a\widetilde\beta\widetilde Q$ on the input $T^j$ is
$$
 P(T)\prod_{\alpha\not\equiv0}(1+5T/\alpha)(1+5T)^{j-d}
 \equiv 1+5(j-a)T\pmod{25}.
$$
In this expansion $P_1$ has order at least $a$, by the crossing $0\to1$, and $P_i$ has order at least $i$ for $i\ge2$. The linear coefficient after dividing by five is $j-d+\sum_{\alpha\not\equiv0}1/\alpha\equiv j-a+X$ modulo five. Hence, for $2\le i<a$ and $j<i$ of opposite label,
$$
 5^j P_{i-j}\equiv
 -5^a\widetilde\beta\big(q_i+5(j-a)q_{i-1}\big)\pmod{5^{a+2}}.     \tag{1}
$$
At $i=2$ the crossing from 0, if present, uses $2P_2=P_1^2$. A crossing from 1 uses $P_1\equiv-5^a\widetilde\beta q_1\bmod5^{a+1}$. Both possibilities give
$$
                  q_2-5a q_1\equiv0\pmod{25}.
$$
For $i\ge3$ the term containing $q_{i-1}$ disappears in (1).

In particular the set $I=\{3\le i<a:q_i\not\equiv0\bmod25\}$ lies in one parity class. For such an $i$ every crossing ending at $i$ has $v_5(P_{i-j})=a+1-j$. It is the first crossing of its length. A predecessor ending at index at least two would force a strictly larger valuation, by the first correction and $h=0$. A predecessor ending at 1 would give length one and $j\ge2$, incompatible with $v_5(P_1)\ge a$.

Apply the periodic-prefix proof in [§2 of the first-correction argument](FIRST.md) with $a+1$ in the valuation bounds. The only potentially weaker bound in the reciprocal product occurs for a crossing from 0 ending at 1. In the repeated-label case $i=2s\ge4$ its product is $P_1P_{2s-1}$, of order at least $a+3$. In the one-opposite-label case the analogous product $P_1P_{i-1}$ has order at least $a+2$. Thus those terms still vanish at the required precision. The same two prescribed prefixes follow, proving the parity assertion. No information about the degree-$a$ coefficient was used.
