# The first inactive shift for the ordinary list of halves and quarters

Keep [the empty-core notation and hypotheses](empty.md), now with $y=0$. Thus the upper list is $xO_2+wO_4$, $N=x+w$, $d=x+2w$ and $G=\lfloor(d-1)/2\rfloor$.

**Theorem.** If $w\ge6$ and $N\not\equiv2\bmod4$, then $r=1$ using the comparison at five alone.

We write $v=v_5$ with $v(0)=+\infty$. The active shifts alone approach a reflection-symmetric transfer when $N$ is highly divisible. The omitted shift two produces a second contribution. Its exact first digit in the compressed transfer resolves the case $y=0$, where the estimate $1+v(y)\le1+\log_5 w$ is unavailable.

## 1. Initial labels and comparison at the reflection

Suppose $r\ge2$. Sections 2–4 of [the empty-core proof](empty.md) still apply for $y=0$, using $s=t$ in §4 when $5\mid x,w$, where $t=\min(v(x),v(w))$ in that section. They give $20\mid N$ and the following labels.

* If $5\nmid w$, let $k=4$ except at $w\equiv2\bmod5$, where $k=5$. The first $k$ indicators alternate starting with one.
* If $5\mid w$, take $k=4$. The first four labels are $1,0,\chi_2,0$. In this case §4 also gives $v(x)=v(w)$ and $v(N)>v(w)$.

In particular $x>0$, so $G\ge w$. From now on set $t=v(w)$ in both cases and put $e=v(N)$. Use centered powers $p_j(T)=(T+1/8)^j$. Write $V_*$, $g_b$ for the reflection model and its active factors in §5 of the empty-core proof. Write $\pi_*=(I,H_*)$, $S_*$, $D_*=R^{-1}S_*$ for its compression in the indicated size. The matrix $S_*$ preserves parity. We may compress $V_*$ directly on the integral Tate algebra. Formula (1) there is a contraction on bounded integral maps from the tail, as both tail blocks have norm at most $5^{-k}$. The unique solution respects the reflection by conjugating the fixed point equation with reflection.

For the actual transfer, extend its finite matrix $B$ to all columns by taking the first $d-1$ centered rows of $U$ on extra input columns and putting higher rows equal to zero. This extension differs from $U$ by an operator of order at least $G$ on the integral Tate algebra. On the original columns this is the finite reduction estimate, and on the extra columns the discarded rows of $U$ have order at least $d-1\ge G$. These uniform column bounds hold on the full algebra because the input coefficients tend to zero. The extension preserves the original quotient. In fact, if $L$ is the span of $p_k,\ldots,p_{d-2}$, then $B_{21}$ takes values in $L$ and $B_{22}$ maps $L$ into itself. Restricting the fixed point equation for $H$ to $L$ gives exactly the finite equation, with the same unique solution there. In particular the extended $S$ agrees with the finite $S$. This convention lets us use $\pi_*$ on the full power series of the omitted shift.

On active shifts the perturbing factors are $\phi_{2,b}(5T)^N$. Their deviations from one have constant term in $5^{e+1}$ and coefficients of order at least $e+i-\lfloor\log_5 i\rfloor$ in degree $i\ge1$. This uses $4\mid N$ and the estimate of §3 there. Consequently rows $i=0,\dots,4$ of the change on active shifts have order at least $e+i$ and all further rows have order at least $e+4$. On input one the row-one change, divided by $5^{e+1}$, is $4N/5^e\bmod5$ by the two half-orbit logarithmic coefficients $4,0$. Multiplying the constant perturbation by the first derivatives of $g_b^w$ makes no contribution to this digit. Centering the output preserves this calculation because higher rows cost at least one more digit.

Assume first that $e\le w-k+1$. The total change meets the comparison (3) of the empty-core proof with $s=e$, including the tail bound $5^{e+k-1}$, since all inactive shifts cost $w$ digits. Thus the normalized quotient change $\Delta=\overline{5^{-e}(D-D_*)}$ has $\Delta_{10}=4N/5^e\ne0$. For alternating labels, equation (4) there forces $\Delta_{10}=0$ using column zero. In the other possibility the projected image in dimension four is the constant line, so $S_{10}=0$ and $(S_*)_{10}=0$ by parity. Both contradict the change. Hence
$$
                          e\ge w-k+2 .                               \tag{1}
$$
In the case $5\mid w$ we may in addition use size two, whose scaled leading block is upper triangular invertible on reduction by §4 of the empty-core proof. If $e\le w-2$ then the same argument in size two has the stronger tail bound $5^{e+2}$, so the row-one comparison again gives a contradiction. Hence $e\ge w-1$ in this case.

By (1) we now have $x\ge5^{w-3}-w$, giving $x,G\ge w+t+1$ for $w\ge6$. For instance $t\le w$, $5^{w-3}>5w+3$ for all $w\ge6$, and $G=\lfloor(x+2w-1)/2\rfloor$. Thus shifts three and four are negligible at precision $5^{w+t+1}$ because every half contributes a vanishing factor at those shifts.

## 2. Keeping the first inactive shift

The identity $A_4(n)=A_2(n)A_2(2n)$ gives
$$
    \frac{\phi_{4,2}(5T)}{\phi_{2,2}(5T)}
        =\phi_{2,4}(10T)=5(1+4T)\eta(T).
$$
Indeed the rising-factorial numerator for digit four contains $10T+5/2$. All its other factors and the denominators are units. Thus $\eta(0)$ is a unit and its coefficient of degree $i$ is in $5^i\mathbf Z_5$. Also $\phi_{2,2}(5T)^N\equiv1\bmod 5^{e+1}$, with $e\ge t$. On input $p_j$ the digit-two contribution is $5^w f_j\bmod5^{w+t+1}$ for
$$
              f_j(T)=(1+4T)^w\eta(T)^w p_j(5T+2).
$$

When $t=0$ keep the original $k$ from §1. When $t>0$ allow any $k=2,3,4$. Denote by $C_j$ the active part of $(U-V_*)p_j$. For $0\le j<k$ we claim
$$
      (S-S_*)p_j\equiv \pi_* C_j+5^w\pi_*f_j
                                  \pmod{5^{w+t+1}}.                    \tag{2}
$$
In both cases $q=w-k+1$ satisfies $e\ge q$. The difference between the actual and model transfers has row orders at least $q+i$ for $i<k$ and at least $q+k-1$ on the tail. Indeed the active tail has order at least $e+\min(k,4)$, and $q+k-1=w$ suffices for all inactive terms. Hence $H-H_*\in5^q$ by the comparison in the empty-core proof.

When $t=0$ the actual tail on the initial $k$ columns has order at least $k$. When $t>0$ we have $k\le4$ and this order is at least $t+k$. For this, compare $V_*$ with the transfer having both active weights equal to one. The latter preserves the initial flag. Since $g_b(0)\equiv1\bmod5$, the constant of $g_b^w-1$ lies in $5^{t+1}$ and positive coefficients in degree $l$ have order at least $t+\min(l,4)$ by §3 there. In the product with $p_j(5T+b)$ a factor of degree $h$ from the polynomial costs $h$ digits. Whenever $l+h\ge k$, the total cost is at least $t+k$ because $k\le4$. Centering the output mixes only rows of at least the same index. The actual active correction costs $e+k\ge t+k$ on the tail, while the inactive shifts and finite reduction cost at least $w\ge t+4$. Thus $B_{21}$ has order at least $t+k$ in both cases. In the identity
$$
 S-S_*=\pi_*(B-V_*)|_{\langle p_0,\ldots,p_{k-1}\rangle}+(H-H_*)B_{21},
$$
the last term has order at least $q+t+k=w+t+1$, proving (2).

The contribution $\pi_* C_j$ has order at least $e+i$ in row $i<k$. This includes $i=k-1$ because the active tail has order at least $e+\min(k,4)\ge e+k-1$. At $i=1,j=0$ its order is exactly $e+1$, since the active tail costs at least $e+2$.

## 3. Unit $w$

Take $t=0$ and set $q=w-k+1$. In the normalized difference $5^{-q}(D-D_*)$, the active contribution vanishes modulo five **even at the boundary $e=w-k+2$**, since it still has order at least $e-q\ge1$ in every row. By (2) the only remaining contribution is in row $k-1$, where it is $(\pi_* f_j)_{k-1}\bmod5$ in column $j$.

The reduction of $\pi_*$ is particularly simple. If $M$ is the scaled leading $k$-square of $V_*$ modulo five, then $\bar\pi_*$ is $M^{-1}$ times the first $k$ scaled rows on the whole space, by (1) of the empty-core proof. Set
$$
 B_b(X)=1+3(-1)^bX+2X^2+3X^4\quad(b=0,1).
$$
These are the first five normalized coefficients of $g_b$ modulo five, verified by [the direct calculation](check_yzero.py). Since centering shifts the scaled output variable by a multiple of five, and since $5T+b+1/8=5(T+1/8)+b-1/2$, we get
$$
 M_{ij}=[X^i]\sum_{b=0}^1 B_b(X)^w(X+b-1/2)^j,\qquad
 \lambda=M^{-1}\big([X^i] B_0(X)^w(1-X)^w\big)_{0\le i<k}.
$$
Indeed $f_j(T)\equiv(1-T)^w\eta(0)^w p_j(2)\bmod5$. The translate at $b=1$ of $(1-T)^w$ contributes $(-X)^w$, invisible at this cutoff. Therefore
$$
             \bar\pi_* f_j=\eta(0)^w p_j(2)\lambda .
$$
The table requires only $w\bmod5$ by Frobenius, since $k\le5$.
$$
\begin{array}{c|c|c}
 w\bmod5 & k & \lambda^{\mathsf T}\\\hline
 1&4&(0,1,2,4)\\
 2&5&(3,4,2,2,2)\\
 3&4&(2,0,4,2)\\
 4&4&(4,2,1,3)
\end{array}
$$
In each case the last entry is nonzero. Apply the normalized commutation equation (4) of the empty-core proof at precision $q$. If $k=4$, column zero forces the last entry of the change to vanish, since $\chi_3=0$. If $k=5$, use column one. The only candidate unknown above its diagonal is $Z_{01}$, forced to zero by row zero because $M_{00}=2$. Row four then requires $\lambda_4 p_1(2)=0$ since $\chi_4=1,\chi_1=0$. This is impossible, as $p_1(2)\equiv4\bmod5$.

## 4. Nonunit $w$

Let $t\ge1$ and $W=w/5^t$. For $(i,j)=(1,0),(2,1),(3,0)$ take $k=i+1$. We claim
$$
          5^{-t}(\pi_* f_j)_i\equiv
            \tfrac12 W\eta(0)^w p_j(2)d_i\pmod5,\qquad
                     (d_1,d_2,d_3)=(2,2,1).                           \tag{3}
$$
All three digits are nonzero. To prove this, apply $V_*$ once. The shift one term contains $(5+20T)^w$, so it vanishes modulo $5^{t+4}$. The shift zero term is
$$
           \big(g_0(T)(1+20T)\eta(5T)\big)^w p_j(25T+2).
$$
After removal of the constant, the logarithm of the factor in parentheses has coefficients in degrees $l=1,2,3$, divided by $5^l$, reducing to
$$
                  (-2,0,3)_l+(-1)^{l-1}4^l/l=d_l\bmod5 .
$$
Here the first vector comes from the difference of the two orbit logarithms in §3 of the empty-core proof, while $\eta(5T)$ contributes no digit because of its extra scaling. The logarithm calculation only uses degrees below five. The binomial estimate of that same section controls all higher terms. In particular the tail starting at $k$ of $V_* f_j$ lies in $5^{t+k}$. For $(i,j)=(2,1)$ the extra linear term of $p_1(25T+2)$ costs two digits, so it gives no leading contribution at degree two. Centering also leaves the leading digit at degree $i$ unchanged. Thus $(\pi_*V_* f_j)_i$ equals $5^{t+i}W\eta(0)^w p_j(2)d_i$ modulo $5^{t+i+1}$. Every positive coordinate $l$ of $\pi_*V_* f_j$ has order at least $l+1$.

Put $h=\pi_* f_j$. From $S_* h=\pi_*V_* f_j$ and the upper triangular invertible reduction of $D_*$, all positive coordinates of $h$ are zero modulo five. The bottom row $i=k-1$ of $S_*$ has diagonal $5^i(2+O(5^t))$ and lower entries of order at least $t+i$, by comparison with the constant weights. Moreover $(S_*)_{i0}$ has order at least $t+i+1$. For odd $i$ this follows by parity. For $i=2$ the two degree-two normalized logarithmic coefficients of $g_0,g_1$ vanish modulo five by the log table, and the tail starts with order at least $t+3$. Hence $(S_*h)_i\equiv 2\cdot5^i h_i\bmod5^{t+i+1}$. This proves (3).

Take first $(i,j)=(1,0)$. The actual and model entries vanish by the constant line in the two-dimensional quotient and model parity. The two terms on the right of (2) have respective orders $e+1$ and $w+t$ by (3). Thus $e+1=w+t$.

If $\chi_2=1$, take $(i,j)=(2,1)$. In size three the diagonal $\Xi$ is the parity projector, so $E-\Xi\in5^{w-2}$ by the comparison at $q=w-2$. Also $S_{20}\in5^{t+3}$ by the model estimate and (2). Row two, column one of $SE=ES$ now gives
$$
                   S_{21}=-S_{20}E_{01}\in5^{w+t+1}.
$$
If $\chi_2=0$ take $(i,j)=(3,0)$. The rank-one image in dimension four gives $S_{30}=0$. In both cases the model entry vanishes by parity. The active contribution to (2) has order at least $e+i\ge w+t+1$, but the shift two term has exact order $w+t$ by (3), a contradiction. This proves the theorem. $\square$
