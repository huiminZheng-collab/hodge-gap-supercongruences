# Eliminating all small denominators at any odd prime

Take complete primitive rational orbits of upper parameters in $(0,1)$, all lower entries one, argument $+1$, and an odd prime $p$ prime to every denominator. Let $a\ge1$ count the upper entries divisible by $p$, with multiplicities. Write $F(N),P(X)=\phi_0(X)$ and $\gamma$ as in the [digit formulas](../hodge-gap-all-orders-at-three-2026-12-21/digits.md). Use only the following asymptotic assumption for an integer $r\ge1$:
$$
 v_p(F(Np^s)-\gamma F(Np^{s-1}))\ge rs-O_N(1)
                   \qquad(s\to\infty)
$$
for every fixed positive $N$. [Geometric descent](../hodge-gap-descent-at-one-2026-12-20/descent.md) supplies this under its hypotheses for the actual gap $r$.

**Theorem.** Write $D=1+(p-1)^2$ and $B=(9p)^6$. Then
$$
 \min(a,r) \le D-1+\log_p\big(2(Ba^2)^D\big).                    \tag{1}
$$
In particular if $a\ge32p^2$, then $r<a$ and
$$
        v_p(F(Np^s)-\gamma F(Np^{s-1}))\ge rs+1
                        \qquad(N,s\ge1).                          \tag{2}
$$
The number and multiplicities of orbits of denominators $2,\ldots,p-1$ are unrestricted. This applies to a range of **deletion counts**. Large total order alone need not put a list in this range.

## 1. Which coefficients are safe to use?

Set $L=\min(a,r)$. The compactness and centered-iterate arguments in [the moment note](../hodge-gap-all-orders-at-three-2026-12-21/moment-obstruction.md) §1 and [centered iterates](../hodge-gap-all-orders-at-three-2026-12-21/jordan-and-iterates.md) §1 apply at every odd prime. They imply
$$
 P(pz)\equiv1\bmod p^L\mathbf Z_p\langle z\rangle,\qquad
 v_p(F(Np^s)-\gamma F(Np^{s-1}))\ge Ls+1.
$$

Let $m$ run over the primitive orbit denominators including repetitions. Use
$$
 C_b=\sum_{m:b\mid m}\mu(m/b)-[b=1]\sum_m\varphi(m),\quad
 L_i=\sum_b C_b b^i,\qquad \Lambda=\prod_b b^{b C_b}.
$$
Then $L_1=0$ and $A_n=\Lambda^{-n}\prod_b (bn)!^{C_b}$ by Möbius inversion. Removing multiples of $p$ in $A_{pz}/A_z$ and using $L_1=0$ gives
$$
 \log P(pz)=-z\log(\Lambda^{p-1})+\sum_b C_b H_p(bz),
\quad
 H_p(t)=\sum_{k\ge1}\frac{(-1)^{k-1}p^k}{k}
                \Big(\sum_{u=1}^{p-1}u^{-k}\Big)\sum_{0\le i<t}i^k.
                                                                  \tag{3}
$$
Indeed the product for each block of $p-1$ units after constant factors cancel is $\prod_{u=1}^{p-1}(1+pi/u)$. Power sums in (3) are continued as polynomials. In the basis of falling factorials their denominators have $p$-order at most $\lfloor\log_p(k+1)\rfloor$, proving convergence in the Tate algebra. Thus equality at nonnegative integers suffices.

For every $j\ge2$ with $p-1\mid j-1$ one has the **exact** evaluation
$$
       v_p([t^j]H_p)=j-1-v_p(j(j-1)).                            \tag{4}
$$
For detail, put $S_k=\sum_{u=1}^{p-1}u^{-k}$ and use the Bernoulli convention $B_1=-1/2$. By the power sum formula the coefficient after extraction of $(-1)^{j-2}p^{j-1}/(j(j-1))$ is
$$
          \sum_{b\ge0}(-p)^b\binom{j-2+b}{j-2}B_b S_{j-1+b}.
$$
The first term is $-1\bmod p$. All other terms vanish modulo $p$. Indeed $pB_b$ is integral, and $B_1$ itself is integral. An elementary induction for the denominator bound uses the identity
$$
 (1-p^b)B_b=
  \sum_{i=0}^{b-1}\binom bi p^{i-1} B_i
                            \sum_{u=0}^{p-1}u^{b-i}\qquad (b\ge1),
$$
obtained by summing the Bernoulli polynomial multiplication formula at zero, or expanding $\sum_{u=0}^{p-1}t e^{ut}/(e^{pt}-1)=t/(e^t-1)$. The $i=0$ term has valuation at least $-1$, and the remaining terms have the same lower bound by induction. This proves (4) without a nonvanishing hypothesis for general $p$-adic zeta values.

## 2. A positive integer that forgets every small denominator

The auxiliary polynomial uses exactly the degrees for which (4) is proved:
$$
 W(x)=x\prod_{b=1}^{p-1}(x^{p-1}-b^{p-1}),\qquad
 T=\sum_b C_b W(b)=\sum_{m>p} T_m,\qquad
 T_m=\sum_{b\mid m}\mu(m/b)W(b).
$$
The second expression is independent of the multiplicities at all denominators below $p$, since $W(1)=\cdots=W(p-1)=0$ and $p\nmid m$. Its linear coefficient contributes zero by $L_1=0$. The order of every coefficient of (3) is at least $L$. Applying (4) to the remaining powers in $W$ gives
$$
                      v_p(T)\ge L-(D-1).                        \tag{5}
$$
For $m>p$ the value $W(m)>0$. If $b$ is a proper divisor with $b\ge p$, each factor satisfies
$(b^{p-1}-u^{p-1})/(m^{p-1}-u^{p-1})\le(b/m)^{p-1}$.
Consequently
$$
 |T_m-W(m)|\le W(m)\sum_{i=2}^\infty i^{-D}<W(m)
$$
by $D\ge5$, giving $0<T_m<2m^D$. There is at least one such $m$ because $a\ge1$.

The contribution $a_m$ to $a$ counts $1\le i<m/p$ coprime to $m$, by writing the original divisible numerator as $pi$. Thus $a_m\ge1$. Inclusion-exclusion gives
$$
 a_m\ge \varphi(m)/p-2^{\omega(m)}
             \ge \sqrt{m/2}/p-3m^{1/3}.
$$
For the last bounds compare prime powers. In $\varphi(m)/\sqrt m$ only the first power of two can give a loss. For $2^{\omega(m)}/m^{1/3}$ only $2,3,5,7$ can increase the product, and $16^3<27\cdot210$. If $m\ge B$ the last expression is at least $\sqrt{m/2}/(2p)$. For smaller $m$ use $a_m\ge1$. In either case $m\le B a_m^2$, so
$$
                 0<T<2 B^D\sum_{m>p}a_m^{2D}\le2(Ba^2)^D .
$$
This proves (1) by (5). At $a=32p^2$, use $D\le p^2$, $\log_p B\le18$, and $\log_p32<4$ to see that the right side of (1) is less than $31p^2$. Thereafter its derivative in $a$ is $2D/(a\log p)<1$. Hence $L<a$, forcing $L=r$, as required.

## 3. Five

At $p=5$ the safe degrees in (4) are $5,9,13,17$. To lower the threshold one can also use degrees $3,7$. In the displayed Bernoulli expansion, for $j=3,7$ the constant term $S_{j-1}$ has valuation one, by direct reduction of the four units modulo 25. The term $b=1$ vanishes modulo 25 since $S_j=0\bmod5$. The term $b=2$ is divisible by 25 since $B_2=1/6$, and higher terms vanish by the denominator bound. Thus the exact coefficient orders for $j=3,5,7,9$ are $3,3,7,8$. The smaller polynomial
$$
       x(x^2-1)(x^2-4)(x^2-9)(x^2-16)
$$
eliminates $2,3,4$ as well, and gives the sharper condition $v_5(T)\ge L-8$ with degree nine. The remaining two independent multiplicities after one scalar constraint are a real issue at five. Formula (1) does not dispose of lists with a bounded number of deletions.
