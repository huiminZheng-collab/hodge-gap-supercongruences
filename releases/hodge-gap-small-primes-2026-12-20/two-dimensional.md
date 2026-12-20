# A dimension test for a two-dimensional extreme factor

Fix an odd prime $p\nmid m$. We use the geometric realization and notation of the descent theorem at $+1$. Thus $\delta=d/2$, $w=d-1$, $Q(z)=\prod_i(z+a_i)$, $\mathcal D f=z^df(z)-Q(z)f(z+1)$, and $L=\mathbf Z_p[z]_{<w}$. Assume $F(p)$ is a unit and the extreme subspace $A$ has dimension two. The pair of slopes on $A$ is then $0,w$, and its Hodge gap is $w$. Write $Uh(z)=\mathcal H_h(pz)$, with $\mathcal H_h(X)\in \mathbf Z_p[[X]]$ for $h\in L$. Denote by $B=\Pi U$ the action on $L\otimes\mathbf Q_p$, by $R_0=\Delta U$ the tail on this finite space, and by $\gamma$ the unit eigenvalue.

Our obstruction uses **only $p$ and $d$**, independently of the upper parameters in the stated class. In particular, there is no ordinary two-dimensional extreme factor at a prime
$$
                       d/2<p<d-1.
$$
Below we give a more general test and an estimate on the remaining losses.

## 1. Division at infinity also for odd $d$

Set
$$
 l=\max_{n\ge0}\{v_p(d+2n)-n\},\qquad b=w-l .
$$
The maximum is finite and nonnegative. There is no need to search beyond the first $n$ with $p^n>d+2n$, since this inequality persists. We claim
$$
 R_0 L\subseteq p^b\mathbf Z_p\langle z\rangle,\qquad
 [z^i]Bh\equiv p^i [X^i]\mathcal H_h(X)\pmod{p^b}\qquad (i<w).          \tag{1}
$$
In particular $B$ preserves $L$. In fact $b\ge\lfloor d/2\rfloor$ since $v_p(d+2n)\le(d+2n-1)/2$.

Here is a uniform proof, including half-integral $\delta$. Use formal series $z^\alpha\mathbf Z_p[[z^{-1}]]$ with $\alpha\in\mathbf Z_p$ and formal translation by $1$ defined by the binomial expansion. The series $\Psi\in z^{-\delta}(1+z^{-1}\mathbf Z_p[[z^{-1}]])$ with
$$
                     (z+1)^d\Psi(z+1)=Q(z)\Psi(z)
$$
is obtained from
$$
 \frac{\prod_i\prod_{1\le j\le[a_i-1]_{p^t}}(z+j)}
      {\left(\prod_{0\le j<p^t}(z+j)\right)^\delta}.
$$
Powers of monic products here are expanded at infinity. Indeed the total numerator degree is $\delta(p^t-1)$ by complementarity. When $t$ increases by one, the normalized numerator and denominator gain the same complete blocks modulo $p^t$, totaling $\delta(p-1)$ blocks. Binomial expansion with exponent in $\mathbf Z_p$ preserves the congruence of normalized units, by taking their ratio. Passage to the limit gives the equation by translation of each product.

For $\alpha\in\mathbf Z_p$ use the formal falling factorial
$$
        G_\alpha=z^\alpha\left(1+\sum_{j\ge1}c_j(\alpha)z^{-j}\right).
$$
The coefficients for $\alpha\in\mathbf Z_{\ge0}$ are defined by the ordinary falling factorial $z(z-1)\cdots(z-\alpha+1)$. For fixed $j$, $c_j(\alpha)$ is a polynomial over $\mathbf Q$ in $\alpha$, by the recursion $c_j(n+1)-c_j(n)=-n c_{j-1}(n)$ and polynomial discrete integration. Its values lie in $\mathbf Z_p$ on $\mathbf Z_p$ by density. Translating the classical identity coefficientwise gives
$$
               (1-E)G_\alpha=-\alpha G_{\alpha-1},\qquad E f(z)=f(z+1).
$$

For $h=z^{w+n}$ match $\Psi h$ down to exponent $\delta-1$ with the series $G_{\delta-1+k}$, $0\le k\le n$. This is triangular division with integral unit diagonal. Taking a primitive for $1-E$ on these series loses at most $\max_{0\le k\le n}v_p(d+2k)$ digits. Call the primitive $Z$. Let $f$ be the nonnegative part of $Z/(z^d\Psi)$, an ordinary Laurent series at infinity. Since $z^d\Psi f-Z$ has degree at most $\delta-1$, translation difference lowers that to at most $\delta-2$. Thus $\Psi(h-\mathcal D f)$ has degree at most $\delta-2$ and $h-\mathcal D f$ has degree at most $d-2$. This gives the desired loss bound for both $\Delta h$ and $\Pi h$. Summing with the usual row valuation $w+n$ proves (1).

## 2. The unit covector and its paired vector

Use the kernel
$$
 C(x,y)=\frac{y^d-(-1)^d x^d}{x+y}
        -\frac{Q(y)-(-1)^d Q(x)}{x+y+1}
$$
of the companion pairing argument. Write $C$ also for its coefficient matrix. It is integral, supported on $i+j\le w-1$, with
$$
           C_{i,w-1-i}=(-1)^i(i+1-\delta),\qquad B C B^t=p^w C .
$$
Let $\lambda B=\gamma\lambda$, normalized by $\lambda(1)=1$. This covector exists over $\mathbf Q_p$ and is integral on $L$. Indeed $B\bmod p$ has only row zero and its top left coefficient is the unit $F(p)\bmod p$. Reduction of a primitive left eigenvector therefore has nonzero initial entry.

Set
$$
          a=C\lambda^t,\qquad x=(B-\gamma)1 .
$$
Then $a\in L$ and $[z^{w-1}]a=(-1)^{w-1}(\delta-1)\ne0$. The kernel identity gives $Ba=(p^w/\gamma)a$. The eigenvalue $p^w/\gamma$ is simple on $H$, by the paired spectrum on the pure part and the additional line of smaller slope when present. By Cayley–Hamilton on $A$ one has $Bx=(p^w/\gamma)x$. Consequently
$$
            x=\beta a,\qquad
            v_p(\beta)\ \ge\ h:=\min(w-1,b)-v_p(d-2).                  \tag{2}
$$
Indeed $[z^{w-1}]x$ has valuation at least $\min(w-1,b)$ by (1). Thus
$$
                \mathcal H_1(X)\equiv F(p)\pmod{(p,X^h)}.              \tag{3}
$$
The assertion follows from (1) by dividing row $i<h$ by $p^i$. It uses the two-dimensional subspace itself. A factorization of the local Euler polynomial alone would be insufficient.

## 3. The formal power series test

Write
$$
 D=\left\lfloor\frac{(d-2)(p-1)}{2p}\right\rfloor,\quad
 G(Y)=\left(1+Y^{p-1}+Y^{p^2-1}+\cdots\right)^{-\delta}
          \in\mathbf F_p[[Y]] .
$$
If **any coefficient of $G$ in degrees $D<i<h$ is nonzero, there is no such ordinary two-dimensional extreme subspace.**

Indeed by the finite-field translation formula,
$$
   \mathcal H_1(X)\equiv (1-X^{p-1})^{-\delta} C_1(X^p-X)\pmod p,\qquad
       C_1\in\mathbf F_p[Y],\quad\deg C_1\le D.
$$
The sum of the translates of the digit polynomial of degree $\delta(p-1)$ has degree at most $(\delta-1)(p-1)$ in $X$ and is invariant by translation by $1$, giving this bound. Inverting $Y=X^p-X$ gives $X=-\sum_{i\ge0}Y^{p^i}$, hence $(1-X^{p-1})^\delta=G(Y)$. By (3),
$$
                   C_1(Y)\equiv F(p)G(Y)\pmod{Y^h}.                    \tag{4}
$$
This proves the test. If $h>D$, (4) completely specifies $\mathcal H_1\bmod p$. In particular its first positive nonzero degree, if any, is the first index above $D$ with nonzero coefficient of $G$.

For an explicit computation write $d=p^t d_0$ with $p\nmid d_0$, $\delta_0=d_0/2$. Only degrees $p^t(p-1)n$ occur, with coefficients
$$
             [Y^{p^t(p-1)n}]G=\binom{pn-\delta_0}{n}\bmod p .          \tag{5}
$$
To see this, first take $t=0$. In $Z=Y^{p-1}$ the series $S=1+Y^{p-1}+\cdots$ solves $S=1+ZS^p$. Lift this equation to $\mathbf Z_p[[Z]]$ and apply Lagrange inversion to $S^{-\delta_0}$, giving $(-\delta_0)/(pn-\delta_0)$ times the binomial coefficient. The prefactor reduces to $1$. Raising to the power $p^t$ gives the full claim. Lucas' test on the $p$-adic digits of the upper argument applies by continuity.

**The upper half of the small primes.** Suppose $d/2<p<d-1$. Then $p+2\le d<2p$. No $n\ge1$ has $p^{n+1}\le d+2n$ and $p\nmid d$, so $l=0$. We have $D<p-1$ and $h\ge p-1$. Thus $C_1=F(p)$ and the first positive nonzero coefficient of $\mathcal H_1$ modulo $p$ is in degree $p-1$, with value $\delta F(p)$. This contradicts (3) unless $d=p+2$. In that case $w=p+1$ and the coefficient in degree $p$ is zero, since $p$ is not divisible by $p-1$. Equation (1) gives $[z^p]x\in p^{p+1}\mathbf Z_p$. Since $v_p(\delta-1)=1$, this improves (2) to $v_p(\beta)\ge p$, contradicting the coefficient in degree $p-1$ as well.

## 4. Tail control from the unprojected pairing identity

There is an integral $f\in\mathcal T^0=\mathbf Z_p\langle z\rangle$ such that
$$
              Ua=\eta a+p^d\mathcal D f,\qquad \eta=p^w/\gamma .       \tag{6}
$$
Extend $\lambda$ to the whole Tate algebra by $\lambda_*=\gamma^{-1}\lambda\Pi U$. The proof of (1) applies to any integral Tate input and shows integrality of the extension. The descent identities imply $\lambda_*\mathcal D=0$ and $\lambda_* U=\gamma\lambda_*$. Indeed $U\mathcal D=p^d\mathcal D S$ and $\Pi\mathcal D S=0$, and $Uh=\Pi Uh+\mathcal D\Delta Uh$. The companion calculation gives
$$
 U_xU_y C(x,y)=p^w C(x,y)+p^d\big(\mathcal D_y G_0(x,y)
                          -(-1)^d\mathcal D_x G_0(y,x)\big)
$$
for integral restricted $G_0$. Apply $\lambda_*$ in the second variable and divide by $\gamma$ to obtain (6).

A true eigenvector in the Tate algebra is therefore given by
$$
        a^*=a+\mathcal D g,\qquad
        g=p\gamma(1-p\gamma S)^{-1}f\in p\mathcal T^0,\qquad Ua^*=\eta a^* .
$$
The inverse exists by the geometric series. Write $g_0=R_0 1-\beta g$. Then for every multiplier $N$ and $s\ge1$
$$
\begin{aligned}
 F(Np^s)-\gamma F(Np^{s-1})
   &=\beta\eta^{s-1}\mathcal L_N a^*
      -N^d A_N p^{d(s-1)}(S^{s-1}g_0)(N).                                \tag{7}
\end{aligned}
$$
This follows by iterating $U\mathcal D=p^d\mathcal D S$ from $U1-\gamma1=\beta a^*+\mathcal D g_0$, then using $\mathcal L_N\mathcal D g_0=-N^d A_N g_0(N)$.

A useful consequence of (7) is a uniform bound $ws-(w-h)$ for the valuation. More precisely, if $v_p(\beta)\ge w-k$ and $R_0 1\in p^{w-k}\mathcal T^0$ for some $k\ge0$, the valuation is at least $ws-k$. For a fixed $N$, sharp precision $ws$ for all $s$ is then equivalent to
$$
 v_p(\beta\mathcal L_N a^*)\ge w,\qquad
 v_p(N^d A_N (S^j g_0)(N))\ge w-j\quad(0\le j<k).                       \tag{8}
$$
Indeed the second term in (7) has sufficient precision automatically for $s-1\ge k$, so the first requirement is necessary and the rest follows by subtraction. Equivalently one may simply test $s=1,\ldots,k+1$. The value $k=w-h$ is always available by (1) and (2).

## 5. No loss at all in the first tail

In fact
$$
                       R_0 1\in p^w\mathcal T^0 .                        \tag{9}
$$
We use the trace lemma of the separate note, with $f=1$. Put
$$
 J_i=[X^i]P(p/X)\mathcal H_1(X),\qquad
 \Psi(z)=z^{-\delta}P(1/z),\quad P(0)=1.
$$
We always have $v_p(J_i)\ge\max(0,-i)$. Suppose to the contrary that the Gauss valuation of $R_0 1$ is $w-c$ for a positive integer $c$. Write $a_0=v_p(d-2)$. Since the top coefficient of $B1$ has valuation at least $w-c$, the last row in §2 yields $v_p(\beta)\ge w-c-a_0$. Consequently, from $U1=\gamma 1+\beta a+\mathcal D R_0 1$ we obtain
$$
              v_p(J_i)\ \ge\ w-c-a_0-i\qquad (i\ge1).                  \tag{10}
$$
Indeed $p^iJ_i$ is the coefficient of $z^i$ in $P(1/z)U1$ and the constant input $\gamma$ contributes nothing at positive indices.

**Locating a possible loss.** For some $n\ge0$, setting $A_0=\delta+n$ and $t=v_p(A_0)$, we must have
$$
              t\ge n+c,\qquad v_p(J_{w+n})\le t-n-c .                  \tag{11}
$$
To prove this, expand $\Psi U1$ in ordinary powers at infinity. Its terms of degrees at least $\delta-1$ are $p^{w+n}J_{w+n}z^{\delta-1+n}$, $n\ge0$. A primitive for $1-E$, down to degree $\delta$, is given by taking the terms of those degrees in
$$
      -\frac{\partial}{\exp(\partial)-1}
           \sum_{n\ge0}\frac{p^{w+n}J_{w+n}}{\delta+n}\,z^{\delta+n},
         \qquad \partial=\frac{d}{dz}.
$$
Indeed $E=\exp(\partial)$ on formal powers. The coefficient of $T^k$ in $T/(\exp(T)-1)$ has valuation at least $-k/(p-1)$ by inversion of the series with coefficients $1/(k+1)!$. For $1\le k\le n$, applying $\partial^k$ cancels the denominator $\delta+n$ and the remaining falling product is integral. The valuation of this contribution is at least $w+n-k/(p-1)\ge w$. All sums for a fixed coefficient converge by these estimates and the logarithmic bound for $v_p(\delta+n)$. Dividing the primitive by $z^d\Psi$ and keeping the polynomial part termwise computes $R_0 1$, as in §1. This division adds no loss. Thus some contribution with $k=0$ must satisfy (11).

Fix such an $n$ and put $L_0=t-n-c+1\ge1$. We will show $v_p(J_{w+n})\ge L_0$, contradicting (11). Note first that
$$
                 a_0=v_p(n+1)\le n ,
$$
since $d-2=2A_0-2(n+1)$ and $t\ge n+1>v_p(n+1)$.

**First trace.** The trace lemma at $i=w+n>D$ gives
$$
        J_i+\sum_{k\ge1}\binom{A_0+k-1}{k}J_{i-k(p-1)}
                                  \in p^{t+1}\mathbf Z_p .             \tag{12}
$$
Write $j=i-k(p-1)$ and $u=v_p(k)$. The binomial coefficient has valuation at least $t-u$ by extracting $A_0/k$. Every term on the left except $J_i$ has valuation at least $L_0$, with at most one exception, as follows.

* For $j>0$ it suffices to consider $u\ge n+c$. Then (10) gives $v_p(J_j)\ge k(p-1)-n-c-a_0\ge u-n-c+1$, since $k(p-1)\ge u+a_0+1$.
* For $j=0$ the identity $k(p-1)=2A_0-n-1$ gives $u=v_p(n+1)\le n$.
* For $j=-m<0$ use $v_p(J_j)\ge m$. We need only consider $m<L_0$. If $m\ne n+1$, then $k(p-1)=2A_0+m-n-1$ gives $u=v_p(m-n-1)$, since $0<|m-n-1|<p^t$. In particular $u\le m+n$, which suffices.

**Second trace.** The only remaining term has $m=n+1<L_0$ and $p-1\mid 2A_0$. In particular $t\ge 2n+c+1\ge2$. Write $2A_0=C_0(p-1)p^t$ with $C_0$ a positive integer. Set
$$
 k'=(\lfloor p C_0/2\rfloor+1)p^{t-1},\qquad
 i'=(p-1)k'-n-1,\qquad A'=i'+1-\delta .
$$
Then $A'=\epsilon(p-1)p^{t-1}$, with $\epsilon=1$ for even $C_0$ and $\epsilon=1/2$ for odd $C_0$. In particular $v_p(A')=t-1$, $i'>D$, and
$$
 w-i'=\delta-A'=A_0-n-A'\ge (p-1)^2p^{t-1}/2-n .
$$
Apply (12) with $i',A'$ and modulus $p^t$ instead. The coefficient of $J_{-n-1}$ is a unit. In fact, for $s_0=\lfloor C_0/2\rfloor$ we have
$$
       A'+k'-1=s_0p^t+p^t-1,\qquad
             s_0p^t\le k'<(s_0+1)p^t ,
$$
so this is Lucas' criterion.

All other terms of the second trace have valuation at least $L_0$. For positive indices, including $i'$, use (10) and $(p-1)^2p^{t-1}/2\ge t+1+a_0$, since $a_0\le n<t$. Index zero is possible only for $p-1\mid n+1$, hence $n\ge1$, and then $u=v_p(n+1)\le n-1$. For negative indices $-m$ with $1\le m<L_0$ and $m\ne n+1$, again $u=v_p(m-n-1)$ since $0<|m-n-1|<p^{t-1}$. Here $u\le m+n-1$, because $|m-n-1|\le m+n$. Thus $t-1-u+m\ge t-n\ge L_0$. This proves $J_{-n-1}\in p^{L_0}\mathbf Z_p$ as well. The first trace now contradicts (11), proving (9).

## 6. The top row and the conclusion

**Theorem.** In the setting of §1, for every odd prime $p<d-1$,
$$
     F(Np^s)-\gamma F(Np^{s-1})\in p^{ws}\mathbf Z_p
                                  \qquad(N,s\ge1).                     \tag{13}
$$
Moreover $p\mid d-2$ is impossible for such an ordinary two-dimensional extreme factor.

By (9), (2)–(4) hold with $h=d-2-a_0$, where $a_0=v_p(d-2)$. This $h$ exceeds $D$. Indeed $d\ge5$ and $v_p(d-2)<(d-2)/2$.

First suppose $p\mid d-2$. Write $z_0=(d-2)/p$. We have already excluded $z_0=1$ in §3. For $z_0\ge2$ we produce a nonzero coefficient of $G$ of degree $(p-1)j$ in the forbidden range
$$
                       z_0/2<j< (p z_0-a_0)/(p-1).
$$
If $z_0$ is odd, take $p^b\le z_0<p^{b+1}$ and $j=(z_0+p^b)/2$. Then $j\le z_0$ and $a_0=1+v_p(z_0)<z_0$. Since $pj-\delta=p^{b+1}/2-1$, the first $b+1$ base-$p$ digits of the upper argument in (5) are all $p-1$. Lucas' test applies because $j<p^{b+1}$. For $z_0=2q$ even, take the positive integer $j$ with $j-\lfloor j/p\rfloor=q+1$ and $p\nmid j$. It exists since the nonmultiples of $p$ enumerate these successive values once each. The upper argument is $pj-\delta=p(\lfloor j/p\rfloor+1)-1$, again satisfying Lucas' test. Here $j>q$. If $q=1$, then $j=2$ works. For $q\ge2$, use $(p-1)j\le p(q+1)-1$ and $a_0=1+v_p(q)\le q$. Both cases contradict (4).

We now have $a_0=0$ and $h=d-2=w-1$. We claim that the coefficient of degree $w-1$ of $\mathcal H_1$ vanishes modulo $p$. If it were nonzero, the first index above $D$ with nonzero coefficient in $G$ would be exactly $d-2$ by (4). In particular $p\nmid d$ by (5), since otherwise all degrees in the support are divisible by $p$. Write $n=(d-2)/(p-1)$, an integer. We have $n>1$ since $p<d-1$, and $n\ne2$ since that would give $d=2p$. Also $p\nmid n$.

Set $M=pn-\delta=(p+1)n/2-1$. By (5) the digits of $n$ are each at most the corresponding digits of $M$. There is some position $r\ge1$ at which the latter digit is strictly larger. Indeed $M-n\ge p$ for $n\ge3$ with $p\nmid n$ (when $p=3$ use $n\ge4$). Let $j<r$ be the highest position below $r$ at which $n$ has a nonzero digit. Such a position exists as $p\nmid n$. Then
$$
      n'=n-p^j\quad\text{has digits at most those of}\quad
      pn'-\delta=M-p^{j+1}.
$$
To verify this, decrement the first nonzero digit of $M$ at or above $j+1$, borrowing across zeros if necessary. That digit is at or below $r$, and exceeds the corresponding digit of $n$ since all digits of $n$ strictly between $j$ and $r$ are zero. All lower comparisons are preserved.

Finally $M\ge p^{j+1}$ implies $pn'\ge\delta$, so $n'(p-1)>D$. This gives an earlier nonzero coefficient above $D$, by (5), contradicting (4). Thus $[X^{w-1}]\mathcal H_1$ vanishes modulo $p$. From (9) and the top coefficient of $x=\beta a$ in §2, now with $\delta-1$ a unit, we conclude $\beta\in p^w\mathbf Z_p$. Formula (7) proves (13).

The separate endpoint $p=d-1$ was not used in this argument. At that endpoint $n=1$ in the last argument and the Lucas descent is unavailable. In particular the theorem does not discard the endpoint's first-layer condition.
