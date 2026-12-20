# Descent and sharp congruences on the fiber at one

## 1. Statement

We consider the point $+1$ of [Roberts–Rodriguez Villegas, Conjecture 1](https://arxiv.org/pdf/1803.10834v1#page=3). Let $d\ge3$, $w=d-1$, $e=\lfloor d/2\rfloor$, $\delta=d/2$. Let $\alpha=(a_1,\ldots,a_d)$ be rational in $(0,1)$, stable as a multiset under all units of the common denominator $m$, with the lower parameters all $1$. Write
$$
 A_k=\prod_{i=1}^d\frac{(a_i)_k}{k!},\qquad F(N)=\sum_{k=0}^{N-1}A_k.
$$
Let $p\nmid m$ be prime. We assume $F(p)\in\mathbf Z_p^\times$ for the congruences. The rank and the statements of exact cancellation do not need ordinarity, except where we single out the unit root.

Use the ordinary open Kummer cohomology $H$ of [the geometric calculation](geometry.md), with its rational permutation convention, and its weight-$w$ subspace $V$. In particular $V$ is the image from compact supports. Write $\Phi$ for Frobenius pullback on ordinary cohomology, $B=p^w\Phi^{-1}$ and $u_j$ for the class of $z^j$ in [the flag calculation](filtration.md). We use these precise geometric inputs:

* $u_0,\ldots,u_{w-1}$ are a basis, $\operatorname{Fil}^k H=\langle u_j:w-h_j\ge k\rangle$ with $h_j=j+\mathbf1_{j\ge e}$, and $u_0\in V$.
* Polynomial digit transfer modulo $\mathcal D$ induces $B$ in this basis. On $V$ there is a nondegenerate pairing of multiplier $p^w$. For even $d$, $H/V$ is a line on which $B$ has positive slope $e-1$. For odd $d$, $V=H$.

Here and below slope means the $p$-adic valuation, with $v_p(p)=1$. To apply the conclusions to another realization one must identify these objects or supply the corresponding inputs.

Let $A\subset V$ be an **actual** $\Phi$-stable subspace containing $u_0$. Give it the induced filtration. For the sharp estimate assume the following standard conditions of an extreme polarized factor:

1. The filtration degrees of $A$ lie in $[0,w]$, are symmetric under $k\mapsto w-k$, and the first positive degree is $r$. The top and bottom degrees occur with multiplicity one.
2. $V$ and $A$ are weakly admissible, and $A$ has a nondegenerate pairing of multiplier $p^w$ for $\Phi$. A sufficient source of these assumptions is a polarized filtered Frobenius splitting of the pure part into weakly admissible factors with $A$ containing the top line. In fact, under the stated assumptions the unit root automatically belongs to $A$. The quotient $V/A$ is weakly admissible with strictly positive minimum filtration degree by strictness and the one-dimensional bottom graded piece of $V$. Thus it has strictly positive Newton slopes.

The hypotheses include the usual case of an actual polarized motivic summand in this realization with the indicated crystalline comparison. We do not deduce the existence of such a summand from a single local polynomial. One may take $A=V$ when no finer splitting is specified and the same compatibility holds.

**Descent theorem.** Put $P_Z(T)=\det(1-TB\mid Z)$, also for quotients. Write $\gamma$ for the unique unit root. Then the following assertions hold.

1. At every allowed prime the numerator of the series of truncations contains the **entire** polynomial $P_{H/A}$, including multiplicities. This holds for every positive multiplier $N$. The corresponding exact factor of the pure part is $P_{V/A}$. More precisely the numerator is the Fredholm cofactor defined in §3, before any cancellations. This assertion uses only the actual stable subspace containing $u_0$.
2. For $p\ge d$ one has
$$
 \boxed{F(Np^s)-\gamma F(Np^{s-1})\in p^{rs}\mathbf Z_p\qquad(N,s\ge1).}      \tag{1}
$$
3. At every allowed prime, including $p<d$, for each fixed $N$ the assertion for all $s$ is equivalent to the same assertion for $1\le s\le2r-2$. This gives a finite check for each fixed datum and gap at all remaining primes. There is also a finite version for simultaneous $N$ in §5. Even without initial tests, putting
$$
 \ell=\sum_{\xi\text{ on }H/A}\max(0,r-v_p(\xi)),\qquad K=\binom r2-\ell ,
$$
with $\xi$ the eigenvalues of $B$ counted with multiplicity, gives $0\le K\in\mathbf Z$ and an unconditional-in-$s$ bound $rs-K$ under the stated geometric hypotheses. In particular if $K=0$ no tests are needed.

For $N=1$ all denominators $F(p^{s-1})$ are units, so (1) is the desired quotient formulation. The small-prime test is a theorem about a family with a **certified geometric gap**. Without that input failure at an arbitrarily late layer is possible, as in the earlier notebook hodge-gap-obstructions-2026-12-20. No uniform claim of the exact bound for the unchecked small primes is made here.

## 2. The operator at the singular parameter

Write $\mathcal T=\mathbf Q_p\langle z\rangle$ with unit ball $\mathcal T^0$. The digit weights, as in the geometric calculation, satisfy
$$
 \phi_b(pn)=A_{pn+b}/A_n,\qquad
 \phi_b(X)=\phi_0(X)\prod_i\frac{(X+a_i)_b}{(1+X)_b}\in\mathbf Z_p[[X]],\qquad
 \phi_0(0)=1 .
$$
Here $a\mapsto(a+[-a]_p)/p$ permutes the multiset, where brackets denote least nonnegative residues. In particular the $A_n$ are integral by digit recursion. For $Q(z)=\prod_i(z+a_i)$ set
$$
 U h(z)=\sum_{b=0}^{p-1}\phi_b(pz)h(pz+b),\quad
 \mathcal D f=z^d f(z)-Q(z) f(z+1),\quad S f(z)=\phi_0(pz)f(pz).
$$
For $h\in\mathcal T^0$, the coefficient of $z^j$ in $Uh$ and in $Sh$ lies in $p^j\mathbf Z_p$. This follows by binomial expansion on polynomials and continuity. We have
$$
 U\mathcal D=p^d\mathcal D S,\qquad
 \mathcal L_N U=\mathcal L_{pN},\qquad \mathcal L_N h=\sum_{n<N} A_n h(n).
 \tag{2}
$$
For the first identity telescope adjacent digits, using $Q(pz+p-1)\phi_{p-1}(pz)=p^d Q(z)\phi_0(p(z+1))$ at the last digit. The identity of weights follows on nonnegative integers and hence analytically. The second identity is just regrouping.

Let $P=\mathbf Q_p[z]_{<w}$. On polynomials write $h=\Pi h+\mathcal D\Delta h$ with $\Pi h\in P$. The leading term of $\mathcal D z^k$ is $-(k+\delta)z^{k+w}$. Thus this division is unique, although not necessarily integral. For odd $p$ both outputs on $z^i$, $i\ge w$, lose at most
$$
                 b_i=\sum_{k=0}^{i-w}v_p(d+2k)
$$
digits by downward elimination. For each power $p^j\le d+2(i-w)$ at most $(i-w+1)/p^j+1$ terms count, so $b_i\le i/(p-1)+O_d(\log(i+2))$. The output degrees are at most $w-1$ and $i-w$, respectively. Consequently $\Pi,\Delta$ apply to $Uh,Sh$ and to $\mathcal D Sh$, with the infinite part still overconvergent, and the identities for division pass to these inputs by polynomial approximation. In the identity $\Delta\mathcal D Sh=Sh$, approximate $Sh$ by its partial sums. Its tail coefficient bounds remain of slope one up to a fixed additive loss after applying $\mathcal D$.

For $p=2$, the hypotheses force even $d=2e$, since all primitive fraction orbits of odd denominator greater than one have even size. We give the improved estimate for even $d$ at any allowed prime. It uses the residue at infinity of the earlier notebook, adapted from [Blanco Gómez's four-parameter method](https://doi.org/10.5281/zenodo.25032501). There exists a series
$$
 \Psi(z)\in z^{-e}(1+z^{-1}\mathbf Z_p[[z^{-1}]]),\qquad
 (z+1)^d\Psi(z+1)=Q(z)\Psi(z).
$$
The notation for the first expression means a series with leading coefficient one. Indeed take the coefficientwise limit at infinity of
$$
 \frac{\prod_i\prod_{1\le j\le[a_i-1]_{p^l}}(z+j)}
      {\prod_{0\le j<p^l}(z+j)^e}.
$$
The complementary indices add to $p^l-1$ in each pair. On passing to $l+1$ the numerator and denominator each acquire $e(p-1)$ complete blocks modulo $p^l$, giving coefficientwise stability after factoring out $z^{-e}$. Taking the ratio at $z+1$ and $z$ proves the equation.

For a monomial $h=z^i$ write $R=z^d\Psi$, $E f(z)=f(z+1)$. Then $\Psi\mathcal D f=(1-E)Rf$. Take the terms of $\Psi h$ of degree at least $e-1$ and take a polynomial primitive $v$ for $1-E$ of those terms, working with the falling factorial basis. The changes of basis are integral, and the primitive of the falling factorial of degree $k$ divides the next one by $-(k+1)$. Put $f$ equal to the nonnegative part of $v/R$ at infinity. Then $Rf-v$ has degree at most $e-1$, so $(1-E)(Rf-v)$ has degree at most $e-2$. This gives $\deg(h-\mathcal D f)\le2e-2$, as required. The loss is at most $\lfloor\log_p(i+1)\rfloor$ for $i\ge w$. This proves the same continuity assertions at two.

Use the bounded maps
$$
 J:P\oplus\mathcal T\to\mathcal T,\quad J(a,f)=a+\mathcal Df,\qquad
 K_0:\mathcal T\to P\oplus\mathcal T,\quad K_0h=(\Pi Uh,\Delta Uh).
$$
We now have
$$
 U=JK_0,\qquad \widehat U=K_0J=
 \begin{pmatrix}B&0\\ R_0&p^d S\end{pmatrix},\quad
 B=\Pi U|_P,\qquad R_0=\Delta U|_P .                                   \tag{3}
$$
Here $K_0$ is a norm limit of finite rank maps by truncating the rows of $U$ before division. We have used (2) and division on $Sh$, without claiming that $\mathcal D$ has a bounded inverse on its image in the whole Tate algebra. The class map from the geometric calculation kills $\mathcal D\Delta Uh$ because $\Delta Uh$ is overconvergent, so the upper left block is exactly the $B$ in §1.

## 3. Exact cancellation on the pure part

For a norm limit of finite rank maps in these spaces use the Fredholm determinant, computed by principal minors when the rows tend uniformly to zero. The identities below can also be read coefficientwise by first taking finite-rank approximants. For fixed degree $k$, the determinant coefficient is continuous for the operator norm: on finite matrices the ultrametric bound on the difference is the norm of the difference times the maximum of the two norms to the power $k-1$. The same proof by truncating output rows applies to our operators and their finite-rank approximants. In particular $\det(1-TJK_0)=\det(1-TK_0J)$ by the finite-rank identity. Thus
$$
 \mathscr A(T):=\det(1-TU)=P_H(T)\prod_{j\ge d}(1-p^jT).                 \tag{4}
$$
The lower diagonal block has the indicated determinant by triangularity. The product converges for all $p$-adic $T$. Row divisibility gives $\mathscr A\equiv1-F(p)T\bmod p$, and $F(p^s)\equiv F(p)^s\bmod p$ by digit recursion. In the ordinary case there is a unique simple unit eigenvalue of $B$. It comes from $V$, because $H/V$ has positive slope when present. The pairing on $V$ identifies the characteristic polynomials of $B$ and $\Phi$ there, and the same holds on $A$. Hence this unit eigenvalue is $\gamma$ in the notation of §1.

Define
$$
 G_N(T)=\mathcal L_N(1-TU)^{-1}1=\sum_{s\ge0}F(Np^s)T^s,\qquad
 \mathscr B_N=\mathscr A\,G_N.
$$
For $N=1$ this is the determinant obtained by deleting the constant row and column of $U$. For arbitrary $N$, use
$$
  \mathscr B_N=[x]\det(1-TU+x\,1\mathcal L_N).
$$
The coefficient of $T^i$ on the right is a sum of minors with the constant row occupied by $\mathcal L_N$ and $i$ distinct positive rows of $U$. In particular
$$
              v_p([T^i]\mathscr B_N)\ge H_i:=i(i+1)/2 .                  \tag{5}
$$
This is independent of $N$ and does not require $F(N)$ to be a unit.

Now $1=J(1,0)$ and $UJ=J\widehat U$. The vector $(1,0)$ belongs to the stable space $A\oplus\mathcal T$ in (3). Computing $G_N$ there with output functional $\mathcal L_N J$ gives
$$
                 \mathscr B_N=P_{H/A}\,\mathscr E_N,                    \tag{6}
$$
where $\mathscr E_N$ is the cofactor of the restricted operator. It is entire, since in any basis of $A$ the tail rows of the lower block tend to zero, giving coefficients of valuation growing faster than linearly. This argument counts all multiplicities even for nonsplit extensions and repeated eigenvalues. In particular $P_{V/A}$ is removed in full. For even $d$ the remaining quotient $H/V$ accounts for the previously known residue line. Neither the complementary summand nor its projector has to be integral.

## 4. Large primes, including the endpoint

Assume $p\ge d$. On $L=\mathbf Z_p[z]_{<w}$ we claim
$$
                 B L\subseteq\sum_{j=0}^{w-1}p^{h_j}\mathbf Z_p z^j,
       \qquad     R_0 L\subseteq p^w\mathcal T^0.                         \tag{7}
$$
Here $h_j=j+\mathbf1_{j\ge e}$ is the jump dictated by the Hodge flag.

For a polynomial $a\in L$ write $Ua(z)=\mathcal H_a(pz)$. Put
$$
 D_0(Y)=\prod_i\binom{Y+[a_i-1]_p}{[a_i-1]_p}.
$$
Modulo $p$ one has
$$
 \mathcal H_a(X)\equiv(1-X^{p-1})^{-\delta}
                   \sum_{b\in\mathbf F_p}D_0(X+b)a(X+b).                \tag{8}
$$
Indeed, in the product for $\phi_0(X)$ over the indices $1\le k\le[a_i-1]_{p^l}$ with $p\nmid k$, normalized by their constant factors, each full block contributes $1-X^{p-1}$ modulo $p$. The number of full blocks, summed over $i$, is $\delta(p^{l-1}-1)$ by complementarity. For each fixed coefficient take the $p$-adic limit of that binomial exponent. The remaining block gives $D_0$, and the factors $(X+a_i)_b/(1+X)_b$ translate it by $b$. This proves (8), also when $\delta$ is a half-integer.

The sum in (8) is a polynomial in $X^p-X$. Its degree in $X$ is at most
$$
                 (\delta-1)(p-1)+d-2=(\delta-1)(p+1)
$$
because summing translates lowers degree by at least $p-1$. The degree in $X^p-X$ is less than $e$ for $p\ge d$. Therefore the coefficients of $\mathcal H_a$ of degrees $e$ through $d-2$ vanish modulo $p$. If $p=d$ the coefficient of degree $w=p-1$ also vanishes, because $\delta\equiv0\bmod p$ kills the first correction from the prefactor.

To account for division, a row of index $i=w+n$ loses at most $b_i$ digits. For $p>d$ we have $b_w=0$. For $n\ge1$ and $p\ge5$,
$$
 b_{w+n}\le v_p((d+2n)!)\le(d+2n-1)/(p-1)<n+1,
$$
so $b_{w+n}\le n$. When $p=d=3$ the bound before taking the strict inequality is $n+1$; for $n=1$ direct counting gives one, and for $n\ge2$ the omitted even term $6$ saves at least one. For $p=d$ one has $b_w=1$, compensated by the extra digit just proved. Thus all rows $i\ge w$ contribute inside $p^w$ to both outputs, proving (7).

The determinant of $B$ has valuation $\sum_j h_j$. Indeed the paired pure part contributes $w\dim V/2$, and the extra line contributes $e-1$ when present. Thus the row-normalized matrix in (7) is unimodular and
$$
                 \Phi(L\cap\operatorname{Fil}^k H)\subseteq p^k L .
$$
Let $L_A=A\cap L$ and take an adapted basis $v_i$ for its induced filtration, containing $v_0=1$, with highest filtration degrees $k_i$. Such bases exist because intersections with subspaces are saturated. Then $p^{-k_i}\Phi v_i\in L_A$. Weak admissibility gives equality of the valuation of the determinant with $\sum_i k_i$, so these vectors are a basis of $L_A$. Applying $B$ yields
$$
                 B L_A=\sum_i p^{w-k_i}\mathbf Z_p v_i
                           \subseteq\mathbf Z_p1+p^r L_A.                \tag{9}
$$
This step avoids all denominators of a motivic projection.

It remains to carry (9) through the infinite tail. In $M=L_A\oplus\mathcal T^0$ put $v=(1,0)$, $a=\mathcal L_1J$, $M_0=M\cap\ker a$. We have $a(v)=1$ and every $\mathcal L_NJ$ is integral on $M$. By (3), (7), (9) and $r\le w$,
$$
           \widehat U M\subseteq\mathbf Z_p v+p^r M_0 .
$$
One subtracts the actual $a$-value, since a difference term may have nonzero constant. On $v+p^rM_0$ define $T(h)=\widehat U h/a(\widehat U h)$. The denominator is congruent to $F(p)$ modulo $p$. If $h-h'\in p^iM_0$, the nonconstant parts of the two outputs differ by an element of $p^{i+r}M_0$ and their denominators differ by a multiple of $p^i$. Consequently $T(h)-T(h')\in p^{i+r}M_0$. Writing $v_s=T^sv$, we get $v_s-v_{s-1}\in p^{rs}M_0$ and $a(\widehat U v_{s-1})-a(\widehat U v_\infty)\in p^{rs}\mathbf Z_p$. The limiting scalar is the unique unit eigenvalue $\gamma$, since the tail block contracts and the first component is nonzero. Now $\widehat U^s v=F(p^s)v_s$. Applying $\mathcal L_NJ$ proves (1).

## 5. All primes and the finite test

By weak admissibility and the pairing, every eigenvalue of $B$ on $A$ except $\gamma$ has valuation at least $r$. In fact the first two Newton slopes of $\Phi$ sum to at least $r$ by the Hodge polygon and the first slope is zero. Write
$$
 \mathscr C=\mathscr A/(1-\gamma T),\qquad
 \mathscr I=\frac{P_A(T)}{1-\gamma T}\prod_{j\ge d}(1-p^jT).
$$
Then $\mathscr C=P_{H/A}\mathscr I$. The rescaled $\mathscr I(t/p^r)$ is an integral formal unit, since $r<d$. The Gauss valuation of $P_{H/A}(t/p^r)$ is $-\ell$ by factoring over an extension, so $\ell$ is an integer. Likewise $v_p([T^i]\mathscr C)\ge H_i$: the coefficients of $\mathscr A$ have valuation at least $i(i-1)/2$ by the row bounds and one may divide backwards from the root $1/\gamma$. Explicitly,
$$
 [T^i]\mathscr C=-\sum_{k\ge i+1}\gamma^{i-k}[T^k]\mathscr A .
$$
It follows that $\ell\le\binom r2$ by the Gauss bound, since $\mathscr I(t/p^r)$ has Gauss valuation zero. By (5), (6) and multiplicativity of the Gauss valuation on restricted series,
$$
             v_{\rm Gauss}(\mathscr E_N(t/p^r))\ge-\binom r2+\ell=-K .
$$
Multiplying it by the inverse formal unit $\mathscr I(t/p^r)^{-1}$ preserves this lower bound. The resulting coefficients are $F(N)$ and the errors of (1) divided by $p^{rs}$. This gives the claimed bound.

If the first $2r-2$ normalized errors are integral, multiplication by the integral series $p^\ell\mathscr C(t/p^r)$ shows that $p^\ell\mathscr B_N(t/p^r)$ has integral coefficients through that degree. All subsequent coefficients are integral by (5), since $H_i-ri\ge0$ for $i\ge2r-1$. Factoring off $p^\ell P_{H/A}(t/p^r)$ of Gauss valuation zero in (6) proves that $\mathscr E_N(t/p^r)$ is integral. Hence all errors are integral after normalization. The reverse implication is immediate. The range may be shortened to the largest $i\ge1$ with $H_i-ri+\ell<0$, or zero if the set is empty.

For simultaneous multipliers one can check finitely many $N$ at each of the indicated layers. Put $J_s=rs$ and $g_s=(U^s-\gamma U^{s-1})1$. The error is $\mathcal L_Ng_s$. Taking successive differences reduces the test to $A_j g_s(j)\equiv0\bmod p^{J_s}$ for all $j\ge0$. It suffices to check $0\le j<p^{J_s}$. Indeed $g_s$ is integral in the Tate algebra and has the same value modulo $p^{J_s}$ at $j$ and its least residue $j_0$. Moreover
$$
 v_p(A_j)=\sum_{a\in\alpha}\sum_{b\ge1}
                 \mathbf1_{\,[j]_{p^b}>[-a]_{p^b}}\ge v_p(A_{j_0}).
$$
The terms for $b\le J_s$ agree and at higher levels the residue of $j$ is at least $j_0$. The sum is just the count of multiples of $p^b$ in the rising factorials after the denominator is removed. The unit root needed to any fixed precision can itself be computed from $\mathscr A$ by the digit matrix modulo the requested power and simple-root lifting. This makes the reduction effective once the geometric gap is certified.

## 6. The extra line, including at two

Here is the residue proof of the line used in §1, included to specify both the sign and the direction of Frobenius. It also appears in the earlier notebook. Let $d=2e$ and use the rational functions $R_l$ defining $\Psi$ in §2. Set
$$
 V_l(X)=
 \frac{\prod_i\prod_{1\le k\le[a_i-1]_{p^l},\ p\nmid k}(X+k)}
      {\prod_{1\le k<p^l,\ p\nmid k}(X+k)^e}.
$$
The same full-block argument shows convergence coefficient by coefficient to a unit series $V_\infty$. The ratio $V_\infty(X)/V_\infty(0)$ is $\phi_0(X)$, since translating by $pn$ leaves just the unit parts of the rising factorials divided by those of the factorials, and translating the complete denominator blocks contributes one in the limit. For each complementary pair $a,1-a$ its contribution to $V_l(0)$ is
$$
 \prod_{1\le j\le [-a]_{p^l},\ p\nmid j} \frac{j}{p^l-j}
 \equiv(-1)^{[-a]_{p^l}-\lfloor[-a]_{p^l}/p\rfloor}\pmod {p^l}.
$$
Thus $c=V_\infty(0)=\pm1$. The parity exponent is $[-a]_p$ for odd primes and $\lceil[-a]_4/2\rceil$ for $p=2$ and $l\ge2$.

Write $\Lambda(h)=[z^{-1}]h(z)\Psi(z)$, a continuous functional on $\mathcal T$. The difference identity of §2 implies $\Lambda\mathcal D=0$ by invariance of the formal residue under translation, first on polynomials and then by continuity. It is nonzero on $P$ since $\Lambda(z^{e-1})=1$. For polynomial $h$ one has
$$
 [z^{-1}]\sum_{b=0}^{p-1} h(pz+b)p^e R_l(pz+b)
          =p^{e-1}[y^{-1}]h(y)R_l(y).
$$
On the left use the Laurent norm at $|z|_p=p^{1/2}$, and on the right expand at infinity. In partial fractions each integer pole on the right contributes on the left only for the digit congruent to that pole modulo $p$, and only its simple-pole term contributes. Splitting off the multiples of $p$ gives
$$
 p^eR_l(pz)=R_{l-1}(z)V_l(pz),\qquad
 \frac{R_l(y+1)}{R_l(y)}=\frac{\prod_i(y+1+[a_i-1]_{p^l})}{(1+y)^d}
                                 \left(\frac y{y+p^l}\right)^e.
$$
Consequently $p^e R_l(pz+b)\to c\,\Psi(z)\phi_b(pz)$ in this Laurent norm. For the second identity take $y=pz+j$, $0\le j<b<p$. All $1+y$ are units and $y/(y+p^l)$ tends to one, including for $j=0$ by negative-power expansion. Bounded coefficients give uniform convergence of the two tails since $|z|_p>1>|pz|_p$. Thus
$$
                         \Lambda U=c p^{e-1}\Lambda .
$$
This descends to $B$ by division, and by the weights in the geometric calculation its kernel on $P$ is exactly $V$: all reciprocal roots for $V$ have complex absolute value $p^{w/2}$, different from $p^{e-1}$. This proves the assertion about $H/V$ without requiring a splitting of the mixed extension.
