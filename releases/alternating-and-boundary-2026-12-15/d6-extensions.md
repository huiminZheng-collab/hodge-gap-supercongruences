# Full, half and reciprocal sixth-power sums

Research note for independent review, 15 December 2026. All notation and numbered references below refer to the [companion paper](../d6-unit-root-2026-12-15/paper/d6_unit_root.pdf). This note assumes its results and supplies the additional arguments for different truncations.

## Three evaluations

Fix an odd prime $p$. Write $\alpha_j=4^{-j}\binom{2j}j$, $A_j=\alpha_j^6$ and let $a_p$ be the weight-six coefficient in §1. Put

$$
F(N)=\sum_{0\le j<N}A_j,\qquad
B(N)=\sum_{0\le j\le(N-1)/2}A_j\quad(N\text{ odd}),\qquad
W(N)=\sum_{j=1}^N(j\alpha_j)^{-6}.
$$

Set $\mathcal R(f,N)=f(p^2N)-a_pf(pN)+p^5 f(N)$ and $e_p=11-[p=5]$.

**Proposition 1.** Let $g=g_p=EG-DK-\mathcal V G$ be the series in §8 of the paper. Then $g\in p^{e_p}\mathbb Z_p\langle z\rangle$, and for every positive $N$ the following hold, with the middle identity restricted to odd $N$.

$$
\begin{aligned}
\frac{\mathcal R(F,N)}{(N\alpha_N)^6}&=g(N),\\
\frac{\mathcal R(B,N)}{((N/2)\alpha_{(N-1)/2})^6}&=-g(-N/2),\\
J(N):=A_N\big(p^{12}W(p^2N)-a_p p^6W(pN)+p^5W(N)\big)&=A_Ng(0)-g(-N).
\end{aligned}
$$

The last identity in particular gives $J(N)\in p^{e_p}\mathbb Z_p$ despite the denominators of the individual sums. The factor $A_N$ is part of the assertion.

**Proof of the half-length identity.** The full identity is Theorem 1.1. Use $\mathcal U,\mathcal V,\mathcal T$ from §2, $\mathcal I h(z)=h(-1/2-z)$ and $\mathcal K h(z)=h(1/2-z)$. For $h=1,P$ write

$$
\mathcal U h=\Phi h+\mathcal T H_h,\qquad H_1=G,\quad H_P=K.
$$

Let $M_h(z)$ be the part of $\mathcal U h$ indexed by $t>n=(p-1)/2$. Equation (4.4) gives $M_h(z)=(z+1/2)^6 Q_h(z)$, where $Q_h(-3/2-z)=Q_h(z)$. The complementary part is $\mathcal I$-invariant, as is $\Phi h$. Consequently

$$
\mathcal T(H_h+\mathcal K H_h)=M_h-\mathcal I M_h=-\mathcal T(Q_h(z-1)).
$$

The translation on the right is defined on restricted series. The kernel of $\mathcal T$ there is zero. Evaluating at zero forces the value of a kernel element at $1$ to be zero, and induction forces vanishing at every positive integer. These integers are dense in $\mathbb Z_p$. Hence $H_h(z)+H_h(1/2-z)=-Q_h(z-1)$.

For $u=(N-1)/2$, put $B_h(N)=\sum_{j=0}^u A_jh(j)$. Group the digits in $B_h(pN)$. The last block has indices only up to $n$. Using (2.5) and $A_{u+1}(u+1)^6=A_u(N/2)^6$ gives

$$
\begin{aligned}
 B_h(pN)-B_{\Phi h}(N)
  &=-A_u(N/2)^6\big(H_h(u+1)+Q_h(u)\big)\\
  &= A_u(N/2)^6 H_h(-N/2).
\end{aligned}
$$

Pairing the digits $0,n$ in the first reflection of §4.2 gives
$A_{(pN-1)/2}/A_u=U_n(u)^6=U_0(-N/2)^6$.
Apply the last block formula twice. The contribution of the upper error is $\mathcal V G(-N/2)$ after factoring out $A_u(N/2)^6$. The lower errors contribute $(A-a_p)G+DK=-EG+DK$ at $-N/2$, where $A$ without an index denotes the matrix entry in (4.6). The remaining vector in the plane vanishes by Proposition 7.1. This gives exactly $-g(-N/2)$.

**Proof of the reciprocal identity.** For $j\ge1$ and $0\le t<p$ the digit weight satisfies

$$
 U_t(-j)=\frac{pj\alpha_j}{(pj-t)\alpha_{pj-t}}.
$$

At $t=0$ this follows from $f(X)f(-X)=1$ and the positive integer digit identity. The quotient of the right sides for $t+1$ and $t$ is $(pj-t-1/2)/(pj-t-1)$, as required. Define $W_h(N)=\sum_{j=1}^N (j\alpha_j)^{-6}h(-j)$. The intervals $pj-t$ partition $1,\ldots,pN$, so

$$
 W_{\mathcal U h}(N)=p^6W_h(pN),\qquad
 W_{\mathcal T h}(N)=A_N^{-1}h(-N)-h(0).
$$

The second equality telescopes by $(j-1/2)/\alpha_j=j/\alpha_{j-1}$. Apply $W$ to $\mathcal U^2 1-a_p\mathcal U1+p^5=-\mathcal T g$ and multiply by $A_N$. This finishes the proof.

## Consequences for half truncations

**Corollary 2.** For every positive odd $N$,

$$
 B(pN)\equiv a_p B(N)\pmod {p^5},\qquad
 v_p(\mathcal R(B,N))\ge e_p+6v_p(N\alpha_{(N-1)/2}).
$$

Indeed the first discrepancy equals $D B_P(N)-E B(N)+A_u(N/2)^6G(-N/2)$. For $p=5$ use the termwise divisibility $5\mid P(j)A_j$ in §4.3. The second assertion follows from Proposition 1. As in Corollary 1.2, for $p\nmid a_p$ and $\gamma_p$ the unit root of $X^2-a_p X+p^5$, one obtains for all odd positive $m$ and $s\ge1$

$$
 B(mp^s)\equiv\gamma_p B(mp^{s-1})\pmod{p^{5s}}.
$$

In particular the ratio with $m=1$ is well defined at every step. This proof uses the change of the last block at both levels. Replacing the full sum by the half sum separately in each term would need an estimate for the discarded tail that is too strong in general.

For $p=3,7,59,97$ let $\ell,\rho_p$ be as in Corollary 8.2. Its simple-root argument holds at all $p$-adic inputs, giving

$$
 v_p(\mathcal R(B,N))=\ell+6v_p(N\alpha_{(N-1)/2})+v_p(N+2\rho_p).
$$

At $5$ the value is $10+6v_5(N\alpha_{(N-1)/2})$. Also, at the four simple-root primes,

$$
 v_p\left(\frac{\mathcal R(F,N)}{(N\alpha_N)^6}
 +\frac{\mathcal R(B,N)}{((N/2)\alpha_{(N-1)/2})^6}\right)
 =\ell+v_p(3N).
$$

Indeed the difference quotient of $p^{-\ell}g$ at $N$ and $-N/2$ reduces to its nonzero slope modulo $p$. The factor $3$ in this formula is necessary even at $p=3$.

## Interpolation from positive full truncations

Put $U_i^*= \mathcal R(F,iN)/(iN\alpha_{iN})^6$. For $k\ge1$ and $1\le i\le k$ define the Lagrange polynomial

$$
 L_i(x)=\prod_{\substack{1\le j\le k\\j\ne i}}\frac{x-j}{i-j}
 =\binom{x-1}{i-1}\binom{k-x}{k-i}.
$$

It takes integral values on $\mathbb Z_p$ by continuity from the ordinary integer binomial coefficients. Let $s_p(a)$ be the digit sum in base $p$. Define

$
\begin{aligned}
 d_{p,1}&=e_p+[p\ge11\text{ or }p=5],\\
 d_{p,k}&=e_p+1+[p\ge5]\quad(k\ge2),\\
 b_{p,k}&=\max\left(d_{p,k},\ k+10-[p=5]-\left\lfloor\frac{s_p(k+2)}{p-1}\right\rfloor\right).
\end{aligned}
$

**Proposition 3.** For all $k,N\ge1$ one has

$$
 J(N)\equiv\sum_{i=1}^k(-1)^{i-1}
 \left(A_N\binom{k}{i}-i\binom{k+1}{i+1}\right)U_i^*
 \pmod{p^{b_{p,k}}N^k k!\,\mathbb Z_p}.
$$

For odd $N$ one also has

$$
 -\frac{\mathcal R(B,N)}{((N/2)\alpha_{(N-1)/2})^6}
 \equiv \sum_{i=1}^k L_i(-1/2)U_i^*
 \pmod{p^{b_{p,k}}N^k(2k+1)!!\,\mathbb Z_p}.
$$

Here $(2k+1)!!=1\cdot3\cdots(2k+1)$. In particular, at fixed $p,N$ both approximations converge as $k$ grows, including when $N$ is a unit.

**Proof.** First all coefficients of $g$ in degrees at least $k$ belong to $p^{d_{p,k}}\mathbb Z_p$. For $p\ne5$ this is Proposition 8.1. For $p=5$ use the constant first digit in Corollary 8.2. The proof of Proposition 8.1 gives $G,K$ affine modulo $5^8$. Since $D\in5^4\mathbb Z_5$, $E\in5^5\mathbb Z_5$ and $\mathcal VG\in5^{12}\mathbb Z_5\langle z\rangle$, the reduction of $5^{-10}g$ is affine modulo $5^2$ as well.

There is a further bound that grows with the order. To obtain any coefficient of degree at least $k$ in $G$ or $K$ by the division of §3, only input degrees $j\ge k+5$ contribute. The divisors needed down to this degree are at most the consecutive list $j-2,\ldots,k+3$. By the row bound in §2 each contribution has valuation at least

$
 j-v_p((j-2)!)+v_p((k+2)!)
 \ \ge\ k+5-\left\lfloor\frac{k+2}{p-1}\right\rfloor+v_p((k+2)!)
 = k+5-\left\lfloor\frac{s_p(k+2)}{p-1}\right\rfloor .
$

Here $j-\lfloor(j-3)/(p-1)\rfloor$ is nondecreasing and the last step is Legendre's formula. Multiplication by $E$ or $D$ adds at least $5-[p=5]$ and the corresponding coefficients of $\mathcal V G$ have valuation at least $12+k$. Thus $g$ satisfies the asserted bound $b_{p,k}$ in all degrees at least $k$.

 Let $x=0,-1$ or $-1/2$. Interpolating $g(Nx)$ on the nodes $1,\ldots,k$ reproduces all lower terms exactly. For $j\ge k$ the monic division of $x^j$ by $\prod_{i=1}^k(x-i)$ has integral quotient and interpolating remainder. The quotients take integral values at $x$, and multiplication by the coefficients of $g$ gives a convergent sum. Therefore

$$
 g(Nx)-\sum_i L_i(x)g(iN)\ \in\
 p^{b_{p,k}}N^k\prod_{i=1}^k(x-i)\,\mathbb Z_p .
$$

At $0$ and $-1$ the products are signed $k!$ and $(k+1)!$, respectively. Also $L_i(0)=(-1)^{i-1}\binom{k}{i}$ and $L_i(-1)=(-1)^{i-1}i\binom{k+1}{i+1}$. At $-1/2$ the product is $(-1)^k(2k+1)!!/2^k$. Apply Proposition 1.

## How to check the formulas

Run `python -B check_d6_extensions.py` in this directory. The program keeps the unit and valuation of each central coefficient separately. It clears reciprocal denominators with $p^{6B}$, where $B=\lfloor\log_p(2p^2 kN_{\max})\rfloor$ for the largest interpolation order. Indeed $v_p(j\alpha_j)\le\lfloor\log_p(2j)\rfloor$, since the first $v_p(j)$ summands in Legendre's formula for the central binomial coefficient vanish. The working modulus includes this loss, with 38 digits remaining. Small cases are checked independently over the rationals. The tests use both interpolation laws at orders one through six. These calculations support the identities over a finite range. All propositions here depend on the companion manuscript, and no independent peer review is claimed.
