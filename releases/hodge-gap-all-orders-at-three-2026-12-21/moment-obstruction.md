# A gap bound independent of the number of half parameters

Work at $+1$ with complete primitive rational upper orbits, all lower parameters one and good odd $p$. Use $A_n,F(N),U,\gamma$ as in [the digit note](digits.md). Let $a\ge1$ count upper entries divisible by $p$, including multiplicities. Then $F(p)\equiv1\bmod p$.

The input is the following weak necessary bound with an integer $r\ge1$:
$$
 v_p(E_{N,s})\ge rs-O_N(1)\qquad(N\ge1,\ s\to\infty),\qquad
 E_{N,s}=F(Np^s)-\gamma F(Np^{s-1}).
 \tag{1}
$$
For a geometric gap $r$ this follows from [geometric descent](../hodge-gap-descent-at-one-2026-12-20/descent.md) §1 under its hypotheses. All observations in (1) concern the **same** orbit of the initial vector.

## 1. A necessary condition in the power series lattice

Let $P(X)=\phi_0(X)$ be the zeroth digit weight and write $\operatorname{ord}$ for the minimum valuation of the coefficients in $\mathbf Z_p\langle z\rangle$. We claim
$$
       \operatorname{ord}\big(P(pz)-1\big)\ \ge\ L:=\min(r,a).      \tag{2}
$$
All positive digit weights $\phi_b(pz)$ have order at least $a$, by the product formula. Consequently $Ug\equiv P(pz)g(pz)\bmod p^a$ on the integral ball. Set $cg=g-g(0)$, $Z=z\mathbf Z_p\langle z\rangle$. As in the digit note use the integral unit functional $\lambda$, $\lambda(1)=1$, $\lambda U=\gamma\lambda$, and $Jg=g-\lambda(g)$ on $Z$. Then $\lambda(Z)\subset p^a\mathbf Z_p$. Indeed $(Ug)(0)\in p^a\mathbf Z_p$ on $Z$ and $cUg\in pZ$, so the eigenfunctional equation raises the divisibility on $Z$ by one until $a$ is reached. Thus, with $T=cUJ$ and $v=cU1$, we have
$$
      Tg\equiv P(pz)g(pz)\pmod{p^a},\qquad
      v\equiv P(pz)-1\pmod{p^a}.                              \tag{3}
$$
Also $E_{N,s}=\mathcal L_N JT^{s-1}v$ with $\mathcal L_N f=\sum_{j<N}A_j f(j)$. These identities use $JT=UJ$ and $Jv=(U-\gamma)1$. Every output row $i\ge1$ of $T$ and of $v$ has valuation at least $i$.

Suppose $b=\operatorname{ord}(v)<L$. The primitive vector $p^{-b}v$ is supported modulo $p$ on degrees $1,\ldots,b$. For every primitive $g\in Z$ with such support, some coefficient of index at most $b$ is a unit, hence $\operatorname{ord}(g(pz))\le b$. Multiplication by $P(pz)$ preserves this order since $P(pz)$ is a unit. Formula (3) then gives $\operatorname{ord}(Tg)\le b<a$. The new primitive vector has the same support restriction by the row bounds. Therefore
$$
      d_s=\operatorname{ord}(T^{s-1}v)\le bs,\qquad
      g_s=p^{-d_s}T^{s-1}v,\qquad
      v_p([z^i]g_s)\ge\max(0,i-b).
$$
These primitive vectors lie in a compact set in the Gauss norm. This follows by taking subsequences of the first finitely many coefficients and using the uniform bound on the tails. A converging subsequence has a primitive limit $g\in Z$. By (1), $\mathcal L_N Jg=0$ for every fixed $N$. Taking successive differences gives $A_j(Jg)(j)=0$ for all $j\ge0$. Every $A_j$ is nonzero and these arguments accumulate at zero, forcing the analytic function $Jg$ to vanish identically. Since $cJg=g$, this contradicts primitivity. This proves (2) and its variant for $U1-1$ since $(U1)(0)\equiv1\bmod p^a$.

In particular, if $\operatorname{ord}(P(pz)-1)=b<a$, some **fixed** multiplier detects an infinite subsequence with $v_p(E_{N,s})\le bs+O(1)$. The same compactness argument proves this directly by choosing an observation nonzero on the limit.

## 2. At three, the first four nonlinear moments

Now $p=3$. Denote orbit denominators by $m\ge2$, repeated according to multiplicity. For an integer $j>0$ put $J_j(m)=\sum_{\ell\mid m}\mu(m/\ell)\ell^j$ (Jordan's totient), and write
$$
 C_\ell=\sum_{m:\ell\mid m}\mu(m/\ell)-[\,\ell=1\,]\sum_m\varphi(m),
 \quad \Lambda=\prod_\ell \ell^{\ell C_\ell},\quad
 L_j=\sum_\ell C_\ell\ell^j=\sum_m(J_j(m)-\varphi(m)).
$$
Here $\mu$ is the Möbius function and $L_1=0$. The full product of $(i/m)_n$ for $1\le i\le m$ equals $(mn)!/m^{mn}$. Möbius inversion and the lower parameters give
$$
       A_n=\Lambda^{-n}\prod_{\ell}(\ell n)!^{C_\ell}.
$$
Removing the multiples of three and using $L_1=0$ cancels the factor $6^{zL_1}$. For integers $z\ge0$ this yields
$$
 P(3z)=\frac{A_{3z}}{A_z}=\Lambda^{-2z}\prod_\ell G(\ell z)^{C_\ell},
 \qquad G(t)=\prod_{i=0}^{t-1}\left(1+\frac92 i(i+1)\right).
$$
Define $S_j(t)=\sum_{0\le i<t}(i(i+1))^j$ by its polynomial continuation. In the integral Tate algebra one has
$$
 \log P(3z)=-z\log(\Lambda^2)+\sum_\ell C_\ell H(\ell z),\qquad
 H(t)=\sum_{j\ge1}\frac{(-1)^{j-1}}{j}\left(\frac92\right)^j S_j(t).
 \tag{4}
$$
Indeed each coefficient of the $j$th summand has valuation at least
$2j-v_3(j)-\lfloor\log_3(2j+1)\rfloor$.
Expand the integer polynomial in the basis of falling factorials. Summation replaces $i^{\underline{l}}$ by $t^{\underline{l+1}}/(l+1)$. This proves convergence. Both sides of (4) agree on all nonnegative integers and hence agree identically. All logarithms taken here are of units in $1+3\mathbf Z_3$ or the corresponding Tate group.

The four valuations of $[t^i]H(t)$ for $i=3,5,7,9$ are exactly
$$
                      c_3=1,\quad c_5=4,\quad c_7=5,\quad c_9=6 .
$$
In fact the first contributing term for $i=2j+1$ has leading coefficient $(-1)^{j-1}(9/2)^j/(j(2j+1))$. The next possible ambiguity for $i=5$ is removed by $[t^5]S_3=-2/5$. The term $j=4$ has order at least six and all terms $j\ge5$ have order at least seven. For the latter check $j=5,6$ directly and bound both logarithmic losses by $\lfloor\log_3(2j+1)\rfloor$ thereafter.

By (2) the entire logarithm in (4) belongs to $3^L\mathbf Z_3\langle z\rangle$. The linear term of $H$ contributes zero to (4) by $L_1=0$. Thus
$$
  \Lambda^2\equiv1\bmod 3^L,\qquad
  v_3(L_i)\ge L-c_i\qquad(i=3,5,7,9).                          \tag{5}
$$
Use $v_3(\log u)=v_3(u-1)$ for $u\in1+3\mathbf Z_3$, immediate from the series.
