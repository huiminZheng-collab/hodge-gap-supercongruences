# Low-degree kernels and corrected output lattices at one

**Anonymous research notes for review · 20 December 2026**

在超几何特殊纤维 $\tau=1$ 上，低次多项式平移和有核时，单射判据失效。配对恒等式仍能限制两个正交因子模 $p$ 后的公共向量。由此得到以下结果。

* 对任意阶和允许的奇素数，给出一个显式的高行修正。修正后，数字转移的输出格具有预期的全部权重。输入的滤过格保持原样。
* 对维数至少四的真实极端因子，若按次数逐行归一化的矩阵为整，或者下文更弱的交空间条件成立，则任意间隙和任意固定正乘子的全层精度等价于首层精度。这个结论允许平移和有非零核。一般阶还有按投影列分母计算的有限层判据。
* 在下述局部几何假设下，$3\le d\le31$ 的所有允许普通素数、所有可能间隙和所有正乘子均达到预期全层精度。这里无需在别的素数处实现同一因子。三组无穷参数族说明，即使一次核存在、两个主子式都消失、标准和的首层第二位失败，几何间隙也可能只能为一。

一般阶的整投影和锐精度仍有未解分支。本文没有构造出原猜想的反例。

## 1. Setting

We study the singular value $+1$ in [Roberts–Rodriguez Villegas, Conjecture 1](https://arxiv.org/pdf/1803.10834v1#page=3). Take $d\ge3$ upper parameters $\alpha$ in $(0,1)$, forming a multiset of complete primitive rational orbits, and all lower parameters equal to 1. Let $m$ be a common denominator and $p\nmid m$ prime. Set
$$
 A_n=\prod_{a\in\alpha}\frac{(a)_n}{n!},\quad F(N)=\sum_{0\le n<N}A_n,\quad
 w=d-1,\quad D=d-2,\quad \delta=d/2,\quad
 g=\lfloor w/2\rfloor,\quad e=\lfloor d/2\rfloor .
$$
Define $Q(z)=\prod_{a\in\alpha}(z+a)$. Use the digit operator $U$ and the polynomial quotient of the descent notes,
$$
 \phi_b(pn)=A_{pn+b}/A_n,\qquad
 Uh(z)=\sum_{0\le b<p}\phi_b(pz)h(pz+b),\qquad
 \mathcal D f=z^df(z)-Q(z)f(z+1).
$$
Here $\phi_b$ are the analytic digit functions there. The quotient transfer is $B=\Pi U$ with $\Pi$ the remainder modulo $\mathcal D$. Write $q_i(h)=p^{-i}[z^i]Uh\bmod p$, $q_{ij}=q_i(z^j)$ and $[x]_p$ for the least nonnegative residue. The polynomial translation map over $\mathbf F_p$ is
$$
      \mathcal J(h)(X)=\sum_{b\in\mathbf F_p}D_0(X+b)h(X+b),\qquad
      D_0(Y)=\prod_{a\in\alpha}\binom{Y+[a-1]_p}{[a-1]_p}.
$$
The low rows $0\le i<g$ are the coefficients of $(1-X^{p-1})^{-d/2}\mathcal J(h)(X)$ for odd $p$.

**Local geometric hypotheses for the congruences.** Use the ordinary open Kummer cohomology and comparison of the descent notes. Thus $H=\mathbf Q_p[z]_{<w}$, $B=p^w\Phi^{-1}$ for Frobenius pullback $\Phi$, and the filtration is the initial degree flag with grades $w-i-\mathbf1_{i\ge e}$. The pure weight-$w$ part $V$ is the image from compact supports. For odd $d$ it is $H$. For even $d$ it is the residue kernel with index $g$ omitted from its flag, and $B$ on $H/V$ has slope $e-1$. Assume an actual $\Phi$-stable subspace $A\subseteq V$ containing $1$ with the induced filtration. Assume weak admissibility of $V,A$, nondegenerate pairings of multiplier $p^w$ and symmetric Hodge degrees of $A$ with simple endpoints $0,w$. Its first positive Hodge degree is $r$. For the congruences require $F(p)\in\mathbf Z_p^\times$. Denote by $\gamma$ the unique unit eigenvalue of $B$. The desired statement is
$$
           E_{N,s}:=F(Np^s)-\gamma F(Np^{s-1})\in p^{rs}\mathbf Z_p
                          \qquad (N,s\ge1).                             \tag{*}
$$
For $N=1$ this gives the standard quotient statement since the denominators are units. An abstract factorization of a Frobenius polynomial or a finite-field kernel does not establish the assumed geometric subspace. We make no assertion of a largest possible exponent for individual primes.

## 2. Results and proof guide

1. **An output lattice in every order.** For odd $p$, take the self-dual lattice $L$ of the earlier small-prime notes with basis $b_i$ at the actual indices $I=\{0,\ldots,g-1\}\cup\{e,\ldots,D\}$. [The row correction](skew.md) gives
$$
          B=(1+R_0^*)\operatorname{diag}(p^{i+\mathbf1_{i\ge e}}) M_0
          \quad\text{on }L,\qquad M_0\in\mathrm{GL}_{2g}(\mathbf Z_p).
$$
   The correction maps low rows into high rows and can respect the pairing exactly. This assertion needs neither ordinarity nor a factor. The correction changes the output lattice and alone gives no filtered splitting on the original input lattice.
2. **The common reduction and the first layer.** Suppose $p$ odd and $M=\operatorname{diag}(p^{-i})B$ integral. [The paired minor argument](collision.md) proves that $\bar A\cap\overline{A^\perp}\subseteq\ker\bar M$. For $\dim A\ge4$, [the first-layer theorem](first-layer.md) gives $rs-1$ digits and reduces (*) for each fixed $N$ to $s=1$. For simultaneous multipliers it suffices to test that layer for $1\le N\le\min(r,q+1)$ with $q=\min_{a\in\alpha}[-a]_p$. At gap two with $A_1$ a unit, (*) for all multipliers is equivalent to $q_1(1)=0$.
3. **Allowing denominators.** [The elementary divisor criterion](defect.md) extends the first-layer theorem to the case that the common reduction misses the subspace $K_2$ of residues admitting lifts mapped by $M$ into $p^2 L$. It gives a low-row test for this and a bound even when it fails. The first-layer theorem holds for every $d\le p(p-1)+2$ and every odd $d\le p^2$ under the same factor and ordinary assumptions. At $d=p(p-1)+2$ the uncorrected $M$ already has a denominator. In a different direction, [the projected lattice](projected.md) and [its cofactors](projected-cofactors.md) give a test using at most the first $\max(0,u-m_0)$ layers in any order, where $p^u$ clears the orthogonal projector and $m_0$ counts upper parameters divisible by $p$. The column bounds can reduce the number further. These results assume $\dim A\ge4$.
4. **Local range.** [The projection equations and the prime five](bands.md), [the calculation at three](three.md) and [the remaining primes](local.md) give (*) for $3\le d\le31$ with no rank restriction and no auxiliary prime. This is an implication for each actual local gap. The earlier global range in the small-prime package identified gaps under additional hypotheses. Its count of rational data has a different meaning.
5. **Testing a possible counterexample.** In [three prime-power families](power-family.md) the linear polynomial $z-1/2$ belongs to the kernel and the first standard error is nonzero modulo $p^2$. The last two rows of the paired transfer exclude every actual gap greater than one. The examples warn against inferring geometry from low digit minors.

Notation is local to each proof. In skew.md and bands.md the symbols $R,M$ in the correction formula denote $R_0^*,M_0$ above. Elsewhere $R$ often denotes the common reduction. In bands.md and three.md $U$ is a finite matrix of low normalized rows. The gap in a two-dimensional extreme factor is $w$, which generally differs from two.

## 3. Earlier inputs and reproduction

Use the following archived packages in this repository, each at its indicated commit. No earlier package is modified.

* *Geometric descent for hypergeometric truncations at one*, folder hodge-gap-descent-at-one-2026-12-20, commit 79025645811798a3b53fdcf58365f6605a0cedb2. See geometry.md, filtration.md, descent.md, dyadic.md and challenge/small-extension.md for the realization, transfer identities, slope and division bounds, and short ranges. The residue method in the descent argument was informed by [Blanco Gómez](https://doi.org/10.5281/zenodo.25032501).
* *A multiplier obstruction for hypergeometric truncations at one*, folder hodge-gap-multiplier-test-2026-12-20, commit 5224aa1e319cc3ece69675bf9b423d1b03a90c65. See §2 for the three-row calculation.
* *Small odd primes and integral splitting at one*, folder hodge-gap-small-primes-2026-12-20, commit 593cbfdf7ae37ecfa684e2d06d3314886db0a5f2. See kernel.md, lattice.md and trace.md for the pairing, lattice and trace inputs. See quotient.md, two-dimensional.md and endpoint.md for the short band, rank two and its Cauchy sums.

Run from this directory with Python 3.10 or newer without optimization. [The replay](replay.py) uses only the standard library and compares eight tables. The separate signature verifier requires cryptography.

~~~sh
python -B replay.py
python -B verify_release.py
~~~

These AI-assisted notes have undergone internal adversarial review. The tables certify the specified finite checks. The deductions for arbitrary layers rely on the proofs and the listed inputs. There is no independent peer review or Lean verification and no claim of priority. See the [authorship protocol](AUTHORSHIP-PROTOCOL.md), [rights](RIGHTS.md) and [timestamp evidence](timestamp/VERIFICATION.md).
