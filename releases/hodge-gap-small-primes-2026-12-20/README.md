# Small odd primes and integral splitting at one

**Anonymous research notes for review · 20 December 2026**

在 $\tau=1$ 的几何下降中，难点是把有理分解用于整系数的截断和。这里给出一个显式配对和一个自对偶整格。无论阶数多大，检验有限域上一个低次多项式空间的线性映射是否单射，就能在单射成立时证明整投影。由此和另两种方法得到以下全层结果。各项均使用下文的几何假设。

* **间隙为二。** 在当前素数处给定真实的间隙二因子，$3\le d\le24$ 的所有允许普通素数、所有正乘子和层数都得到 $2s$ 位精度。这里不需要跨素数比较。
* **因子秩为二。** 此时间隙是 $d-1$。任意阶的奇素数 $p<d-1$ 均得到 $(d-1)s$ 位精度。结合旧稿，仅余端点 $p=d-1$ 的一般情形，已化为有限二项式等式。
* **同一个有理因子可以在辅助素数处实现。** 在此加强的假设下，对三至三十阶的 724,860 组完整有理轨道多重集确定了极端因子的间隙，并得出预期精度的全层同余。其中 724,829 组的间隙为一。这个计数的主要内容是排除更大的几何间隙。

一般猜想仍未解决。没有找到满足几何假设的反例。三进八阶全半参数确实推翻了一个更强的逐行整除估计，见[整格证明末段](lattice.md)。

## 1. Setting and conclusions

Take the singular value $+1$ in [Roberts–Rodriguez Villegas, Conjecture 1](https://arxiv.org/pdf/1803.10834v1#page=3). The lower parameters are all 1. The $d\ge3$ upper parameters form a multiset $\alpha$ of complete primitive rational orbits in $(0,1)$ with repetitions allowed. Write $m$ for a common denominator and $[x]_p$ for the least nonnegative residue. Put
$$
 A_n=\prod_{a\in\alpha}\frac{(a)_n}{n!},\qquad F(N)=\sum_{0\le n<N}A_n,\qquad
 w=d-1,\quad D=d-2,\quad \delta=d/2,\quad g=\lfloor w/2\rfloor .
$$
For the congruences take $p\nmid m$ with $F(p)$ a $p$-adic unit. With $\gamma$ the unique unit eigenvalue of the digit transfer, the assertion of precision $rs$ means
$$
         F(Np^s)-\gamma F(Np^{s-1})\in p^{rs}\mathbf Z_p
                              \qquad(N,s\ge1).                          \tag{*}
$$
This includes the standard quotients at $N=1$ since their denominators are units. It does not assert optimality at a particular prime.

**Local assumptions.** Use the ordinary open Kummer cohomology $H$ and the comparison in the descent notes listed in §3. In the polynomial model $H=\mathbf Q_p[z]_{<w}$, $B=p^w\Phi^{-1}$ is the digit transfer modulo $\mathcal D f=z^df-Q(z)f(z+1)$, where $Q(z)=\prod_{a\in\alpha}(z+a)$ and $\Phi$ is Frobenius pullback. The filtration is the initial degree flag with degrees $w-i-\mathbf1_{i\ge\lfloor d/2\rfloor}$ at index $i$. Its pure weight-$w$ subspace $V$ is the image from compact supports. For even $d$ omit index $d/2-1$ in the pure flag and use the residue kernel. For odd $d$ one has $V=H$.

Assume that $A\subseteq V$ is an actual $\Phi$-stable subspace containing $1$ with the induced filtration. Assume weak admissibility of $V,A$, nondegenerate pairings of multiplier $p^w$ and symmetric Hodge degrees of $A$ with simple endpoints $0,w$. Let $r$ be its first positive degree. A local polynomial factor alone does not supply these inputs. A gap of two generally differs from a two-dimensional factor, for which $r=w$.

**Additional assumptions for a global identification of the gap.** For Theorem G in [the range proof](ranges.md) and the auxiliary-prime arguments only, take a simple polarized extreme summand over $\mathbf Q$ with rational coefficients. Require its projector to realize a subspace as above at the target and each auxiliary prime used for it, with the same Hodge degrees. The auxiliary primes need not be ordinary unless the specific test uses ordinarity. For even all-half data use the rational inversion splitting of the descent notes and the summand containing the top line in its endpoint block. These results concern this compatible realization. We make no general claim about further splitting over a different field.

## 2. Guide to the proofs

1. [The pairing](kernel.md), §§1–4, gives an explicit polynomial $C$ with $BCB^t=p^w C$ and a relation between the highest two rows for every gap at least two in the stated degree range. Its construction uses the two denominators $x+y$ and $x+y+1$ to telescope a digit across a difference. The error before projection remains divisible by $p^d$.
2. [The self-dual lattice](lattice.md) uses the low monomials and the opposite columns of $C$. For every odd prime the row with index $i$ on this lattice has valuation at least $\min(i,g)$. Injectivity of the low-degree translation map in §1 there gives an integral filtered projection and proves (*) for $\dim A\ge4$ with no upper bound on $d$. The full bound $i$ holds for $d\le p(p-1)$, with a stronger linear test in this range. Injectivity is sufficient and can fail.
3. [The saturated orbit and quotient minors](quotient.md) and [the low-prime calculations](low-primes.md) start from the three-row test. Failure at gap two forces a specific collision modulo $p$ under the row assumption there. For $p\ge5$ and $d=p+2,p+3,p+4$, these arguments and [the pairing](kernel.md), §§5–6, prove (*) for every possible gap. The latter also gives a symmetry criterion when $p+3\le d<2p$, excludes higher gaps at $d=2p+1$ for $p\ge5$, and in §7 bounds the loss by an index of minors.
4. [Two-dimensional factors](two-dimensional.md) use a [trace lemma](trace.md) to remove the loss in the division tail, then a base-$p$ argument to settle every odd $p<d-1$. In particular no such ordinary factor exists for $d/2<p<d-1$. At [the endpoint](endpoint.md) $p=d-1$, (*) is equivalent to
$$
        A_b\equiv(-1)^b\binom qb\binom{q+b}b\pmod p
        \quad(0\le b\le q),\qquad q=\min_{a\in\alpha}[-a]_p .
$$
   The test holds for $q=0$ or at most two complementary pairs differing from the half residue. The remaining endpoint is open in general.
5. [Theorems L and G](ranges.md) give the two exhaustive ranges and the precision proofs for their finite checks. [Nonordinary witnesses for odd all-half data](odd-half.md) and [infinite mixed families](families.md) give additional unbounded results for gap one. None of these arguments uses numerical quotient precision to assign a Hodge gap.

In the pairing note $D(X)$ denotes the product called $D_0(X)$ in the lattice note. The two-dimensional note uses $D$ locally for a degree bound on the polynomial in $X^p-X$. Indices of monomials start at zero. To read the arguments in dependency order, one can first read §§1–3 of the pairing note and §1 of the two-dimensional note, then the lattice proof before §6 of the pairing note.

## 3. Dependencies and reproduction

The following earlier packages in this repository are used as stated. Each is independently archived. The present supplement leaves both frozen versions unchanged.

* *Geometric descent for hypergeometric truncations at one*, folder hodge-gap-descent-at-one-2026-12-20, commit 79025645811798a3b53fdcf58365f6605a0cedb2. See geometry.md, filtration.md and descent.md for the realization, digit operator, contraction and all-prime test, dyadic.md for two, challenge/small-extension.md for short final blocks and the earlier endpoint, and parity/parity.md and ranges.md for inversion and the low orders. The use of residues at infinity in that work was informed by [Blanco Gómez](https://doi.org/10.5281/zenodo.25032501).
* *A multiplier obstruction for hypergeometric truncations at one*, folder hodge-gap-multiplier-test-2026-12-20, commit 5224aa1e319cc3ece69675bf9b423d1b03a90c65. Its §2 proves the three-row criterion used here.

Run in this directory with Python 3.10 or newer, without optimization. The [arithmetic replay](replay.py) uses only the standard library and compares all nine tables. The release verifier separately requires cryptography.

~~~sh
python -B replay.py
python -B verify_release.py
~~~

The finite tables test the indicated computations. The deductions for arbitrary layers depend on the proofs. These AI-assisted notes have received internal adversarial review only. There has been no external peer review or Lean verification. No claim of priority is made. See the [authorship protocol](AUTHORSHIP-PROTOCOL.md), [rights](RIGHTS.md) and [timestamp evidence](timestamp/VERIFICATION.md).
