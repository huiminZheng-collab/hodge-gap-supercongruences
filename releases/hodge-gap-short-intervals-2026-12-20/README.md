# Short intervals and integral projection at three

**Anonymous research notes for review · 20 December 2026**

在奇异值 $+1$、素数 $3$ 处，删去剩余类为 $0,1$ 的全部互补参数对，记保留阶为 $h$。本稿证明实际数字转移在下列整个区间具有整投影性质
$$
        h=2P+2b,\qquad P=3^t,\qquad t\ge1,\qquad 1\le b<P/2.
$$
此前的一致范围为 $b\le P/27$，另有部分特例。此次证明用到了真实数字转移的第二位交换式。在最短的一段，将相距 $2P/3$ 的两行相加，可以逐个消去除以三后产生的核向量修正。随后用三角零区和逐层极点比较处理剩下的矩阵。文中还给出一个去掉支撑条件就失败的例子。

在下文列出的几何假设下，该整性推出全部正乘子和全部层的间隙同余。另有一条适用于奇偶各阶的递归，可算出低次方阵模三的核维数。首位核有多大和高位整投影能否成立是两个问题。这里没有解决一般三进保留阶或完整的霍奇间隙猜想。

## 1. Setting

We study the singular value $+1$ in [Roberts–Rodriguez Villegas, Conjecture 1](https://arxiv.org/pdf/1803.10834v1#page=3). Take $d\ge3$ upper parameters $\alpha$ in $(0,1)$, forming a multiset of complete primitive rational orbits, and all lower parameters equal to 1. Let $m$ be a common denominator and $p\nmid m$ an odd prime. Set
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

## 2. Projection theorem

On the pure part use the self-dual lattice $L$ of the earlier small-prime notes. Its indices are $I=\{0,\ldots,g-1\}\cup\{e,\ldots,D\}$. The low basis vectors are $z^i$. For a high index $i$ take the coefficient of $y^{D-i}$ in
$$
 C(z,y)=\frac{y^d-(-1)^d z^d}{z+y}
          -\frac{Q(y)-(-1)^d Q(z)}{z+y+1}
$$
and halve its terms of degree $<g$ in $z$ to obtain the exactly paired basis. Write $T=\operatorname{diag}(p^i)_{i\in I}$, $M=T^{-1}B|_V$ in this basis. For any actual stable subspace $A$ with symmetric leading indices take $W=A^\perp$ and let $P$ be the orthogonal projector onto $A$. The pairing of the opposite leading indices shows that the pairing restricted to $A$ is nondegenerate and the splitting respects the filtration. Indeed the pairing of a pair of flag vectors vanishes below the opposite diagonal and on the diagonal is a unit times their two leading coefficients. The complementary indices give the flag of $W$ by the same triangular argument. The similitude makes $P$ commute with $B$.

Put $R=\bar A\cap\bar W$, where reductions use the intersections with $L$, and
$$
 K_j=\{x\bmod pL:x\in L,\ Mx\in p^j L\},\qquad
 a=\#\{v\in\alpha:v\equiv0\bmod p\},\qquad h=d-2a .
$$
Thus $h$ counts residues other than 0 and 1, with multiplicity. The splitting is integral exactly when $R=0$, by reduction of bases of the two saturated lattices. In particular a proof of integrality excludes $R\cap K_2\ne0$ without assuming it away.

### All even retained orders strictly between $2P$ and $3P$

**Theorem.** Take $p=3$ and write $P=3^t$ for $t\ge1$. Assume
$$
              h=2P+2b,\qquad 1\le b<P/2 .
$$
Every filtered self-adjoint endomorphism commuting with the actual transfer on the pure part and integral on the graded pieces preserves $L$. In particular every orthogonal projection in §2 is integral, and $R=0$. The number of deleted pairs is unrestricted. Under the local geometric hypotheses of §1, (*) follows for all positive integers $N,s$.

From here on $P$ denotes a power of three. In the proofs the dimension indices $g,e$ refer to the retained data unless indicated otherwise. In particular $g=P+b-1$, $e=P+b$ for the theorem. In this range ordinarity is automatic. With a deleted pair the first nonconstant digit already vanishes modulo three, giving $F(3)\equiv1$. Without one all residues are $2$, and $F(3)\equiv1+(-1)^h=2$. Examples include $h$ copies of $1/2$ and any number of complete orbits $(1/4,3/4)$.

The [rank recursion](hankel.md) treats the first digit for every $h\ge3$ at three. In the theorem the low square has nullity $b$, and the Bockstein can also have arbitrarily large nullity. For example, if $P=3A$ and $b=A+(A-1)/2$ for $A=3^k\ge9$, its nullity on the retained square is $(A-3)/2$ by nullity.md in the second-digit notes. Thus the theorem applies even with both nullities growing. Outside this interval the rank recursion still implies integral projection whenever it returns zero. A [reflection formula](filtered-reflection.md) produces the actual basis and the missing pivot positions in all orders. It preserves leading coefficients and shifts the degrees by a known amount. No compatibility with the second digit is asserted.

## 3. Proof and reading guide

For $t=1,2$ use the finite theorem of the earlier projection notes, since $h\le26$ is even. For $t\ge3$ the argument below is uniform and uses no finite search. Throughout it we assume a denominator after clearing it minimally. The central reduction of the projection notes and the second-digit equations of the next package give a nonzero alternating matrix $Z$. In brief, $N$ denotes the strictly upper triangular reduction of the cleared numerator, $U$ the reduced low output rows and $C_*$ the inverse pairing in the exactly paired basis. They satisfy
$$
      N=C_*U^t ZU,\qquad UN=0 .
$$
The low block $D_1$ of the second-digit equation has diagonal $\tau_i$ and first superdiagonal $N_{i,i+1}$. We need the equation on **all** low rows, including after deleting pairs. The central correction equation for $Z$ retains exterior terms, with the bounds from the earlier notes.

* For $1\le b\le P/9$, [the first ninth](ninth.md) combines the [middle square](short-middle.md) and [boundary columns](rows.md) with the previous smaller range.
* For $P/9<b<P/2$, put $A=P/3$. The [triangle](triangle.md) follows just from integrality of the corrected expression and the shape of the first kernel. It gives a zero square on coordinates complementary to the low image. The [reduction](reduction.md) proves that as soon as $D_1$ preserves that image, $Z$ sends the image into the annihilator of the Bockstein image. We call this annihilator the radical.
* For $P/9<b\le A$, the [diagonal](short-parity.md) and [superdiagonal](super.md) arguments show that $D_1$ is diagonal and constant on each parity. It preserves the low image since the shifted input columns have definite parity. For $b=A$ the radical vanishes, so the first case of the reduction suffices. For $b<A$ its second case uses the [column tests](short-pole.md) and [Pascal matrix argument](dual.md). The latter gives an explicit counterexample to dropping a support hypothesis. The triangle and the outer-column estimate supply that hypothesis for the actual transfer.
* For $A<b<P/2$, the [paired rows](beyond-flag.md) extend the usable flag from $P-2b$ to $b$, even at $P-2b=1$. The [restriction and support argument](beyond-support.md) gives the same diagonal conclusion and kills the entire first superdiagonal. Now apply §§1–2 of the reduction and [the last interval proof](extension.md). A larger zero square gives access to the additional argument $P+A$, which tests the highest pole. A final comparison at $A$ removes the last possible odd coordinate.

Each case contradicts $Z\ne0$. This proves the integrality assertion. For the geometric deduction apply the projected-lattice estimate of the earlier kernel notes with denominator exponent zero. Here $d\ge8$. This deduction still requires the actual geometric subspace and the hypotheses of §1. The result does not settle all retained orders at three or the full Hodge-gap conjecture.

## 4. Earlier inputs and reproduction

Use the following archived packages in this repository, each at its indicated commit. No earlier package is modified.

* *Geometric descent for hypergeometric truncations at one*, folder hodge-gap-descent-at-one-2026-12-20, commit 79025645811798a3b53fdcf58365f6605a0cedb2. See geometry.md, filtration.md, descent.md, dyadic.md and challenge/small-extension.md for the realization, transfer identities, slope and division bounds, and short ranges. The residue method in the descent argument was informed by [Blanco Gómez](https://doi.org/10.5281/zenodo.25032501).
* *A multiplier obstruction for hypergeometric truncations at one*, folder hodge-gap-multiplier-test-2026-12-20, commit 5224aa1e319cc3ece69675bf9b423d1b03a90c65. See §2 for the three-row calculation.
* *Small odd primes and integral splitting at one*, folder hodge-gap-small-primes-2026-12-20, commit 593cbfdf7ae37ecfa684e2d06d3314886db0a5f2. See kernel.md, lattice.md and trace.md for the pairing, lattice and trace inputs. See quotient.md, two-dimensional.md and endpoint.md for the short band, rank two and its Cauchy sums.
* *Low-degree kernels and corrected output lattices at one*, folder hodge-gap-kernel-at-one-2026-12-20, commit bb690cfe1a6991b9443f97a1d2a326472b9093a6. See skew.md §§1–5 for the exact basis, output lattice and correction, defect.md for the elementary divisors, projected.md for all layers, and local.md for the earlier range.
* *Orthogonal projection and overlapping reductions at one*, folder hodge-gap-projection-at-one-2026-12-20, commit 07d96b504170e406d332ce909f726c7f8e2a6af6. Use center.md for the central reduction, overlap.md §1 for the block commutator and log-kernel.md for the correction and its denominator estimates.
* *Second-digit constraints and integral projection at one*, folder hodge-gap-second-digit-2026-12-20, commit 070a2c10c5bc709e818b0c655de71ae031e4ace4. Use second.md for the second digit, single-entry.md for the first kernel, bockstein.md and singular.md for interpolation and transposition, nullity.md for block ranks and general-pole.md for the one-sided Laurent inversion. The proof through the first ninth also cites growing.md, parity.md, middle.md, periodic.md, uniform.md and all-radical.md there.

Run from this directory with Python 3.10 or newer without optimization. The [replay](replay.py) uses only the standard library and compares ten output tables. The separate signature verifier requires cryptography.

~~~sh
python -B replay.py
python -B verify_release.py
~~~

These AI-assisted notes have undergone internal adversarial review. The checks illustrate proof steps and boundary cases. There has been no independent peer review or Lean verification. No priority claim is made. See the [authorship protocol](AUTHORSHIP-PROTOCOL.md), [rights](RIGHTS.md) and [timestamp evidence](timestamp/VERIFICATION.md).
