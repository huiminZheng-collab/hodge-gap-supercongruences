# Second-digit constraints and integral projection at one

**Anonymous research notes for review · 20 December 2026**

三进情形，删去模三为 $0,1$ 的全部互补参数对，记保留阶为 $h$。若
$$
 h=2\cdot3^t+2b,\qquad t\ge3,\qquad 1\le b\le 3^{t-3},
$$
则实际转移的整投影成立。低次方阵的核维数恰好是 $b$，第二位映射的核维数也可无界。证明逐层使用交换等式和配对，允许任意多对被删参数，不依赖有限枚举。在下述局部几何假设下得到所有正乘子、所有层的间隙同余。一般阶数的整投影与原猜想仍然开放。

另给出任意奇素数的截断界、四个非普通例外的刚性证明，以及三进保留阶 74、76、78、80 的独立有限证明。74 阶的一个低次核向量可提升到模九。这个例子否定了第二位映射总是单射的设想，同时仍有整投影。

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

### A uniform theorem at three

**Theorem.** Suppose $p=3$ and $h=2P+2b$, where $P=3^t$. Assume either
$$
 b=1,\ t\ge2,\qquad\text{or}\qquad
 b\ge2,\ t\ge\min\{k+3,\max(3,2k)\},\quad k=\lceil\log_3 b\rceil.
$$
Every filtered self-adjoint endomorphism commuting with $B$ and integral on the graded pieces preserves $L$. In particular $R=0$ for every actual stable subspace with symmetric induced degrees. All these data are ordinary. Under the local geometric hypotheses in §1, the predicted estimate (*) follows for all $N,s\ge1$.

This includes the entire interval $1\le b\le3^{t-3}$ for every $t\ge3$. Here $P$ in the formula for $h$ denotes a power of three. In the preceding setup it denoted a projector. One can take $h$ copies of $1/2$ and arbitrarily many copies of the complete orbit $(1/4,3/4)$. The theorem concerns all allowed data with the indicated retained order.

The [uniform proof](uniform.md), with its [extension by periodicity](periodic.md), places no rank assumption on the low square or on its Bockstein, the map from the first kernel to the first cokernel obtained by lifting, applying the digit square and dividing by three. In fact the original and retained low squares both have nullity $b$. The retained Bockstein has nullity $(A-3)/2$ when $A=3^m\ge9$ and $b=A+(A-1)/2$. Thus the two nullities can grow simultaneously. The case $b=1$ has a shorter [single-entry proof](single-entry.md).

### Additional results

* For $p=3,5,7$ and $h\le50$, the earlier integrality statement now has no exceptions, including at nonordinary data. The four cases omitted previously have [only scalar filtered self-adjoint commuting endomorphisms](prime-power.md). The ordinarity requirement for (*) stays in force.
* At $p=3$ the retained orders [74, 76, 78 and 80](case74.md) satisfy the same projection and all-layer conclusions outside the displayed uniform range. At 74 there is a primitive polynomial of degree 31 killed modulo nine by the low square. These four proofs use exact finite elimination. A second implementation checks the Laurent terms and high columns directly at actual halves.
* At any allowed odd prime, [determinants near repeated lists](stability.md) give exact reductions on adding or removing a half. The determinant stabilizes under any fixed permitted addition or removal once the repetition exceeds the indicated bound. A nonzero determinant implies integral projection by the preceding projection theorem. For example the all-half family of order $2\cdot5^t-3$ at five is ordinary and has nonzero determinant for $t\ge2$.

## 3. How the argument fits together

1. The [full low-row lemma](second.md) gives the second-digit equation on the last row as well as the previous rows. Transposition gives the dual equations on high inputs. Both tests descend after deleting an arbitrary number of pairs. The [cutoff](cutoff.md) bounds all exterior indices and required precision in every order, and removes unknown Laurent coefficients from the correction under an explicit condition. A nonzero solution of these necessary equations need not be an endomorphism.
2. The [low kernel](single-entry.md), [parity lemma](parity.md) and [growing-kernel proof](growing.md) give the exact first kernel, the parity diagonal, the complement of the low image and a carry estimate. [Partial fractions](bockstein.md) give the whole second-digit matrix. The [recursion](nullity.md) computes its exact nullity. Use §§1–3 of [the two-row argument](singular.md) for the dual kernel and its binomial coordinates.
3. The [middle interval](middle.md) turns each individual column on that interval into the restriction of a dual kernel vector. The [pole calculation](general-pole.md) compares rows at each ternary valuation and eliminates the contributions of higher poles. On each parity, only one shifted binomial can remain. The [binomial argument](all-radical.md) rules it out using the second-digit kernel. The [uniform proof](uniform.md) explains the simultaneous induction across columns. [Periodic representatives](periodic.md) remove the need for $t\ge2k$ at large $k$.
4. A simpler method uses two selected rows and [reflection](reflection.md). It succeeds for Bockstein nullity at most two. [The exact limitation](blind.md) proves that every larger nullity leaves a nonzero candidate invisible even on all rows with unit distance to the end. This explains why the rows with poles matter.

Notation is local. In the matrix arguments $U$ often denotes the reduced low rows of the digit operator. The symbols $K_j$ for the filtration in §2 and $K_b$ for the explicit Bockstein matrix in the three-adic argument have different meanings. In the cutoff note $b$ denotes a precision parameter.

## 4. Earlier inputs and reproduction

Use the following archived packages in this repository, each at its indicated commit. No earlier package is modified.

* *Geometric descent for hypergeometric truncations at one*, folder hodge-gap-descent-at-one-2026-12-20, commit 79025645811798a3b53fdcf58365f6605a0cedb2. See geometry.md, filtration.md, descent.md, dyadic.md and challenge/small-extension.md for the realization, transfer identities, slope and division bounds, and short ranges. The residue method in the descent argument was informed by [Blanco Gómez](https://doi.org/10.5281/zenodo.25032501).
* *A multiplier obstruction for hypergeometric truncations at one*, folder hodge-gap-multiplier-test-2026-12-20, commit 5224aa1e319cc3ece69675bf9b423d1b03a90c65. See §2 for the three-row calculation.
* *Small odd primes and integral splitting at one*, folder hodge-gap-small-primes-2026-12-20, commit 593cbfdf7ae37ecfa684e2d06d3314886db0a5f2. See kernel.md, lattice.md and trace.md for the pairing, lattice and trace inputs. See quotient.md, two-dimensional.md and endpoint.md for the short band, rank two and its Cauchy sums.
* *Low-degree kernels and corrected output lattices at one*, folder hodge-gap-kernel-at-one-2026-12-20, commit bb690cfe1a6991b9443f97a1d2a326472b9093a6. See skew.md §§1–5 for the exact basis, output lattice and correction, defect.md for the elementary divisors, projected.md for all layers, and local.md for the earlier range.
* *Orthogonal projection and overlapping reductions at one*, folder hodge-gap-projection-at-one-2026-12-20, commit 07d96b504170e406d332ce909f726c7f8e2a6af6. Use center.md for the central reduction, overlap.md §1 for the block commutator and log-kernel.md for the correction and its denominator estimates.

Run from this directory with Python 3.10 or newer without optimization. [The replay](replay.py) uses the standard library and compares twelve tables. The separate signature verifier requires cryptography.

~~~sh
python -B replay.py
python -B verify_release.py
~~~

These AI-assisted notes have undergone internal adversarial review. The finite results use the indicated exact computations. The uniform proof and all-layer deductions use the arguments and earlier inputs cited above. There is no independent peer review or Lean verification and no claim of priority. See the [authorship protocol](AUTHORSHIP-PROTOCOL.md), [rights](RIGHTS.md) and [timestamp evidence](timestamp/VERIFICATION.md).
