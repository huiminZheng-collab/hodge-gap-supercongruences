# Ternary reflection and integral projection in every even order

**Anonymous research notes for review · 20 December 2026**

在奇异值 $+1$ 和素数 $3$ 处，删去剩余类为 $0,1$ 的互补参数对，记保留阶为 $h$。本稿证明下列两类情形的整投影定理。

* 全部偶数阶，无阶数上界。删去的参数对数任意。
* 奇数阶中，低次方阵模三的核维数至多为二。这里排除 $h=9$ 且没有删对的情形，它在三处非普通。

关键是把首位核的反射提升到模九，并控制提升后的次数。对 $h=4P-2b$，它把第二位的核修正与 $2P+2b$ 阶的修正联系起来。多次反射时只传递障碍矩阵必须满足的两个条件，极点消去始终使用原阶的真实修正。奇数阶还要处理末行多出的两项。文中给出第二位矩阵的显式公式，并检验了两种过强的推广。两种推广都有反例，均未否定整投影。

在下文的局部几何假设和普通性条件下，整投影给出所有正乘子、全部层的间隙同余。一般奇数阶的大核情形仍待解决，本文没有证明完整的霍奇间隙猜想。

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

### Results at three

**Theorem.** Take $p=3$. For the actual transfer at $+1$, each of the following suffices for every filtered self-adjoint endomorphism commuting with $B|_V$ and integral on the graded pieces to preserve $L$.

* $d$ is even, equivalently $h$ is even.
* $h$ is odd and the first nullity $\mu_h$ is at most two, excluding $h=9$ with $a=0$.

For $h\le 2$ take the first nullity to be zero. For $h\ge3$ it is the nullity of the retained low square modulo three. It can be found without forming the digit matrix. Write $h=2m_0+\epsilon$ with $\epsilon=0,1$. By hankel.md of the short-interval notes it is the nullity over $\mathbf F_3$ of the $m_0$ by $m_0$ matrix
$$
               [i+j+1+\epsilon\text{ is a power of three}]
                        \qquad (0\le i,j<m_0).
$$
Thus the test also describes infinite odd-order families. For example $h=2P+1$ and $2P+3$ have first nullities one and two respectively for powers $P\ge3$ of three. Reflections to larger orders preserve the nullity. The earlier theorem of center.md remains available at ordinary orders $h\le50$ even when the new odd-order test does not apply.

**Consequence.** Under either hypothesis the projection of §2 is integral, so $R=0$. Under all the local geometric hypotheses of §1 the congruence (*) follows for every $N,s\ge1$. Indeed if $\dim A\ge4$, the symmetric degrees imply $1\le r\le g-1$, so apply projected.md of the kernel notes with denominator exponent zero. There is no middle degree in the pure flag, so the only other case is rank two. Use two-dimensional.md of the small-prime notes for $d\ge5$, endpoint.md there at $d=4$ (at most two complementary pairs), and the large-prime result of the descent notes at $d=3$.

Ordinarity at three holds automatically for even orders. In fact $F(3)\equiv1$ with a deleted pair, and $F(3)\equiv1+(-1)^h$ with none. In particular the odd-order congruence concerns the case with deletions. One can take any number of copies of $1/2$ together with copies of the orbit $(1/4,3/4)$ to realize the desired retained order and deletion count. Existence of $A$ with specified degrees remains a separate geometric question.

## 3. Proof and reading guide

For a power $P=3^t$, $t\ge1$, reflect between orders $h_-=3P-n$ and $h_+=3P+n$ with $0<n<3P$. Write $X=z+1$ for the shifted input and $x$ for the output. The earlier first-kernel reflection takes the Laurent polynomial part of $(X-X^{-1})^n F$. The point here is to compare the outputs after lifting a kernel vector and dividing by three.

* [Lifting reflected columns](lift.md) proves a triangular identity on all low inputs modulo three. For each first-kernel vector of degree $j$ we can choose its reflected lift of degree $n+j$ so that its normalized output equals $(-x)^n$ times the lower output modulo nine. At $h_+=4P-2b$, $1\le b<P/2$, take $n=P-2b$. Then $h_-=2P+2b$. For an adapted lift the substitution simply replaces the factor $(z+1)^n$ by $\big(z(z-1)\big)^n$. The larger interval requires an explicit correction.
* [Pairing and interpolation](reflection-pairing.md) identifies the paired Bockstein in the even case. [The extension to odd orders](odd-lift.md) includes a second pairing proof for both parities by principal parts. The Bockstein is the map from the first kernel to the first cokernel given by dividing the lifted output by three. Its paired form changes only by $(-1)^n$.
* [The descent theorem](descent.md) proves the full even case. The [first reflected interval](reflected-flag.md), [upper interval](upper-flag.md) and [superdiagonal](superdiagonal.md) arguments use the actual second-digit commutator at the starting order. Once its low action preserves the first image, an alternating obstruction kills the earlier columns and sends the first image into the annihilator of the Bockstein image. Both conditions descend and the matrix stays nonzero. The [pole estimates](reflected-poles.md) supply the initial diagonal comparison and eliminate the final restricted matrix using the correction at the original order. This avoids any need to construct a smaller commuting endomorphism. The earlier theorem covers the unreflected interval.
* [Odd nullity one](odd-line.md) uses the last coordinate of the annihilator. [The odd terminal interval](odd-bockstein.md) gives a sparse matrix in every first nullity. [Odd nullity two](odd-plane.md) detects the extra last-row term using distances one, three and five, then uses the first high column and a diagonal entry of the correction.
* Two proposed shortcuts fail. At $8\to10$ the lifting identity modulo nine fails for an ordinary input outside the kernel with the specified normalization, as shown in §4 of the lifting note. At $25\to24$ [multiplication by the shifted variable](odd-shift.md) fails to preserve even the kernel of the Bockstein. Both examples concern auxiliary claims only.

The odd case in general remains open in this argument. A first nullity of three already permits a singular paired Bockstein. For example $h=59=2\cdot27+5$ has nullity three. Adding a deleted pair makes the data ordinary. Degeneracy alone gives no denominator, and this work supplies no counterexample to integral projection or to the Hodge-gap conjecture.

## 4. Earlier inputs and reproduction

Use the following archived packages in this repository, each at its indicated commit. No earlier package is modified.

* *Geometric descent for hypergeometric truncations at one*, folder hodge-gap-descent-at-one-2026-12-20, commit 79025645811798a3b53fdcf58365f6605a0cedb2. See geometry.md, filtration.md, descent.md, dyadic.md and challenge/small-extension.md for the realization, transfer identities, slope and division bounds, and short ranges. The residue method in the descent argument was informed by [Blanco Gómez](https://doi.org/10.5281/zenodo.25032501).
* *A multiplier obstruction for hypergeometric truncations at one*, folder hodge-gap-multiplier-test-2026-12-20, commit 5224aa1e319cc3ece69675bf9b423d1b03a90c65. See §2 for the three-row calculation.
* *Small odd primes and integral splitting at one*, folder hodge-gap-small-primes-2026-12-20, commit 593cbfdf7ae37ecfa684e2d06d3314886db0a5f2. See kernel.md, lattice.md and trace.md for the pairing, lattice and trace inputs. See quotient.md, two-dimensional.md and endpoint.md for the short band, rank two and its Cauchy sums.
* *Low-degree kernels and corrected output lattices at one*, folder hodge-gap-kernel-at-one-2026-12-20, commit bb690cfe1a6991b9443f97a1d2a326472b9093a6. See skew.md §§1–5 for the exact basis, output lattice and correction, defect.md for the elementary divisors, projected.md for all layers, and local.md for the earlier range.
* *Orthogonal projection and overlapping reductions at one*, folder hodge-gap-projection-at-one-2026-12-20, commit 07d96b504170e406d332ce909f726c7f8e2a6af6. Use center.md for the central reduction, overlap.md §1 for the block commutator and log-kernel.md for the correction and its denominator estimates.
* *Second-digit constraints and integral projection at one*, folder hodge-gap-second-digit-2026-12-20, commit 070a2c10c5bc709e818b0c655de71ae031e4ace4. Use second.md for the second digit, single-entry.md for the first kernel, bockstein.md and singular.md for interpolation and transposition, nullity.md for block ranks and general-pole.md for the one-sided Laurent inversion. The proof through the first ninth also cites growing.md, parity.md, middle.md, periodic.md, uniform.md and all-radical.md there.
* *Short intervals and integral projection at three*, folder hodge-gap-short-intervals-2026-12-20, commit 3bba300dd75db8c03ef25c32b81133d805a08af6. Use hankel.md and filtered-reflection.md for the first digit, the main result for the unreflected interval, and triangle.md, reduction.md, short-pole.md, dual.md and extension.md for the embedded estimates.

Run from this directory with Python 3.10 or newer without optimization. The [replay](replay.py) compares ten deterministic tables using the standard library. These include [direct prefix tests](check_descent.py) and [odd support tests](check_plane.py) up to order 729. The separate signature verifier requires cryptography.

~~~sh
python -B replay.py
python -B verify_release.py
~~~

These AI-assisted research notes have undergone internal adversarial review. The new finite checks illustrate the proofs. The earlier bounded-order input includes a finite elimination. There has been no independent peer review or Lean verification. No priority claim is made. See the [authorship protocol](AUTHORSHIP-PROTOCOL.md), [rights](RIGHTS.md) and [timestamp evidence](timestamp/VERIFICATION.md).
