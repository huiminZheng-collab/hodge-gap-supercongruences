# Orthogonal projection and overlapping reductions at one

**Anonymous research notes for review · 20 December 2026**

在 $\tau=1$ 的纯部上，假设投影分母存在，将它清掉后取模 $p$。得到的非零算子必须同时满足配对、滤过、修正矩阵的分母约束和真实数字转移的第二位交换等式。即使低次平移和有核，也可以逐对删去模 $p$ 为 $0,1$ 的参数，保留这些必要条件。

记删完后剩下的参数个数为 $h$。在下述局部几何假设和普通性条件下，任意允许奇素数的 $h\le p$ 情形，以及 $p=3,5,7$ 的 $h\le50$ 情形，均有整投影和全部正乘子、全部层的预期间隙精度。另给出无界 $h$ 的重复剩余类判据。七进 60 阶的对照例子说明，只有配对、修正矩阵、弱容许性、单位根和常数列的前两位还不够。这个例子改变了数字转移。一般阶问题和原猜想仍然开放。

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

**Theorem.** The following conditions each imply $PL\subseteq L$ for every such $A$.

1. $h\le p$.
2. $p=3,5,7$ and $h\le50$, except possibly when $a=0$, every residue is $1/2$, and $(p,h)$ is $(3,9),(3,27),(5,25)$ or $(7,49)$. All four exclusions are nonordinary.
3. $h=2b p^t$ with $b,t\ge1$. After deleting the $a$ pairs with residues $0,1$, the remaining multiplicities are divisible by $p^t$. Divide them by $p^t$ to obtain $\beta$. Require $\det U_{b-1}(\beta)\ne0$ in [the repeated residue test](log-kernel.md), §6. This is automatic for $b=1$. For $b=2$ the constant digit sum of the **retained** list must be a unit.

For 1 and 2 see [the proof by deletion](center.md). In these two cases integrality holds even for every filtered self-adjoint commuting endomorphism with integral diagonal. For 3 the first $a$ monomial columns have a lower triangular initial square with diagonal one, and later low columns start with $a$ zeros and then give precisely the retained low square, by §2 of that proof. Its determinant is $\det U_{b-1}(\beta)$ by the repeated residue identity. Thus the whole low square is invertible. Equation (1) of the deletion proof then kills the reduced numerator of any putative denominator. This also proves the stronger endomorphism statement in 3.

**All layers.** With the additional ordinary extreme hypotheses of §1 the three conditions give (*) for all $N,s\ge1$. In dimension at least four, use the earlier projected-lattice estimate with denominator exponent $u=0$. In dimension two use the earlier large-prime result for $p\ge d$ and the two-dimensional theorem for $p<d-1$. At $p=d-1$, a deleted pair gives $q=\min_{v\in\alpha}[-v]_p=0$ in the earlier endpoint theorem. With no deletion only case 2 can apply there, with $d=4,6,8$, covered by the earlier local theorem.

For example, at three take 24 or 26 halves and any number of copies of the complete orbit $(1/4,3/4)$. The reduced size stays 24 or 26. With at least one added orbit the first digit sum is 1 modulo three. At five take 25 halves and at least one copy of $(1/6,5/6)$. Retaining one such pair in the computation removes the possible exclusion. These are genuine rational data of unbounded order. For unbounded reduced size one can take $2p^t$ halves at any odd prime, covered by case 3. None of these examples requires the existence of a proper factor.

## 3. What the constraints detect

* [Logarithmic kernel](log-kernel.md). The largest denominator exponent in $M$ is the maximum of 0 and the positive $s$ with $D\ge(p-1)p^s$ for even $d$ or $D\ge p^{s+1}$ for odd $d$. A two-variable logarithm gives the leading matrix, its Cauchy blocks and an odd boundary correction. This exponent measures the row normalization. The projector has its own exponent $u$.
* [Common reductions](overlap.md). If $u\ge2$, only $H=\operatorname{im}(p^uP\bmod p)\subseteq R$ enters a rank bound. A loss of all $u$ digits in the projected-lattice estimate requires both a two-step excess of rank over the number of nonzero adjacent entries and an intersection of $H$ with $K_2$. In the first denominator range a test on individual digit rows can succeed even when the old joint rank test fails. Ten ordinary local data through order 325 exclude an extreme factor of dimension at least four with gap at least two. Five have a singular low square.
* [Second digit](center.md). The commutator on low columns gives an equation modulo earlier columns. Deletion preserves this equation. Two outside indices suffice in the calculation of the scaled correction under the bound in §4. The [enumeration](center.txt) covers 6,900 residue patterns. Of these 41 need the second digit, with 301 lift choices. An [independent check](check_center.txt) uses a different lifting algorithm on seven of these patterns.
* [Structural counterexample](overlap-example.md). At seven in order 60 a replacement matrix with the same full correction, pairing, weak admissibility, exact unit eigenvalue and left eigenfunctional, and the same constant output modulo $7^2$ admits a gap-three factor with $R\cap K_2\ne0$ and $u=2$. Its first error at zero has valuation one. The normalized row on $z$ distinguishes it from the actual digit transfer. The true low square has rank 29, which excludes any such denominator. This is a counterexample only to a proposed structural implication.

Notation is local. In the projection arguments $U$ denotes the matrix of reduced low rows, $\mathcal U$ the digit operator and $\mathcal L_N f=\sum_{0\le n<N}A_n f(n)$. The earlier unit functional $\lambda$ satisfies $\lambda B=\gamma\lambda$ and $\lambda(1)=1$. In the logarithmic kernel note $a$ denotes a denominator exponent.

## 4. Earlier inputs and reproduction

Use the following archived packages in this repository, each at its indicated commit. No earlier package is modified.

* *Geometric descent for hypergeometric truncations at one*, folder hodge-gap-descent-at-one-2026-12-20, commit 79025645811798a3b53fdcf58365f6605a0cedb2. See geometry.md, filtration.md, descent.md, dyadic.md and challenge/small-extension.md for the realization, transfer identities, slope and division bounds, and short ranges. The residue method in the descent argument was informed by [Blanco Gómez](https://doi.org/10.5281/zenodo.25032501).
* *A multiplier obstruction for hypergeometric truncations at one*, folder hodge-gap-multiplier-test-2026-12-20, commit 5224aa1e319cc3ece69675bf9b423d1b03a90c65. See §2 for the three-row calculation.
* *Small odd primes and integral splitting at one*, folder hodge-gap-small-primes-2026-12-20, commit 593cbfdf7ae37ecfa684e2d06d3314886db0a5f2. See kernel.md, lattice.md and trace.md for the pairing, lattice and trace inputs. See quotient.md, two-dimensional.md and endpoint.md for the short band, rank two and its Cauchy sums.
* *Low-degree kernels and corrected output lattices at one*, folder hodge-gap-kernel-at-one-2026-12-20, commit bb690cfe1a6991b9443f97a1d2a326472b9093a6. See skew.md §§1–5 for the exact basis, output lattice and correction, defect.md for the elementary divisors, projected.md for all layers, and local.md for the earlier range.

Run from this directory with Python 3.10 or newer without optimization. [The replay](replay.py) uses only the standard library and compares five output tables. The separate signature verifier requires cryptography.

~~~sh
python -B replay.py
python -B verify_release.py
~~~

These AI-assisted notes have undergone internal adversarial review. The finite computations support the indicated parts of the arguments. The all-layer deductions use the proofs and the archived inputs. There is no independent peer review or Lean verification and no claim of priority. See the [authorship protocol](AUTHORSHIP-PROTOCOL.md), [rights](RIGHTS.md) and [timestamp evidence](timestamp/VERIFICATION.md).
