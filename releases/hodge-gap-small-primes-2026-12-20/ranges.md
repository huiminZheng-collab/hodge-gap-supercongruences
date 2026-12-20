# Two finite ranges that give all layers

Throughout, use the [assumptions and notation of the introduction](README.md). The two results have different hypotheses. The first needs an extreme factor only at the target prime. The second tests a single rational factor at several primes and in return does not stipulate its gap.

## 1. A local theorem for gap two

**Theorem L.** Let $3\le d\le24$. If the local extreme factor has gap $r=2$, the congruence of precision $2s$ holds for every $N,s\ge1$ at every allowed ordinary target prime. In particular, if $p$ is odd, $A_1$ is a unit and the two preliminary minors (1) vanish, then all four conditions (2) hold.

**Proof.** The large-prime and dyadic results of the descent notes handle $p\ge d$ and $p=2$. At $d=3$ this suffices. For $d=4,5,6$ the pure degrees do not include 2. Suppose now $d\ge7$. Let $m_0$ count upper parameters in $p\mathbf Z_p$. For $r=2$ the short-block result in the descent notes, challenge/small-extension.md §4, settles $m_0>0$. Thus every reduced denominator is $<p$, since a larger denominator $l$ would give the parameter $p/l$ in its orbit. At three only halves remain, covered by [reflection](low-primes.md), §1, after the next preliminary step.

Let $q_{ij}=p^{-i}[z^i]U(z^j)\bmod p$, $0\le i,j\le2$. Use the preliminary tests
$$
             q_{00}q_{11}=q_{01}q_{10},\qquad \det q=0.                 \tag{1}
$$
If either fails, the descent loss $K$ must vanish. Indeed $K=1-\ell\in\{0,1\}$, where $\ell$ is the sum of the positive deficits from slope two in the quotient $H/A$. If $K=1$ then every slope apart from the ordinary root is at least two, which forces (1) by the principal minor bounds of the multiplier test. If $K=0$ the descent theorem gives the desired result. Under (1) the three-row criterion applies, and the necessary and sufficient vanishing is
$$
            q_{10}=q_{11}=q_{12}q_{20}=q_{12}q_{21}=0 .                 \tag{2}
$$
Here $A_1$ is a unit. No implication from the standard truncations alone is used.

For $p\ge5$, enumerate all pairs of a prime $5\le p<d$ and an orbit list of weight $7\le d\le24$ with denominators $<p$. The weight of an orbit is its Euler totient. The following table gives the first applicable step of [screen.py](screen.py) and its [output](screen.txt). This includes the nonordinary pairs before exclusion.

| Step | Number | Argument |
| --- | ---: | --- |
| 0 | 16,878 | $q_{00}=0$, outside the hypotheses |
| 1 | 223,386 | At least one equality of (1) fails |
| 2 | 92 | All four equalities of (2) hold |
| 3 | 1,655 | Injectivity in [the lattice criterion](lattice.md), §1 |
| 4 | 146 | $d\le p+4$, covered by the endpoint and quotient results |
| 5 | 338 | Reduction of the two highest rows contradicts failure |
| 6 | 49 | Exact relation between the two highest rows excludes the geometric hypothesis |
| Total | 242,544 | All the indicated pairs |

Step 3 applies because a gap of two forces at least four Hodge degrees for $d\ge7$. In step 4 use challenge/small-extension.md §1–2 of the descent notes for $d=p+1$ and [the quotient argument](quotient.md) for $p+2\le d\le p+4$.

For step 5 put $D=d-2$. The code checks $p\nmid D$, $d<p^2$, $d-3<p(p-1)$. By [the pairing argument](kernel.md), (9), $B\equiv U\bmod p^D$ on the polynomial lattice. By (12) of that argument, $q_{D-1}$ vanishes on $L_A=L\cap A$, since $c_0=1-d/2$ is a unit. If the congruence failed, $L_A\bmod p$ would contain both $1$ and $z$ by the [saturated orbit argument](quotient.md), §2. Consequently a nonzero value of either $q_{D-1}(1)$ or $q_{D-1}(z)$ excludes failure. Here $B\equiv U\bmod p^3$ as required there.

For clarity on the finite arithmetic, write $D_0$ for the product in [the lattice criterion](lattice.md). For all $i,j\ge0$ one has
$$
 [X^i]\mathcal J(z^j)=
  -\sum_{k\ge1}\binom{i+k(p-1)}{i}\,[Z^{i+k(p-1)-j}]D_0(Z).
$$
A coefficient outside the polynomial is zero. This is the sum of powers of translating digits. The code uses direct translation through degree two in (1)–(2) and the coefficient formula for the rank test and the higher rows. The series prefactor $(1-X^{p-1})^{-d/2}$ has no effect through degree two for $p\ge5$. Step 5 restores it by convolution, with binomial indices $<p$ by the stated degree test.

## 2. The 49 remaining pairs

Write $\lambda$ for the unit left eigenfunctional of $B$, normalized by $\lambda(1)=1$. On the Tate algebra the normalized unit left eigenfunctional of $U$ restricts to this one. Indeed $U\mathcal D=p^d\mathcal D S$ with $S$ integral, so the functional kills the image of $\mathcal D$ by iteration. For any gap at least two in this range, [the pairing identity](kernel.md), (11), applied to $v=1,j=1$ requires
$$
 \begin{split}
   E&=c_0 B_{D-1,0}-\lambda(h_1)B_{D,0}=0,\\
   h_1&=\delta-1-[z^{d-2}]Q(z)+(\delta-2)z,\qquad c_0=1-\delta,\quad\delta=d/2.
 \end{split}                                                          \tag{3}
$$
The expression for $h_1$ is the column of the explicit kernel. This test retains all factors even if $c_0$ is divisible by $p$.

The [first computation](last_rows.py) gives a [nonzero leading digit](last_rows.txt) for every one of the 49 residual pairs. Each final pair of integers records $v_p(E)$ and $p^{-v_p(E)}E\bmod p$. We specify precision here to distinguish an exact exclusion from an estimate based on a floating point eigenvector.

* Take $n=w+10$. Evaluate $U1$ at $0,\ldots,n-1$ by the ratios $A_{pk+b}/A_k$, using rational products modulo $p^{n+v_p((n-1)!)}$. Newton interpolation keeps $n$ digits. The omitted series terms have coefficients in $p^n$ by their row indices. Division by the monic polynomial of the interpolation nodes preserves this bound on remainders.
* Apply the descending polynomial reduction by $\mathcal D$. By [division at infinity](two-dimensional.md), §1, degree $w+j$ loses at most $\lfloor\log_p(d+2j)\rfloor$ digits. For $0\le j\le10$ this is at most two. Thereafter it increases by at most one per step. Thus the retained errors as well as the entire omitted tail contribute within $p^{w+8}$ to the reduced polynomial. In particular $B_{D,0}\in p^{w-2}\mathbf Z_p$, also checked directly.
* Use $\lambda(z)\equiv (U^{L+1}z)(0)/(U^{L+1}1)(0)\bmod p^L$ for $L=8$. In fact the normalized iteration on integral covectors $\mu$ with $\mu(1)=1$ sends $\mu$ to $\mu U/\mu(U1)$. Its denominator is a unit and two such covectors agree on constants, so the nonconstant row bound gives contraction by $p^{-1}$. Starting at evaluation at zero proves the approximation. In the implementation, Lagrange evaluations at integer nodes are integral, and the $L$-node interpolation is valid modulo $p^L$ on $1,z$ and all their positive iterates by the same monic remainder argument. No spectral assertion about arbitrary node values is needed.
* These bounds give $E$ modulo $p^{w+6}$. Every reported valuation is strictly smaller than the available precision.

An [independent implementation](rows_independent.py) computes valuations and units of the factorial products separately, uses the full Lagrange coefficient matrix at $w+12$ nodes and iterates the monomial matrix modulo $p^{11}$. It checks the exact list, valuations and first nonzero digits. The [counts](rows_independent.txt) are 22 pairs at five, 25 at seven and two at eleven. Thus all the residual pairs contradict (3), finishing Theorem L. They provide examples where inferring a geometric gap from the preliminary minor conditions would lead to an error.

## 3. A compatible rational factor in orders three through thirty

**Theorem G.** Use the compatible rational realization in the introduction. In particular the same extreme factor over $\mathbf Q$ must give an actual filtered stable subspace at the auxiliary primes used below with the same Hodge degrees. For even all-half data take the simple extreme factor in the endpoint block of the rational inversion splitting. The following list gives its first positive degree. At every allowed ordinary target prime the congruence has precision at least $rs$ for every $N,s\ge1$.

| Orbit data | Count | Gap $r$ |
| --- | ---: | ---: |
| $d=3$ | 4 | 2 |
| $d=4$ | 14 | 3 |
| $5\le d\le30$, with at least one parameter different from $1/2$ | 724,816 | 1 |
| Odd all-half orders $5,7,\ldots,29$ | 13 | 1 |
| All-half order 6 | 1 | 5 |
| Even all-half orders $8,10,\ldots,30$ | 12 | 2 |

**Proof.** For an orbit list use a nondecreasing tuple of integers $m_i\ge2$. It specifies every primitive fraction of denominator $m_i$ once for each occurrence. The sum of the $\varphi(m_i)$ is $d$. There is no truncation of denominators in this enumeration, since $\varphi(l)^2/l\ge1/2$ follows by multiplication over prime powers. At a prime power $b^k$ the factor is $b^{k-2}(b-1)^2$ and only the factor at 2 can be less than one. Hence $l\le2d^2$.

At any ordinary auxiliary prime $b\ge\max(5,d)$ prime to every denominator, §4 of the descent theorem gives
$$
                 B1\in\mathbf Z_b1+b^r L_A,\qquad R_0 1\in b^w\mathcal T^0 .
$$
It follows that $q_i(1)\ne0$ for $0<i<w$ implies $r\le i$. At the auxiliary prime only, $q_i$ denotes the digit row computed with $b$ in place of $p$. The test needs one ordinary witness for each orbit list and does not require ordinary reduction at all primes.

The [translation computation](global_check.py) enumerates by totients and recursion. It multiplies the translates for each orbit modulo $X^3$ and sums them. For the mixed row of the table it finds $q_0(1)q_1(1)\ne0$ in every case, and in the last row $q_0(1)q_2(1)\ne0$. The [record](global_check.txt) gives counts by order and witness prime. The code label 0 reserves the 19 two-dimensional cases treated geometrically. The 13 entries labeled unresolved by this ordinary test are exactly the odd all-half row.

A [second computation](values.py) uses reduced fractions by gcd, partitions by exact weight and short factorial products. For mixed data it uses $U1$ at 0 and 1 modulo $b^2$, since
$$
          (U1)(1)-(U1)(0)\equiv b q_1(1)\pmod{b^2}.
$$
These values are sums of $A_j$ and $A_{b+j}/A_1$ for $0\le j<b$ respectively. Each orbit contributes integral digit ratios, so pairs of trailing zeros modulo $b^2$ can be discarded before multiplying by further orbits. For the even half data it uses the second forward difference at zero, equal to $2b^2 q_2(1)$ modulo $b^3$. The [output](values.txt) confirms all 724,828 positive tests with independently selected witnesses between 31 and 47.

For the odd all-half row, the [nonordinary test](odd-half.md) at three or 31 forces gap one. It gives two slopes $1/2$ on the extreme factor. This use of a nonordinary prime only detects the Hodge gap. For the last row the inversion splitting already puts the gap at least at two. Its upper bound just proved therefore suffices even without proving simplicity of the entire endpoint block. At $d=3,4$ and at all-half $d=6$ the two-dimensional cases and their congruences are in the earlier descent notes, ranges.md §§1–2. For $r=1$ use ordinary contraction at the target prime. For the last row use the inversion argument there, parity/parity.md, valid in every even order at least six. This finishes the proof.

The two tables concern distinct questions. Theorem G does not classify every subspace at a single prime, give a simplicity certificate for every factor, or allow an arbitrary change of the coefficient field. Theorem L uses no auxiliary realization.
