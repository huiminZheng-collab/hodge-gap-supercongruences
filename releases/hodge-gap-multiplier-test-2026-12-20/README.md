# A multiplier obstruction for hypergeometric truncations at one

**Anonymous research addendum · 20 December 2026**

在 $\tau=1$，从标准截断的全层 $2s$ 精度可以推出任意正乘子的同样精度吗？这里给出一个反例族。素数固定为 13，四个半参数加一对四分参数，另可添加任意多个由 156 个半参数组成的组。标准截断每层都成立，乘子 2 在第一层即失败。这解释了为什么从数值观察走向几何下降需要额外输入。

## 1. Result and scope

Write
$$
 A_n=\prod_{a\in\alpha}\frac{(a)_n}{n!},\qquad F(N)=\sum_{n=0}^{N-1}A_n.
$$
**Theorem.** For every integer $k\ge0$, take $p=13$ and
$$
 \alpha=\big((1/2)^{[4+156k]},1/4,3/4\big)
$$
where brackets indicate multiplicity. Then $F(p)\equiv11\bmod p$ and there is a unique unit $\gamma\in\mathbf Z_p^\times$ for which
$$
 \frac{F(p^s)}{F(p^{s-1})}\equiv\gamma\pmod{p^{2s}}\qquad(s\ge1).
$$
Yet
$$
 F(2p)-\gamma F(2)\equiv91\pmod{169}.
$$
In particular even allowing the unit root to be inferred solely from the standard quotients does not justify imposing their precision on every multiplier.

[Roberts–Rodriguez Villegas, Conjecture 1](https://arxiv.org/pdf/1803.10834v1#page=3) takes the exponent from a specified motivic Hodge gap and uses the standard quotients. The theorem is a counterexample to an extrapolation based on numerical precision alone. It does **not** contradict that conjecture. In the compatible rational polarized setting of the companion notes *Geometric descent for hypergeometric truncations at one*, the $k=0$ datum has gap 1 (the certificate in challenge/witnesses.tsv with denominators $2,2,2,2,4$, auxiliary primes 3 and 7). We make no classification claim for $k>0$. The arithmetic proof below is independent of any motivic identification.

## 2. A three-row test

Here $p$ is an odd prime. The parameters in $(0,1)\cap\mathbf Q$ have denominators prime to $p$ and the multiset is stable under $a\mapsto a'=(a+[-a]_p)/p$, with brackets denoting least residues. Suppose $F(p)$ is a unit. Write $\mathcal T=\mathbf Q_p\langle z\rangle$. The digit weights and operator are
$$
 \phi_b(pn)=A_{pn+b}/A_n,\quad
 Uh(z)=\sum_{0\le b<p}\phi_b(pz)h(pz+b),\quad
 \mathcal L_N h=\sum_{0\le n<N}A_n h(n).
$$
For a single parameter put $c_a(n)=(a)_n/n!$. We have $\phi_b=\prod_a\phi_{a,b}$ where
$$
 \phi_{a,b}(pn)=c_a(pn+b)/c_{a'}(n),\qquad
 \phi_{a,b}(X)=\phi_{a,0}(X)(X+a)_b/(1+X)_b
       \in\mathbf Z_p[[X]].
$$
For completeness take a coefficientwise convergent subsequence of the products
$$
 \prod_{\substack{1\le j\le[a-1]_{p^L}\\p\nmid j}}(1+X/j)
$$
as $L\to\infty$ to obtain $\phi_{a,0}$. At $X=pn$ cancellation by shifting the product leaves the unit factors in $(a)_{pn}/(pn)!$ in the limit. The removed multiples of $p$ contribute exactly $c_{a'}(n)$. This also proves uniqueness by evaluation at nonnegative integers accumulating at zero. The denominators of the finite products for $b<p$ have unit constant term. In particular $A_n$ is integral by recursion. These digit calculations follow the method of [Blanco Gómez](https://doi.org/10.5281/zenodo.25032501) and the companion descent notes.

Let $U_{ij}=[z^i]U(z^j)\in p^i\mathbf Z_p$ by expansion. Set
$$
 q_{ij}=p^{-i}U_{ij}\bmod p,\quad 0\le i,j\le2,\qquad
 q^{(2)}=(q_{ij})_{0\le i,j\le1}.
$$
We impose the following two determinant conditions.
$$
               \det q^{(2)}=\det q=0\quad\text{in }\mathbf F_p.             \tag{1}
$$

**Proposition.** Put $E_{N,s}=F(Np^s)-\gamma F(Np^{s-1})$, with the unique unit eigenvalue of $U$ as $\gamma$. Under (1) the following are exact criteria.

* $E_{1,s}\in p^{2s}\mathbf Z_p$ for all $s\ge1$ if and only if $q_{11}=q_{12}q_{21}=0$.
* If $A_1$ is a unit, the assertion for every positive $N,s$ holds if and only if in addition $q_{10}=q_{12}q_{20}=0$. It suffices to test $N=1,2$ at $s=1,2$.
* If $q_{01}\ne0$, the standard assertion under (1) suffices for every multiplier, with no assumption on $A_1$.

**Proof.** The $i$th output row has norm at most $p^{-i}$. Define
$$
 \mathscr A=\det(1-TU),\qquad
 \mathscr B_N=\mathscr A\,\mathcal L_N(1-TU)^{-1}1
             =\mathscr A\sum_{s\ge0}F(Np^s)T^s.
$$
Indeed $\mathcal L_N U=\mathcal L_{pN}$ by regrouping. The determinant can be defined by principal minors. Row bounds give convergence of their sums. The finite-dimensional identities used below pass to the limit by truncating output rows, which approximates $U$ in operator norm. In particular
$$
 \mathscr B_N=[x]\det(1-TU+x\,1\mathcal L_N),\quad
 v_p([T^i]\mathscr A)\ge\binom i2,\quad
 v_p([T^i]\mathscr B_N)\ge\binom{i+1}2.
$$
In the last determinant the rank-one perturbation occupies row zero, leaving $i$ distinct positive rows.

We have $\mathscr A\equiv1-F(p)T\bmod p$. Its simple unit zero lifts uniquely, and we write that zero as $1/\gamma$. Equivalently $\gamma$ is the unique unit eigenvalue. For a direct justification split off the constant coordinate. The remaining block $D$ has norm at most $p^{-1}$, so $1-TD$ is invertible on $|T|_p\le1$. The scalar Schur complement vanishes exactly at the unit zero and its kernel lifts to a nonzero eigenvector. Also $F(p^s)\equiv F(p)^s\bmod p$ by digit recursion.

For $\mathscr C=\mathscr A/(1-\gamma T)$, write $C_i=[T^i]\mathscr C$. Backward division from the zero gives
$$
 C_i=-\sum_{j>i}\gamma^{i-j}[T^j]\mathscr A,\qquad
 v_p(C_i)\ge\binom{i+1}2.
$$
For $i=2,3$ the only principal minor of $\mathscr A$ of possible lowest valuation uses rows $0,\ldots,i-1$. Thus (1) says precisely that the second and third coefficients have valuations at least 2 and 4 respectively. First using the third coefficient $C_3-\gamma C_2$ and then the second $C_2-\gamma C_1$ shows $v_p(C_2)\ge4$, $v_p(C_1)\ge2$. The other indices already meet $v_p(C_i)\ge2i$. Hence $\mathscr C(t/p^2)$ is an integral formal unit. This proof accounts for the whole denominator without any geometric hypothesis.

Now $\mathscr B_N/\mathscr C=F(N)+\sum_{s\ge1}E_{N,s}T^s$. After scaling $T=t/p^2$, it suffices and is necessary that the first two positive coefficients of the scaled numerator be integral. All higher coefficients are integral by their triangular bounds. Up to the sign $(-1)^i$, the first two unscaled coefficients divided respectively by $p,p^3$ reduce to
$$
 \det\begin{pmatrix}L_0&L_1\\q_{10}&q_{11}\end{pmatrix},\qquad
 \det\begin{pmatrix}L_0&L_1&L_2\\q_{10}&q_{11}&q_{12}\\q_{20}&q_{21}&q_{22}\end{pmatrix},
 \qquad L_j=\mathcal L_N(z^j)\bmod p .
$$
Only these row sets contribute modulo $p$. For $N=1$ use $(1,0,0)$ as top row. This proves the first equivalence. For $N=2$ the row acquires $A_1(1,1,1)$. The two extra equations are exactly those claimed if $A_1$ is a unit. Together the four equations make both determinants vanish for every top row. The equivalence through degree two holds also on the error side, by the integral formal unit. Finally if $q_{01}\ne0$, (1) and the standard conditions force first $q_{10}=0$ by the two-row minor and then $q_{12}q_{20}=0$ by the three-row determinant. This proves the proposition.

## 3. Computation of the example and the infinite family

For $p=13$ the three types of digit weights through degree two can be calculated from the elementary products in §2. One convenient formula in $\mathbf F_{13}[X]/(X^3)$ uses
$$
 D(Y)=\binom{Y+6}{6}^4\binom{Y+3}{3}\binom{Y+9}{9},\qquad
 q_{ij}=[X^i]\sum_{b=0}^{12}D(X+b)(X+b)^j .
$$
Indeed a full block of units in the product for $\phi_{a,0}$ gives $1-X^{12}$ modulo 13. The partial block of length $[a-1]_{13}$ gives its corresponding binomial. Multiplication by $(X+a)_b/(1+X)_b$ translates the binomial by $b$. For $k=0$ the result is
$$
              q=\begin{pmatrix}11&0&10\\8&0&3\\0&0&12\end{pmatrix}.
$$
Both preliminary determinants vanish. The two standard equations hold. Since $A_1=3/256\equiv9\bmod13$, the first extra condition for all multipliers fails. More explicitly $E_{2,1}/p\equiv A_1q_{10}=7\bmod13$. Here we used $C_1\equiv0\bmod p^2$ and the negative sign for the degree-one minor. This proves the assertions for $k=0$, including uniqueness since the standard quotients are units and determine $\gamma$ to arbitrary precision.

In the same truncated ring, any element with nonzero constant has 156th power 1, by the 13th power map and the order of the multiplicative group of the field. A half-parameter digit factor having zero constant is already killed by the four copies present. Adding $156k$ copies therefore leaves every digit product unchanged through degree two. It preserves $A_1\bmod13$ as well. The calculation and the proof apply to all $k\ge0$. The case $k=1$ already has $p<d$.

## 4. Reproduction

Run from this directory using Python 3.10 or later, without optimization. The two arithmetic programs use the standard library. The last command additionally requires cryptography.

~~~sh
python -B q13.py
python -B gap2_test.py
python -B verify_release.py
~~~

[Field calculation and direct sums](q13.py) · [Output](q13.txt) · [Independent matrix checks](gap2_test.py) · [Output](gap2_test.txt) · [Interpolation code](small.py)

For the direct check write $C(n)=\binom{2n}n$. Splitting $(1/2)_{2n}$ into two progressions gives
$$
              A_n=\frac{C(n)^{5+156k}C(2n)}{2^{(14+312k)n}} .
$$
The script uses this expression through $13^4$ terms at $k=0,1,2$. For $k=0$ the residues of $F(13),F(2),F(26)$ modulo 169 are $37,36,71$ respectively. Thus $71-37\cdot36\equiv91\bmod169$, as required.

The matrix check computes the leading four rows and columns modulo $p^4$ by interpolation at $0,1,2,3$ with $v_p(3!)$ guard digits. Reduction by the monic node polynomial keeps the omitted rows zero to that precision. For the unit approximation it applies $U$ four times to 1 and takes the ratio of consecutive constant terms. To justify this even without (1), use the triangular bounds on $\mathscr B_1,\mathscr C$ with $T=t/p$. Their quotient is then integral, giving the standard one-digit-per-layer bound. The program also compares the first two layers to direct summation for $N=1,2$. In the sample, 55 of 765 ordinary cases pass (1), 19 of those pass the standard test and 18 pass the two-multiplier test. This is a selected set including the constructed example, without statistical interpretation.

This AI-assisted note has been internally cross-checked. It has no external peer review, formal verification or claim of priority. See the [authorship protocol](AUTHORSHIP-PROTOCOL.md), [rights](RIGHTS.md) and [external timestamp](timestamp/VERIFICATION.md).
