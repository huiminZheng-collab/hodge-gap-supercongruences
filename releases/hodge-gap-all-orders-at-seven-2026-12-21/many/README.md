# Six or more deleted pairs at seven

Let $p=7$, take the argument $+1$, all lower entries one, and upper entries in $(0,1)$ forming a multiset of complete primitive rational orbits of denominators prime to seven. Put
$$
 A_j=\prod_\alpha\frac{(\alpha)_j}{j!},\qquad F(M)=\sum_{0\le j<M} A_j,\qquad
 E_{N,s}=F(N7^s)-\gamma F(N7^{s-1}).
$$
The multiplicities modulo seven in order are $(a,a,t,u,k,u,t)$. In particular $a$ counts deleted pairs. As soon as $a>0$, $F(7)\equiv1\bmod7$. Let $\gamma$ be the unit eigenvalue of the analytic digit operator below.

**Theorem.** For $a\ge7$, assume only that for an integer $r\ge1$ and for every fixed positive multiplier $N$ one has
$$
                 v_7(E_{N,s})\ge rs-O_N(1) \qquad (s\to\infty).
$$
Then $r<a$, and $v_7(E_{N,s})\ge rs+1$ for all $N,s\ge1$. The multiplicities of all five denominators $2,3,4,5,6$ are unrestricted.

At $a=6$, use the local geometric hypotheses of the descent theorem at one for the actual extreme subspace and its first positive Hodge degree $r$. Then $r\le7$ and $v_7(E_{N,s})\ge rs$ for all $N,s\ge1$. The geometric hypotheses also supply the preceding asymptotic assumption when $a\ge7$.

The analytic inputs below are the digit formula of descent.md §§2,4 from *Geometric descent for hypergeometric truncations at one* and the compactness argument in moment-obstruction.md §1 and jordan-and-iterates.md §1 from the all-orders-at-three notes. The extra geometric input used only in §6 is stated there in cofactor form. The argument uses finite integer checks, with the complete procedure in §7.

## 1. Centered iterates and the residue constraints

On $\mathcal O=\mathbf Z_7\langle z\rangle$ use the analytic digit weights $\phi_b(7n)=A_{7n+b}/A_n$, with $\phi_b(X)\in\mathbf Z_7[[X]]$ and $\phi_0(0)=1$. Put
$$
 P(z)=\phi_0(7z),\quad
 Q_b(z)=7^{-a}\prod_\alpha\frac{(7z+\alpha)_b}{(7z+1)_b}\quad(1\le b\le6),
$$
$$
 Uf(z)=P(z)\left(f(7z)+7^a\sum_{b=1}^{6}Q_b(z)f(7z+b)\right),\quad
 cf=f-f(0),\quad w_i=(cU)^i1 .
$$
All $Q_b$ are integral, since each zero residue supplies a numerator divisible by seven. Row $j$ of $U$ has order at least $j$. Write $L=\min(r,a)$. The estimates used are
$$
 P\equiv1\bmod7^L,\quad w_i\in7^{Li}\mathcal O,\quad
 w_i(7z)\in7^{L(i+1)}\mathcal O,\quad v_7(E_{N,s})\ge Ls+1.           \tag{1}
$$

For clarity, normalized iteration $\ell\mapsto\ell U/\ell(U1)$ on integral linear functionals taking $1$ to $1$ contracts by the row bound. The fixed functional $\lambda$ has $\lambda U=\gamma\lambda$, with $\lambda(Z)\subset7^a\mathbf Z_7$ on $Z=z\mathcal O$ by iterating this equation, since $eUZ\subset7^a\mathbf Z_7$ and $cUZ\subset7Z$ for $ef=f(0)$. Put $Jf=f-\lambda(f)$ on $Z$, $T=cUJ$, $v=cU1$. Then
$$
 (U^s-\gamma U^{s-1})1=JT^{s-1}v,\qquad
 E_{N,s}=\mathcal L_N JT^{s-1}v,\quad
 \mathcal L_N f=\sum_{0\le n<N} A_n f(n).
$$
Here $Tf\equiv P(z)f(7z)\bmod7^a$ and $\mathcal L_NJZ\subset7\mathbf Z_7$, since $A_n\equiv0\bmod7$ when $7\nmid n$.

Inductively $T^{i-1}v\in7^{Li}Z$. Otherwise at the first failure $g=T^{i-1}v/7^{L(i-1)}$ has order $b<L$ and row $j$ of order at least $j$. Its primitive normalization is supported modulo seven in degrees $1,\ldots,b$. Every such vector has $T$-image of order at most $b$, by the formula modulo $7^a$. The row bounds preserve the support restriction after normalization. Successive primitive vectors have tails of order at least $j-b$ in row $j$, so a subsequence converges to a primitive vector $f$. The original orders grow by at most $b<r$ per step. The asymptotic estimate for each fixed $N$ therefore gives $\mathcal L_NJf=0$ for all $N$ on this same limit. Taking differences in $N$ forces $Jf$ to vanish at every nonnegative integer, impossible since $cJf=f$. This proves the induction and the first and last claims of (1). The integral span of the vectors $7^{-Li}T^{i-1}v$ is stable under $T/7^L$, hence also under $cU/7^L$ since $cUf=Tf+v\lambda(f)$ on $Z$. This proves the $w_i$ bound. Applying $cU$ once more to $7^{-Li}w_i$ and using the zero digit modulo $7^L$ proves the bound on $w_i(7z)$.

For the exclusion arguments assume $r\ge a\ge6$. The unscaled zero-digit formula modulo seven, with the deleted pairs canceled, gives
$$
 \bar\phi_0(X)=\prod_{x=2}^6
 \left((1-X^6)^{-1/2}\prod_{h=1}^{x-1}(1+X/h)\right)^{n_x},
 \quad (n_2,n_3,n_4,n_5,n_6)=(t,u,k,u,t).
$$
By (1) this is one modulo $X^6$. Its logarithmic derivative in degrees $0,2,4$ gives the matrix on $(t,u,k)$
$$
                  \begin{pmatrix}2&3&3\\2&4&1\\2&6&6\end{pmatrix}.
$$
Its determinant is $4\bmod7$, so $7\mid t,u,k$. In particular $t>0$ implies $t\ge7$, and the unscaled zero digit is one through degree six modulo seven by Frobenius.

## 2. Two independent eliminations of the five free counts

Let $m$ run over the orbit denominators with repetitions, $d$ over divisors, and use the Möbius function $\mu_{\rm M}$. Define
$$
 C_d=\sum_{m:d\mid m}\mu_{\rm M}(m/d)-[d=1]\sum_m\varphi(m),\quad
 L_j=\sum_d C_d d^j,\qquad C=\sum_d C_d d\,\frac{\log(d^6)}7 .
$$
Here $L_1=0$. Single-orbit values are denoted by appending $(m)$. The factorial identity $A_n=\prod_d ((dn)!/d^{dn})^{C_d}$ follows by Möbius inversion. Removing multiples of seven gives
$$
 \log P(z)=-7Cz+\sum_d C_d H(dz),\qquad
 H(t)=\sum_{j\ge1}\frac{(-1)^{j-1}7^j}{j}
       \Big(\sum_{v=1}^6 v^{-j}\Big)\sum_{0\le i<t}i^j .
$$
The polynomial sums have coefficient denominators of order at most $\lfloor\log_7(j+1)\rfloor$ by summing in falling factorials. Thus the identity on nonnegative integers extends analytically. The block product $\prod_{v=1}^6(1+7i/v)$ is invariant under $i\mapsto-1-i$, so $H$ is odd by the difference equation and $H(0)=0$. Consequently all nonconstant even coefficients of $P$ are zero modulo $7^{2a}$ by (1) and $P(z)P(-z)=1$.

The orders of $[t^h]H$ at $h=3,5,7,9,11,13$ are $3,5,5,9,11,12$. Indeed after extracting $(-1)^{h-2}7^{h-1}/(h(h-1))$ the power-sum formula gives
$$
 \sum_{b\ge0}(-7)^b\binom{h-2+b}{h-2}B_b\sum_{v=1}^6 v^{1-h-b}.
$$
Use $B_1=-1/2$. The $b=0$ sums modulo 49 are $14,14,20,7,35,34$. The $b=1$ term vanishes modulo 49 by oddness of the inverse power on the finite field. The $b=2$ term has integral $B_2$, and $7B_b$ is integral for every $b$ by the Bernoulli multiplication identity, giving the same vanishing thereafter. For example the denominator bound follows inductively from
$$
 (1-7^b)B_b=\sum_{i=0}^{b-1}\binom bi 7^{i-1}B_i\sum_{v=0}^{6} v^{b-i}\qquad(b\ge1).
$$
The linear contribution of $H$ disappears by $L_1=0$. Hence
$$
 v_7(C)\ge a-1,\qquad v_7(L_h)\ge a-c_h,\quad
      (c_3,c_5,c_7,c_9,c_{11},c_{13})=(3,5,5,9,11,12).             \tag{2}
$$

Take $W(x)=\prod_{j=-6}^{6}(x+j)$ and define
$$
 D_m=\frac1{7\cdot13!}\sum_{d\mid m}\mu_{\rm M}(m/d)W(d).
$$
Every $W(d)$ is divisible by $13!$ and has at least two factors divisible by seven if $7\nmid d$. Thus $D_m$ is integral. It is zero for $2\le m\le6$. For $m>7$ it is positive and $7\cdot13!D_m<2m^{13}$, since $0\le W(d)/W(m)\le(d/m)^{13}$ for a proper divisor and $\sum_{j\ge2}j^{-13}<1$. As $W$ is odd, its sum against $C_d$ uses exactly the powers in (2) and $L_1$. Thus
$$
                \sum_{m>7}D_m\equiv0\bmod7^{\max(a-14,0)}.             \tag{3}
$$

For a second congruence use the six rows
$$
 V=\left(C,L_3,L_5,\frac{L_7-7C}{49},
                   \frac{L_9-L_3}7,\frac{L_{11}-L_5}7\right)^t .
$$
They are integral by Fermat and $\log(d^6)\equiv d^6-1\bmod49$. The first five entries of $V(2),\ldots,V(6)$ give a matrix $B$ with determinant $3\bmod7$. For each $m>7$ subtract the unique linear combination of those five full columns canceling the first five entries of $V(m)$. Write $R_m$ for its remaining last entry. This operation is integral, annihilates the five small columns, and the six entries of the total column have orders at least $a-1,a-3,a-5,a-7,a-10,a-12$ by (2). Therefore
$$
                \sum_{m>7} R_m\equiv0\bmod7^{\max(a-12,0)}.          \tag{4}
$$
The program only uses up to ten digits of (4). With $M=7^{52}$ it evaluates $\log(d^6)/7$ modulo $M$ as $(d^{6M}-1)/(7M)$, using the numerator modulo $7M^2$. This is valid by the logarithm series for $d^{6M}$. The fourth row loses one digit, leaving ample precision.

## 3. Finite range and enumeration

The price of a positive-cost orbit is $a_m=\#\{1\le i<m/7:\gcd(i,m)=1\}$. The numerators divisible by seven are exactly $7i$ for these indices. By inclusion-exclusion and centering the residues $1,\ldots,6$ at $7/2$,
$$
 |a_m-\varphi(m)/7|\le(5/14)2^{\omega(m)}.
$$
Prime-power multiplication gives $\varphi(m)\ge m^{3/4}/2$ and $\varphi(m)/2^{\omega(m)}\ge m^{1/3}/4$. In both cases only the primes two and three can lower the product, with respective combined constants $2/6^{3/4}$ and $1/(2\sqrt[3]6)$. Thus for $m\ge8000$ we have $\varphi(m)\le14a_m$. The same bound is checked directly for smaller eligible $m>7$. Consequently
$$
 m\le(28a_m)^{4/3},\qquad
 0<7\cdot13!\sum D_m<2(28a)^{52/3}.
$$
At $a=70$ the last upper bound is less than $7\cdot13!\,7^{a-14}$ by cubing. This persists by $71^{52}<7^3\,70^{52}$. Thus $a\le69$ and $m<25000$.

[The catalog](seven_catalog.py) finds 788 types of positive price at most 69. The maximum denominator is 1980. The exact maximum of $\sum D_m$ at price $j$ is the maximum of $D_m$ plus the maximum already found at $j-a_m$, over $a_m\le j$, starting from zero at $j=0$. By (3) the largest price still possible is 49, leaving 554 types.

[The sieve](seven_sieve.cpp) orders these types by price and then denominator. Enumerate multisets in nonincreasing index order with repetition. When the remaining price is at most eight, join to the table of all such suffixes by price and required residues in (3) and (4). The suffix indices may not exceed the last prefix index. Within each hash bucket the largest suffix index is nondecreasing, and the exact residues and price are tested, so collisions cannot suppress a match. For a positive remaining price the next strictly larger multiple in (3) must be reachable, even when the current sum is divisible. Branches failing that test are skipped using the usual unrestricted-repetition maximum for the remaining price with the allowed indices. This gives every candidate exactly once. The positive sums are below $49\cdot2^{110}<2^{116}$, within unsigned 128-bit arithmetic. Residues of (4) are summed in 64 bits from at most 49 numbers less than $7^{10}$.

## 4. Even coefficients and the two small tests

Write $V_i=w_i/7^{ai}$. By (1) each is integral and $[z^j]V_i$ is divisible by $7^{a-j}$ for $j<a$. Also
$$
 [z^j]V_1\equiv[z^j]\sum_{b=1}^6Q_b\bmod7^a\qquad(j>0\text{ even}),  \tag{5}
$$
by the even coefficients of $P$. The recurrence is
$$
 V_{i+1}=c\left(P(z)\left(7^{-a}V_i(7z)+
                    \sum_{b=1}^6Q_b(z)V_i(7z+b)\right)\right).          \tag{6}
$$
The bracket is integral by (1).

**Case $t=0$.** The catalog allows only denominators $8,10,12$ at positive price, each of price one and with one residue five. Among the small denominators only $2,3$ are possible. Thus digits $b\ge3$ vanish modulo $7^a$ in (5). For every multiset of the three positive-price types of total price $6\le a\le49$, solve $C=L_3=0\bmod H$ for the two free counts, where $H=7^{a-3}$. The determinant is $2\bmod7$. Imposing $L_5=0\bmod7^{a-5}$ leaves 28 rows at six, six at seven and none above. For $Q_1,Q_2$ both free factors are units with constant reduction. The ratio of the digit-two to digit-one constant for each orbit is $-1\bmod7$ (the rational ratios are $3/4$ and $5/9$). Changing either count by $H$ therefore preserves both factors up to scalar units modulo $7^{a-2}$, changing their relative phase by $-1$. The two choices of adding $0$ or $H$ to the first count cover all lifts up to a common scalar unit. [The final checks](seven_finish.py) impose (5) through $j<a$ to precision $7^{a-j}$. None survives.

**Case $t>0$.** Now $t\ge7$, so $Q_b\equiv0\bmod7^7$ for $b\ge2$. Let $\nu$ run through the $a$ zero-residue entries,
$$
 \Pi_*(z)=\prod_\nu(z+\nu/7)=\sum z_j z^j,\quad
 \eta=\prod_{\alpha\not\equiv0}\alpha,\quad
 s_i=\sum_{\alpha\not\equiv0}\alpha^{-i}-d,
$$
where $d$ is the total number of upper entries. The residue constraints give $s_i\equiv-a\bmod7$. Thus
$$
 \eta^{-1}Q_1=\Pi_*(z)(1+7z)^{-d}\prod_{\alpha\not\equiv0}(1+7z/\alpha)
 \equiv\Pi_*(z)\left(1+7s_1 z+49\binom{a+1}{2}z^2\right)\bmod343.       \tag{7}
$$
For $2\le j<a$ even, (5) first gives $[z^j]Q_1\equiv0\bmod7$. In the coefficient of degree $j$ in (6) at $i=1$, all positive-digit terms vanish modulo seven, since the shifted inputs have constant reductions. The same holds for the output. Thus $[z^j]V_1$ is divisible by $7^{a-j+1}$. By (5) and (7) this forces
$$
 z_j-7a z_{j-1}\equiv0\bmod49 \qquad(2\le j<a,\ j\text{ even}),      \tag{8}
$$
$$
 z_j+7s_1 z_{j-1}+49\binom{a+1}2z_{j-2}\equiv0\bmod343
                           \qquad(2\le j\le a-2,\ j\text{ even}).       \tag{9}
$$
Crucially (9) requires just one extra unknown $s_1\bmod49$ with $s_1\equiv-a\bmod7$, for all the even rows together. No enumeration of the five free exponents is required.

## 5. The last analytic cases

The [recorded counts](expected.txt) include all costs. Above 19 none pass (3) and the truncated (4). At 18 and 19 none pass (8) modulo seven. The smaller counts in the $t>0$ search are as follows. Rows with $t=0$ before adding the free exponents are included.

| $a$ | (3) and (4) as used | (8) mod 7 | (8) mod 49 |
|---:|---:|---:|---:|
| 17 | 3156 | 61 | 0 |
| 16 | 64774 | 0 | 0 |
| 15 | 1300963 | 29839 | 0 |
| 14 | 3621784 | 375 | 0 |
| 13 | 9823156 | 263367 | 6 |
| 12 | 25872843 | 22668 | 3 |
| 11 | 9424057 | 42083 | 12 |
| 10 | 3310428 | 1477 | 1 |
| 9 | 1116302 | 5725 | 0 |
| 8 | 359293 | 2800 | 17 |
| 7 | 109580 | 679 | 8 |
| 6 | 31371 | 832 | 10 |

In the sieve the seven root counts modulo seven are packed in separate bytes, each at most 49. This permits memoizing the first test modulo seven. The second digit is evaluated directly on the corresponding multiset. [The last program](seven_finish.py) recomputes $\Pi_*$ by orbit polynomial multiplication, verifies (8) again, and tests all seven lifts in (9). Only two rows remain. In ascending coefficient order modulo 343 they are

| $a$ | nonfree denominators | $s_1\bmod49$ | $\Pi_*$ |
|---:|---|---:|---|
| 7 | $9,24,68$ | 0 | $126,342,0,98,0,280,49,1$ |
| 6 | $9,15,15,30$ | 15 | $295,84,98,100,133,294,1$ |

At seven, (7) gives $[z^6]Q_1\equiv49\eta\bmod343$ and $[z^5]Q_1\equiv0\bmod7$. In degree six all positive-digit terms in (6) now vanish modulo 49. The constant of the shifted input multiplies the sixth coefficient, its linear term is divisible by seven and multiplies the fifth, and all higher terms are divisible by 49. Thus for $i=1,2$
$$
                  [z^6]V_{i+1}\equiv [z^6]V_i/7\bmod49.
$$
Since $[z^6]V_3$ is divisible by seven, $[z^6]V_2$ is divisible by 49 and $[z^6]V_1$ by 343. This contradicts (5). All $a\ge7$ are excluded under $r\ge a$, proving the first assertion via (1).

## 6. The remaining six-deletion row under geometric descent

We use the ordinary open Kummer realization of the descent theorem, its polynomial comparison with $B=7^{d-1}\Phi^{-1}$, and the actual Frobenius-stable extreme subspace containing $1$ with the induced filtration, weak admissibility, pairings and symmetric Hodge degrees stipulated there. These imply the asymptotic input. Write $Y_s=(U^s-\gamma U^{s-1})1$ and $\mathscr A(v)=\det(1-vU)$. The additional input from descent.md §§3,5 for $1\le R\le r$ is
$$
 \operatorname{ord}Y_s\ge Rs-\binom R2+\ell_R,\qquad
 v_7([v^{j+1}]\mathscr A)\ge Rj-\ell_R,                              \tag{10}
$$
where $\ell_R$ is the negative Gauss order of the quotient polynomial $P_{H/A}(v/7^R)$. Indeed the cofactor proof applies to every integral coefficient functional, and the only remaining factor of negative rescaled Gauss order is the unit root, contributing $R$. The quotient is taken with respect to the actual stable factor.

Assume $r\ge8$. We are in the second remaining row above. Write $D_{ij}=7^{-i}[z^i]Uz^j$, and use the unscaled variable $X$ by setting $(\mathcal U f)(7z)=Uf(z)$. For $\Pi(X)=\prod_\nu(X+\nu)$ the first two digits give
$$
 \mathcal U\Pi(X)=\phi_0(X)\Pi(X)G(X),\quad
 G(X)=1+\prod_\nu\left(1-\frac{\nu^2}{(1+X)^2}\right)
                     \prod_{\rm retained}\frac{X+\alpha}{X+1},       \tag{11}
$$
up to terms whose coefficients at degree $i$ have order at least $a+t-i$ when positive. This follows by including the shifted input $\Pi(X+1)$ in digit one. The omitted terms vanish modulo 49 through degree eight. Put $\rho=\prod_{\rm retained}\alpha\equiv\eta\bmod7$. Through degree six modulo seven, $\phi_0$ is one and $G$ is the constant $1+\rho$, by the residue constraints. In particular $D_{60}\equiv\rho\bmod7$, so $\operatorname{ord}Y_1=6$ by (1) and centering. From (10) at $R=8$ we get $\ell_8\le26$. Consequently the coefficients of $\mathscr A$ in degrees seven and eight have orders at least 22 and 30, above the row bounds 21 and 28 by one and two.

In degree seven only the initial principal minor matters modulo one further digit. Replace its column six by $\Pi$, a unit triangular change. The low square on indices zero through five is triangular with diagonal one modulo seven. By (11) the reduced determinant is $1+\rho$, forcing $\rho=-1\bmod7$.

In degree eight the only other set within one extra row weight is $\{0,\ldots,6,8\}$. Its changed column vanishes modulo seven by (11). In the initial set divide the changed column by seven. Modulo seven its entries below degree six are zero, since the low coefficients of $\Pi$ and the required coefficients of $G$ already carry one digit each. Its degree-seven entry is $[X]G/7\bmod7$, using $[X]\phi_0\equiv0\bmod7$. Column seven vanishes in degrees below six modulo seven and gives $-1,0$ in degrees six and seven, by the two-digit expression $X^6(X-(1+X))$ through degree seven. The required second digit of the determinant therefore gives $[X]G\equiv0\bmod49$.

But the logarithmic derivative of $G-1$ at zero is
$$
 E_1=\sum_{\rm retained}(\alpha^{-1}-1)
           +\sum_\nu((1-\nu)^{-1}+(1+\nu)^{-1}-2)
       \equiv s_1+a-7z_5\equiv21\bmod49.
$$
Here $z_5=294\bmod343$ from the last row. Since $G(0)-1$ is a unit, this contradicts the derivative condition. Hence $r\le7$.

For $r\le6$ use (1). For $r=7$ the initial six rows give the sixth Fredholm coefficient of order exactly 15 by triangularity. Applying (10) with $R=7,j=5$ gives $\ell_7\ge20$, hence $\operatorname{ord}Y_s\ge7s-1$. Finally $Y_s=JcY_s$ and $\mathcal L_NJZ\subset7\mathbf Z_7$ restore the missing digit simultaneously for all multipliers. This proves the second assertion.

## 7. Reproduction

The companion files are [seven_catalog.py](seven_catalog.py), [seven_sieve.cpp](seven_sieve.cpp), [seven_finish.py](seven_finish.py), [replay.py](replay.py), and [expected.txt](expected.txt). Run Python 3.9 or newer with a C++17 compiler providing unsigned 128-bit integers.

~~~text
python -B replay.py
~~~

The optional argument *--cxx PATH* selects a compiler. The replay builds in a temporary directory and verifies every output line. The two generated tables are small, holding 554 orbit types and 57 rows respectively. No external data, computer algebra package or large saved intermediate table is needed. These finite integer checks support the stated steps under the given hypotheses. They do not supply a geometric factor or a formal verification.
