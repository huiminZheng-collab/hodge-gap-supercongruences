# The prime two on the fiber at one

Use the notation of the descent argument. This supplement treats all odd-denominator multisets in its scope and does not use a low-rank search. The conclusion is conditional on exactly the geometric factor hypotheses in that argument. The obstruction to a two-dimensional factor at higher ranks below is a consequence of the digit matrix itself.

## 1. Statement

Suppose $p=2$ is allowed. The upper parameters occur in complementary pairs and none equals $1/2$. Thus $d=2e$, $e\ge2$, $w=2e-1$. Let $A$ be the filtered extreme factor in the descent theorem, with Hodge gap $r$. Then $F(2)$ is automatically a unit and
$$
 \boxed{F(N2^s)-\gamma F(N2^{s-1})\in 2^{rs}\mathbf Z_2
           \qquad(N,s\ge1).}                                             \tag{1}
$$
In fact an extreme factor of dimension two with the stated hypotheses is impossible for $e\ge6$. The impossibility concerns an actual stable subspace containing the class of 1. It does not preclude an arbitrary two-dimensional spectral subspace.

We write $L=\mathbf Z_2[z]_{<w}$, $\mathcal T^0=\mathbf Z_2\langle z\rangle$, $B=\Pi U|_L$, $R_0=\Delta U|_L$, so
$$
 U h=B h+\mathcal D R_0 h\quad(h\in L),\qquad
 U\mathcal D=2^d\mathcal D S,\qquad S f(z)=\phi_0(2z) f(2z).
$$
The geometric input identifies the first block $B$ on this basis with $2^w\Phi^{-1}$. Here $\mathcal D f=z^d f-Q(z)f(z+1)$, $Q(z)=\prod_{a\in\alpha}(z+a)$.

## 2. Low rows and divisibility of the tails

For every $n\ge1$ one has
$$
                  v_2(A_n)\ge e .                                       \tag{2}
$$
Indeed each complementary pair has one even member. In the digit formula for the valuation, at $b=v_2(n)+1$ one has $[n]_{2^b}=2^{b-1}$, while the two thresholds $[-a]_{2^b},[-(1-a)]_{2^b}$ sum to $2^b-1$. At least one threshold is exceeded. This gives (2) and hence $F(2)\equiv1\bmod2$.

For $h\in L$ put
$$
 \mathcal H_h(X)=\phi_0(X)\left(h(X)+\frac{Q(X)}{(1+X)^{2e}}h(X+1)\right),
 \qquad U h(z)=\mathcal H_h(2z).
$$
The series $\phi_0(X)$ is congruent to 1 modulo 2. In the finite product for the unit factors, the number of odd indices in a pair of complementary initial intervals of total length $2^l-1$ is $2^{l-1}$. Thus the whole product modulo 2 is $(1+X)^{e2^{l-1}}$, which tends coefficientwise to 1. Exactly $e$ of the parameters are even, so
$$
             \mathcal H_{z^j}(X)\equiv X^j+X^e(1+X)^{j-e}\pmod2.           \tag{3}
$$
In particular the first $e$ normalized rows $2^{-i}U_{ij}$ reduce to the corresponding identity rows for all columns $j\ge0$. The whole normalized column of index $e$ vanishes modulo 2.

Set $t=\lfloor\log_2 e\rfloor$ and $b=w-t$. Then $b\ge e$. The polynomial division used in §2 of the descent argument gives the following estimates:
$$
 R_0 L\subseteq2^b\mathcal T^0,\qquad
 [z^i]B h\equiv 2^i[X^i]\mathcal H_h(X)\pmod{2^b}
                    \quad(0\le i<w).                                   \tag{4}
$$
Both estimates improve by one power of 2 when $\mathcal H_h\equiv0\bmod2$. To verify the constant in (4), recall the Laurent series $\Psi(z)=z^{-e}(1+O(z^{-1}))$ with integral coefficients and $(z+1)^d\Psi(z+1)=Q(z)\Psi(z)$. For $z^{w+n}$ with $n\ge0$ take the part of $\Psi z^{w+n}$ of degree at least $e-1$. Its highest degree is $e-1+n$. A discrete primitive using falling factorials divides by integers **at most $e+n$**, so loses at most $\lfloor\log_2(e+n)\rfloor$ bits. Dividing by $z^d\Psi$ at infinity and taking the polynomial part gives $\Delta z^{w+n}$ with the same bound. Indeed the discarded remainder in $z^d\Psi\cdot\Delta z^{w+n}$ has degree at most $e-1$, and the difference lowers this to $e-2$. The same bound follows for $\Pi z^{w+n}$. Since $w+n-\lfloor\log_2(e+n)\rfloor\ge b$, (4) follows by summation.

Consequently $B$ preserves $L$. For $0\le i<e$, its normalized rows $2^{-i} B_{ij}$ still reduce to the identity rows. Every row $i\ge e$ is divisible by $2^e$.

## 3. The first range of gaps

The first $e$ Newton slopes of $B$ are exactly $0,1,\ldots,e-1$. Indeed for $1\le k\le e$ the leading $k$-row principal minor has valuation $k(k-1)/2$ by (3), (4). Every other principal minor of size $k$ has larger valuation. For $k>e$ all such valuations are at least $e(e-1)/2+(k-e)e$. This proves the assertion by the Newton polygon.

For $r\le e$ the positive slopes strictly below $r$ all occur on $H/A$, since the nonunit slopes of $A$ are at least $r$ by weak admissibility and the pairing. Therefore the loss term $K$ of the descent theorem vanishes:
$$
 \sum_{\xi\text{ on }H/A}\max(0,r-v_2(\xi))
      =\sum_{j=1}^{r-1}(r-j)=\binom r2 .
$$
This proves (1) in this range. Hodge symmetry implies that any gap exceeding $e$ forces $A$ to have dimension two and $r=w$. We now analyze that case.

## 4. A vector of slope $w$

When $A$ has dimension two, the eigenvalues of $B|_A$ are $\gamma$ and $\lambda$ with $v_2(\lambda)=w$. Write
$$
 x=(B-\gamma)1,\qquad Bx=\lambda x,
$$
using Cayley–Hamilton on $A$. We claim that $x\in2^eL$. The high rows of $B$ give this for coefficients of degree at least $e$. If the minimum valuation of the remaining coefficients were $a<e$, apply the low rows of $B$ to $x/2^a$ and divide each resulting row $i<e$ by $2^i$. Their reductions are the corresponding coefficients of $x/2^a$, whereas $\lambda/2^i$ is even. This contradicts the minimum.

Write $v=x/2^e$. The same low-row argument gives $v_i\equiv0\bmod2$ for $0\le i<e$, where $v_i=[z^i]v$. For $e\ge4$ we have $b\ge e+1$. By (3) applied to 1 and (4),
$$
                    v\equiv z^e\bmod2,\qquad
                    \mathcal H_v(X)\equiv0\bmod2.                        \tag{5}
$$
The second assertion uses the vanishing of the entire column, not just its first $e$ entries. Consequently
$$
              R_0x\in 2^{b+e+\mathbf1_{e\ge4}}\mathcal T^0 .             \tag{6}
$$

## 5. Rank two is impossible when $e\ge6$

Suppose $e\ge6$. The estimate $b\ge e+3$ follows from $e\ge4+\lfloor\log_2 e\rfloor$. Equations (4)–(5) imply $R_0v\in2^{e+4}\mathcal T^0$, and $\lambda v$ also lies there. Thus $Uv=\lambda v+\mathcal D R_0v$ has every coefficient divisible by $2^{e+4}$. Dividing each row $0\le i\le e+1$ by $2^i$ and using that $\phi_0(X)$ is a unit, we obtain
$$
              v(X)+\frac{Q(X)}{(1+X)^{2e}}\,v(X+1)
                       \equiv0\pmod{(8,X^{e+2})}.                        \tag{7}
$$

Let $E(X)=\prod_{a\text{ even}}(X+a)$, the product over the $e$ even parameters, counting multiplicities. It is a monic polynomial whose coefficient at degree $e-j$ is divisible by $2^j$. In $\mathbf Z_2[X]/E$ the remainder of $X^{e+2}$ is divisible by 8. Indeed each replacement of $X^e$ by the lower terms gains at least as many bits as the drop in degree. This quotient is complete and $X$ is topologically nilpotent, so any integral formal series can be evaluated there. Applying this to (7) shows that $E$ divides $v$ modulo 8. By the high rows in (4),
$$
                v_{e+k}\in2^{\min(k,3)}\mathbf Z_2\qquad(k\ge0).
$$
Polynomial division modulo 8 therefore gives
$$
 v(X)\equiv E(X) f(X)\pmod8,\qquad
 f(X)=c_0+2c_1 X+4c_2 X^2,\qquad c_0\text{ odd}.                          \tag{8}
$$
In detail the coefficient of the quotient in degree two is divisible by 4, the degree-one coefficient is even, and reduction modulo two uses (5).

By complementarity
$$
 \frac{Q(X)E(X+1)}{(1+X)^{2e}}
 =E(X) C(X),\qquad C(X)=\prod_{a\text{ even}}\left(1-\frac{a^2}{(1+X)^2}\right).
$$
Hence the left side of (7) is congruent modulo 8 to $E(X)J(X)$, where
$$
                        J(X)=f(X)+C(X)f(X+1).
$$
Since $C(X)\equiv1\bmod4$ and its linear term is divisible by 8,
$$
                 J(X)\equiv2(c_0+c_1)\bmod4,\qquad
                 [X]J(X)\equiv4c_1\bmod8 .
$$
The coefficient of $X^e$ in (7) modulo 4 forces $c_1$ odd. But the coefficient of $X^{e+1}$ modulo 8 forces $c_1$ even: the coefficients of $J$ of degrees at least two are divisible by 4 and all nonleading coefficients of $E$ are even. This contradiction finishes the exclusion. No classification of small-rank motives was used.

## 6. The remaining rank-two cases

Let $2\le e\le5$. In this range (6) gives
$$
             R_0 x\in 2^{2w-e}\mathcal T^0,\qquad
             R_0 1\in 2^{w-e}\mathcal T^0.                              \tag{9}
$$
For $e=2,3$ the first bound uses $t=1$, and for $e=4,5$ it uses $t=2$ and (5). Recall
$$
 \mathcal L_N h=\sum_{n<N}A_n h(n),\quad
                 \mathcal L_N\mathcal D f=-N^d A_N f(N).                 \tag{10}
$$
The second identity is telescoping. From $Ux=\lambda x+\mathcal D R_0x$ at zero we have
$$
 (1-\lambda)x(0)=-A_1 x(1)-Q(0)(R_0x)(1).
$$
Since $Q(0)=A_1$, (2), (9) and $x\in2^e L$ give $x(0)\in2^{2e}\mathbf Z_2$. Thus $\mathcal L_N x\in2^{2e}\mathbf Z_2$ for all $N$.

By (2) and (10), applying $\mathcal L_N\mathcal D$ gains at least $e$ bits on $\mathcal T^0$. For $s\ge1$, the identity $U\mathcal D=2^d\mathcal D S$ gives
$$
\begin{aligned}
 (U^s-\gamma U^{s-1})1
   ={}&\lambda^{s-1}x+
      \mathcal D\left(2^{d(s-1)}S^{s-1}R_0 1\right)\\
    &+\mathcal D\left(\sum_{k=0}^{s-2}
       2^{dk}\lambda^{s-2-k}S^k R_0x\right),
\end{aligned}
$$
with empty sum at $s=1$. The first term after applying $\mathcal L_N$ has valuation at least $w(s-1)+2e$. For the second the bound is $d(s-1)+w-e+e\ge ws$. In the sum the $k$th bound is $dk+w(s-2-k)+2w-e+e=ws+k$. The claimed sharp congruences (1) follow with no restriction on the multiplier.

## 7. Independent calculation and a further rank exclusion

The proof of (1) above does not depend on computation. There is also a short finite complement to §5. **For every allowed odd-denominator multiset of size $d\ge6$, the two-dimensional extreme factor described in §1 is impossible.** For $d\ge12$ this is §5. For $d=6,8,10$ we give the following reproducible calculation.

Let $u=B1$ and $v=B^2 1$ in the basis $1,z,\dots,z^{w-1}$. Any two-dimensional stable space containing $1$ forces
$$
                    u_i v_j-u_j v_i=0\qquad(1\le i<j\le w-1).
$$
For the three small dimensions we check a nonzero minor directly. The [script](check_two.py) uses only the standard library and runs with Python 3.10 or later. Multisets are encoded by lists of primitive denominators, each contributing $\varphi(m)$ entries. A denominator with $\varphi(m)\le10$ satisfies $m\le200$ by the prime factor formula $\varphi(m)^2/m\ge1/2$. The exhaustive counts in dimensions $6,8,10$ are $4,6,9$, respectively.

For each case take $n=d+16$, and compute the first $w$ columns of $U$ at $0,\ldots,n-1$ from exact rational rising factorials. Interpolate at those nodes with $n+v_2((n-1)!)$ bits, leaving $n$ bits after Newton differences. The interpolation polynomial is the remainder modulo the monic product of the node factors. The degree $i\ge n$ terms have valuation at least $i$ and contribute only multiples of $2^n$ to this interpolant. For projection we precompute $\Pi z^i$ by the rational triangular equations $\Pi\mathcal D z^k=0$. Bound (4) and its proof give precision at least
$$
                   n-\lfloor\log_2(n-e+1)\rfloor
$$
for every entry of $B$, accounting both for the omitted tails and for the possible denominators of the projections of the retained terms. Since $B$ is integral this precision also holds for $B^2$. The observed minimum minor valuations range from 6 to 12 in the three complete dimensions, strictly below the respective precisions $18,20,22$. See the [line-by-line results](check_two.txt).

The script additionally checks (3) and the projection bounds on the same matrices, tests eleven higher-rank examples and checks the two fourth-order data as controls. For the latter there are 30 direct cross-products from the original sums, eliminating the unit root between levels $s$ and $s+1$. Vanishing modulo the working precision in a control is used only as a consistency check.
