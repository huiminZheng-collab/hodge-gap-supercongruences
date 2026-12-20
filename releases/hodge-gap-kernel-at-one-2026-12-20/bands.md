# An integral projection test on the low rows

This argument uses the row correction in [skew.md](skew.md). It works with a nonzero kernel of the low polynomial trace. Its finite-field conditions involve the low rows of digit transfer and certain numerical coefficients of the correction. No high row of the actual Frobenius matrix has to be computed.

The application in §§5–6 is local. At $p=5$, in every order $3\le d\le31$, the sharp congruence holds for **every** ordinary datum and every true extreme factor under the descent hypotheses, without an auxiliary compatible realization.

## 1. Removing the unknown high rows

Use $d,w,D,g,e,\delta,I_-,I_+,b_i,L^\natural,h_i,B^\natural$ and the correction $R$ of [skew.md](skew.md), §§1–3, at an odd prime $p$. Here $w=d-1$, $D=d-2$, $g=\lfloor(d-1)/2\rfloor$, $e=\lfloor d/2\rfloor$ and $h_i=i+\mathbf1_{i\ge e}$. We retain the original basis, before the optional change of basis in §5 of that note. Write
$$
 H=\operatorname{diag}(p^{h_i}),\qquad B^\natural=(1+R)HM,
 \qquad M\in\mathrm{GL}_{2g}(\mathbf Z_p),\qquad U=\overline M[I_-,:].
$$
Bars denote reduction modulo $p$. In this note $U$ denotes a $g$-row matrix. We denote the infinite digit operator by $\mathcal U$. In particular the column $U_j$ has entries $q_i(b_j)=p^{-i}[z^i]\mathcal U b_j\bmod p$, $i<g$, by the low-row calculation in the previous lattice argument.

Let $\eta=(-1)^{d-1}$, $J$ the matrix reversing the order of $g$ coordinates, and $C^\natural$ the inverse form on the lattice from the previous pairing argument. Thus
$$
 C^\natural=\begin{pmatrix}A_0&\eta J\\ J&0\end{pmatrix},
 \qquad (C^\natural)^t=\eta C^\natural,\qquad
 B^\natural C^\natural(B^\natural)^t=p^w C^\natural .
$$
Let $P$ be the orthogonal projection onto an actual $B^\natural$-stable subspace of the pure part with symmetric induced Hodge degrees. As in §4 of the previous lattice argument the form on this subspace is nondegenerate and its orthogonal complement is stable. The matrix $P$ is upper triangular by degree, with diagonal entries $\pi_i\in\{0,1\}$ and $\pi_{D-i}=\pi_i$. Also $PC^\natural=C^\natural P^t$ and $PB^\natural=B^\natural P$. These facts use the Hodge flag and the pairing only. No ordinarity is needed for the projection test itself.

Suppose $P$ has a denominator and choose the least $u\ge1$ with $X=p^uP$ integral. Put $N=\bar X\ne0$, a strictly upper triangular matrix. The following necessary conditions eliminate the unknown high rows of $M$.

**Lemma.** There is a nonzero $g\times g$ matrix $Z$ over $\mathbf F_p$ with
$$
 \begin{split}
  Z^t&=\eta Z,\qquad U_i^t Z U_j=0\quad(i+j\le D),\\
  N&=\overline{C^\natural}U^t Z U,\qquad
          \bar M N\bar M^{-1}=\begin{pmatrix}0&0\\JZ&0\end{pmatrix}.
 \end{split}                                                    \tag{1}
$$
Here $i,j$ are actual basis indices, including the omission of $g$ for even $d$.

**Proof.** Commutation gives
$$
   M X M^{-1}=H^{-1}(1-R)X(1+R)H,\qquad
   (1-R)X(1+R)=
   \begin{pmatrix}
     L+TR&T\\
     V R-RL-RTR&V-RT
   \end{pmatrix}
 \tag{2}
$$
when $X=\left(\begin{smallmatrix}L&T\\0&V\end{smallmatrix}\right)$. On the two diagonal blocks $L,V$, conjugation by $H$ kills the strictly upper entries modulo $p$ and the diagonals already vanish. The upper right block also vanishes. For the low-by-low block of $TR$, column $k$ has valuation at least $g-k$ by the bound of skew.md (2). Scaling in low row $i<g$ leaves valuation at least $g-i$. For $RT$ in high row $i$, the bound $i-g+1$ leaves at least $j-g+1$ after scaling in high column $j\ge e$. Thus only the lower left block survives. Write it as $J Z$.

Moreover
$$
                  \bar M\overline{C^\natural}U^t=\binom{0}{J}.
$$
Indeed $MC^\natural M^t=p^w H^{-1}(1-R) C^\natural (1-R)^t H^{-1}$. The low-by-low block vanishes modulo $p$ since $w>2(g-1)$. The high-by-low block before scaling is $J-RA_0$. For high $i$ and low $k$, scaling by $p^{D-i-k}$ makes the $RA_0$ contribution divisible by $p^{D-g+1-k}$, which is at least $p$. This proves the displayed identity. Multiplying back gives the expression for $N$ in (1). Hence $U^t Z U=(\overline{C^\natural})^{-1}N$ has transpose equal to $\eta$ times itself by self-adjointness. The rows of $U$ are independent, so $Z^t=\eta Z$. The inverse form vanishes in entries with index sum less than $D$. Multiplication by the strictly upper triangular $N$ extends this vanishing to index sum $D$, proving (1).

For later use, when $j,j+1$ are both present write
$$
     s_j=N_{j,j+1}=
     \begin{cases}
       \eta U_{D-j}^t Z U_{j+1} & j<g,\\
       U_{D-j}^t Z U_{j+1} & j\ge e .
     \end{cases}                                                  \tag{3}
$$
This follows since in that entry of (1) only the opposite diagonal of $C^\natural$ contributes. Otherwise set $s_j=0$.

## 2. Conditions indexed by the row difference

Put $n=p-1$. For an integer $a\ge1$ set
$$
     q=\lceil a/n\rceil,\qquad f(a)=nq-\lfloor\log_p q\rfloor .
$$
For every high index $i$ and low index $k$, let $a=i-k$. Then a necessary restriction is
$$
              f(a)>a+1\quad\Longrightarrow\quad Z_{D-i,k}=0 .
 \tag{4}
$$
For $p=3$ the antecedent never holds. We give the proof and additional conditions for $p\ge5$.

For $i-k=qn$, $1\le q<p$, set $\beta_{ik}=p^{-qn}R_{ik}\bmod p$. By skew.md (8)–(9) only terms with $m=b=0$ can contribute, giving
$$
 \beta_{ik}=(-1)^i
   \sum_{\substack{1\le l\le q\\j=i-nl<g}}
   \frac{(-1)^l}{l}\binom{\alpha_j-1}{l-1}
                     \binom{\alpha_j+q-l-1}{q-l}\pmod p,\qquad
                  \alpha_j=j+1-\delta .
 \tag{5}
$$
Set $\beta_{ik}=0$ when the indices or differences are outside this prescription. Let $\tau_i=\pi_i$ for $u=1$ and $\tau_i=0$ for $u\ge2$. The following further necessary equations apply for $1\le q<p$:
$$
\begin{array}{ll}
 i-k=qn:
 & Z_{D-i,k}=\beta_{ik}(\tau_i-\tau_k),\\[2mm]
 i-k=qn-1:
 & Z_{D-i,k}=s_i\beta_{i+1,k}-\beta_{i,k-1}s_{k-1}
                     -\beta_{i,g-1}s_{g-1}\beta_{g,k}.
\end{array}                                                       \tag{6}
$$
An absent central index in the even case makes the last product zero. These tests deliberately leave some longer differences untreated.

**Proof.** By (2), $Z_{D-i,k}$ is the reduction of
$$
            p^{-a-1}(V R-RL-RTR)_{ik}.
 \tag{7}
$$
Each of the first two products has valuation at least $f(a)$, since $f$ is nondecreasing and $V,L$ are upper triangular. For the third we always have the lower bound $i-g+1+g-k=a+1$. We detail possible equality, which matters also for (4) in very large orders.

In a term of $R_{i,l}$ from skew.md (8) use the indices $m,b,v\ge0$, $r\ge1$, with $v$ denoting the final binomial index called $u$ there. Put $j=l-b+nv=i+m-nr<g$. Its valuation is at least $i-l+m+b-v_p(\alpha_j)$ by (6) of that note. This equals the bound $i-g+1$ plus
$$
             m+nv+g-j-1-v_p(\alpha_j).
$$
For $p\ge5$ the last difference $g-j-1-v_p(\alpha_j)$ is strictly positive for $g-j\ge2$, since $2(g-j)<p^{g-j-1}$. Thus equality requires $j=g-1$, $l=g-1$, $m=b=v=0$, and $n\mid i-g+1$. For a term of $R_{h,k}$, using instead $v_p(\alpha_{h+m})$ gives the bound $g-k$ plus
$$
                    b+h+m-g-v_p(\alpha_{h+m}) .
$$
For even $d$ this is strictly positive. For odd $d$ it can vanish only for $h=g$, $m=b=0$, by $2x+1<p^x$ for $x\ge1$. In that case $n\mid g-k$. Therefore the product $RTR$ at valuation $a+1$ is possible only when $a+1$ is divisible by $n$. For such a difference $f(a)\le a+1$, so this proves (4).

When $a=qn$ with $q<p$, off-diagonal entries in $VR$ or $RL$ involve differences at least $qn+1$, and $f(qn+1)\ge qn+n-1>qn+1$. Thus only the diagonal entries of $X$ contribute to (7), giving the first equation of (6). When $a=qn-1$ the diagonal entries vanish after scaling, since they were divisible by $p$ and $f(a)=qn$. Only differences $qn$ in the first two products and the possible central term in the third product remain. This gives the second equation. In that central term both positive differences are multiples of $n$ summing to $qn$, so (5) applies to each.

## 3. Using the equations

All tests below are necessary conditions on a hypothetical denominator. They do not construct a geometric factor. One first solves (1) and (4) for $Z$, and then appends (6) with (3). The only coefficients from the hypergeometric data are the low columns $U_j$, computed by finite-field translation.

* If the homogeneous system with $\tau=0$ gives only $Z=0$, then every such projection satisfies $pP\in\operatorname{End}(L^\natural)$.
* If one also obtains $Z=0$ for every binary choice $\tau_i=\tau_{D-i}$, the projection is integral. Binary choices for which the actual pivot set is impossible can be retained. This only enlarges the test.

The homogeneous test permits an economical check of the second assertion. Use a basis of the first solution space as the initial variables, followed by the $g$ variables for $\tau$. If the homogeneous test passes, the initial columns are independent. Left-to-right elimination therefore puts every free coordinate among the $\tau$ variables. It suffices to run over the binary values of these free coordinates and discard solutions with any nonbinary $\tau$.

## 4. One possible lost digit contributes only once

We now assume the geometric descent hypotheses. In particular $A$ is an actual stable extreme subspace containing $1$, satisfying the weak admissibility and polarization conditions. Let $r$ be its first positive Hodge degree, $\dim A\ge4$, $F(p)$ a unit, and $\gamma$ the unit root. Write $P$ for the projection onto $A$ as above and $m_0$ for the number of upper parameters in $p\mathbf Z_p$, counted with multiplicity.

**Proposition.** If $pP$ is integral on $L^\natural$, every multiplier and layer satisfy
$$
     v_p\big(F(Np^s)-\gamma F(Np^{s-1})\big)\ge rs-1\qquad(N,s\ge1).
$$
The bound improves to $rs$ if $m_0>0$ or if $P b_r$ is integral. In particular an integral projector suffices. These statements hold in every order and do not require the test of §§1–3.

**Proof.** Write $L_A=A\cap L^\natural$. The Hodge degrees imply $r\le g-1$, so $b_r$ is a low basis vector. For $j<r$ the projection $P b_j$ is a scalar multiple of $1$, since the projection preserves the degree flag and $A$ has no other leading index below $r$. For $j\ge r$ the vectors $pP b_j$ belong to $L_A$. The $j$th output row of $B^\natural$ on $L_A$ has valuation at least $\min(j,g)$. Express $B|_A=PB|_A$ by summing the products of each row with the corresponding $P b_j$. In lattice coordinates beginning with $1$, and after deleting the first output row, every term is divisible by $p^r$ except possibly the term at $j=r$. This single outer product is divisible by $p^{r-1}$ and has rank at most one. Hence in a determinant it can cost at most one digit, irrespective of the size of that determinant.

For detail, use the restricted block of the descent argument
$$
     \widehat{\mathcal U}_A(v,h)=(Bv,R_0v+p^d S h),\qquad
     J_0(v,h)=v+\mathcal D h
$$
on $L_A\oplus\mathbf Z_p\langle z\rangle$. Here $\mathcal U v=Bv+\mathcal D R_0v$, $S h(z)=\phi_0(pz)h(pz)$ and $\mathcal U J_0=J_0\widehat{\mathcal U}_A$. The tail rows have valuation at least $g>r$. For any integral functional $L'$ on the Tate algebra put
$$
  \mathscr A_A(T)=\det(1-T\widehat{\mathcal U}_A),\qquad
  E_i(L')=[T^i]\mathscr A_A(T)\,L'(1-T\mathcal U)^{-1}1 .
$$
The cofactor replaces the first row by $L'J_0$. Each term of degree $i$ thus contains $i$ rows other than the first. The rank-one observation proves $v_p E_i(L')\ge ir-1$ for $i\ge1$, or at least $ir$ when $P b_r$ is integral. The argument passes from finite minors to the cofactor since the tail rows tend uniformly to zero. The slope bound on $A$ away from $\gamma$ and on the tail makes $\mathscr A_A(T)/(1-\gamma T)$ an integral formal unit after $T\mapsto T/p^r$. Taking $L'=\mathcal L_N$, division proves the corresponding error bounds.

If $m_0>0$ let $M_N=\lceil N/p\rceil$ and $L'=(\mathcal L_{M_N}\mathcal U-\mathcal L_N)/p^{m_0}$. This is integral since the missing digits of the last block are positive, supplying at least $m_0$ factors divisible by $p$. The resolvent identity gives
$$
 E_i(\mathcal L_N)=E_{i+1}(\mathcal L_{M_N})
       -F(M_N)[T^{i+1}]\mathscr A_A(T)-p^{m_0}E_i(L').
$$
The terms on the right have respective valuations at least $(i+1)r-1$, $ir$, and $ir-1+m_0$. Thus the same division gives the sharp estimate for all $i\ge1$.

## 5. Exhaustion at five in orders seven through thirty-one

Complementary residues modulo five have the form
$$
        a\text{ copies of }(0,1),\quad b\text{ copies of }(2,4),
                  \quad d-2a-2b\text{ copies of }3
$$
for $a,b\ge0$, $a+b\le\lfloor d/2\rfloor$. Here $m_0=a$. The range includes every permitted upper multiset, since the projection tests use only the residues. It may include residue patterns that are not realized by a rational orbit list. The following calculation therefore has no cutoff on the original denominators.

The verification uses [bands.py](bands.py) with Python 3.10 or newer. Run python -B bands.py to obtain [the log](bands.txt). The code computes $Q$ modulo $5$ and the product $D_0(X)=\prod_v\binom{X+[v-1]_5}{[v-1]_5}$. To obtain the column $U_j$ it sums translates of $D_0 b_j$ over the prime field and applies the prefactor $(1-X^{p-1})^{-\delta}$ through degree $g-1$. For a monomial $z^j$ the coefficient in degree $i$ before the prefactor is
$$
           -\sum_{l\ge1}\binom{i+l(p-1)}i
                         [X^{i+l(p-1)-j}]D_0(X).
$$
This follows from the sums of powers in the prime field. The coefficients of the prefactor are reduced from exact rational binomial coefficients. For high inputs the program expands the column of $C$ before taking the linear combination of these monomial columns. It checks full row rank of $U$ in every case. The tests in §§1–3 then use only arithmetic modulo five.

| First applicable conclusion | Number of residue patterns |
| --- | ---: |
| (1), (4) already force $Z=0$ | 1,490 |
| Adding (6) with unrestricted $\tau$ forces $Z=0$ | 93 |
| Binary $\tau$ forces $Z=0$ | 7 |
| Only the homogeneous test is needed, since $a>0$ or $F(5)$ is not a unit | 12 |
| Total | 1,602 |

The total is $\sum_{d=7}^{31}\binom{\lfloor d/2\rfloor+2}2$. The nonordinary count of 64 and the old low-trace kernel count of 672 in the log are overlapping diagnostics. Neither is deducted in this table. The homogeneous test passes throughout. Every ordinary pattern with $a=0$ has an integral projection. For $a>0$ the one-digit bound and compensation in §4 suffice. This proves the local result in this range for factors of dimension at least four. A two-dimensional extreme factor is covered by the earlier two-dimensional theorem since $5<d-1$.

**Example outside the old injectivity test.** Take $d=25$ and 23 halves together with $(1/3,2/3)$ or $(1/4,3/4)$. Both give $(a,b)=(0,1)$. The previous low-degree kernel has dimension five and contains $z+2$. We have $q_0(1)=2$, $q_1(1)=2$. The solution space of (1), (4) has dimension nine. After adding (6) the linear system in these nine coordinates and the low indicators has dimension six. It imposes
$$
               \tau_3=3(\tau_8+\tau_{11})\pmod5
$$
and the nine coordinates for $Z$ are proportional to $\tau_8-\tau_{11}$, as checked explicitly in the program. Binary values force $\tau_8=\tau_{11}$ and hence $Z=0$. This proves integrality despite the nonzero kernel. In fact an ordinary extreme factor here must have gap one. If its gap were at least two, the integral projection and the row estimates would give $B1\in\mathbf Z_5 1+5^2 L^\natural$ and $q_1(1)=0$, a contradiction. For this last implication it suffices that $P b_1$ is constant and that all later rows are divisible by $5^2$.

## 6. The endpoint $p=5,d=6$

Orders $3,4,5$ use the earlier large-prime theorem. At $d=6$ the pure Hodge degrees are $0,1,4,5$, so only dimension two with gap five needs attention. We include the endpoint argument for arbitrary permitted upper parameters.

Assume such an ordinary factor exists. Let $\lambda B=\gamma\lambda$ with $\lambda(1)=1$ on the monomial lattice. Modulo five the only possibly nonzero row of $B$ is row zero and
$$
          \lambda(h)\equiv F(5)^{-1}\sum_{j=0}^4 A_j h(j)\pmod5 .
$$
Put $v=C\lambda^t$ in the monomial coordinates of the full polynomial quotient. By the paired-vector calculation of §§2 and 4 of the earlier two-dimensional argument,
$$
         (B-\gamma)1=\beta v,\qquad v_5(\beta)\ge4,\qquad
                           R_0 1\in5^5\mathbf Z_5\langle z\rangle .
$$
Here the tail bound follows directly by division since $v_5(6+2j)\le j$ for $j\ge0$. The estimate for $\beta$ uses the unit leading coefficient of $v$. In particular $q_1(1)=0$. If $\mathcal L_N v\equiv0\bmod5$ for all $N$, then the same two-dimensional argument proves the sharp bound. Explicitly its true eigenvector $v^*=v+\mathcal D h$ has $h\in5\mathbf Z_5\langle z\rangle$. The error is the sum of $\beta(5^5/\gamma)^{s-1}\mathcal L_N v^*$ and a tail from $R_0 1-\beta h$, of valuation at least $5+6(s-1)$.

Let $b_*=\min_{x\in\alpha}[-x]_5$. If $[j]_5>b_*$ then $5\mid A_j$ by the digit formula. It therefore suffices to have $C(i,j)=0\bmod5$ for $0\le i,j\le b_*$, by the expression for $\lambda$ above. The kernel is alternating and for distinct such indices we may evaluate
$$
   C(i,j)=\frac{j^6-i^6}{i+j}
             -\frac{Q(j)-Q(i)}{i+j+1}
$$
directly, since the denominators are units.

* For $a>0$ one has $b_*=0$, so alternation suffices.
* For $a=0,b=0$, $b_*=2$ and $Q(X)=(X+3)^6\bmod5$. The three values $C(0,1),C(0,2),C(1,2)$ are all zero modulo five.
* For $a=0,b=1$, $b_*=1$ and $Q(X)=(X+3)^4(X+2)(X+4)\bmod5$. Here $C(0,1)=1+3/2=0\bmod5$.
* For $a=0,b=2,3$, the translation formula gives respectively $q_1(1)=1,3\bmod5$, contradicting the paired-vector bound. These two coefficients are obtained by summing the translates of $\binom{X+2}{2}^{6-2b}\big(\binom{X+1}1\binom{X+3}3\big)^b$ in degree one.

This completes the endpoint and the stated local theorem at five.
