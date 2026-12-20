# Common reductions of two orthogonal factors

## 1. Setup and statement

This note works at $+1$ with the pure part and the self-dual lattice of the small-prime notes. Let $p$ be odd, $w=d-1$, $D=d-2$, $g=\lfloor w/2\rfloor$, and
$$
     I=\{0,\ldots,g-1\}\cup\{D-g+1,\ldots,D\}.
$$
For an index set $S$, write $D-S=\{D-i:i\in S\}$. Use the natural basis $b_i$ of $L=L^\natural$, with $b_i=z^i$ for $i<g$. On $V=L[1/p]$ the form $\Gamma$ is unimodular on $L$, zero at $i+j<D$ and a unit at $i+j=D$. It is either symmetric or alternating. The transfer $B$ is a similitude for $\Gamma$ of multiplier $p^w$. We use the **full** row normalization
$$
             T=\operatorname{diag}(p^i)_{i\in I},\qquad M=T^{-1}B
                     \in\operatorname{Mat}_{2g}(\mathbf Z_p).            \tag{1}
$$
The earlier lattice theorem supplies (1) for $d\le p(p-1)$. The proof here applies whenever (1) holds.

Let $A\subset V$ be an actual $B$-stable subspace with symmetric Hodge degrees. Let $W=A^\perp$ for this explicit form. Write $L_X=X\cap L$ and $\bar X=L_X/pL_X\subset\bar L$ for $X=A,W$. The index sets $I_X$ of leading degrees in the induced degree flags are disjoint, complementary in $I$ and individually stable under $i\mapsto D-i$. Indeed opposite-diagonal pairing shows that $A$ is nondegenerate and forbids a leading index of $A$ on $W$. The similitude makes $W$ stable as well. Write
$$
       R=\bar A\cap\bar W,\qquad K=\ker\bar M,\qquad K'=\operatorname{im}\bar M .
$$

**Theorem.** Every common reduction is killed by the normalized transfer,
$$
                              R\subseteq K .                              \tag{2}
$$
In particular, if the extreme factor has $r=2$, any failure of the all-multiplier congruence at an allowed ordinary prime forces
$$
         \mathcal J(z)=c\,\mathcal J(1),\qquad
         c=q_{01}/q_{00},\qquad
         \mathcal J(f)=\sum_{b\in\mathbf F_p}(D_0 f)(X+b),               \tag{3}
$$
where $D_0(Y)=\prod_{a\in\alpha}\binom{Y+[a-1]_p}{[a-1]_p}$ and $q_{ij}=p^{-i}[z^i]U(z^j)\bmod p$. Thus for gap two, independence of just the first two columns of $\mathcal J$ suffices, even when its low-degree kernel is nonzero. The proof below gives the pivot positions in $R$ and in a second intersection after rescaling.

## 2. A weighted minor equality

Put $\Gamma'=p^{-D}T\Gamma T$. It is integral unimodular and its reduction is the opposite diagonal alone. Then
$$
                       M^t\Gamma'M=p\Gamma.
$$
Consequently $pM^{-1}$ is integral and $v_p(\det M)=g$. Its elementary divisors consist of $g$ units and $g$ copies of $p$. The kernel $K$ is maximal totally isotropic for $\bar\Gamma$. For instance the reduction of $pM^{-1}$ has image $K$, and $(pM^{-1})^t\Gamma(pM^{-1})=p\Gamma'$.

For either $X=A,W$, let $a_X=\dim X$ and choose a lattice basis $Z$ of $L_X$ adapted to the degree flag. Such a basis exists by saturation at every step. The column $v_i$ of degree $i\in I_X$ has leading coefficient $p^{e_i}$ after unit scaling. Set
$$
 E_X=\{i\in I_X:e_i>0\},\quad k_X=|E_X|,\qquad
 u_X=\min_{|S|=a_X}\left(v_p(\det Z_S)+\sum_{i\in I_X}i-\sum_{s\in S}s\right).
$$
Here $Z_S$ takes the rows in $S\subseteq I$, and a zero determinant has valuation $+\infty$. Then
$$
             u_X=\dim(K\cap\bar X)-a_X/2\ \ge k_X.                        \tag{4}
$$

Indeed write $BZ=ZB_X$. The determinant of the restricted similitude has valuation $wa_X/2$, whereas $\sum_{i\in I_X}i=Da_X/2$. In $T^{-1}Z=MZ B_X^{-1}$ the minimum valuation of a maximal minor of $MZ$ is exactly $\dim(K\cap\bar X)$. To check this last assertion, $M L_X$ is contained in $L\cap MX$ and contains $p(L\cap MX)$ by integrality of $pM^{-1}$. Hence all elementary divisors are units or $p$, and reduction counts the latter. Taking maximal minors gives the equality in (4). For the inequality, in every nonzero determinant term the entry selected from column $i$ lies in a row $s\le i$. For $i\in E_X$ either $s=i$ contributes valuation at least one, or the difference $i-s$ contributes at least one.

Since $L$ is self-dual, $\bar W=\bar A^\perp$. Total isotropy and $\dim K=g$ give
$$
                     u_A=u_W=:u .
$$
Indeed $\dim(K\cap\bar W)=g-a_A+\dim(K\cap\bar A)$. Since the two intersections are contained in $K$ their common part has dimension at least $2u$.

On the other hand, $R$ is the radical of the reduced pairing on $\bar X$. Keeping the columns whose indices lie outside $E_X\cup(D-E_X)$ gives a nondegenerate reduced subspace by opposite-diagonal pairing. Thus
$$
       2u\le \dim(K\cap R)\le \dim R
            \le |E_X\cup(D-E_X)|\le 2k_X\le 2u .                         \tag{5}
$$
Every inequality is equality. In particular (2) holds, $k_A=k_W=u$, $E_X\cap(D-E_X)=\varnothing$ and
$$
             K=(K\cap\bar A)+(K\cap\bar W),\qquad
             \bar M\bar A\cap\bar M\bar W=0 .                           \tag{6}
$$
For the last assertion, equal images give a difference in $K$. Using the preceding sum, subtract kernel elements to obtain a common representative in $R\subseteq K$.

## 3. Exact positions in the original flag

For any subspace of the reduction let $\operatorname{piv}$ record the leading indices in the degree flag. Then
$$
 \begin{aligned}
  \operatorname{piv} R &= (D-E_A)\cup(D-E_W),\\
  \operatorname{piv}\bar A &= (I_A\setminus E_A)\cup(D-E_W),\\
  \operatorname{piv}\bar W &= (I_W\setminus E_W)\cup(D-E_A).              \tag{7}
 \end{aligned}
$$

To prove this, take the nondegenerate subspace retained in (5) for $X=A$. By equality in (5) its orthogonal complement inside $\bar A$ is precisely $R$. For $i\in E_A$, the vector $\bar v_{D-i}$ still has degree $D-i$. Subtract its orthogonal projection onto that nondegenerate subspace. This projection preserves the degree flag by the same opposite-diagonal calculation. Explicitly, against pivot vectors in increasing order below index $i$, orthogonality forces all projection coefficients of index $>D-i$ to vanish successively. Since the retained indices omit $D-i$, the result still has degree $D-i$ and belongs to $R$. Repeating for $W$ gives $2u$ distinct indices, exhausting $R$. Each $\bar X$ already contains the pivot vectors for $I_X\setminus E_X$, so dimension counting gives the other formulas.

## 4. The rescaled lattice

Write $X'=T^{-1}X=MX$, $\bar X'=(X'\cap L)\bmod p$ and $R'=\bar A'\cap\bar W'$. Use the form $\Gamma'$ on this side. For $i\in I_X$, the vectors
$$
                      v_i'=p^{i-[e_i>0]}T^{-1}v_i
$$
are integral. They form a lattice basis of $X'\cap L$ because the minimum valuation of their maximal minors is $u-k_X=0$. Their reductions have the shape
$$
        \bar v_i'=\alpha_i b_i+\beta_i b_{i-1},\qquad
        \alpha_i=[e_i\le1].
 \tag{8}
$$
The second term is zero for $e_i=0$ or a missing predecessor, and otherwise $\beta_i$ is the coefficient of $b_{i-1}$ in $v_i$ reduced modulo $p$. Before applying this description we may and do clear from each column all lower coordinates indexed by $I_X\setminus E_X$, by subtracting earlier unit-leading columns in descending order.

When $\beta_i\ne0$ for $X=A$, necessarily $i-1=D-j$ for some $j\in E_W$. Indeed $\bar v_i$ has degree $i-1$, so this follows from (7) and the clearing convention. Put $\varepsilon_s=\bar\Gamma'_{s,D-s}$. Orthogonality between the two columns of (8) at $i,j$ gives
$$
                  \beta_i\alpha_j\varepsilon_{i-1}
                 +\alpha_i\beta_j\varepsilon_i=0 .                       \tag{9}
$$
If $\alpha_i=0$, then $\alpha_j=0$ and $\beta_j\ne0$ by independence. If $\alpha_i\ne0$, then $\alpha_j\ne0$ as well, since otherwise (9) forces $\beta_j=0$. In this case $\beta_j\ne0$ too. The same reasoning applies with $A,W$ exchanged. In particular every $e_i\ge2$ forces the adjacent shift to $i-1$ and pairs with $j=D+1-i$ on the other side with $e_j\ge2$.

Let $E_X^{(2)}=\{i\in I_X:e_i\ge2\}$. We get
$$
            R'=\bigoplus_{i\in E_A^{(2)}}
                      \big(\mathbf F_p b_{i-1}\oplus\mathbf F_p b_{D-i}\big),
                  \qquad R'\cap K'=0 .                                 \tag{10}
$$
Indeed each displayed basis vector lies in both spaces by (8) and the opposite-side unit pivots. The upper bound $\dim R'\le2|E_A^{(2)}|$ follows by the same Gram argument as in (5), since the new leading coefficients have valuations $\max(e_i-1,0)$. For the last assertion, the elementary divisors of $M:L_X\to L\cap X'$ are units or $p$, so the map $pM^{-1}$ in the reverse direction has complementary elementary divisors. Therefore $\bar X'\cap K'=\bar M\bar X$ by restricting the kernel of $\overline{pM^{-1}}$. Apply (6). In particular $\overline{pM^{-1}}$ injects $R'$ into $R$.

For completeness the finite quotient groups
$$
 \Delta=L/(L_A+L_W),\qquad
 \Delta'=L/((L\cap A')+(L\cap W'))
$$
satisfy $\Delta'\simeq p\Delta$ by the map $pM^{-1}$. Indeed $|\Delta|=p^{2\sum_{i\in I_A}e_i}$, since the pairing with $L_A$ maps $L$ onto its dual with kernel $L_W$, and the restricted Gram determinant has the stated valuation. The same proof for $\Delta'$ gives $|\Delta'|=p^{-2u}|\Delta|$. But $\dim_{\mathbf F_p}\Delta/p\Delta=\dim R=2u$, and the composite induced by $M$ and then $pM^{-1}$ is multiplication by $p$. The order equality gives the claim.

## 5. Consequences when $r=2$

Assume the descent hypotheses for the ordinary extreme factor $A$ containing $1$, of gap two. It suffices here to take $g\ge3$, since orders below seven are covered separately in the small-prime notes. Let $\lambda$ be the left unit eigenfunctional, normalized by $\lambda(1)=1$. By the unit row and its simplicity, $\lambda$ is integral and annihilates $W$. Since $1\in I_A$ would contradict the gap, the degree-one pivot belongs to $I_W$. Its monic vector is necessarily $z-\lambda(z)$.

In case of a failure we have $K_{\rm loss}=1$ in the notation of the three-row argument. Thus
$$
       q_{00}q_{11}=q_{01}q_{10},\qquad \det(q_{ij})_{0\le i,j\le2}=0 .
$$
The cofactor test implies $q_{10}\ne0$ or $q_{12}q_{20}\ne0$. Indeed if $q_{10}=0$ then $q_{11}=0$ and vanishing of $q_{20}$ forces $q_{12}q_{21}=0$. In the first case take $a=1$. Otherwise take
$$
                 a=p^{-2}\big(B1-(B1)_0 b_0\big),
$$
where the subscript denotes the coordinate in the natural basis. By (1) and the normalized low rows, this is in $L_A$, and modulo $p$ it is a multiple of $z$ plus $q_{20}z^2$. In either case $(Ma)_1\ne0\bmod p$. Then $\big(Ba-(Ba)_0 b_0\big)/p\in L_A$ reduces to a nonzero multiple of $z$. Thus $\bar A$ contains $1,z$, and $z-c\in R$ with $c=\lambda(z)\bmod p=q_{01}/q_{00}$. By (2) all normalized low rows on $z-c$ vanish.

By the digit translation formula these rows are the first $g$ coefficients of $(1-X^{p-1})^{-d/2}\mathcal J(z-c)$. The polynomial $\mathcal J(z-c)$ is in $X^p-X$ of degree less than $g$ in that variable, since its degree in $X$ is at most $(d/2-1)(p-1)+1<pg$. As $X^p-X$ has order one, this proves (3).

There are also necessary conditions in the two flags. Since $\bar M\bar A\subset\bar A'$ contains a vector with nonzero coordinate one and $1\notin I_A$, (8) forces
$$
        2\in E_A,\qquad \beta_2\ne0,\qquad D-1\in E_W,\qquad
        \beta_{D-1}\ne0.
$$
These are the paired columns of (9). For every $x\in L_A$,
$$
                     \alpha_2 (Mx)_1=\beta_2 (Mx)_2\bmod p .
$$
Only column two can supply either coordinate in $\bar A'$ because $\beta_3\ne0$ would force $2\notin I_A$. When $e_2\ge2$, (10) in particular excludes every nonzero linear combination of $b_1,b_{D-2}$ from $K'$.
