# The largest denominator of a filtered projector

The kernel filtration in the earlier small-prime work uses the whole common reduction $R=\bar A\cap\bar W$. For a nonintegral orthogonal projector $P$ the obstruction to the largest possible loss is confined to a subspace
$$
                      H=\operatorname{im}\overline{p^u P}\subseteq R.
$$
The integer $u$ is the minimum exponent making the orthogonal projector $P$ integral. The inclusion can be strict. We give a rank inequality for $H$ at every odd prime and in every order, and tests using the actual low digit rows. The calculations use the previous projection and row correction formulas.

## 1. Commuting in the corrected basis

Use the setting at $+1$ of the previous projection argument. Put $D=d-2$, $g=\lfloor(d-1)/2\rfloor$, $e=\lfloor d/2\rfloor$ and $\eta=(-1)^{d-1}$. Low indices run from $0$ to $g-1$ and high indices from $e$ to $D$. Use the exactly paired basis, with inverse pairing
$$
  C_*=\begin{pmatrix}0&\eta J\\J&0\end{pmatrix}
$$
for the reversal matrix $J$. Write $L$ for this lattice. For $T=\operatorname{diag}(p^i)$, the full row normalization of the transfer has the form
$$
  M=T^{-1}B=\begin{pmatrix}1&0\\ JF&p\end{pmatrix}M_0,\qquad
              F=JS,\qquad F^t=-\eta F .
$$
Here $S_{ik}=p^{k-i}R^*_{ik}$ is the scaled correction and $M_0$ is an integral isometry. The unaveraged correction already has this symmetry by the [logarithmic kernel](log-kernel.md). Write $U$ for the low rows of $\bar M_0$. In particular $U$ has rank $g$. We use $P$ for the projector and $P_b$ for the Laurent coefficients only when quoting the convolution formula.

Let $A$ be a stable subspace with symmetric induced degrees, $W=A^\perp$, and $P$ the orthogonal projection onto $A$. Thus $P$ is upper triangular and commutes with $B$. Suppose $u\ge1$. Put $X=p^uP$, $N=\bar X\ne0$. The matrix $N$ is strictly upper triangular. Its image lies in both reductions since $X-p^u$ has image in $W$. Write
$$
      T^{-1}XT=p\begin{pmatrix}L_1&CJ\\0&J L_1^t J\end{pmatrix},
                \qquad C^t=\eta C .
$$
The blocks $L_1,C$ are integral by triangularity and the diagonal of $P$. The transposed block and the symmetry of $C$ follow from self-adjointness, since $T C_* T=p^D C_*$. Put
$$
                   s_i=N_{i,i+1}
$$
when both indices exist, with zero otherwise. Then $\bar L_1$ has the first superdiagonal $s_i$, $0\le i<g-1$, and diagonal $\tau_i=[u=1]P_{ii}$, with all other entries zero. The only possible entry of $\bar C$ is $s_{g-1}$ at the last diagonal position for odd $d$.

Direct multiplication gives
$$
 M_0 X M_0^{-1}=
 \begin{pmatrix}
 p(L_1+CF)&p^2 CJ\\
 JZ_*&pJ(L_1^t-FC)J
 \end{pmatrix},\qquad
 Z_*=L_1^t F-FL_1-FCF.                                                 \tag{1}
$$
In particular $Z_*$ is integral. Also $CF$ is integral and reduces to zero except possibly in its last row. Indeed the entry of $C$ in row $i$ and column $j$ has valuation at least $D-j-i-1$, while $F_{jk}$ has valuation at least $g-D+j$ by the correction estimate $v_p(R^*_{D-j,k})\ge g-k$. Thus the product has valuation at least $g-i-1$. The transpose handles $FC$.

Reducing (1) and using the isometry gives
$$
   \bar M_0 N\bar M_0^{-1}=\begin{pmatrix}0&0\\JZ&0\end{pmatrix},
   \qquad N=\bar C_*U^t Z U,\qquad Z=\bar Z_*,\quad Z^t=\eta Z.           \tag{2}
$$
Thus $\operatorname{rank}N=\operatorname{rank} Z$. If the ordinary extreme factor contains $1$ and has first positive degree $r\le g-1$, the integral left unit functional $\lambda$ gives $P b_j=\lambda(b_j)1$ for $j<r$. Consequently
$$
                 ZQ=0,\qquad Q=(q_i(z^j))_{i<g,\ 0\le j<r}.
                                                                         \tag{3}
$$
In fact (3) holds with $Q$ replaced by $U$ on any known subspace of $\ker N$. One such subspace is the sum of the two reductions.

## 2. Restrictions on all the negative elementary divisors

Put $\Lambda=\mathbf Z_p^g$. For $j\ge2$ let
$$
 E_j=\{p^{j-1}Fz\bmod p:z\in\Lambda,\ p^{j-1}Fz\in\Lambda\}.
$$
These are the spaces of the logarithmic kernel note with their coordinates reversed. In the earlier kernel filtration,
$$
 K_j=\bar M_0^{-1}(0\oplus J E_j),\qquad
 \dim(H\cap K_j)=\dim(\operatorname{im} Z\cap E_j).                     \tag{4}
$$
The first identity follows by writing the low coordinate of $M_0x$ as $p^j z$ and solving for the high coordinate modulo $p$. The second follows from (2).

**Lemma.** Each $E_j$ is invariant under $\bar L_1^t$. The induced endomorphism on $E_j/E_{j+1}$ is self-adjoint for the nondegenerate form induced by
$$
    \big(p^{j-1}Fy,\ p^{j-1}Fz\big)\longmapsto y^t p^{j-1}Fz\bmod p.    \tag{5}
$$
Here both arguments of the form are reduced modulo $p$, and $y,z\in\Lambda$ are lifts satisfying the displayed integrality conditions.

For a support restriction, define
$$
  \ell_j=\max\big(\{0\}\cup
       \{v_p(D+2t)-t-j+2:t\ge1\}\big).
$$
Then
$$
      \operatorname{supp} E_j\subseteq
        \{0,\ldots,\ell_j-1\}
          \ \cup\ \{0\le i<g:2i\equiv D\bmod p^{j-1}\}.                \tag{6}
$$
Support is the union of the nonzero coordinate positions of vectors in the subspace. In particular, for every $i\in\operatorname{supp}E_j$ with $i\ge\ell_j$,
$$
                                s_i=0.                                \tag{7}
$$
More generally (7) holds whenever $i\in\operatorname{supp} E_j$ and $i+1$ is outside this support. If $u=1$ and $\ell_j\le r-1$, the diagonal pivot indicators alone act on $E_j$ and on (5), because $s_i=0$ also for $i<r-1$.

**Proof of the support assertion.** With low indices $i,k$ set
$$
   F^\circ_{ik}=(-1)^{D-i}H_{\log}(D/2-i,D/2-k),
$$
allowing negative low indices in this formula. Here $H_{\log}$ is the scalar logarithmic kernel of that note. The convolution identity gives
$$
 F_{ik}=\sum_{m,b\ge0} p^{m+b}P_mP_b F^\circ_{i-m,k-b}.
$$
The alternating sign on the first weight in the logarithmic formula has been absorbed into the row sign. Let $V$ be the lower unitriangular matrix with $V_{ij}=p^{i-j}P_{i-j}$ for $0\le j\le i<g$. Replacing $F$ by $V^{-1}FV^{-t}$ leaves every $E_j$ unchanged since $V$ reduces to the identity.

In the transformed convolution, row $i$ uses only the original index $i$ and exterior indices $-t$ with $t\ge1$. The coefficient at $-t$ has valuation at least $i+t$, by the corresponding lower bounds on entries of $V^{-1}$. The same holds on columns. For an interior row $i$ a term of valuation at most $1-j$ therefore requires $p^{j-1}\mid D-2i$ by (6) of the logarithmic kernel note. For an exterior contribution in row $i$ it requires $p^{i+t+j-1}\mid D+2t$, hence $i<\ell_j$. This proves (6). The boundary width $\ell_j$ is zero unless $p^{t+j-1}\mid D+2t$ for some $t\ge1$.

In all cases $g-1$ is absent from (6). The congruence there cannot hold because $D-2(g-1)$ is 1 or 2. An exterior term in this row would require $p^{g-1+t+j-1}\le D+2t$, whereas $3^{g+t}>2(g+t)\ge D+2t$.

**Proof of invariance.** Set $\Omega=L_1+CF/2$. This integral matrix satisfies
$$
                   \Omega^t F-F\Omega=Z_* .
$$
For any $p^{j-1}Fz$ integral, its image under $\Omega^t$ equals $p^{j-1}F\Omega z$ modulo $p$ by (1). Since $\overline{CF}$ has at most its last row and $E_j$ avoids the last coordinate, the action on $E_j$ is precisely $\bar L_1^t$. This proves invariance and (7). Formula (5) is well defined by the symmetry up to sign of $F$. The reductions of $y$ with $p^{j-1}Fy$ integral are exactly $E_{j+1}^\perp$ for the coordinate dot product. Indeed inclusion follows by pairing with $p^jFz\in\Lambda$ and equality of dimensions follows from elementary divisors. Thus (5) has radical $E_{j+1}$, and the same commutator identity gives self-adjointness.

## 3. A rank bound and the actual low rows

Suppose $u\ge2$. Write
$$
 m=\operatorname{rank}N,\qquad
 n=\#\{i:s_i\ne0\}=2\#\{0\le i<g-1:s_i\ne0\}+[s_{g-1}\ne0].
$$
The equality uses reflection of the high entries by self-adjointness. Set $E=E_2$, $V=E^\perp$ in the coordinate dot product. Let $F_0$ on $V$ be the following bilinear form. Lift $x,y\in V$ to $x',y'\in\Lambda$ such that $Fx',Fy'$ are integral and take
$$
                  F_0(x,y)=(x')^t Fy'\bmod p .
$$
These lifts exist by the elementary divisor calculation used above, and changing either lift leaves the answer unchanged. Extend $F_0$ to a matrix on the ambient space with $F_0^t=-\eta F_0$, for instance by setting all values on a chosen complement equal to zero.

For every low pair $i,i+1$ with $s_i\ne0$, include the two rows
$$
                       e_{i+1}^t,\qquad e_i^t F_0
$$
in a matrix $W_0$. Here $e_i$ denotes a coordinate vector in $\mathbf F_p^g$. If $s_{g-1}\ne0$, add the single row $e_{g-1}^t F_0$. Thus $W_0$ has $n$ rows. For the low matrix $Q$ in (3), let
$$
      t_0=\dim W_0(\operatorname{im}Q\cap V),\qquad
      h=\dim(H\cap K_2).
$$

**Theorem.** The first inequality below applies without any ordinarity hypothesis, with $Q$ any matrix satisfying $ZQ=0$. The second writes the test entirely with $E$ and digit rows.
$$
 \begin{split}
        0\le m-n&\le 2h-2t_0,\\
        m-n&\le 2\left(\dim E-
            \dim Q^t\big(E+\operatorname{im}W_0^t\big)\right).            \tag{8}
 \end{split}
$$
In particular, a nonzero $s_i$ can impose a further cost in (8) even when $E$ is already invisible on the monomials of degree less than $r$.

**Proof.** Strict upper triangularity makes the rows $i$ and columns $i+1$ with $s_i\ne0$ a triangular minor with nonzero diagonal. This gives $m\ge n$.

The restriction of $Z$ to $V\times V$ equals the restriction of
$$
             \bar L_1^t F_0-F_0\bar L_1-F_0\bar C F_0 .                 \tag{9}
$$
To see this, use the integral lifts just chosen in (1). On $V$ the operator $\bar L_1$ takes values in $V$ by §2. Thus for the first two terms we may replace $L_1 x'$ or $L_1 y'$ by any admissible lift of its reduction, as the other argument has integral $F$-image. The last term uses only the last coordinate of the two integral images. The last coordinate vector is in $V$ by (6). This proves (9).

As $u\ge2$, $\bar L_1$ has zero diagonal. Each nonzero $s_i$ with $i<g-1$ contributes to (9) the two rows of $W_0$ paired by the matrix
$$
                   s_i\begin{pmatrix}0&1\\\eta&0\end{pmatrix}.
$$
The central row, if present, contributes the scalar $\eta s_{g-1}$. Thus (9) has the form $W_0^t\mathcal B W_0$ for a nondegenerate $n$-dimensional form $\mathcal B$. The subspace $W_0(\operatorname{im}Q\cap V)$ belongs to the radical of $W_0(V)$ by (3). If $b=\dim W_0(V)$, that radical has dimension at most $n-b$ by nondegeneracy. Consequently the rank of the restriction is at most $b-t_0\le n-2t_0$.

Conversely restricting the domain of $Z$ to $V$ lowers its rank by exactly $\dim(\operatorname{im} Z^t\cap E)=h$, by (4). Passing to the quotient of the target by $E$ loses at most $h$ more. Thus the rank of the restricted form is at least $m-2h$. This proves the first inequality. Now $h\le\dim E-\dim Q^t E$ since $\operatorname{im} Z$ annihilates $\operatorname{im}Q$. Also
$$
                t_0=\dim Q^t(E+\operatorname{im} W_0^t)-\dim Q^t E
$$
by restricting the rows of $W_0$ to $\operatorname{im} Q\cap E^\perp$. This proves (8).

**Consequence for the leading loss.** Assume the ordinary extreme hypotheses, $1\le r\le g-1$. For $u\ge2$ the leading polynomial from the projected-lattice theorem satisfies
$$
     f_u=p^{u-r}(\mathcal U1-\gamma)\bmod p=q_r(1)N b_r .
$$
Here $\mathcal U$ is the full digit operator. If $f_u\ne0$ then
$$
   m\ge n+2,\qquad \dim(H\cap K_2)\ge1+t_0,\qquad
             \dim Q^t(E+\operatorname{im}W_0^t)<\dim E.                \tag{10}
$$
In particular if $H\cap K_2=0$, every multiplier at every layer satisfies
$$
                    v_p\big(F(N'p^s)-\gamma F(N'p^{s-1})\big)
                                  \ge rs-u+1 .                         \tag{11}
$$
The same conclusion holds whenever $m=n$. The use of $H$ can reduce the hypothesis when the total common reduction $R$ is larger. In fact if $u=2$, (11) leaves at most one digit of loss.

To prove the claim, $f_u\ne0$ implies $u<r$ by ordinary reduction modulo $p$. Its degree $k$ satisfies $k\le r-u$ by the raw row divisibilities of $\mathcal U$. Column $r$ is the first nonzero column of $N$ and has highest nonzero row $k\le r-2$, since these low coordinates are monomials. The reflected entry in row $D-r$ and column $D-k$ is nonzero. The rows $k,D-r$ and columns $r,D-k$ can be adjoined to the earlier triangular minor. Indeed no nonzero $s_i$ occurs below index $r$ or above index $D-r-1$, by the first nonzero column and reflection. In the enlarged minor the new first column vanishes below row $k$, and the new last row vanishes before column $D-k$ by reflection. This proves $m\ge n+2$ and (8) gives (10). If $f_u=0$, (11) is the leading-residue formula of the projected-lattice theorem.

## 4. A support test using the individual digit rows

Assume $u\ge2$ and the ordinary extreme hypotheses, with $r\le g-1$. We now use more than (3). Write $Q_i$ for row $i$ of $Q$. Let
$$
        \mathcal S=\{i+1:0\le i<g-1,\ s_i\ne0\}.
$$
In (1) apply $M_0 X$ to the first $r$ basis vectors, divide the low rows by $p$ and reduce. The left side vanishes since $X b_j=p^u\lambda(b_j)1$ for $j<r$. As $\overline{CF}$ has only a possible last row and $\bar L_1$ has zero last row, we obtain
$$
           \bar L_1 Q=0,\qquad \overline{CF}\,Q=0,\qquad
                        Q_i=0\quad(i\in\mathcal S).                     \tag{12}
$$

We construct a graph on the low indices, allowing loops for $\eta=1$. For every nonintegral entry $F_{ik}$ put $a_{ik}=-v_p(F_{ik})>0$ and draw the following undirected edges. Process both ordered entries of a symmetric pair.

* Join $i$ to $k$ if $a_{ik}\ge u-1$.
* Join $i$ to $j$ for $k<j<g$ and $j-k\le a_{ik}+1$. For $j<r$ omit this edge unless $k=0$ and $a_{ik}\ge u+j-1$.

The first rule can omit a pair for which the two pivot indicators necessarily agree, because the diagonal contributions cancel. In particular the indicators are $1$ at $0,r$ and $0$ strictly between them. Edges prescribed several ways are retained if any prescription applies. For $p=3$ in odd order there are additional edges specified below. Any upper bounds on the losses give safe enlargements of this graph, and $u$ in the rules can be replaced by any known lower bound at least two.

**Theorem.** There is a matrix $Y$ supported on this graph satisfying
$$
                  Y^t=\eta Y,\qquad YQ=0,\qquad
                        \operatorname{rank}Y\ge m-n .                   \tag{13}
$$
Thus $f_u\ne0$ requires a solution of (13) of rank at least two. One can delete any vertex for which the rows $Q_i$ indexed by its current neighbors are linearly independent. Count the vertex itself among its neighbors if there is a loop. Repetition until no edges remain proves (11). Alternatively one can solve the linear equations for $Y$ directly.

If the test forces $Y=0$, all positive low rows $Q_i$ are nonzero and $d$ is even, then $u\ge2$ is impossible. For odd $d$ and $p\ge5$ the same implication holds provided $v^t Q\ne0$, with $v$ defined below. These assertions exclude a denominator of exponent at least two. They do not assert its existence if a test fails.

**Proof.** Write $F=F_1+F_-$ with both matrices of the same symmetry type, retaining in $F_-$ only the nonintegral entries. Let $c=g-1$, $D_c=\operatorname{diag}(p^{c-i})$ on the low coordinates. The matrix $D_c F$ is integral by the bounds on the correction, using the stronger bound $g-k+1$ on the even side. Moreover
$$
             C=p^{D-2g+1}D_c C_0 D_c,\qquad (C_0)_{ij}=X_{i,D-j}.
$$
If $d$ is even then $CF$ and $FCF$ vanish modulo $p$ by these formulas. For odd $d$ the reduction of $D_c F$ has at most the row
$$
            v^t=F_{c,:}\bmod p
$$
at $c$, and at $p=3$ the additional possible row
$$
            w^t=pF_{c-1,:}\bmod p
$$
at $c-1$. Interpret $w$ as zero in all other cases. In fact putting $l=c-i$ in the convolution of the logarithmic kernel note bounds the valuation of each summand of row $i$ of $D_c F$ below by
$$
                         l+m+b-v_p(2(l+m)+1).
$$
This is positive for $l\ge2$ since $3^t>2t+1$ for $t\ge2$, with $l=1$ possible only at three.

In odd order put $a=(\bar C_0)_{cc}=s_c$, $b=(\bar C_0)_{c,c-1}$ and $b'=(\bar C_0)_{c-1,c-1}$. Use zero for absent entries. Then (12) says $(a v+b w)^t Q=0$, and
$$
         -\overline{FCF}=a vv^t+b(vw^t+wv^t)+b'ww^t .
$$
If $a\ne0$, separate the rank-one term $(av+bw)(av+bw)^t/a$ which kills $Q$. The remaining term is supported on $\operatorname{supp}w\times\operatorname{supp} w$. When $a=0$ there can also be terms joining $\operatorname{supp} w$ to $\operatorname{supp}v$, and these require $w^t Q=0$ by (12). This specifies the extra graph edges at three. Add all pairs in the first support, and the second group of pairs only if $w^t Q=0$. These additions use the actual rows $v,w$ and require no knowledge of $a,b,b'$.

Let $Y_*$ denote the integral matrix $L_1^t F_--F_-L_1$. Its integrality follows from (1) and that of $FCF$. Its reduction is supported on the graph by the entry bounds on $L_1$. Indeed the off-diagonal multiplier in position $(k,j)$ has valuation at least $j-k-1$. For $j<r$ it is zero unless $k=0$, when it has valuation at least $u+j-1$. The diagonal multiplier has valuation at least $u-1$.

Add to $\bar Y_*$ the remaining terms at three just described, then set rows and columns in $\mathcal S$ to zero to obtain $Y$. In the difference $Z-Y$, apart from the separated central term, every entry lies in a row or column indexed by $\mathcal S$. This holds for $\bar L_1^t\bar F_1-\bar F_1\bar L_1$ since $\bar L_1$ has just the first superdiagonal. Thus $\operatorname{rank}(Z-Y)\le 2|\mathcal S|+[s_c\ne0]=n$. Since $Q$ vanishes in rows $\mathcal S$, equation (3) in the other rows gives $YQ=0$. This proves (13). The deletion rule follows by applying $YQ=0$ one row at a time and using the symmetry. If the graph test forces $Y=0$ then $m=n$. Under the additional nonvanishing assumptions (12) would force $n=0$, contradicting $N\ne0$.

## 5. A single zero row is necessary in the first range

Assume $p\ge5$, $u\ge2$, $P_0=p(p-1)$, $P_0\le D<2P_0$. Put
$$
     t=D-P_0,\qquad
     \mathcal J_0=\{0\le j\le t: 2j\equiv D\bmod p\},\qquad
     \mathcal J_*=\{i\in\mathcal J_0:i\le t-r+2\}
                 \cup(\{0\}\cap\mathcal J_0).
$$
The earlier elementary divisor test asks for full row rank on $\mathcal J_0$ in order to treat the whole common reduction. For the largest loss the following weaker condition suffices.

**Corollary.** If $f_u\ne0$, then some individual row $Q_i$ with $i\in\mathcal J_*$ is zero. If $u\ge3$ one can use $t-r+1$ in place of $t-r+2$ and omit the last singleton. In particular (11) holds as soon as $r\ge3+\max\mathcal J_0$, with the empty set automatic. If $\mathcal J_0$ is a singleton $\{j_0\}$, (11) already holds for $r\ge j_0+2$.

**Proof.** The previous calculation of the first negative elementary divisors gives precisely the poles
$$
           i+k=t,\quad i,k\in\mathcal J_0,\qquad a_{ik}=1 .
$$
Thus the only off-diagonal multipliers in §4 that can contribute at a pole $(i,k)$ come from $j=k+1,k+2$ with $j\ge r$. Each such $j$ is outside $\mathcal J_0$, and has only this one neighbor $i$ since the successive indices in $\mathcal J_0$ differ by $p$. All these leaves have neighbors $i\le t-r+2$. If $u\ge3$ and $f_u\ne0$, the term with $j=k+2=r$ vanishes by $N_{r-2,r}=0$, from the degree bound in §3. This gives the shorter cutoff.

It remains to consider the edges from diagonal multipliers. These disappear for $u\ge3$. For $u=2$ they form disjoint pairs inside $\mathcal J_0$, with no effective loop since equal diagonal entries cancel. Any surviving pair has an endpoint in $\mathcal J_*$. Indeed otherwise both indices are positive and strictly less than $r-2$, with both indicators zero. Consequently if every row in $\mathcal J_*$ is nonzero, the leaf deletions followed by the pair deletions give $Y=0$, contradicting (10). The automatic case uses $q_0(1)\ne0$.

Finally take $\mathcal J_0=\{j_0\}$, $r=j_0+2$. The case $j_0=0$ follows from ordinarity. Otherwise the only edge can come from $N_{j_0,r}$ at the double step. If this entry is zero, then $Y=0$. If it is nonzero and $f_u\ne0$, then $\deg f_u=j_0=r-2$ and $u=2$. The leading coefficient of $f_u$ is exactly $q_{j_0}(1)\ne0$, so the single row passes the test after all.

## 6. Excluding denominators of exponent at least two

Suppose the argument of §4 gives $Y=0$ for a hypothetical $u\ge2$. In the first range it suffices that every individual row on $\mathcal J_*$ be nonzero, using the original cutoff in §5. Here we do not assume $f_u\ne0$.

**Proposition.** There is a first nonzero column $j$ of $N$, with $r\le j\le g-1$ or $j=g$ in odd order. Write $U_k$ for column $k$ of $U$. The following conditions are necessary.

* $U_{j-1}$ lies in the span of $U_0,\ldots,U_{j-2}$, and $U_j$ is outside the span of $U_0,\ldots,U_{j-1}$.
* If $j<g$, then $q_j(z^k)=0$ for every $k<j$.
* If $j=g$ and $p\ge5$, then $v^t U_k=0$ for all $k<g$, where $v$ is the central row in §4.

**Proof.** By §4 we have $m=n>0$. The columns $i+1$ of $N$ for $s_i\ne0$ form a basis of its image by the triangular minor. Their highest indices are distinct. Thus every nonzero vector in the image has highest index among those $i$. It follows that the first nonzero column has index $j=\min\{i+1:s_i\ne0\}$. Reflection proves the upper bound. The image of $N$ lies in $\ker U$ by (2), and column $j$ has degree $j-1$. This proves the dependence. Independence of the next column follows from (2) since $ZU_k=0$ for $k<j$ and $ZU_j\ne0$.

The proof of §4 also shows that projecting the image of $Z$ off the coordinates in $\mathcal S$ gives rank at most $|\mathcal S|+[s_{g-1}\ne0]$. Thus equality $m=n$ forces every $e_i$ with $i\in\mathcal S$ to lie in $\operatorname{im}Z$. Such rows therefore annihilate $U_k$ for $k<j$. If $j=g$, there is only the central shift. For $p\ge5$ this means $Z=s_{g-1}vv^t$, which proves the last assertion.

For use in computations in odd order and $p\ge5$, up to a common unit
$$
              v^t U_k=
   \sum_{1\le l\le g/(p-1)}4^{-l}\binom{2l}{l}\,q_{g-l(p-1)}(z^k),
                  \qquad 0\le k<g.                                    \tag{14}
$$
In fact only the unshifted central row in the logarithmic formula contributes. Its distance from the center is $1/2$, so terms with $m+b>0$ vanish by the bound in §4. By symmetry of the logarithmic kernel one may take its second argument to be $1/2$. Formula (4) of that note then has just the summand $u=0$, giving $(-1)^l\binom{-3/2}{l-1}/l=-2\binom{2l}l4^{-l}$.

## 7. Local applications

Take $d-2$ halves and one pair $(1/b,1-1/b)$, each member of the pair with multiplicity one. In the computation every occurrence of an upper parameter is counted, including repeated residues. For the cases below there is no ordinary extreme factor of dimension at least four and gap $r\ge2$. These tests concern one prime at a time.

| $p$ | $d$ | $b$ | $q_0(1),q_1(1)$ | Rows on $\mathcal J_0$ of the first two columns | Rank |
| ---: | ---: | ---: | ---: | --- | ---: |
| 5 | 32 | 3 | $3,2$ | $(3,2),(1,0),(0,2)$ | 2 |
| 7 | 58 | 4 | $4,5$ | $(4,3),(6,2),(3,2)$ | 2 |
| 7 | 63 | 3 | $2,5$ | $(2,1),(4,2)$ | 1 |
| 7 | 65 | 3 | $3,6$ | $(3,3),(5,5),(4,3),(4,2)$ | 2 |
| 11 | 134 | 3 | $8,6$ | $(8,8),(3,10),(1,4)$ | 2 |
| 13 | 184 | 3 | $3,3$ | $(3,1),(8,9),(7,7)$ | 2 |
| 17 | 308 | 3 | $16,12$ | $(16,15),(6,8),(0,7)$ | 2 |
| 11 | 145 | 3 | $10,5$ | $(10,5),(9,10),(1,8),(6,7)$ | 2 |
| 13 | 197 | 4 | $8,1$ | $(8,5),(11,12),(3,10),(6,3)$ | 2 |
| 17 | 325 | 3 | $7,15$ | $(7,10),(16,16),(13,10),(9,3)$ | 2 |

At $r=2$ none of these matrices has full row rank, but every individual row is nonzero. Thus §5 gives $Y=0$ for any $r\ge2$ if $u\ge2$. The first-column test of §6 leaves no candidate in any of the ten cases. Consequently $u\le1$.

Now $\mathcal U1-\gamma$ is divisible by $p^{r-u}$ in the integral Tate algebra by the projected-lattice estimate. The displayed $q_1(1)\ne0$ leaves only $r=2$ and $u=1$. In that case $f_1$ is a nonzero polynomial of degree at most one killed by all low digit rows. But the first two columns of $U$ are independent in every example. This contradiction proves the assertion.

For comparison, the full $g$-by-$g$ low matrix is already invertible at the five even orders $32,58,134,184,308$. Section 5 of the logarithmic kernel note gives integral projection there directly. Those examples illustrate the distinction between the graph and the $K_2$ row rank test. The odd orders $63,65,145,197,325$ have low matrix ranks $29,31,70,95,159$, respectively, all strictly below $g$.

Run python -B overlap.py with [the certificate](overlap.py), using only the standard library of Python 3.10 or newer. The [output](overlap.txt) includes the rows in the table. The script constructs the low digit columns by expanding the translates of $D_0(X)z^k$ with $z=X$ and restoring the unit series $(1-X^{p-1})^{-d/2}$, retaining terms of degree below $g$. It performs the deletions on an enlarged graph at $r=2$, then checks the first-column conditions by elimination over the prime field. For $j=g$ in odd order the central test (14) suffices without using the high input column $U_g$. The program also checks the independence of $U_0,U_1$.
