# A limitation of the paired lattice argument in the presence of overlap

This example concerns a replacement for the digit transfer. It leaves the arithmetic conjecture open. It uses the **full correction matrix** of the paired lattice for a fixed ordinary rational datum, including its integral terms. We vary the remaining unimodular isometry. Even weak admissibility and agreement on the two scalars $q_0(1),q_1(1)$ do not force the first-layer estimate in this class.

## 1. Statement

Take
$$
 p=7,\qquad d=60,\qquad D=58,\qquad w=59,\qquad g=29,
 \qquad \alpha=(1/2)^{38},\ (1/3,2/3)^{11},
$$
where exponents on the parameters denote repetitions. Use the exactly paired basis of the row correction theorem. Write $e_a=b_a$ and $f_a=b_{D-a}$ for $0\le a<g$, so the pairing has $\langle e_a,f_b\rangle=\delta_{ab}$ and is alternating. Let $E$ be the low space with basis $e_a$ and identify the high space with $E^*$ using $f_a$. Let $L$ be the full lattice spanned by this basis. Set
$$
  Te_a=p^a e_a,\qquad Tf_a=p^{D-a}f_a,\qquad
  H(S)=\begin{pmatrix}1&0\\S&p\end{pmatrix}.
$$
Here $S_{ab}=p^{a+b-D}R^*_{D-a,b}$ with $R^*$ the symmetrized correction for the specified datum. In these coordinates the correction makes $S$ symmetric. Write $\mathcal F_i$ for the flag spanned by basis vectors of index at most $i$, with indices $a,D-a$ for $e_a,f_a$. The complementary Hodge weights $h_i$ are $a,w-a$ respectively. For a subspace $X$, let $I_X$ consist of the leading indices for this flag.

**Proposition.** There exists an integral unimodular symplectic $M_0$ for which
$$
                 B=TH(S)M_0,\qquad M=T^{-1}B
$$
has the following properties.

1. The map $B$ is a similitude of multiplier $p^w$. It has a simple unit eigenvalue $\gamma=1$, with normalized left eigenfunctional the coefficient of $e_0$. The low rows have the usual divisibilities and every high row is divisible by $p^g$.
2. There are orthogonal stable summands $A,W$ with complementary symmetric leading indices. The extreme summand $A$ contains $e_0=1$ and has gap $r=3$. The filtered spaces for $\Phi=p^wB^{-1}$ are weakly admissible, with filtration degrees $w-h_i$. The nonunit slopes of $B$ on $A$ are at least $3$.
3. For $X=A,W$ set $L_X=L\cap X$ and denote its reduction by $\bar X$. Put $R=\bar A\cap\bar W$ and $K_j(X)=\{x\bmod p:x\in L_X,\ Mx\in p^j L\}$. Then
$$
         R\subseteq K_1,\qquad R\cap K_2(A)=R\cap K_2(W)=R\cap K_2
                          =\mathbf F_p f_3,
$$
   where $K_j$ allows lifts in all of $L$. For both sides the number of nonunit pivots $k_X$ equals one and the weighted minor invariant $u_X$ equals two. The orthogonal projector onto $A$ has denominator exactly $p^2$.
4. The first two normalized entries on $1$ agree modulo $p$ with the hypergeometric ones. Yet
$$
               (B-\gamma)1\equiv -p e_1\pmod{p^2L}.                  \tag{1}
$$
   In particular the inclusion $(B-\gamma)1\in p^{r-1}L$ fails. The same failure occurs after applying the actual integral functional $\mathcal L_2$ on polynomials. The reduction of the saturated constant orbit contains $e_1$.

The low row on $z$ distinguishes this example from the true operator, as we verify below. The factor $A$ is an actual stable summand of the constructed matrix. No geometric realization of this matrix is claimed. Section 8 modifies the construction to agree on the entire zeroth digit row, the exact unit eigenvalue and eigenfunctional, and the first output on $1$ modulo $p^2$. A different digit entry then distinguishes the two matrices.

## 2. The exact correction allowed in the construction

The proof will use only two congruences on $S$, so it also works for every symmetric matrix satisfying them. Write $F$ for the symmetric matrix having entries
$$
                      F_{1,15}=F_{15,1}=1,\qquad F_{8,8}=-1
$$
and zero elsewhere. Then the correction in §1 satisfies
$$
               S-p^{-1}F\ \text{integral},\qquad
               S_{ab}\in p\mathbf Z_p\quad(a+b\not\equiv4\bmod6).   \tag{2}
$$

We recall the calculation to include the integral terms relevant to the second assertion. In the row correction theorem let $P(x)$ be the series at infinity with constant term one, $V(x)=1/P(x)$ and $\delta=d/2$. The defining identity
$$
             (1+x)^\delta P(x/(1+x))=x^d Q(1/x)P(x),
             \qquad Q(z)=\prod_{v\in\alpha}(z+v)
$$
gives $P_1=\binom{\delta}{2}-[z^{d-2}]Q(z)=-60/8+11/36=-259/36$, hence $P_1,V_1\in p\mathbf Z_p$.

In the grouped difference formula (10) of that theorem, put $i=D-a$ and use $b$ for the low column. To avoid a clash of indices, call the orders of the series factors $m,t$ so the product is $V_m P_t$. In a block with step $q\ge1$ one has
$$
       m+t=6q-(D-a-b),\qquad
       v_p(\text{normalized summand})\ge m+t-v_p(q).
$$
For $q\ge14$ the right side is positive since $6q-58>v_7(q)$. For $1\le q<14$ the only possible exceptions to divisibility by $p$ are $m+t=0$, or $q=7,\ m+t=1$. The latter terms vanish modulo $p$ by $P_1,V_1$. For $m+t=0$ one must have $a+b\equiv4\bmod6$. A pole requires $q=7$, so $a+b=16$. Here the formula for a prime-power step gives
$$
             p S_{ab}\equiv
             \kappa_{D-a}\,\mathbf1_{b+1-\delta\equiv0\bmod7}
                    \pmod7,\qquad \kappa_i=-(-1)^i .
$$
The three pairs and signs are exactly those of $F$. Symmetrization changes the normalized correction only by a matrix divisible by $p$. This proves (2).

## 3. Two decompositions of the flag

Put $J=\{2,8,14,20,26\}$ and $C=\{0,\ldots,28\}\setminus(J\cup\{1\})$. Choose the following low subspaces:
$$
 \begin{split}
 X&=\operatorname{span}\{e_3+p^{-2}e_1,\ e_i:i\in C\setminus\{3\}\},\\
 V&=\operatorname{span}\{e_1,\ e_i:i\in J\}.
 \end{split}
$$
In formulas with a vector followed by an indexed family, the first vector is included once. For a subspace $Z\subset E$, let $Z^\circ$ be its annihilator in the high space. Take
$$
                 A=X\oplus V^\circ,\qquad W=V\oplus X^\circ .
$$
Thus $V^\circ$ has basis $f_i$ for $i\in C$, and $X^\circ$ has basis $f_1-p^{-2}f_3$ and $f_i$ for $i\in J$. The summands are perpendicular and their low indices are $C$ and its complement. The high indices are their respective opposites. In particular the smallest positive index in $A$ is three.

Write $U$ for the low space obtained from $X$ by replacing $e_3+p^{-2}e_1$ by $e_3+e_1$. Then
$$
         T^{-1} A=U\oplus V^\circ,\qquad
         T^{-1} W=V\oplus U^\circ .                                  \tag{3}
$$
The displayed bases of $U$ and $V$ together are an integral basis of the low lattice. Denote the basis of $U$ by $u_i$ for $i\in C$, with $u_3=e_3+e_1$.

## 4. Building the isometry

First replace $S$ by $S_0=p^{-1}F$. Define $M_{00}$ by the following table and fix every unlisted basis vector.

| $i$ | $M_{00} e_i$ | $M_{00} f_i$ |
|---:|---|---|
| $0$ | $e_0-e_3-e_1$ | $f_0$ |
| $1$ | $f_1-f_3$ | $-e_1$ |
| $3$ | $-e_{15}$ | $-f_{15}$ |
| $15$ | $e_3+e_1$ | $f_3+f_0$ |

The two column families are individually isotropic and their mutual pairing is the identity, so $M_{00}$ is integral symplectic. The map $H(S_0)M_{00}$ takes $A,W$ to the spaces in (3). To check the mixed low vector, its image is
$$
            H(S_0)M_{00}(e_3+p^{-2}e_1)=-e_{15}-p^{-1} f_3 .
$$
The two mixed-block images from $W$ are $p(f_1-f_3)$ and $-e_1$ for $e_1$ and $f_1-p^{-2}f_3$ respectively. In the remaining columns the term from $F_{8,8}$ stays in the second summand and the additional $f_{15}$ terms stay in the first.

Now use **any** $S$ satisfying (2). In the decomposition $E=U\oplus V$, the cross block of $S$ is divisible by $p$ in every column $e_i$ for $i\in J$. Indeed each such $i$ is $2\bmod6$, and no component of any $u_j$ has this residue. The remaining cross column is described by the integral functional
$$
              l(u)=p S(u,e_1),\qquad l(u_i)\equiv [i=15]\pmod p .
$$
Here $S(u,v)=u^t S v$. Choose $N$ identical on $V$ and preserving $U$ by the formulas
$$
        N u_{15}=u_{15}/l(u_{15}),\qquad
        N u_i=u_i-l(u_i)u_{15}/l(u_{15})\quad(i\ne15).
$$
It is integral unimodular and congruent to the identity. In the basis adapted to $U,V$, the cross block of $N^t S N-S_0$ is now divisible by $p$. Let $Z$ be the integral symmetric bilinear form obtained by dividing this cross block and its transpose by $p$ and taking zero on $U\times U$ and $V\times V$. Set
$$
 S'=N^t S N-p Z,\qquad
 M_0=\begin{pmatrix}N&0\\0&N^{-t}\end{pmatrix}
           \begin{pmatrix}1&0\\-Z&1\end{pmatrix} M_{00}.
$$
Both new factors are integral symplectic. Direct multiplication gives
$$
        H(S)M_0=\begin{pmatrix}N&0\\0&N^{-t}\end{pmatrix} H(S')M_{00}.
                                                                    \tag{4}
$$
The form $S'-S_0$ is integral, with zero cross block. The shear by this difference preserves both spaces in (3), as does the diagonal matrix in (4). Consequently $B=TH(S)M_0$ preserves $A,W$ for the full correction. Its multiplier is $p^{D+1}=p^w$. The low row divisibilities follow from $T$. Every high coordinate has index at least $30$ and $S$ loses at most one digit, so those rows are divisible by $p^{29}$.

## 5. Filtration and slopes

The coefficient of $e_0$ is unchanged by $B$, since $N$ alters only the $e_{15}$ coordinate and the table preserves the $e_0$ row. All other output rows are zero modulo $p$. This gives the simple unit root and the stated functional.

For completeness we check the weak admissibility inequalities on arbitrary stable subspaces. With the convention $\Phi=p^w B^{-1}$ and the induced flag, the required inequality for a $B$-stable subspace $Y$ is
$$
                  v_p(\det B|_Y)\le\sum_{i\in I_Y}h_i .               \tag{5}
$$
Equality is required on the whole space. We use two facts.

* On a flag basis with increasing weights $h_i$, a matrix $\operatorname{diag}(p^{h_i})G$ with $G$ integral unimodular satisfies (5), with equality on the whole block. For a basis matrix $Z_Y$ of the saturated lattice in $Y$, the minimum valuation of the maximal minors of $GZ_Y$ is zero. Writing $B Z_Y=Z_Y B_Y$ gives
$$
        v_p(\det B_Y)=\max_S
           \left(\sum_{i\in S}h_i-v_p(\det (Z_Y)_S)\right).
$$
  Each nonzero minor has row indices componentwise at most $I_Y$ in increasing order, proving the inequality.
* The assertion is preserved by extensions with induced subspace and quotient flags. For a stable subspace of an extension, its intersection and projected image give additive determinant valuations. Their filtration weights have sum at most the sum for that stable subspace. Indeed at each cutoff the dimension of its filtered piece is at most the sum of the two corresponding dimensions on the intersection and the image. The full extension has equality in these dimension counts.

On $A$ the high part $V^\circ$ is stable. The low quotient in the basis of $X$ has the form $\operatorname{diag}(p^i)_{i\in C}G$ with $G$ integral unimodular. In fact the low outputs of the table on the low basis of $X$ give the basis of $U$ with $u_0$ replaced by $u_0-u_3$, $u_3$ by $-u_{15}$ and $u_{15}$ by $u_3$. These form an integral basis, still one after $N$. The map $T$ gives the indicated powers of $p$. By the similitude, the high action in the dual basis is $\operatorname{diag}(p^{w-i})_{i\in C}G^{-t}$. Reorder by increasing weights when applying (5). This proves the claim on $A$. The low quotient with the $e_0$ coordinate zero has rows divisible by $p^3$, and the high weights are larger, proving the slope assertion there.

On $W$ the subspace spanned by $f_i$ for $i\in J$ is stable with diagonal entries $p^{w-i}$. Adjoin $e_1,f_1-p^{-2} f_3$ to obtain a stable subspace with two-dimensional quotient over that first subspace. By (4), on this quotient the two columns in the indicated order are
$$
                         \binom{0}{p^D},\qquad
                         \binom{-p}{-p^{D-1} S'_{11}} .
$$
Indeed $N$ fixes $V$ pointwise, so $N^{-t}$ fixes $U^\circ$ pointwise. For the first column $H(S')M_{00}$ contributes $p(f_1-f_3)$, while in the second column its high component modulo the $f_i$ for $i\in J$ is $-S'_{11}(f_1-f_3)$. Here $T(f_1-f_3)=p^{D-1}(f_1-p^{-2}f_3)$. Also $S'_{11}$ is integral since $(S_0)_{11}=0$. The determinant valuation is $w$ and both slopes are $w/2$ since $D-1>w/2$. Any invariant line, even after extension of scalars, has nonzero high coordinate and hence weight $D>w/2$. The last quotient in $W$ has diagonal matrix with entries $p^i$ for $i\in J$. This proves (5), including equality for the full blocks, on $W$ and the whole space.

## 6. The common reduction and the defect

In $L_A$ replace the mixed low vector by $e_1+p^2 e_3$. In $L_W$ use $f_3-p^2 f_1$ in place of the mixed high vector. Together with the unmixed vectors these are saturated bases. Thus $R=\operatorname{span}_{\mathbf F_p}(e_1,f_3)$. In each factor one leading coordinate has valuation two, and its only alternative in a nonzero maximal minor is a coordinate exactly two steps lower. Hence $k_A=k_W=1$ and $u_A=u_W=2$ in the weighted minor formula. The projection sends $e_3$ to $e_3+p^{-2}e_1$ and $f_1$ to $p^{-2}f_3$, with all other columns integral.

The first kernel $K_1$ consists of vectors annihilated by the low rows of $\bar M_0$. This follows from $H(S)$ by choosing lifts with zero low component in $M_0$ coordinates. From (2) the second kernel in these coordinates is
$$
                \bar M_0 K_2=\operatorname{span}(f_1,f_8,f_{15}).
$$
Indeed a lift with low component $p^2 y$ requires its high component to equal $-pSy$ modulo $p$. By (4) or the table, $e_1$ and $f_3$ map under $\bar M_0$ to $f_1-f_3$ and $-f_{15}$. This gives $R\subseteq K_1$ and $R\cap K_2=\mathbf F_p f_3$.

For the two restricted lifts take $x_A=f_3+p^2e_{15}$ and $x_W=f_3-p^2 f_1$. Their images by $M_{00}$ are $-f_{15}+p^2(e_3+e_1)$ and $-f_{15}+p^2 e_1$. Applying $H(S_0)$ gives elements in $p^2 L$. This remains true with $S'$ in place of $S_0$ since $S'-S_0$ is integral. Equation (4) proves the two restricted kernel assertions.

Finally the low output on $1$ before $T$ is $N(e_0-e_3-e_1)$, whose $e_1$ coefficient equals $-1$. This proves (1) and the assertion about the saturated orbit by dividing $(B-1)1$ by $p$. For comparison the true digit polynomial is
$$
           D_0(z)=\binom{z+3}3^{38}
                    \binom{z+2}2^{11}\binom{z+4}4^{11}.
$$
On the seven digits its values modulo seven are $(1,2,5,0,0,0,0)$ and the derivative values are $(0,5,1,0,0,0,0)$. Thus the true first two normalized entries on $1$ are $1,-1$ modulo seven. Also $\mathcal L_2 e_1=A_1\equiv2\bmod7$, so the constructed error after this evaluation has valuation one. However the true row $q_0(z)$ equals $2+2\cdot5\equiv5\bmod7$, whereas the constructed row gives zero. In particular the displayed defect does **not** compute a hypergeometric truncation error. It rules out an argument using just the paired lattice, the full shear, the indicated slope and flag conditions, and those two entries on $1$.

## 7. Reproducible checks

Run **python -B check_overlap.py** with Python 3.10 or newer. The [script](check_overlap.py) uses the $m=t=0$ terms from §2 to compute $pS\bmod p^2$, choosing the least nonnegative representatives divided by $p$. The second lift adds $p(a+b+1)$ in every entry. For each lift the code uses exact rational arithmetic to check the pairings on all 58 columns, commutation with the projector, both columns in the two-dimensional quotient of $W$, the two restricted lifts into $K_2$, and (1). It computes the true digit entries separately. The [output](check_overlap.txt) checks two representatives, while the proof above treats every lift satisfying (2).

## 8. Matching the actual unit eigenfunctional

In this section $U_\alpha$ is the hypergeometric digit operator for the datum in §1, and $B_\alpha$ its true finite transfer. Denote its simple unit eigenvalue and normalized left eigenfunctional on $L$ by $\gamma_\alpha,\lambda_\alpha$. No gap is assumed for this true transfer. We have $\gamma_\alpha\equiv1\bmod p$ and
$$
      \lambda_\alpha(x)\equiv q_0(x)=\mathcal L_p x\bmod p
                  \quad (x\in L),\qquad \lambda_\alpha(1)=1 .
$$
Indeed $B_\alpha\bmod p$ has only the row $q_0$ and $q_0(1)=1$, so a primitive left unit eigenfunctional takes a unit value on $1$ and reduces after normalization to $q_0$. This $q_0$ is the degree-zero coefficient of the normalized digit series. Agreement on this row alone does not identify the polynomial translation map $\mathcal J$.

**Strengthening.** One may retain all the structural conclusions about the paired lattice, weak admissibility, the gap and both restricted intersections, with the following changes. The new matrix $\widetilde B$ has unit eigenvalue $\gamma_\alpha$ and exact left unit eigenfunctional $\lambda_\alpha$. Write $\widetilde q_i(x)$ for the reduction of $p^{-i}$ times the $e_i$ coordinate of $\widetilde Bx$ for $i<g$. Then
$$
 \begin{split}
  \widetilde q_0&=q_0\quad\text{on all of }L,\qquad
                \widetilde q_1(1)=q_1(1)=-1,\\
  (\widetilde B-\gamma_\alpha)1
     &\equiv (U_\alpha-\gamma_\alpha)1
      \equiv -p\big(z-\lambda_\alpha(z)\big)\pmod{p^2\mathcal T^0}.
 \end{split}                                                        \tag{6}
$$
Here $\mathcal T^0=\mathbf Z_p\langle z\rangle$ and we use the polynomial realization of $L$. Evaluation at zero now gives valuation one already for $\mathcal L_1$. Nevertheless
$$
                         \widetilde q_1(z)=2\ne1=q_1(z)
                                  \quad\text{in }\mathbf F_7.         \tag{7}
$$

**Construction.** Let $D_\gamma$ multiply $e_0$ by $\gamma_\alpha$, $f_0$ by $\gamma_\alpha^{-1}$, and fix the other basis vectors. This is integral symplectic, preserves both factors and is the identity modulo $p$. Use $B D_\gamma$ in place of $B$. Its first row is $\gamma_\alpha e_0^*$, where $e_0^*$ is the coordinate functional. The arguments in §5 are unchanged, since the low block on $A$ is multiplied on the right by an integral unimodular diagonal and the action on $W$ is unchanged.

We construct an integral upper triangular symplectic $G$ fixing $e_0$ with $e_0^*G=\lambda_\alpha$. Write $a_0=0$ and $a_i=\lambda_\alpha(e_i)$ for $1\le i<g$, and put $b_i=\lambda_\alpha(f_i)$ for this construction. In the paired block coordinates take
$$
 G=\begin{pmatrix}V&0\\0&V^{-t}\end{pmatrix}
   \begin{pmatrix}1&C_0\\0&1\end{pmatrix},\qquad V=1+e_0 a^t.
$$
Use the symmetric matrix $C_0$ with entries $(C_0)_{0i}=(C_0)_{i0}=b_i$ for $i>0$, $(C_0)_{00}=b_0-\sum_{i>0}a_i b_i$, and zero elsewhere. These entries give the required first row. Both factors are upper triangular in the actual index order, in which the $f_i$ occur in reverse order.

Put $\widehat G=T^{-1}GT$. We claim that $H(S)^{-1}\widehat G H(S)$ is integral symplectic. The symplectic assertion follows from the similitude identities. For the first factor of $G$ the scaled low block becomes $1+e_0 c^t$ with $c_i=p^i a_i$, and the scaled high block is $1-c e_0^t$. After conjugation by $H(S)$ the only additional block is the lower left block
$$
              -p^{-1}\big(c e_0^t S+S e_0 c^t\big).
$$
It is integral since $c$ is divisible by $p$ and the zeroth row and column of $S$ are integral by (2). For the second factor every entry of its scaled upper right block $C'$ has valuation at least $30$, since its entries are $p^{D-i-j}(C_0)_{ij}$ with $i=0$ or $j=0$ on the support. The conjugate is
$$
          \begin{pmatrix}
             1+C'S & pC'\\
             -p^{-1}S C'S & 1-S C'
          \end{pmatrix},
$$
which is integral by (2). This proves the claim, also for the inverse.

Now take
$$
       \widetilde B=G^{-1}B D_\gamma G,\qquad
       \widetilde A=G^{-1}A,\quad\widetilde W=G^{-1}W .
$$
The new unimodular factor in $TH(S)$ coordinates is $H(S)^{-1}\widehat G^{-1}H(S)M_0D_\gamma G$. Thus the **same** $S$ applies. The conjugation preserves the filtration and the pairing. The two factors retain their leading indices and their lattices are carried by $G^{-1}$. Moreover $T^{-1}\widetilde B=\widehat G^{-1}M D_\gamma G$ and $\widehat G$ is integral unimodular. This transports the kernel filtrations, including their restricted lifts, by $\bar G^{-1}$. The nonunit pivot valuations stay the same by triangularity, and so do the weighted minor invariants since both $G$ and $\widehat G$ are integral unimodular. The eigenfunctional is $e_0^* G=\lambda_\alpha$ as claimed.

For every $x\in L$, $BD_\gamma Gx$ has all coordinates of index at least two divisible by $p^2$. Thus applying $G^{-1}$ does not change the normalized first positive row modulo $p$. On $e_0$ we get $-1$, and on $e_1$ we get $-\lambda_\alpha(e_1)$ because $G e_1=e_1+\lambda_\alpha(e_1)e_0$ and $B e_1$ has zero low part. The zeroth row modulo $p$ is the functional $\lambda_\alpha\bmod p$.

For either $B_\alpha$ or $\widetilde B$ the output on $1$ modulo $p^2$ therefore has the form $c_0 e_0-p e_1$. Applying the common eigenfunctional shows $c_0\equiv\gamma_\alpha+p\lambda_\alpha(e_1)\bmod p^2$. Since $U_\alpha1-B_\alpha1\in p^g\mathcal T^0$, this proves (6). By §6 we have $\lambda_\alpha(e_1)\equiv5\bmod7$, giving the claimed valuation at zero. For the true digit series,
$$
               q_1(z)=\sum_{b=0}^6 \big(D_0(b)+bD_0'(b)\big)
                              \equiv 1+5+2=1\bmod7.
$$
The constructed value is $-5\equiv2$, proving (7). In particular there is no inference here that the true datum admits a factor of gap three. Indeed for that datum the second principal minor of the two low rows on $1,z$ is nonzero modulo $7$, whereas the constructed minor vanishes.
