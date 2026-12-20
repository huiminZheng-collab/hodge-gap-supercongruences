# A finite obstruction in arbitrary order

We use the scaling and [second digit](second.md) at an allowed odd prime. There is no upper bound on the order. We make two reductions. The first bounds how much of the exterior can affect a retained calculation. The second removes all Laurent lifts from the correction equations away from explicit exceptional congruences on the retained order.

Let $d$ be the actual order, delete $s$ complementary pairs with residues $(0,1)$, and let $c=d-2s\ge5$. In this note set
$$
            D=c-2,\quad g=\lfloor(c-1)/2\rfloor,\quad x_i=D/2-i.
$$
Let $b\ge2$ be the least such integer with
$$
                         c-1+b<(p-1)p^{b+1}.                           \tag{1}
$$
This choice grows at most logarithmically. A finite computation with $g$ retained low rows, at most $b$ exterior indices and modulus $p^{b+1}$ suffices for the central correction equation. The second-digit test uses just the retained list modulo $p^2$. In particular all the following tests apply regardless of the size of $s$.

## 1. The exterior bound

Suppose there is a denominator. As in the earlier central reduction, center.md §§2–4, reindex the original low indices by $-s,\ldots,g-1$ and absorb $\chi=(-1)^s$ into both $F$ and $C_1$. Call the resulting blocks $F,L,C$. We only require the inner square of
$$
                        L^t F-F L-F C F\equiv Z\bmod p ,               \tag{2}
$$
where the left side must be integral. The central $Z$ is nonzero and has symmetry $Z^t=(-1)^{c-1} Z$. For the retained low rows $U$ the matrix $N=C_*U^t ZU$ is strictly upper triangular. The $U$ here has $2g$ columns and $C_*$ uses the retained order. For $k<i$ and $i\ge0$,
$$
 L_{ii}\equiv\tau_i\bmod p,\quad L_{ki}=p^{i-k-1}a_{ki},\qquad
 \bar a_{ki}=
 \begin{cases} N_{ki}&k\ge0,\\0&k<0 .\end{cases}
$$
The other entries with $k>i$ vanish. We have $C_{kl}=p^{D-1-k-l}a'_{kl}$, with $\bar a'_{kl}=N_{k,D-l}$ for $k,l\ge0$. All these variables are integral. In the even case $FCF$ vanishes on reduction. In the odd case its reduction uses only $k,l\in\{g-2,g-1\}$, by the estimates in [the second-digit lemma](second.md), §1. In fact the two factors multiplying $a'_{kl}$ are $p^{g-1-k}F_{ik}$ and $p^{g-1-l}F_{lj}$, with one additional $p$ in the even case. The same assertions about the weighted rows apply to negative indices since they are still rows of the original matrix.

For an inner $j$ and any $k$ the formula is
$$
       F_{kj}=(-1)^{D-k}
          \sum_{m,n\ge0}(-p)^m p^n P_m P_n H(x_k+m,x_j+n).             \tag{3}
$$
Here $P_m$ are from the entire original parameter list. The logarithmic kernel of the preceding notes satisfies, on its support,
$$
  (p-1)q=D-k-j+m+n,\quad q\in\mathbf Z_{>0},\qquad
  v_p(H)\ge-v_p(q),\quad v_p(H)\ge-\min(v_p(2x_k+2m),v_p(2x_j+2n)).
$$
In either linear sum in (2) put $l=\max(0,-k)+m+n$ for its intermediate index $k$. The multiplier coming from $L$ has valuation at least $\max(0,-k)$. At $l\ge b+1$ one has
$$
                        (p-1)q\le c-2+l<(p-1)p^l
$$
by (1) at $b+1$ and then induction. Thus every such term disappears **after** multiplication. For $l\le b$, $v_p(q)\le b$. This proves all of the following rules.

1. Ignore indices below $-b$. For each remaining entry use $p^b F$ modulo $p^{b+1}$ from (3) with $l\le b$. Symmetry up to sign gives the entries with the inner index first. This is a rule for the products in (2), without any assertion about the discarded isolated entries. It suffices also for the two weighted central rows of the quadratic term, which have both indices inner.
2. Keep only the first $b+1$ superdiagonals of $L$. Multiply (2) by $p^b$ and require equality modulo $p^{b+1}$ with $p^b Z$. The quadratic term uses only the indicated leading digits of $a'$ and the integral weighted rows. Keep the same variables $a_{ki}$ on the two sides of the commutator. Extra exterior variables may be allowed when fewer pairs were deleted, by permitting them to be zero.
3. Only $P_m$ through $m=b$ are required, to precision $p^{b+1-m}$ for $m>0$. Formula (3) with rational binomials from the earlier log-kernel formula (4) therefore gives a finite linear system at fixed data. The triangular supports, leading residues, (2), and the second-digit equations are all linear. For the latter, independence of the chosen lift holds in the quotient by earlier columns or its transpose. One can reduce the congruences by unit pivots, dividing a remaining system and its modulus by $p$ when all coefficients are divisible by $p$. The earlier central reduction §5 gives the lifting argument for this elimination, unchanged with $b+1$ stages.

If these conditions force $Z=0$, every filtered self-adjoint commuting endomorphism with integral diagonal is integral. A surviving reduced solution gives only necessary conditions.

## 2. Laurent coefficients from individual pairs

For a pair $\nu,1-\nu$ and $h\ge1$ choose the integer $1\le n\le p^h$ with $n\equiv\nu\bmod p^h$. Its contribution to the series of (3) is
$$
             P^{(\nu)}(T)\equiv
               \prod_{j=1}^{n-1}\frac{1+jT}{1-jT}\pmod{p^h}.            \tag{4}
$$
In odd order the remaining half contributes the square root with constant term one of the pair at $\nu=1/2$. The full series is the product of these contributions.

Indeed (4) is exact for $\nu=n$ as a characteristic-zero formula. The product telescopes in
$$
 (1+T)P^{(\nu)}(T/(1+T))=(1+\nu T)(1+(1-\nu)T)P^{(\nu)}(T).
$$
The solution with constant term one is unique over $\mathbf Q_p$ since the quotient of two solutions would be translation invariant at infinity. Each coefficient is continuous in $\nu$, as comparison in degree $m+1$ determines coefficient $m>0$ by division by the fixed integer $-m$. Any full block of $p^h$ consecutive integers gives product one modulo $p^h$ by the permutation of residues under negation. Approximation by positive integers now proves (4) and integrality for every $\nu\in\mathbf Z_p$. Multiplication and the unique square root follow by the same functional equation and oddness of $p$.

In particular modulo $p$ a deleted pair contributes one. Even when it matters at higher precision, the contributions of all deleted pairs in (3) can be recorded by their single product in the truncated coefficient ring. At fixed $c,p$, the number of possible products is finite irrespective of how many such pairs are present.

## 3. Removing all higher Laurent digits

Assume
$$
                     v_p(D+2t)<t\qquad(t\ge1).                         \tag{5}
$$
This is a finite check, since $p^t>D+2t$ eventually and the inequality then persists. The condition leaves arbitrarily large orders. For example, fix a positive integer $m$ so large that $p^m>4m$. Choose a residue for $D$ modulo $p^m$ avoiding the first $m$ forbidden classes, which is possible since $\sum_{t=1}^m p^{-t}<1$. More precisely among $1\le D\le L$ the number excluded is at most $L/(p-1)+O(\log L)$, by counting at most $L/p^t+1$ for every relevant $t$ and using $p^t\le L+2t$. This proves the assertion independently of any particular residue class.

On the inner square put
$$
     F^\circ_{ij}=(-1)^{D-i} H(x_i,x_j),\qquad
     V_{ij}=[i\ge j]\,p^{i-j}P_{i-j}
$$
with entries above the diagonal of $V$ set to zero. The correction equations now require only $F^\circ$ and the parameter residues modulo $p$. This concerns the correction equations. The separate second-digit tests can use the retained parameter lifts modulo $p^2$.

Indeed if $m=i+t$ in (3) with $t\ge1$, the term has valuation at least $i+t-v_p(D+2t)>0$, and likewise if the column runs outside. All exterior terms in the linear sums of (2) also vanish modulo $p$ by this bound with $t=-k+m$ and the factor $p^{-k}$ supplied by $L$. On the inner square we get
$$
                 F=V F^\circ V^t+E,\qquad E\in p M_g(\mathbf Z_p).
$$
In (2) such an error disappears even in the quadratic term since $FC,CF$ are integral, by the weighted bounds of §1. Here we keep just the inner intermediate indices in that term as already justified. Multiply (2) on the left and right by $V^{-1},V^{-t}$, respectively. These matrices reduce to the identity. The resulting equation is (2) on the inner square with $F^\circ$ and
$$
                \widetilde L=V^t L V^{-t},\qquad
                \widetilde C=V^t C V .
$$
It has the same right side $Z$. For $W_{ij}=P_{j-i}$ on and above the diagonal, zero elsewhere, and $T_0=\operatorname{diag}(p^i)$, we have $V^t=T_0^{-1}WT_0$. Consequently, if $A$ denotes the low block of the original scaled numerator restricted to the retained interval, then
$$
 p T_0\widetilde L T_0^{-1}=W A W^{-1},\qquad
 p^{1-D} T_0\widetilde C T_0=W (p^{1-D} T_0 C T_0) W^t .
$$
Both unscaled matrices on the right are integral. Their leading residues are determined by $N$ and $\bar W$, while the diagonal of $\widetilde L$ still reduces to $\tau$. In the second-digit test $\overline{\widetilde L+\widetilde C F^\circ}=D_1$, since conjugation by $V^t$ is trivial modulo $p$ on integral matrices and $E$ is divisible by $p$. Thus one can use the transformed variables with the prescribed leading residues and free higher digits as in §1. Formula (4) shows why no unknown Laurent lifts remain, even with arbitrary deletions.
