# A single entry excludes denominators in a family at three

Use the paired lattice $L$, the actual transfer $B$ at $+1$ and the assumptions of the earlier projection theorem. As there, write $a$ for the number of upper parameters with residue zero and $h=d-2a$. The omitted parameters come in pairs of residues $(0,1)$. We use the reduction to a central interval from §§1–4 of the previous projection proof and the coefficient bound of the logarithmic kernel.

**Theorem.** Suppose $p=3$ and
$$
                          h=2\cdot3^t+2,\qquad t\ge2.                     \tag{1}
$$
There is no restriction on $a$. Every filtered self-adjoint endomorphism commuting with $B$ and having integral diagonal is integral on $L$. In particular all actual stable subspaces with symmetric induced degrees have integral orthogonal projectors. The low square of the digit rows in this theorem has nullity one, so its invertibility cannot give the result.

Under the usual ordinary extreme-factor and comparison assumptions the sharp congruences for factors of dimension at least four follow from the projected lattice theorem. For a two-dimensional extreme factor one can use the earlier two-dimensional theorem since $3<d-1$. In fact the data in (1) are automatically ordinary. When $a>0$ only the constant digit contributes modulo three. When $a=0$ all residues equal $2$ and the digit sum is $1+(-1)^h$ modulo three.

## 1. A test using only selected entries

First let $p$ be any odd prime. Delete $s\le a$ complementary pairs of residues $(0,1)$ to leave an even order $c=d-2s\ge6$. Write
$$
        D=c-2,\qquad g=D/2,\qquad I=\{0,\ldots,g-1\}.
$$
The subscripts on the matrices below refer to the central interval. If an endomorphism as in the theorem has a denominator, the central reduction gives a full-row-rank matrix $U$ of size $g$ by $2g$ over $\mathbf F_p$, a nonzero alternating $g$-by-$g$ matrix $Z$, and
$$
               N=C_* U^t Z U,\qquad UN=0,                              \tag{2}
$$
with $N$ strictly upper triangular. Here $C_*$ is the invertible opposite-diagonal inverse form in the paired coordinates. The first $g$ columns of $U$ are the normalized digit coefficients on $1,z,\ldots,z^{g-1}$ for the retained residue data. A zero column $N_j$ implies $ZU_j=0$ by full row rank. This reduction requires no arithmetic realization of the shorter parameter list.

For clarity, in the unscaled low coordinates indexed by $-s,\ldots,g-1$, the central equation for $Z_{ij}$ is reduction modulo $p$ of the integral expression
$$
       \sum_{k\le i} L_{ki}F_{kj}-\sum_{k\le j}F_{ik}L_{kj}
                      -\sum_{k,l} F_{ik} C_{kl}F_{lj}.                  \tag{3}
$$
These are $L',F',C'$ of §4 of the central reduction. Write $\tau_j=L_{jj}\bmod p$. If $N_j=0$ for $j\in I$, then $L_{kj}\in p^{j-k}\mathbf Z_p$ for every $k<j$, including negative $k$. The same bound holds for negative $k$ without the zero-column assumption. Also $v_p(C_{kl})\ge D-1-k-l$. The correction is symmetric and has entries
$$
  F_{ik}=(-1)^{D-i}\sum_{m,b\ge0}(-p)^m p^b P_mP_b
             H(g-i+m,g-k+b),                                         \tag{4}
$$
where $P_0=1$ and all Laurent coefficients are integral. For positive integral $x,y$,
$$
 v_p(H(y,x))\ge-\min(v_p(x),v_p(y)),\qquad
                  H(y,x)=0\quad\text{unless } p-1\mid x+y.             \tag{5}
$$
Indeed $H$ is the mixed coefficient of $\log((Y(w)-Y(z))/(w-z))$ with $Y(w)=w-w^p$, so either logarithmic derivative gives the valuation bound. The support follows from homogeneity of the nonconstant term inside the logarithm.

Consider a low index $j$ with
$$
       v_p(g-j)=0,\qquad v_p(g-j+l)<l\quad(l\ge1).                     \tag{6}
$$
This finite test can stop as soon as $p^l>g-j+l$. From (4)–(5), for every $i$ in the extended interval,
$$
 \begin{split}
 F_{ij}&\equiv (-1)^{D-i} H(g-i,g-j)\pmod{p\mathbf Z_p},\\
 p^{j-k} F_{ik}&\in p\mathbf Z_p\qquad(k<j).
 \end{split}                                                          \tag{7}
$$
In the first line a term with $b>0$ has valuation at least $m+b-v_p(g-j+b)\ge1$ and one with $b=0$ has valuation at least $m$. In the second line use $l=j-k+b$ in (6). The quadratic term in (3) always vanishes modulo $p$ in even order: $v_p(F_{ik})\ge 1-g+k$ by (4)–(5) and $v_p(n)\le n-1$ for positive integers $n$. The two estimates of this form and the bound for $C_{kl}$ sum to one.

**Entry criterion.** If $N_i=N_j=0$ with $i,j\in I$ and $j$ satisfies (6), then
$$
        Z_{ij}=(\tau_i-\tau_j)(-1)^{D-i}H(g-i,g-j)\pmod p.             \tag{8}
$$
In particular this entry vanishes when $p-1\nmid D-i-j$. For the second sum of (3), (7) eliminates every off-diagonal term. In the first sum $F_{kj}$ is integral by (7) and each off-diagonal $L_{ki}$ is divisible by $p$. Only the diagonal terms remain. Thus (8) needs neither exterior coefficients nor unknown lifts of the Laurent series.

Another sufficient hypothesis on the two indices for (8), still with $N_i=N_j=0$, is
$$
          v_p(g-k+l)\le l\qquad(k=i,j,\ l\ge0).
$$
Indeed now both rows of $F$ are integral by (4)–(5), which handles all off-diagonal multipliers in (3). In $F_{ij}$ itself a term with $m+b>0$ has valuation at least $m+b-\min(m,b)>0$.

## 2. An exact low kernel for a larger family

Put $P=3^t$ and work in $\mathbf F_3$. More generally than (1), suppose $h=c=2P+2b$ with $1\le b$ and $2b<P$, and delete all $a$ pairs. Now $g=P+b-1$ and all retained residues equal $2$. Write $S f(X)=f(X+1)$, $Y=X^3-X$. The kernel of the low square, in polynomial coordinates of degree $<g$, is precisely
$$
           (X+1)^{P-2b}\,\mathbf F_3[Y]_{<b}.                           \tag{9}
$$
Equivalently the missing pivot columns in the low square, in increasing degree order, are $P-2b+3l$ for $0\le l<b$. The full low square before deletion has the same nullity by the initial triangular block and the shift identity in the central reduction.

To prove (9), for $f$ of degree $<g$ put $R=(X+1)^{2b}f$. The digit polynomial is $(1+X)^{2P+2b}$. The common prefactor for the translation sum is $(1-X^2)^{-P-b}\equiv(1-X^2)^{-b}\bmod X^g$. Since $(X+j+1)^{2P}=(X^P+j+1)^2$, the output on $f$ is
$$
    (1-X^2)^{-b}\big((1+S)R+X^P(S-1)R\big)\pmod{X^g}.                  \tag{10}
$$
Indeed the digit $j=-1$ contributes only from degree $2P$, and the other two digits give the indicated operators. The inverse of $1+S$ is $(1-S+S^2)/2$ since $S^3=1$. It preserves degree. Vanishing in (10) therefore requires
$$
                 (1+S)R=X^P w(X),\qquad \deg w\le3b-2.
$$
Now $(S-1)(1+S)^{-1}=S-S^2$, so the remaining condition in (10) is
$$
                      w(X)+w(X+1)+w(X-1)\equiv0\pmod{X^{b-1}}.
$$
The requirement that $R$ be divisible by $(X+1)^{2b}$ becomes
$$
                       w(X+1)-w(X-1)\equiv0\pmod{X^{2b}}
$$
by evaluating $2R=(1-S+S^2)(X^P w)$ at $X-1$. All these conditions are reversible.

Write $w=A(Y)+XB(Y)+X^2 C(Y)$ by division using $X^3=Y+X$. The bounds are $\deg A,\deg B\le b-1$, $\deg C\le b-2$. The translation sum above is $-C(Y)$, so $C=0$ as $Y$ has order one. Then the difference is $-B(Y)$, giving $B=0$. Conversely $w=A(Y)$ gives $R=(X^P+1)A(Y)/2$. This proves (9), and the degrees of the indicated basis elements are exactly the lost pivots.

## 3. A forced entry in the case $b=1$

Now $g=P$. Suppose (2) holds with $Z\ne0$. Since the kernel in (9) has no nonzero polynomial of degree below $P-2$, strict triangularity and $UN=0$ give
$$
                          N_j=0\qquad(0\le j\le P-2).
$$
Thus $Z$ annihilates the $P-2$ dimensional span of $U_0,\ldots,U_{P-3}$. We describe its two annihilating covectors. For a low vector $v=\sum_{j=0}^{P-1}v_j X^j$ put
$$
 A(v)=v_{P-1}+v_0,\qquad
 B(v)=\sum_{\substack{j<P\\j\ {\rm odd}}}v_j+v_1 .
$$
These are linearly independent and kill the indicated columns. Indeed put $w=(1-X^2)v\bmod X^P$ with degree below $P$. For $v=Uf$ with $\deg f\le P-3$, (10) gives $(1+S)R=w$ exactly by the degree bound. Hence $(1-S+S^2)w/2$ has a double zero at $-1$. Its value and derivative there are exactly $A(v)$ and $B(v)$, as follows by substituting
$$
                 w=(1-X^2)v+v_{P-2}X^P+v_{P-1}X^{P+1}
$$
and using $P=0$ in the field.

It follows that $Z$ is a nonzero multiple of $A^tB-B^t A$. In particular $Z_{0j}\ne0$ for every odd $j$ with $3\le j\le P-2$. Choose
$$
                        j=2P/3-1,\qquad g-j=P/3+1 .
$$
This index is in the indicated range for $t\ge2$. It satisfies (6): if $l+1<P/3$, then $v_3(P/3+1+l)=v_3(1+l)<l$. Otherwise $l\ge2$ and $P/3+1+l\le2(l+1)<3^l$. Since $D=2P$ and $j$ is odd, (8) gives $Z_{0j}=0$. This contradiction proves the theorem.

## 4. Reproducibility

Run `python -B check_single_entry.py` with Python 3.10 or later. The [script](check_single_entry.py) translates the digit polynomial at each of the three residues, including the full prefactor. It computes the lost column pivots by forward elimination. A column is represented by two disjoint sets of bit positions for the entries one and two, so exchanging the sets gives its negative. The test separately multiplies each predicted kernel polynomial by the original matrix. At $b=1$ and $P\ge9$ it also checks the annihilators and the forced entry of §3. In the two linear sums of (3) at $(0,j)$, it checks all distance and Laurent-index combinations with total $l$ up to the first $2\cdot3^l>2P+l$. For later terms the denominator bound $v_3(q)$ with $2q\le 2P+l$ is already smaller than $l$. The [output](check_single_entry.txt) covers 31 choices of $(P,b)$ up to $P=729$, 311 kernel vectors, 20 additional matrices with outer pairs, and 194 term estimates. The proof does not depend on the calculation.
