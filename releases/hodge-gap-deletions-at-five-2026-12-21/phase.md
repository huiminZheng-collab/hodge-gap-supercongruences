# Nonordinary case at five

Write $\mathcal A=xO_2+yO_3+zO_4$ with $x,y,z\ge0$, $w=y+z\ge1$, $d=x+2w\ge5$. Use the stable polarized extreme summand, pairing and opposite flag of [the uncentered lemma](framework.md) at 5 and, in the two exceptions below, also at 11 with the same Hodge degrees. As elsewhere the argument is $+1$ and all lower parameters are one.

**Theorem 7.** If $x+w\equiv2\bmod4$, then $r=1$. The prime 11 is used only when
$$
              (x,w)=(0,2\cdot5^t)\quad\text{or}\quad(5^t,5^t),
                        \qquad t\ge1 .
$$
This treats the entire nonordinary case at five for these lists.

## 1. Extracting a common power

At five, $O_3,O_4$ both have residues $2,4$. The shifts where the constant term is nonzero are exactly $0,1$ and the digit-one constant is $3^{x+w}$. In the case in question the first two entries of row zero satisfy $H_{00}=0$, $H_{01}=-1$. Thus just one invertible leading square of size $2\le k\le\lfloor(d-1)/2\rfloor$ contradicts $r\ge2$.

For $q=5,11$ write
$$
 D_{m,q}(T)=\prod_{\alpha\in O_m}\prod_{j=1}^{[\alpha-1]_q}(1+T/j).
$$
The low matrix is the coefficient matrix of the sum over all shifts of the product of the orbit polynomials and the input monomial at $T+b$, followed by multiplication by $(1-T^{q-1})^{-d/2}$. This last multiplication is lower unitriangular, so leaves each leading determinant unchanged. It contributes nothing to any entries of the sizes at most $q-1$ used for direct tests.

Put $P=5^{\min(v_5(x),v_5(w))}$, $X=x/P$, $W=w/P$, using $v_5(0)=+\infty$. Let $D=D_{2,5}^X D_{4,5}^W$. Before the output factor the product for the given list is $D^P$. On $T^j f(T^P)$ for $0\le j<P$ it acts by
$$
             \sum_{b\in\mathbf F_5}(T+b)^j (Df)(T^P+b).
$$
Group the first $kP$ input and output degrees by residue modulo $P$. The block in column $j$ has output residues at most $j$, and its diagonal block is the same translated-product matrix of size $k$ for $X,W$. Thus the determinant is the $P$-th power of the smaller determinant. If $2k<X+2W$ the lifted square is in the allowed range. This algebraic reduction requires no comparison for the shorter list.

## 2. Two small tables

At five take $k\le4$. For an individual translated orbit polynomial with unit constant, the twentieth power is 1 modulo $T^4$ by Frobenius. When the constant vanishes, any exponent at least four kills the shift to this precision. Use exact exponents $0,\ldots,3$ and representatives $4,\ldots,23$ for all larger exponents. Retain $X=0,\ldots,23$, $W=1,\ldots,23$ with $X+W\equiv2\bmod4$ and at least one of $X,W$ prime to 5. Test $2k<X+2W$ on the representatives, so its validity persists when an exponent increases. Among the 133 pairs the first successful sizes $2,3,4$ occur 108, 22 and 1 times respectively. Only $(0,2),(1,1)$ remain. Both exponents in each pair are small and exact. The original order condition gives $P\ge5$.

At eleven use sizes through six, available since the smallest lifted order is 15. For $H$ the reduced low matrix, each invertible leading square of size $k$ must satisfy
$$
 H_{10}=0,\quad H_{00}=0\ \Longrightarrow\ H_{01}=0,\qquad
 \#\{H_{i1}/H_{i0}:0\le i<k,\ H_{i0}\ne0\}\le1 .
$$
This is the uncentered lemma. The powers $P$ modulo 110 run over $\{5,15,25,45,75\}$. An exponent at least six kills nonunit shifts and has period 110 on units. Keep all exponents $0,\ldots,5$ separately and use $6,\ldots,115$ for larger exponents. In particular the exponent 5 and the representative 115 are distinct.

For $P=5$ check every split directly. For $P\ge25$ write $h=P\bmod110$. The half multiplicity is either zero or the large representative of $h$. Enumerate $y,z$ among the 116 representatives with $y+z\equiv Wh\bmod110$ and at least one of them large. There are 610 possibilities in each family and no survivors. Equivalently, set $P=h+330$ for the combinatorial enumeration and take all splits, reducing back to representatives. For any indicated pair of representatives, its sum is at most 230, so the excess needed to reach $W(h+330)$ can be added to a large coordinate in complete periods. Including the exact first power yields respectively 611 and 616 distinct test triples. Both sets are empty after testing. This finishes the proof.

**Computations.** [check_phase.py](check_phase.py) evaluates each translate and uses elimination. [audit_phase.py](audit_phase.py) takes whole products modulo $(T^q-T)^n$ with $n=4,6$ respectively. This reduction preserves all translated jets below $n$. For a product remainder $R$ the coefficient at row $i$ and column $j$ is
$$
          -\sum_{\ell\ge1}\binom{i+\ell(q-1)}i
             [T^{i+\ell(q-1)-j}]R
$$
by finite field power sums. The second calculation also exchanges the two equal residue lists at five. See [the direct transcript](check_phase.txt) and [the independent transcript](audit_phase.txt). $\square$
