# When the second digit of the low square is singular

Take $p=3$ and keep the notation of [the projection theorem](growing.md), with $P=27$ and $10\le b\le13$. Thus $h=2P+2b$ is one of $74,76,78,80$. Allow arbitrary additional pairs of residues $(0,1)$. The retained residues are all halves.

**Theorem.** For these data every filtered self-adjoint commuting endomorphism integral on the graded pieces is integral on the self-dual lattice. In particular all actual stable factors with symmetric induced degrees have integral orthogonal projection. These ordinary data give all the predicted layers and multipliers under the local geometric hypotheses of the introduction, using the same dimension split as in the growing-kernel theorem.

By the [interpolation formula](bockstein.md) and the [nullity recurrence](nullity.md), the Bockstein of the retained low square has nullity $1,2,3,3$, respectively. Here $2b<P$ in all four cases. In particular at order 74 with actual halves a nonzero low kernel vector lifts into the kernel modulo nine. Indeed zero image in the cokernel means that a suitable multiple of three times a lower-space vector cancels the output modulo nine. This disproves universal injectivity of that Bockstein. It leaves the pairing and the rest of commutation to be checked.

## 1. The paired second-digit system

The following is a reproducible finite proof. Take $c=h$, $g=(c-2)/2$, $D=2g$, and number the $2g$ columns of $U$ consecutively from zero. Position $a$ has degree $a$ if $a<g$ and $a+1$ otherwise. Opposite positions add to $2g-1$. For the low digit matrix use the powers of $x+a$ times the successive digit weights, as in [the full-row lemma](second.md). Use actual halves to compute the retained parameters, which is valid modulo nine by pairing. For the high basis columns multiply by the coefficients from the divided differences of the introduction. More precisely the column of degree $j$ has coefficient at $z^r$, $0\le r\le j$, equal to
$$
             -\sum_{k=r}^{j+1} Q_{D-j+k+1}(-1)^k\binom{k}r ,
$$
with an extra factor $1/2$ for $r<g$, where $Q_l=[z^l]Q(z)$. This follows by division by $z+y+1$ in descending powers of $y$. The first divided difference cancels the terms of degree $j+1$.

Reduce rows from left to right so $A=BU$ has pivot positions $a_i$ with identity columns. Write $B_i$ for row $i$ of $B$. The central unknown $Z=B^t Z' B$ is alternating, with free upper entries precisely the pairs $i<j$ such that $a_i+a_j\ge2g$. This is the support condition from strict triangularity in the previous central proof. In particular $N=C_* A^t Z' A$. Let $f_i=C_* A_i^t$ for row $A_i$. This vector has leading position $2g-1-a_i$. On supported pairs form
$$
          K_{ij}= B_i U^+\hat f_j/3\bmod3
                                 \qquad(a_j\ge g).
$$
Here $f_j$ lies in the low space. Since $B_i$ annihilates the columns at positions below $a_i$, the indicated value is independent of the flag-respecting lift. Use symmetry $K_{ji}=K_{ij}$ to supply the other orientation when $a_j<g$. In this section $K$ denotes the partial pairing of the second-digit lemma, not the matrix $K_b$ of the nullity recurrence.

For every pivot column $a_k$, pair its equation with row $B_i$ for $i\ge k$. In even order $D_1$ is just the upper bidiagonal of the diagonal variables $\tau$ and the adjacent entries of $N$. The equations are
$$
      B_i D_1 U_{a_k}-[i=k]\tau_{\min(a_k,2g-1-a_k)}
                     -\sum_j K_{ij}Z'_{jk}=0.                         \tag{1}
$$
Indeed $B_i$ kills earlier columns. The factor $Z U_{a_k}=B^t Z' e_k$ uses only $j$ with $a_j+a_k\ge2g$, so the required $K_{ij}$ are defined. When $a_k$ is high, use the transposed formula (6) of the full-row lemma, expressing the pairing through $f_i$ instead. When both orientations are low lifts the script checks agreement. Thus (1) follows even after arbitrary deletions. Only pivot columns are needed as necessary conditions.

## 2. The remaining correction equations

Use the [arbitrary-order cutoff](cutoff.md) with precision parameter three, so the modulus after multiplying by 27 is 81. For $c=74,76,80$ condition (5) there holds. For $c=78$ it fails only at $t=1$, with $v_3(D+2)=1$. It suffices in each case to check $t=1,2,3,4$ by the size bound.

In the exceptional case the same conjugation works with one extra variable. In the inner square, the only possible contribution from an exterior Laurent index in (3) of the cutoff note requires $i=0,m=1$ or its transpose. Here $P_1\equiv-78/8\equiv0\bmod3$ by (4) there or the earlier Laurent formula, so this contribution also vanishes. In the first linear term of the correction equation an exterior $k<0$ contributes valuation at least
$$
                    i-k+m+l-v_3(D+2(-k+m))
$$
for target row $i$ and shifts $m,l$. A nonpositive bound requires $k=-1$, $i=m=l=0$. Hence in the upper triangle $i<j$ add a free scalar times $3 F^\circ_{-1,j}$ at $i=0$. The lower triangle is fixed by alternation. This extra term is integral and the conjugation by matrices reducing to the identity does not change its residue.

For all four sizes the integral-index formula for $H$ gives
$$
 F^\circ_{ij}\equiv
       -(-1)^g\binom{x+y}{x}\big/\big((x+y)/2\big)\pmod{3\mathbf Z_3},
 \qquad x=g-i,\quad y=g-j
$$
when $x+y$ is even, with zero for odd sums. This also covers the extra row at 78. Compute $27F^\circ\bmod81$. The upper triangular matrix $W$ of the cutoff note is obtained modulo three from $((1+T)/(1-T))^{c/2}$, and its inverse from substitution of $-T$. Only coefficients through degree three are needed. Indeed on the fourth superdiagonal only a strictly upper entry of $N$ can contribute, leaving total distance at most three in the two triangular factors.

Substitute a basis of the solutions of (1) into the correction equations. For $k\le i$ put
$$
 \widetilde L_{ki}=3^{\max(0,i-k-1)}(u_{ki}+3y_{ki})
$$
where $u_{ii}=\tau_i$ and $u_{ki}$ for $k<i$ is the indicated entry of $W N_{\rm low} W^{-1}$ modulo three, with $N_{\rm low}$ the low square of $N$. These expressions can be lifted linearly in the basis coefficients. The $y_{ki}$ are independent and needed only through the third superdiagonal. Any choice of lift of the prescribed residue can be absorbed by these variables where it matters. The quadratic term is zero on reduction in even order. Use unit elimination and successive division as in the cutoff note.

| $c$ | Free entries of $Z'$ | Dimension after (1) | Dimension on $Z'$ | Final dimension on $(Z',\tau)$ | Final dimension on $Z'$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 74 | 145 | 15 | 13 | 2 | 0 |
| 76 | 176 | 18 | 16 | 2 | 0 |
| 78 | 210 | 33 | 31 | 2 | 0 |
| 80 | 247 | 37 | 35 | 2 | 0 |

Thus every case contradicts $Z\ne0$. Run [the script](case74.py) with Python 3.10 or later for [the table](case74.txt). In its output “Z rank” is the dimension of the projected solution space.

An explicit witness at 74 is the polynomial $f$ whose coefficients in increasing order are
$$
 (5,2,7,5,7,2,0,1,2,3,3,1,4,6,0,5,3,2,0,3,4,4,1,1,4,7,6,6,6,4,1,1).
$$
Its constant coefficient is a unit. Direct expansion, included in the script, gives
$$
          (1+X)^{74} f(X)+(5+X)^{74} f(X+1)\equiv0\bmod(9,X^{36}).
$$
Indeed $5$ represents $1/2$ modulo nine, and the remaining digit has a factor $(X+3/2)^{74}$ which vanishes at this precision. Multiplication by the common unit does not change the zero condition.

A [second implementation](independent74.py) uses actual halves, the raw Laurent convolution and six free entries on the three exterior rows before any change of basis. It also computes the paired second-digit condition with direct high-column lifts. The [independent output](independent74.txt) confirms both dimensions after (1) and the final zero projection in all four retained examples. The extension to the full parameter families uses the preceding proof.
