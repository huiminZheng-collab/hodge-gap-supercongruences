# A mixed-modulus to digit reduction at the single-orbit boundary

Assume the [local comparison at five](../framework.md) and the complete orbit hypotheses of [the simultaneous odd-step test](ODD-STEPS.md). Write
$$
 \mathcal A=xO_2+yO_3+zO_4+kO_m,\qquad 5\nmid m,\quad m>5,\quad k>0,
 \quad a=k a_m,\quad w=y+z,\quad N=x+w.
$$

**Theorem.** If $r\ge2$, then $a\le15$. No auxiliary prime besides five is used. This is a necessary upper bound, with no assertion of sharpness.

## 1. Three simultaneous rows give the first ten digits

The [single-orbit theorem](ODD-STEPS.md) leaves eight cases at $a=16$ and none above. Here $b=a$. In each case, take the 80 systems covering all $2^{14}$ possible indicator words on the first 16 degrees. Retain the systems passing [the column-lattice test](AUDIT.md) on the specified core. For each of the eight cases **every** retained system contains the three rows $L,t_3,t_5$ with losses at most four, as checked in [the driver](bridge.py). There are three passing systems for each case except $m=164$, where there are two. For one true projector a single word must work, so the very same $x,y,z$ must solve
$$
 A\begin{pmatrix}x\\y\\z\end{pmatrix}\equiv
 -k\begin{pmatrix}L(m)\\t_3(m)\\t_5(m)\end{pmatrix}\pmod {5^{12}},
 \qquad
 A=\begin{pmatrix}L(2)&L(3)&L(4)\\t_3(2)&t_3(3)&t_3(4)\\t_5(2)&t_5(3)&t_5(4)\end{pmatrix}.
$$
The determinant of $A$ has valuation two. Multiplication by the adjugate followed by division by 25 determines all three exponents modulo $5^{10}$. The computation forms each integer numerator, checks divisibility by 25 and inverts only the remaining unit. Keeping the least nonnegative residues $X,W$ of $x,w$ gives the following table. The last two columns are used below.

| $m$ | $k$ | $X$ | $W$ | exceptional phase | size in that phase |
|---:|---:|---:|---:|---:|---:|
| 23 | 4 | 1,561,059 | 6,058,205 | 2 | 66 |
| 84 | 4 | 2,318,184 | 1,599,201 | 2 | 66 |
| 88 | 2 | 1,188,659 | 5,136,634 | 2 | 66 |
| 132 | 2 | 8,418,359 | 126,984 | 2 | 316 |
| 164 | 1 | 8,870,219 | 3,523,439 | 2 | 26 |
| 176 | 1 | 4,339,159 | 181,634 | 2 | 66 |
| 258 | 1 | 9,512,384 | 2,676,307 | 0 | 66 |
| 294 | 1 | 9,550,684 | 9,058,082 | 0 | 66 |

In particular $w\ge W\ge126984$. This consequence uses nonnegativity. It ensures both a large enough flag and the disappearance of inactive shifts.

## 2. The large square

Use [the full normalized digit formula](../framework.md) modulo 5, now through degree at most 315. At $b\ge2$ both paired-orbit polynomials vanish at $b$, so the contribution has order at least $w$. At $b=0,1$, the three variable weights have unit constant, and $D_{5,3}=D_{5,4}$. The normalized matrix through size $l$ is given by
$$
  H_{ij}=[T^i]\big(f(T)T^j+g(T)(T+1)^j\big),\qquad
  (f,g)_b=(1-T^4)^{-d/2}D_{5,2}(T+b)^xD_{5,4}(T+b)^wD_{5,m}(T+b)^k
$$
where $(f,g)_0=f$ and $(f,g)_1=g$. The size is 17 for all phases $N\bmod4$ except the one in the table. At that phase use the size in the last column.

For each active shift the variable factors raised to 625 are their constants modulo $T^{625}$ by Frobenius. The constants are all 1 at zero and all 3 at one. The output unit depends only on $d\bmod625$ to these orders. Thus $X,W$ modulo 625 and the phase determine all entries being used. Evaluate the two shifts with $x'=X\bmod625$ and $w'=W\bmod625+625h$ where $0\le h<4$ is chosen so $x'+w'$ has the desired phase. These are representatives of active weights alone. The discarded shifts were estimated on the original list.

The [transcript](bridge.txt) gives the size, nonzero determinant modulo five, and a simultaneous nonzero row in the first two columns for each of the 32 squares. The driver constructs each shift from the four linear factors and uses integer binomials and elimination. For $m=132$ at phase two one gets $\det H_{316}=2$. In all cases $H_{00}=1$ and $H_{01}=0$, since digit one has 16 zero factors. The conflicting row is 16 except for $m=164$ at phase two where it is 21. Each has $H_{i0}H_{i1}\ne0$. This contradicts the constant-ratio condition of [the quotient lemma](../framework.md). It proves the bound. $\square$

The mixed system alone and the examination of small fixed leading squares make different demands. The same solution of the former was used to choose all the powers in the latter. The argument needs no compatibility between the motives of a true list and a shorter list.
