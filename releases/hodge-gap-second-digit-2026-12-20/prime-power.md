# Rigidity in the four nonordinary exceptions

Use the realization, pairing and degree flag at $+1$ of *Orthogonal projection and overlapping reductions at one*, referred to here as the projection notes. We use the actual quotient transfer $B$.

**Theorem.** For the four pairs
$$
 (p,d)=(3,9),\ (3,27),\ (5,25),\ (7,49)
$$
with all upper parameters equal to $1/2$, every filtered self-adjoint endomorphism over $\mathbf Q_p$ commuting with $B$ is scalar. In particular there is no proper nonzero stable subspace with symmetric induced degrees. Such a subspace would give a nontrivial filtered self-adjoint projector commuting with $B$ by the opposite-index pairing argument of the projection notes.

These cases exhaust the exceptions in the finite central theorem of those notes for complete primitive rational orbits. Indeed each exception requires all residues to equal $1/2$. An orbit of denominator $m>p$ contains $p/m$, of residue zero. For $m<p$ it contains $1/m$, forcing $m=2$. The case $m=p$ is excluded. All four cases are nonordinary. This result removes exclusions from the projection theorem without invoking any unit root.

## 1. A system using all input columns

Here $d=p^k$, $g=(d-1)/2$ and $D=d-2=2g-1$. Use indices $0$ through $D$ in the exactly paired basis $b_j$ of the projection notes. The inverse pairing $C_*$ is the reversal of all coordinates. If a nonscalar endomorphism exists, subtract its $(0,0)$ entry times the identity. Scale the difference by a power of $p$ to obtain an integral upper triangular matrix $X$ with
$$
 X_{00}=0,\qquad X_{ij}=X_{D-j,D-i},\qquad X_{ii}=p\tau_i.
$$
The coordinates $Y$ consisting of the strict upper entries and the labels $\tau_i$ are integral and at least one is a unit. This follows by normalizing the minimum valuation among the strict upper entries and the diagonal entries divided by $p$. Keep only $i\le j$ with $i+j\le D$ and omit $(0,0)$, giving $g(g+1)-1$ independent coordinates. Allow $X\bmod p$ to vanish if some $\tau_i$ is a unit.

Take $2\le t\le k+1$. For $i<g$ and **all** $0\le j\le D$ compute
$$
 V_{ij}=[x^i]\sum_{b=0}^{p-1} W_b(x)^d b_j(x+b)\pmod{p^t},
 \qquad
 W_b(x)\equiv(1-x^{p-1})^{-1/2}
       \prod_{a=1}^{(p-1)/2}(1+(x+b)/a)\pmod p.
$$
Any lifts of these single-half series suffice. The displayed reduction follows from the digit translation formula for a half parameter, or from the reduction of the initial prefactor and the Pochhammer ratios. The actual weight is the $d$-th power of the single-half weight by the product formula for the digit ratios. Raising congruent integral series to $p^k$-th powers gives agreement modulo $p^{k+1}$ by the binomial theorem. The high vectors $b_j$ are computed by halving the coefficients below degree $g$ in $c_j$, where
$$
 c_{-1}=0,\qquad c_j=(-z)^j-\binom d{j+1}2^{-j-1}-(1+z)c_{j-1}.
$$
Multiplication of the polynomial pairing kernel by $1+z+y$ gives this recurrence for $c_j=[y^{D-j}]C(z,y)$. For $j<g$ simply use $b_j=z^j$.

The digit output agrees with the quotient in the low coordinates modulo $p^g$ before row normalization. Its coefficient of degree $r$ belongs to $p^r\mathbf Z_p$. For $r=2g+n$ with $n\ge0$, polynomial division loses at most $\sum_{a=0}^n v_p(d+2a)\le v_p((d+2n)!)\le g+n$ digits by the division estimate of the descent notes and Legendre's formula. Thus the tail contributes in $p^g$. To bound the high coordinates use the row factorization of the projection notes,
$$
     B=\operatorname{diag}(p^i)
       \begin{pmatrix}I&0\\JF&pI\end{pmatrix}M_0 ,
$$
where $J$ reverses $g$ coordinates, $M_0$ is integral and $F$ is the scaled correction. Since $p^{g-1-a}F_{a,:}$ is integral for $a<g$ by the high-row estimate, the row of index $D-a$ belongs to $p^g$ in paired coordinates. Expanding these high vectors as integral polynomials now contributes only in $p^g$. This argument needs no integrality of the inverse change of basis. In particular $B_{ij}\equiv p^i V_{ij}\bmod p^{\min(i+t,g)}$ for $i<g$. The low rows of $BX=XB$ therefore require
$$
 \sum_{a=0}^j V_{ia}X_{aj}
 -\sum_{a=i}^{g-1}p^{a-i} X_{ia}V_{aj}
 \equiv0\pmod{p^{\min(t,g-i)}}.                                    \tag{A}
$$
The same variables occur on both sides, including the high input columns.

## 2. The paired equations

Put $U=V\bmod p$ and let $F$ denote the scaled correction of the projection notes. For $0\le i,j<g$ use
$$
 (L_1)_{ij}=p^{j-i-1}X_{ij},\qquad
 (C_1)_{ij}=p^{D-i-j-1}X_{i,D-j},\qquad
 Z_*=L_1^tF-FL_1-FC_1F .
$$
The block multiplication in §1 of the common reductions argument (`overlap.md`, equations (1) and (2) in the projection notes) gives $Z_*$ integral and $X\equiv C_* U^t Z_* U\bmod p$. It only uses commutation, self-adjointness, triangularity and divisibility of the diagonal by $p$. It applies also when all entries of $X$ belong to $p\mathbf Z_p$. Thus for any lift of $U$ we require
$$
                  pX-pC_* U^t Z_* U\equiv0\pmod{p^2}.               \tag{B}
$$

Here $pF$ is integral by the denominator formula for odd order in the logarithmic kernel note. For clarity, its required coefficients can be computed directly. Let $x=D/2-i$ and $q=(D-i-j)/(p-1)$. Set $A_{ij}=0$ if $q$ is not an integer, and otherwise set
$$
 A_{ij}=\frac{(-1)^{D-i+q}p}{q}
       \sum_{0\le u<x/(p-1)}(-1)^u\binom qu\binom{-x+pu-1}{q-1}.
$$
Then $pF\equiv A\bmod p^2$. Indeed this is the unshifted term in the logarithmic convolution (`log-kernel.md`, (3) and (4)), using symmetry of the kernel. At total shift $l$ the valuation before multiplication by $p$ is at least $l-v_p(q')$ for a contributing integer $q'$ with $(p-1)q'\le D+l$. For $l\ge3$ we have $D+l<(p-1)p^l$, first at $3$ in all cases and then by induction. At $l=1,2$ we have $v_p(q')\le2$, and the Laurent coefficients $P_1=-d/8$, $P_2=P_1^2/2$ add at least two to the bound. These coefficients follow by comparing the quadratic term in the Laurent equation and using $P(T)P(-T)=1$. Thus all positive shifts contribute in $p\mathbf Z_p$ before multiplication by $p$.

In $p(L_1^t F-FL_1)$ only the diagonal and the first two superdiagonals of $L_1$ matter. The remaining term is computed as
$$
 p(FC_1F)_{ij}
 = p\sum_{a,b<g}(p^{g-1-a}F_{ia})X_{a,D-b}(p^{g-1-b}F_{bj}).
$$
The parenthesized factors are integral by the high-row estimate of the projection notes, or by the explicit check on the last column of $A$ and skew symmetry. They vanish modulo $p$ for $a\le g-3$ or $b\le g-3$, respectively. Their reductions are determined by $A\bmod p^2$. This proves that the displayed data suffice for (B), including the case of a pole of $F$.

## 3. Exact elimination

The standalone script [prime_power.py](prime_power.py) forms (A) and (B) as homogeneous equations in $Y$ modulo $p^t$, multiplying each row by the power of $p$ compensating for its smaller precision. Pivot on any unit entry and eliminate its column from **every** unprocessed row, including those set aside for having no unit entries. When unit pivots run out, divide the remaining equations and their modulus by $p$. Repeat until the modulus is one. At each stage a pivot determines that variable in terms of later variables to the current precision. Hence a full set of distinct pivots forces $Y\equiv0\bmod p$ by reverse substitution. In fact any free residues can be lifted by assigning arbitrary lifts to free entries and solving pivot equations backwards.

Running `python -B prime_power.py` gives [the exact table](prime_power.txt).

| $p$ | $d$ | $t$ | Variables | New pivots at successive stages |
|---:|---:|---:|---:|---|
| 3 | 9 | 2 | 19 | 10, 9 |
| 3 | 27 | 4 | 181 | 125, 38, 9, 9 |
| 5 | 25 | 2 | 155 | 102, 53 |
| 7 | 49 | 3 | 599 | 413, 137, 49 |

In every row the pivot counts sum to the number of variables, contradicting the unit required in §1. This proves the theorem.
