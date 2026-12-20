# Odd retained order with a two-dimensional first kernel

Take the setting of [the one-dimensional case](odd-line.md) at three. All coefficient vectors in the argument are over $\mathbf F_3$ unless a lift is specified.

**Theorem.** For odd retained order $h>9$ with first nullity two, the filtered self-adjoint commutant with integral graded action preserves the lattice. This allows every number of deleted pairs. For $h=9$ with at least one deletion the same assertion already follows from center.md of the projection notes. The case $h=9$ without deletions is excluded.

## 1. A codimension-four flag

Put $h=2e+1$. By the recursion and [reflection](odd-lift.md), a sequence of reflections takes $h$ to $h_0=2P+3$ for a power $P\ge3$ of three, with no reflection needed if $h=h_0$. In fact the terminal interval $2P<h_0\le3P$ has nullity $(h_0+1)/2-P$. At each step the change in $e$ is even. Thus $e$ is even and $3\mid h$. In the first digit the kernel degrees are $e-4,e-1$.

Write $U_j$ for the low rows of the digit column in the paired basis, $H$ for the image of the low square, $W=H^\perp$. Let $C$ be the annihilator of just the first $e-4$ columns. These columns are independent by the kernel degrees. Both annihilators split into even and odd row parities by use of the shifted inputs $X^j$ with $X=z+1$. In this note a coordinate at **distance** $l$ means row $i=e-1-l$. Odd rows therefore have even distances. We need four facts.

1. The space $W$ has an odd generator $w_1$ nonzero at distance zero and an even generator $w_0$ nonzero at distance one. Under $f(w)=C_*U^t w$ these give kernel polynomials of degrees $e-1$ and $e-4$, respectively. The paired Bockstein is nondegenerate on $W$.
2. An even vector of $C$ vanishing at distances one and three is zero.
3. An odd vector of $C$ supported on the support of $w_1$ is a multiple of $w_1$.
4. The support of $w_0$ lies at distances $1\bmod 3$.

For the first three assertions it suffices to work at $h_0$. Indeed restriction to the last $e'$ rows for one reflection from size $e$ to $e'$ identifies both annihilators with their smaller versions. Apply the initial splitting and the prefix assertion of [the lift theorem](lift.md) at the full size and with the final four columns removed. The sign from padding is positive since the shift is even. These restrictions preserve distances, hence also parity. The map on $W$ transports the kernel degrees with the prescribed shift and preserves the paired Bockstein by [the pairing theorem](odd-lift.md).

At $h_0$ use $e=P+1$ and put
$$
          B_i(v)=[Y^i]\,(1-x^2)^{h_0/2}v(x)\big|_{x=-J},\quad
          0\le i\le P,\quad J=\sum_{r=1,3,9,\ldots}Y^r .
$$
Write $B=\sum_{i=0}^P B_i Y^i$. By [the terminal formulas](odd-bockstein.md) with $b=2$ we may take
$$
   w_1=B_1+2\sum_{1\le r<P} B_{P+1-r},\qquad
   w_0=B_2+2\sum_{3\le r<P} B_{P+2-r},
$$
with sums over powers of three. These are $\lambda_0,\lambda_1$ in that order. Their kernel degrees follow from (4) there, and (5) gives off-diagonal entries $2,2$ before inserting the column signs, with zero diagonal. Thus the paired form is nonsingular. At $P=3$ the two vectors are supported only at distances zero and one respectively by direct substitution, and $C$ is the whole four-dimensional space. This proves the first three assertions at that endpoint.

Suppose $P\ge9$. Besides $W$, the space $C$ contains
$$
                      B_P,\qquad T=[Y^{2P}]J^2 B .
$$
Indeed for these early columns the degree of $X^{h_0}F$ is at most $3P-1$. In its decomposition $C_0+XD_0+X^2E_0$ over $\mathbf F_3[Y]$ all three coefficients have degree at most $P-1$. Thus $B=-E_0$ gives $B_P=0$ there, and $C_0-JD_0+J^2E_0=0\bmod Y^{h_0}$ gives the other assertion since $[Y^{2P}]JD_0=0$.

Here are the values of the four covectors on the indicated distances, computed by substituting $x^{P-l}$ for $v$ at distance $l$.
$$
\begin{array}{c|cc}
      & 0&4\\ \hline
 w_1  &1&0\\
 B_P  &2&2
\end{array}
\qquad
\begin{array}{c|cc}
      & 1&3\\ \hline
 w_0  &2&0\\
 T    &2&2
\end{array}
$$
Indeed through relative degree four the substituted series is
$(-Y)^{P-l}(1+Y^2)^{P-l}$, since $3\mid h_0$ and the next term in $J$ has degree nine. For $T$ only the coefficients of $J^2$ at $P+1,P+3$ enter in this table. This gives two independent vectors of each parity and proves assertions 1–3.

To prove assertion 4 back at the original $h$, write $e=3u+1$. The order $h/3=2u+1$ has nullity one. Indeed divide the reflection sequence by three and end at $2(P/3)+1$, including order three if $P=3$. In the normalized column of $X^j$, the rows $3i+2$ vanish unless $j=3k+2$, in which case they give precisely the normalized column $k$ at order $h/3$. This follows by cubing the two translates and the common unit, then extracting exponents $2\bmod3$ from the residual power of degree at most two. There are $u$ such rows and $u$ such columns. Extending the one-dimensional annihilator by zeros therefore gives a vector of $W$. By [the last-coordinate lemma](odd-line.md) it is nonzero at row $3(u-1)+2=e-2$ and is even. This proves assertion 4.

## 2. Vanishing of the extra last row

Suppose a denominator exists and use the central reduction and second.md as in [the one-dimensional case](odd-line.md), with retained $h>9$. Thus $e\ge6$. For $j<e$ the image of $ZU_j$ under $f$ is $N_j$ of degree $<j$. It is zero or a multiple of $f(w_0)$. Hence $ZH\subset\langle w_0\rangle$ and $ZU_j=0$ for $j\le e-4$. Since $Z$ is symmetric, it has the form
$$
          Z=w_0\lambda^t+\lambda w_0^t+c w_1 w_1^t .
$$
Indeed its restriction to $\ker w_0^t$ has $H$ in the radical, and $H$ has codimension one there. The first two high columns $U_e,U_{e+1}$ pair to zero with $w_0$ by the degree of $f(w_0)$, whereas $w_1^tU_e\ne0$. Consequently
$$
       a=N_{e-1,e}=c(w_1^t U_e)^2,\qquad
       b'=N_{e-1,e+1}=c(w_1^t U_e)(w_1^t U_{e+1}).
$$

By second.md (2) write
$$
         D_1=D+B'+\mathbf e_{e-1}(a v^t+b' q^t),\qquad
         v^t=\overline{F'_{e-1,:}},\qquad
         q^t=\overline{3 F'_{e-2,:}},
$$
where $D$ is diagonal, $\mathbf e_{e-1}$ the last unit vector and $F'$ the signed correction. The only possible entry of the low superdiagonal $B'$ is in row $e-4$, at distance three. Both $w_1$ and $w_0$ vanish there by parity and assertion 4 respectively.

On **even** rows the vector $q$ is zero. Its only possibly surviving terms use unshifted arguments by second.md §1, and their sum is odd. On the same rows $v$ has at distances $1,3,5$ respectively a unit, zero and a unit. Indeed the possible extra shift by one gives an odd argument sum, and for the unshifted term log-kernel.md (4) gives up to a sign
$$
       H(1/2,l+1/2)=-2(-1)^k\binom{-1/2}k,\qquad k=(l+1)/2 .
$$
For $k=1,2,3$ the binomials are $-1/2,3/8,-5/16$. Here $H$ denotes the logarithmic kernel.

Applying second.md (3) on the first $e-4$ columns shows $D_1^t w_1\in C$ since $N_j=0$ there. Its even part is the even part of $a(w_1)_{e-1}v$. If $a\ne0$, subtract a multiple of $w_0$ from this even part to cancel distance one. The result vanishes at distances one and three but is nonzero at distance five by assertion 4. This contradicts assertion 2. Thus $a=c=b'=0$.

## 3. The high column and the diagonal test

Now $D_1^t w_1=D^t w_1$ lies in $C$. By assertion 3 it is $\tau_{e-1}w_1$, reading the last coordinate. Apply $w_1^t$ to second.md (3) on every low column. The left action and the earlier columns all pair to zero, so
$$
                   w_1^t\partial(f(ZU_j))=0\qquad(j<e).
$$
Since $ZU_j$ is a multiple of $w_0$, assertion 1 forces $ZU_j=0$ in every case. Thus $\lambda\in W$.

Use the high test second.md (5)–(6) with $w=w_1$ and $j=e$. It applies since $w_1$ annihilates all lower columns. By self-adjointness $\tau_e=\tau_{e-1}$, so the left side is zero. The right side is
$$
                        -(ZU_e)^t\partial(f(w_1)).
$$
Here $ZU_e=w_0(\lambda^t U_e)$, hence $\lambda^t U_e=0$ by assertion 1. This leaves $Z$ a scalar multiple of $w_0w_0^t$.

Finally take $i=e-2$ in the diagonal entry of center.md (7), allowing all exterior indices. For $k<i$ the entry $L'_{ki}$ has valuation at least $i-k$ since all low columns of $N$ are now zero, and the exterior entries also have zero numerator reduction. The correction $F'_{ki}$ has valuation at least $-1$ using the fixed argument $3/2$, since $v_3(3+2l)\le l+1$ for $l\ge0$. At $k=i-1$ it is integral, using the other argument $5/2$ with $v_3(5+2l)\le l$. These bounds follow directly by size for $l\ge2$ and inspection for $l=0,1$. The diagonal entry of $F'$ is zero. Thus the two linear sums vanish after reduction.

For the quadratic term distribute the powers $3^{e-1-k}$ and $3^{e-1-l}$ from $C'_{kl}$ to the two correction factors. Either scaled factor is zero modulo three for index below $e-2$ by the same $-1$ bound and for index $e-2$ by antisymmetry. The factor at index $e-1$ is integral by the argument $1/2$ and $v_3(1+2l)\le l$. At $k=l=e-1$ the remaining coefficient reduces to $N_{e-1,e}=0$. This gives $Z_{ii}=0$, contradicting $Z\ne0$ by assertion 1. The argument used $h>9$ only to make distance five available.
