# Principal parts and the second digit

Let $p$ be odd, let $d=2e+\epsilon$ with $\epsilon\in\{0,1\}$, and put $g=e+\epsilon-1$ and $h=(p-1)/2$. Write $\mathcal P_n=\mathbf Z_p[z]_{<n}$. All maps below use integral coefficients. They permit repeated parameters and repeated roots. We give the all-half calculation at three first.

## 1. All halves at three in even order

Suppose $p=3$, $d=2e$ and all the parameters are $1/2$. Define
$$
  A=(z-1/2)^e,\qquad B=(z+1/2)^e,\qquad L=(z+3/2)^e,\qquad W=A/(LB).
$$
Here $B$ denotes a polynomial. Write the lifted digit sum as
$$
 \mathcal Q f(x)=\phi_0(x)\sum_{b=0}^{p-1} w_b(x) f(x+b),\qquad
   w_b(x)=\prod_{v\in\alpha}\frac{(x+v)_b}{(x+1)_b} .
$$
Use any common unit prefactor lifting the prescribed reduction of the earlier digit calculation. Consider its first $g=e-1$ coefficients on $\mathcal P_g$ modulo nine.

**Proposition.** This square is equivalent by invertible row and column operations, after adjoining one unit, to the $e$-by-$e$ matrix
$$
        \left(\binom{i+j}i(1-2^{-i-j-1})\right)_{0\le i,j<e}
                                                   \pmod9 .           \tag{1}
$$
In particular the reductions have the same nullity and their Bockstein maps from kernel to cokernel have the same rank. The explicit transformations below may be used when further flags need to be tracked.

**Proof.** For each $f\in\mathcal P_g$ write
$$
         W f=P_0(z)/L(z)+P_1(z-1)/L(z-1),\qquad P_0,P_1\in\mathcal P_e .
$$
This is integral partial fraction decomposition because $B(z)=L(z-1)$ and $L,B$ are relatively prime modulo three. The sum $\mathscr R f=P_0+P_1$ belongs to $\mathcal P_g$ since $W f=O(z^{-2})$ at infinity. The digit products satisfy
$$
      w_b(x)=\frac{W(x+b)}{W(x)}
                  \prod_{k=1}^b\left(1-\frac{9}{4(x+k)^2}\right)^e .
$$
This follows by division of consecutive weights. Since $1\le k\le2$, the extra factor is $1$ modulo nine. In the sum of the translates of $W f$ only $P_0(x)/L(x)$ and $P_1(x)/L(x)$ can have nonunit denominators at zero. All regular terms vanish after multiplication by $L(x)$ modulo $(9,x^g)$, as $L(x)\equiv x^e+(3e/2)x^{e-1}\bmod9$. This proves
$$
          \mathcal Q f\equiv\phi_0 B/A\cdot\mathscr R f\bmod(9,x^g).     \tag{2}
$$
The common prefactor on the right is a unit, congruent to $(-1)^e$ modulo three.

For the integral equivalence consider the space $\mathcal V=\mathcal P_{2e-1}$ of possible numerators over $LB$. For each such numerator its partial fractions have the same form as above, with $P_0+P_1\in\mathcal P_g$. The following map is an isomorphism of free lattices:
$$
           \mathcal V\longrightarrow\mathcal P_g\oplus\mathcal P_e,
                   \qquad V\longmapsto(P_0+P_1,P_1).
$$
The inverse simply uses $P_0=(P_0+P_1)-P_1$ and recombines fractions. The second direct summand consists of the numerators $LB(H(z)-H(z+1))$ with $H(z)=P(z)/B(z)$, $P\in\mathcal P_e$, where $P(z)=P_1(z-1)$. Now take the square
$$
    \mathcal P_g\oplus\mathcal P_e\longrightarrow\mathcal V,\qquad
      (f,P)\longmapsto A f+ LB(H(z)-H(z+1)).
$$
By the displayed isomorphism it is equivalent to $\mathscr R\oplus I_e$. By ordinary division by the monic $A$ it is also equivalent to $I_g$ plus the remainder of $LB(H(z)-H(z+1))$ modulo $A$. Both $L,B$ are units there. Translating to $z=y+1/2$, the remaining map takes the first $e$ coefficients of $H(y+1/2)-H(y+3/2)$. Using $H=(z+1/2)^{-j-1}$ for $0\le j<e$ gives exactly (1) after multiplying row $i$ by $(-1)^i$. Cancellation of identity factors follows by elementary divisors. This proves the proposition.

More explicitly, if $\bar f$ is killed by the digit matrix modulo three, the corresponding rational function modulo three is $H=P_1(z-1)/B(z)$ obtained from $W\bar f$. For a lift $f$ use the very same construction over $\mathbf Z_3$. Then
$$
           Af-LB(H(z)-H(z+1))=B\mathscr R f.                           \tag{3}
$$
On the cokernel side a residue $u\in\mathcal P_g$ is sent to $Bu\bmod A$ modulo the image of $LB(H(z)-H(z+1))\bmod A$. This is the quotient by the sum of the two summands' images in $\mathcal V$, hence an isomorphism. For the coordinates of (1), divide by $LB$ before translating, giving the vector $((-1)^i[y^i]\,(u/L)(y+1/2))_{i<e}$. Formula (3) identifies the two Bocksteins up to a minus sign, after undoing the unit in (2).

## 2. The full second digit on an interval

Let $P=3^t$, $t\ge1$, $q=P/3$, $1\le b<P/2$, $e=P+b$. Denote the matrix (1) by $M$. For standard column vectors $e_i$ indexed from zero, put
$$
 h_j=e_{P+j}+\sum_{\substack{0\le i<P\\i-j\ {\rm odd}}}\binom ij e_i
                       \qquad(0\le j<b).
$$
**Theorem.** The $h_j$ reduce to a basis of $\ker M$ in characteristic three. The Bockstein from kernel to cokernel, paired against this same basis by symmetry, has matrix $K_{ij}=h_i^\top M h_j/3\bmod3$. For $0\le a,c<3$ and $3i+a,3j+c<b$ its entries are
$$
 K_{3i+a,3j+c}=(K_3)_{ac}\binom{i+j}i [\,i+j\ {\rm even}\,],
 \qquad K_3=\begin{pmatrix}2&0&1\\0&2&0\\1&0&0\end{pmatrix}.          \tag{4}
$$
Equivalently $K_{ij}=[i+j\ {\rm even}]\,(i+j+2)\binom{i+j}i$ modulo three. Indeed a carry in the final ternary digit kills the binomial and a digit sum of one kills the linear factor. The surviving digit sums are even and give $K_3$ directly. This statement computes the Bockstein on the whole low square. Tracking the degree filtration of an individual kernel vector requires the transformations in §1.

### Kernel and truncation

First the leading $P$-by-$P$ square is invertible modulo three. Put $L_0=(\binom ij)$, $D=\operatorname{diag}(2^{-i})$, $J=\operatorname{diag}((-1)^i)$ on this square. Vandermonde gives $M=L_0L_0^\top-DL_0 L_0^\top D/2$ there. Since $L_0^{-1}DL_0=JDL_0J$ by the binomial theorem, left multiplication by $JL_0^{-1}$ and the transposed right multiplication give $I-DL_0L_0^\top D/2$. The subtracted endomorphism on polynomials of degree $<P$ takes $f$ to
$$
 (2-X)^{-1}f(1/(2-X))\bmod X^P
   =\tfrac12(2-X)^{P-1}f(1/(2-X))\quad\text{in characteristic three}.
$$
The weighted substitution on the right without the scalar $1/2$ has cube the identity, by cubing $\left(\begin{smallmatrix}0&1\\-1&2\end{smallmatrix}\right)$ in characteristic three. The scalar has cube $-1$, proving invertibility.

We may take $b=(P-1)/2$ throughout, since the smaller vectors are supported on the corresponding prefix. Write $F_a=1/(a-X-Y)$, so $M$ has bivariate generating series $F_1-F_2$. To pair the $Y$ index against all $h_j$, split the $Y$ exponents into blocks of length $P$. On the initial block use half the difference of the substitutions $Y=y+1,y-1$, and on the next block use $Y=y$ after removing $Y^P$. Retain degrees $<b$ in $y$. In characteristic three,
$$
 F_a=(a-X-Y)^{P-1}/(a-X^P-Y^P).
$$
Hence for the $X$ block $n=0,1$ the result after removing $X^{nP}$ and writing $X=x$ in the residual polynomial is
$$
 \sum_{a=1,2}(-1)^{a-1}\left(
    \frac{T_{a-1,P}-T_{a+1,P}}{2a^{n+1}}+
    \frac{(n+1)T_{a,P}}{a^{n+2}}\right),
 \qquad T_{a,m}=(a-x-y)^{m-1}.
$$
For $n=0$ this is zero. For $n=1$ only $T_{0,P}$ survives, which vanishes modulo $(x^b,y^b)$ since $P-1>2b-2$. This proves the kernel claim by the identity tail of the $h_j$ and the invertibility just shown. In particular any lifts of these vectors modulo three give the same $K$. For $P=3$ direct substitution gives $K=(2)$, so assume $P\ge9$.

### Five blocks of length $q$

Put $r=q/3$. In each variable split the exponents into five blocks of length $q$ and remove the corresponding power of $X^q$ or $Y^q$. Pair the $X$ index against $h_{\alpha q+i}$, where $\alpha=0,1$ and $0\le i<q_\alpha$ with $q_0=q$, $q_1=(q-1)/2$. On the blocks use the translations $X=x+s$ with respective block weights
$$
 \begin{array}{c|ccc}
 \alpha &(v_1^\alpha)^\top &(v_{-1}^\alpha)^\top &(v_0^\alpha)^\top\\ \hline
 0 &(1/2,1/2,1/2,0,0)&(-1/2,1/2,-1/2,0,0)&(0,0,0,1,0)\\
 1 &(0,1/2,1,0,0)&(0,-1/2,1,0,0)&(0,0,0,0,1)
 \end{array}
$$
Retain degrees $<q_\alpha$ in $x$. Use $Y=y+t$ with weights $v_t^\beta$ independently. These rules give lifts of the required vectors since for $m=0,1,2$ and $i,j<q$, Frobenius gives $\binom{mq+j}{\alpha q+i}\equiv\binom m\alpha\binom ji\bmod3$, and the odd difference condition switches parity at each block. The fifth block is used only without translation, so extension to its full length has no effect on the retained degrees.

Write $\varepsilon=1,-1$ for $a=1,2$ respectively. Set
$$
 \Delta_\varepsilon(U,V)=
 \frac{(\varepsilon-U-V)^3-(\varepsilon^3-U^3-V^3)}3,\qquad
 D_\varepsilon=\varepsilon-X^q-Y^q .
$$
Cubing the Frobenius congruence at exponent $r$ gives
$(a-X-Y)^q\equiv D_\varepsilon+3\Delta_\varepsilon(X^r,Y^r)\bmod9$.
Consequently
$$
 F_a\equiv\frac{(a-X-Y)^{q-1}}{D_\varepsilon}
       -3\frac{(a-X-Y)^{q-1}\Delta_\varepsilon(X^r,Y^r)}
         {D_\varepsilon^2}\pmod9.                                    \tag{5}
$$
For the first term the block coefficients are
$\lambda^\varepsilon_{mn}=\binom{m+n}m\varepsilon^{m+n+1}$, $0\le m,n\le4$.
After translation the sum is $\sum_{c=-1}^4 d_cT_{c,q}$ with
$d_c=\sum_{a-s-t=c}\varepsilon (v_s^\alpha)^\top\lambda^\varepsilon v_t^\beta$.
The equality in the index condition here is over the integers. Direct multiplication gives the rows below modulo nine. Symmetry supplies the omitted pair.
$$
 \begin{array}{c|rrrrrr}
 \alpha\beta\backslash c &-1&0&1&2&3&4\\\hline
 00&7&0&-4&-13&-9&-2\\
 01&2&6&2&-2&-6&-2\\
 11&5&7&7&-2&-2&-4
 \end{array}
$$
Set $W_c=(c-x-y)^{q-2}$ and abbreviate $T_c=T_{c,q}$. For $11$, both $T_0$ and $W_0$ vanish at the required truncation since the maximum total degree retained is $q-3$. Using $T_{c+3}\equiv T_c+3(q-1)W_c\bmod9$, the first term after division by three contributes in the three cases
$$
 \begin{array}{c|l}
 00&T_{-1}+T_1+W_{-1}-W_1\\
 01&-W_{-1}-W_1\\
 11&T_{-1}+T_1-W_{-1}+W_1
 \end{array}\pmod3.                                                   \tag{6}
$$

### The carry correction

All remaining operations are over $\mathbf F_3$. For the second term in (5) use
$$
 (a-X-Y)^{q-1}\equiv(\varepsilon-X^r-Y^r)^2
                                      (\varepsilon-X-Y)^{r-1}.
$$
Split the degree-five polynomial
$$
 \rho_\varepsilon=(\varepsilon-U-V)^2\Delta_\varepsilon(U,V)
        =\sum_{i+j\le1}U^{3i}V^{3j}\rho_\varepsilon^{ij}(U,V),
 \qquad \deg_U\rho_\varepsilon^{ij},\deg_V\rho_\varepsilon^{ij}<3.
$$
The residual product $\rho_\varepsilon^{ij}(X^r,Y^r)(\varepsilon-X-Y)^{r-1}$ has each variable of degree below $q$. The block shifts are precisely $i,j$. Thus the block array for $D_\varepsilon^{-2}$ with these shifts is
$$
 \mu^{ij}_{mn}=(m+n-i-j+1)\binom{m+n-i-j}{m-i}
                        \varepsilon^{m+n-i-j+2}
$$
if $m\ge i,n\ge j$, zero otherwise. Grouping the translations by $c=\varepsilon-s-t$ in $\mathbf F_3$, the correction after division by three is
$$
 \sum_{c=0,\pm1} P_c(x^r,y^r) T_{c,r},\qquad
 P_c(U,V)=-\sum_{\varepsilon-s-t=c}\varepsilon\!
    \sum_{i+j\le1}((v_s^\alpha)^\top\mu^{ij}v_t^\beta)
                          \rho_\varepsilon^{ij}(U+s,V+t).
$$
Expanding this fixed sum gives the following polynomials, where $D_c'=(c-U-V)^2$:
$$
 \begin{array}{c|ccc}
  \alpha\beta&P_0&P_1&P_{-1}\\\hline
  00&0&D_1'&D_{-1}'\\
  01&0&-D_1'&D_{-1}'\\
  11&UV&0&0
 \end{array}
$$
In case $11$ the term $(xy)^rT_{0,r}$ has degree $q-1$ and drops out. The corrections for $00,01,11$ are therefore $T_1+T_{-1}$, $-T_1+T_{-1}$ and zero. Adding (6), the polynomial of each block of $K$ through the required truncation is
$$
 \binom{\alpha+\beta}\alpha\frac{(x+y)^2-1}{2}
          \left((1-x-y)^{q-3}+(-1)^{\alpha+\beta}(-1-x-y)^{q-3}\right).
$$
The factor $(x+y)^2-1$ gives $K_3$. In the average of the two powers only $x^3,y^3$ occur, with exponent $r-1$ on the reduced linear forms. For $u=x^3,v=y^3$, the equality
$(1-u-v)^{r-1}=(1-u^r-v^r)/(1-u-v)$ gives $\binom{i+j}i$ on $i,j<r$. The signed average retains just the terms with $\alpha+\beta+i+j$ even. Since $r$ is odd and a power of three, the binomial at indices $\alpha r+i,\beta r+j$ is $\binom{\alpha+\beta}\alpha\binom{i+j}i$ modulo three, also when a carry kills both sides. This proves (4).

Run `python -B blocks.py` with Python 3.9 or later. The [standalone check](blocks.py) computes the three rows of the main block table and all nine coefficient arrays of the correction over the indicated rings. It also checks the original kernel vectors and both versions of (4) by direct multiplication for $P=3,9,27,81$ at the full endpoint $b=(P-1)/2$. The [output](blocks.txt) records these checks.
