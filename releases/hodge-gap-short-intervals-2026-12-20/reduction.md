# A complementary square and a reduction to the early flag

Take $p=3$, $h=2P+2b$, $P=3^t$, $t\ge3$ and $P/9<b<P/2$. Put $g=P+b-1$, $n=P-2b$, $A=P/3$. Suppose there is a denominator. Use $U,U^+,N,Z,D_1$ of the second-digit notes. The output space $E$ has indices $i=0,\ldots,g-1$, also labeled by the arguments $y=g-i$. Write $U_j$ for the digit column of input degree $j$, $U_0^{\rm sq}$ for the low square, and
$$
 H_0=\operatorname{span}\{U_j:j<n\},\quad
 H_1=\operatorname{im}U_0^{\rm sq},\quad W=H_1^\perp .
$$
Here the perpendicular denotes the annihilator in the dual.

**Theorem.** The following conditions each contradict a denominator.

1. $K_b$ is invertible and $D_1H_1\subset H_1$.
2. $b<A$ and $D_1$ is diagonal, constant on each parity.

## 1. The complementary coordinates

In the second-digit package, single-entry.md §2 gives
$$
    \ker U_0^{\rm sq}=(1+z)^n\mathbf F_3[z^3-z]_{<b}.
$$
Thus $W$ has dimension $b$, and $UN=0$ with strict triangularity implies $N_j=0$ for $j\le n$. Also $ZU_j=0$ there, since $N_j=C_*U^t ZU_j$ and $U$ has full row rank. The full low-row commutation equation gives
$$
          (D_1-\tau_j)U_j\in\operatorname{span}\{U_l:l<j\}
                       \qquad (0\le j\le n).                          \tag{1}
$$

For $w\in W$ use the coordinates $a_m$, $0\le m<b$, on the symmetric interpolation kernel of bockstein.md §§1–2, via its isomorphism on the dual of the cokernel. At $y=P-\delta$, $1\le\delta<P$, the ordinary index is $i=b+l$, $l=\delta-1$. The formula in singular.md §3, now including $l<b$, gives up to a fixed common unit
$$
 w(P-\delta)=(-1)^{l-P}
       \left(\sum_{\substack{m<b\\m\equiv l\ (2)}}a_m\binom lm
                            -2a_l\right),                             \tag{2}
$$
where $a_l=0$ for $l\ge b$. Indeed the contribution from index $m$ before the row sign is
$$
          -\binom lm+
         \sum_{\substack{r<P\\r-m\ {\rm odd}}}\binom rm\binom lr.
$$
It is zero for $m>l$, equals $-1$ for $m=l$, and is $\binom lm[l-m\text{ even}]$ for $m<l$ by summing the odd binomial coefficients of degree $l-m$.

Consequently with $B=\{P-b,\ldots,P-1\}$ in argument labels, restriction to $B$ identifies $W$ with the full dual of $E_B$. Equivalently $E=H_1\oplus E_B$. The [triangle](triangle.md) gives $Z_{B,B}=0$, including when $b>A$.


## 2. Using the actual second digit

Both conditions imply $D_1H_1\subset H_1$, since the shifted inputs $(z+1)^j$ give columns of parity $j$ by the translation formula. On any low column $j$, the full second-digit equation modulo earlier columns implies
$$
                   \partial(N_j)=0\quad\text{in } E/H_1 ,
$$
where $\partial$ is the Bockstein on the low kernel. The symmetry argument of singular.md §1 gives
$$
             ZH_1\subset\mathcal R
                 =\{w\in W:w^t\partial=0\}.                           \tag{3}
$$
Specifically, $w\mapsto C_* U^t w$ identifies $W$ with the low kernel, $ZU_j$ maps to $N_j$, and the resulting pairing with the Bockstein is symmetric, also after deleting any number of pairs. These steps use $2b<P$, with no stronger relative size assumption. In the coordinates of (2), $\mathcal R$ corresponds to $\ker K_b$. This uses the paired parameter polynomial modulo nine, valid for every retained complementary pair of half residues. If $K_b$ is invertible then $ZH_1=0$, so $Z_{B,B}=0$ and alternation give $Z=0$, a contradiction.

## 3. The shorter two-sided argument

Assume condition 2. Put $D=\{b+1,\ldots,P-1\}$ in argument labels. By the triangle, $Z_{B,D}=0$ since $P-b>2A$ excludes the exceptional pair. For every column $x$, its restriction $Z_{D,x}$ therefore equals $w_x|_D$ for some $w_x\in\mathcal R$, by decomposing $e_x$ in the direct sum of §1 and using alternation. In particular $Z_{D,D}=0$, since a column indexed in $D$ vanishes on $B\subset D$, which detects every element of $\mathcal R$.

Fix a column with argument $x$ outside $D$, so $x=x_0$ with $1\le x_0\le b$, or $x=P+x_0$ with $0\le x_0<b$. Take the corresponding covector in $\mathcal R$ and its coordinates $a$. For $1\le\delta<A$ put $y=2A-\delta\in D$. Then (2) uses $l=A+\delta-1\ge b$ and gives, up to a nonzero scalar on each parity,
$$
            Z(2A-\delta,x)=\sum_{m\equiv\delta\ (2)}
                                      a_m\binom{\delta-1}m
$$
since $m<b<A$. The [column test](short-pole.md) therefore gives the hypotheses on layer zero and on the single binomial in the [separation proposition](dual.md).

To check (2) of that proposition, take a nonzero contribution with $s>0$ at layer $q\ge1$. By §3 of the column test $Qs=x_0+l'$ with $0\le l'\le q+1<Q=3^q$. Thus $Q(s-1)<x_0$. For $1\le d\le Q(s-1)$ with $d\le b$, the entry $Z(P-d,x)$ is zero. For $x=x_0$ this follows from the triangle since $P-d>2A$. For $x=P+x_0$ use §4 of the column test. By the triangular formula (2) on $B$, this successively proves $a_m=0$ for all $m<b$ below $Q(s-1)$. The separation proposition now proves $a=0$.

Consequently every column vanishes on $B$. By (3) and injectivity on $B$, $ZH_1=0$. Alternation then gives $Z=0$, the required contradiction.
