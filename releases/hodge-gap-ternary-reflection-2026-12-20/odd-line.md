# Odd retained order with a one-dimensional first kernel

Use the setup of [the even-order descent](descent.md) at three, now with odd retained order $h=2e+1\ge3$. Thus $g=e$, $D=h-2=2e-1$ in the retained coordinates. Write $U_0$ for the low square, $H$ for its image, $W$ for the annihilator of $H$ and $U$ for the full low rows. The nullity is $\nu_1(e)$ of hankel.md in the short-interval notes.

**Theorem.** If $\nu_1(e)\le1$, every filtered self-adjoint endomorphism with integral graded action commuting with the actual transfer preserves the pure lattice, allowing any number of deleted pairs.

The case of nullity zero follows from center.md (1) of the projection notes since the low columns span. For $h=3$ use its short-range theorem. Assume $h\ge5$ and nullity one. We first prove a statement on the first digit that includes the small order $h=3$.

## 1. The last coordinate of the annihilator

Write $X=z+1$, $Y=X^3-X$, and $J(Y)=\sum_{a\ge0}Y^{3^a}$ over $\mathbf F_3$. The Hankel and filtered-reflection calculations of the short-interval notes give a monic generator $F(X)$ of the kernel in shifted inputs, with
$$
       \deg F=e-1,\qquad X^{2e+1}F(X)=C(Y)+X D_0(Y),
             \quad\deg C\le e,\quad\deg D_0<e.
$$
Here $D_0$ is a polynomial coefficient in this decomposition. Thus $C-JD_0\equiv0\bmod Y^{2e+1}$. We claim that $e$ is odd and
$$
                   [Y^{e+1}]J C\ne0 .                                 \tag{1}
$$
Indeed for $2P\le h\le3P$ with $P$ a power of three, nullity one means $e=P$. Then $F=X^{3P-h}$, $D_0=1$, $C=L=\sum_{3^a\le P}Y^{3^a}$. The coefficient in (1) is two from the two orders of $1,P$ if $P>1$, and one for $P=1$.

For $3P<h<6P$ put $h'=6P-h=2e'+1$, $s=h-3P=e-e'$. By filtered-reflection.md §2 the smaller kernel also has dimension one. In particular $h'\ge3$, $e\le3P-2$, $s$ is even, and
$$
       C=L A+Y^s C',\qquad \deg A<e-2P
$$
with $C'$ the corresponding coefficient for the smaller monic generator. Since $J=L$ through degree $e+1$ and $\deg L^2 A<e$, the coefficient in (1) is unchanged from the smaller order. This proves both claims by induction.

We now show that $x^{e-1}\notin H$, with $x$ the output variable. Suppose the contrary. After removing the common unit $(1-x^2)^{-h/2}$, the same vector occurs because its degree is the last retained degree. By the digit formula, some polynomial $R=X^h f(X)$ with $\deg f<e$ then has translation sum $x^{e-1}\bmod x^e$. In the expansion
$$
          R=C_1(Y)+X D_2(Y)+X^2 A_1(Y)
$$
the three degrees in $Y$ are at most $e,e-1,e-1$ respectively, and the translation sum is $-A_1(Y)$. Thus $A_1$ is a nonzero scalar times $Y^{e-1}$. Now $C_1-JD_2+J^2A_1\equiv0\bmod Y^{2e+1}$. Multiply by $D_0$ and take the coefficient of degree $2e$. The first term vanishes by degree, as does the second since $JD_0$ can be replaced by $C$. The last is a nonzero multiple of $[Y^{e+1}]JC$, contradicting (1).

## 2. The last low row of the second digit

Take a generator $w$ of $W$. By §1, $w_{e-1}\ne0$. It has only even coordinates. Indeed the three translates for the shifted input $X^j$ take only the parity of $h+j$, and the common prefactor is even. The image thus splits by parity, as does its one-dimensional annihilator.

Assume a denominator. The retained central reduction now has $Z$ symmetric and nonzero. Each low column $N_j$ belongs to the low kernel and has degree $<j\le e-1$. Hence $N_j=0$ for all low columns and $ZH=0$ as in [the descent](descent.md). Thus $Z=cww^t$ with $c\ne0$. The vector $C_*U^t w$ is nonzero by the full row rank of $U$, has only low coordinates since $w$ annihilates $H$, and lies in the low kernel by isotropy. Its top coefficient in degree $e-1$ is $U_e^t w$, with $U_e$ the first high column. Consequently
$$
                     N_{e-1,e}=c(U_e^t w)^2\ne0 .
$$

Equation (3) of second.md implies $D_1H\subset H$ since all low $N_j$ vanish. Thus $D_1^t w$ must belong to $W$. Its coordinate of index $e-2$ is odd and must vanish. On the other hand there is no low superdiagonal, so by second.md (2) and §3 this coordinate equals
$$
       w_{e-1}\left(
         N_{e-1,e}\,\overline{F'_{e-1,e-2}}+
         N_{e-1,e+1}\,\overline{3F'_{e-2,e-2}}\right).
$$
Here $F'$ is the signed central correction, including the sign for deleted pairs. The second entry is zero by antisymmetry. The first is a unit. Its unshifted logarithmic coefficient is, up to sign, $H(1/2,3/2)=-1$ by log-kernel.md (4) in the projection notes, where $H$ denotes that kernel. The only possible extra shift in the row is by one at three, and its arguments $3/2,3/2$ have sum three, so it vanishes. The coordinate is therefore nonzero, a contradiction. This proves the theorem.
