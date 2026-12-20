# All cases of Bockstein nullity at most two

**Corollary.** In the setting of [the growing-kernel theorem](growing.md), one can replace $\det K_b\ne0$ by $\nu(b)=\dim\ker K_b\le2$. The other hypotheses, in particular $b\ge2$ and $t\ge\max(3,2\lceil\log_3 b\rceil)$, are unchanged.

**Proof.** The case $\nu(b)=0$ is the growing-kernel theorem. For $1\le\nu(b)\le2$ it suffices by §§1–3 of [the two-row calculation](singular.md) that the two functionals in its (5) separate $\ker K_b$. Those sections require only the other hypotheses of the present statement. Write vectors in blocks of length three, padding on the right by zeros when needed. We prove the following two properties by induction.

* Every $x\in\ker K_b$ is supported in blocks with odd block index $u$, counting from zero.
* The two sums $F_s(x)=\sum_{u\ {\rm odd}}x_{3u+s}$, $s=0,1$, have trivial common kernel there.

On such vectors the two functionals in (5) are $-F_0$ and $2F_1$. Indeed the third entry of every block has zero coefficient.

Choose $A=3^k$ such that $A\le b<3A$. The first singular size is ten, so $A\ge9$. If $A\le b\le2A$, the first formula in (1) of [the nullity calculation](nullity.md) and $(A-3)/2\ge3$ give precisely $b=A+1,A+2,2A-2,2A-1$. Both properties follow from the bases in §4 of the two-row calculation.

For $b=3A-r$, $0<r<A$, we have $\nu(r)=\nu(b)$. Write $J_a$ for ordinary reversal of length $a$, $H=\operatorname{diag}((-1)^u)_{u<A}$, $D_1=\operatorname{diag}(2,1,1)$, $D_2=\operatorname{diag}(1,1,2)$. Embed $w\in\ker K_r$ in the first $r$ positions of length $3A$, and put
$$
 x=K_{3A}^{-1}J_{3A}(H\otimes D_2^{-1})w
   =-J_{3A}\big((H C_A+J_A)\otimes D_1 K_3\big)w .
$$
The equality follows from $K_{3A}=C_A\otimes K_3$, $(H J_A) C_A^{-1}(H J_A)=-C_A-H J_A$ and $J_3K_3^{-1}J_3=D_1K_3D_2$, as in the nullity calculation. The first $r$ entries before the final reversal vanish. Indeed $J_A$ is zero between the first $A/3$ blocks, and the other term gives the first $r$ entries of $K_{3A}w$ up to invertible diagonal scaling. Thus $x$ is supported in the first $b$ entries, while $K_{3A}x$ is supported in the last $r$. This gives an injection from $\ker K_r$ into $\ker K_b$, necessarily onto by the nullity identity.

Both $C_A$ and $J_A$ preserve the parity of block indices. For odd $j<A/3$ the binomial identity of the nullity calculation gives
$$
 \sum_{u\ {\rm odd},\ u<A} C_A(u,j)
   =-\sum_{u\ {\rm odd},\ u<A}\binom{A-1-j}u
   =-2^{A-2-j}=-1
$$
in the field. The corresponding column sum of $H C_A+J_A$ is therefore two. The first two rows of $J_3D_1K_3$ are $(1,0,0)$ and $(0,2,0)$. It follows that $F_0(x)=F_0(w)$ and $F_1(x)=-F_1(w)$, proving both assertions and completing the induction.

Run `python -B reflection.py` with [detect.py](detect.py) alongside it. The [script](reflection.py) checks the reflected vectors against the full binomial matrix, computes the nullities independently by elimination and checks both functionals. The [output](reflection.txt) includes every reflected singular size of nullity at most two below 243, including four cases with two successive reflections.
