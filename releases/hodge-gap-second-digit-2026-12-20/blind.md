# Exact limit of the row test at three

Use the hypotheses of [the reflection argument](reflection.md) with no bound on $\nu(b)=\dim\ker K_b$. Put $e=P+b$, $g=e-1$, $n=P-2b$. Write
$$
 \mathcal R=\{w\in\ker U_{\rm low}^t:\ w^t\partial(v)=0
                                  \text{ for every }v\in\ker U_{\rm low}\}.
$$
These are the candidate covectors in (2) of [the two-row argument](singular.md). For an index $0\le i<g$ put $y_i=g-i$. Let $I$ consist of those indices $i\le n$ for which
$$
               3\nmid y_i,\qquad v_3(y_i+a)<a\quad(a\ge1).
$$
For such $i$ the argument of §2 there forces the whole $i$-th row of $Z$ to vanish. Indeed $N_i=0$ and the first superdiagonal on the low square vanishes before the Bockstein rank is used.

**Proposition.** Restriction to $I$ is injective on $\mathcal R$ exactly when $\nu(b)\le2$. For $\nu(b)\ge3$ there is even a nonzero element of $\mathcal R$ vanishing at every low index with $3\nmid y_i$, including indices above $n$.

For $\nu(b)\le2$ this follows from the reflection argument. The two positions $b+mP/3-2$ for $m=1,2$ belong to $I$ and separate the candidate covectors.

For the converse, we first show that $\ker K_b$ contains a nonzero vector supported entirely on indices $2\bmod3$. Take a power of three $A$ with $A\le b<3A$. If $b\le2A$, the [nullity formula](nullity.md) implies $A\ge9$ and $A+3\le b\le2A-3$. With $B=A/3$ and $v$ from (6) of the two-row argument, take $v\otimes e_2$ in the first $b$ positions of length $2A$. Its last nonzero index is $A+2$. Since $K_3e_2=e_0$, its image under $K_{2A}$ is $2e_{2A-3}$, outside the first $b$ positions. This proves the assertion in this range. If $b=3A-r$ with $0<r<A$, use the assertion inductively at $r$ since $\nu(r)=\nu(b)$. The injection from $\ker K_r$ into $\ker K_b$ in the reflection argument is valid for every nullity. It preserves the stated support because its factor on the three positions of a block sends $e_2$ to $J_3D_1K_3e_2=2e_2$ up to the overall sign.

For such a vector $a$ let $w\in\mathcal R$ correspond to $\sum_{j<b}a_j h_j$ in §3 of the two-row argument. This identification is an isomorphism, so $w\ne0$. Each $h_j$ with $j\equiv2\bmod3$ has support only in positions $2\bmod3$. Indeed $P+j$ has this residue, and $\binom{k}j$ vanishes for other residues of $k$ by expanding $(1+X)^k$ in characteristic three.

For **any** $0\le i<g$, the output monomial $X^i$ in the same interpolation coordinates gives the first $e$ coefficients of $(1+X)^{i-e}$ up to a nonzero scalar. This follows directly by substituting the monomial in the output formula before restricting the index range in §3 there. If $3\nmid y_i$, then $i-e=-1-y_i$ has least residue $d_i$ equal to zero or one modulo three. Thus
$$
                (1+X)^{i-e}=(1+X)^{d_i}(1+X^3)^{(i-e-d_i)/3}
                   \quad\text{in }\mathbf F_3[[X]].
$$
This series has no term of degree $2\bmod3$, giving $w_i=0$. In particular this covers every index in $I$, where in fact $y_i\equiv1\bmod3$ by the unit condition and the test at $a=1$. This proves the proposition.

This limit concerns detection by these rows alone. We have not shown that the undetected covector can occur as $ZU_j$ for a solution of the other equations or for an actual endomorphism.
