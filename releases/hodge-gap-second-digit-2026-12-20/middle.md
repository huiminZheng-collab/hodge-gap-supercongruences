# Restricting every column to a middle interval

Use the assumptions of [the growing-kernel proof](growing.md) except for invertibility of $K_b$. In this note suppose $b\ge12$ and put
$$
 \eta=3^{\lceil\log_3 b\rceil},\quad P=3^t\ge\eta^2,\quad
 n=P-2b,\quad g=P+b-1,\qquad I=\{b,\ldots,n-1\}.
$$
Here $\eta$ denotes a power of three. Suppose there is a denominator, and take $Z$ and $N$ as in that proof. Write $E$ for the full space of $g$ low output rows, $E_I$ for the coordinate subspace on $I$, $U_j$ for the digit column of index $j$, and
$$
    H_0=\operatorname{span}(U_j:0\le j<n),\qquad
    H_1=\operatorname{span}(U_j:0\le j<g).
$$
By §2 of the growing-kernel proof through the sentence before (10), $Z H_0=0$ and the low diagonal has the parity form obtained there. By §§1–2 of [the two-row argument](singular.md), $Z H_1$ is contained in
$$
 \mathcal R=\{w\in\ker U_{\rm low}^t:\ w^t\partial(v)=0
                              \ \text{for all }v\in\ker U_{\rm low}\},
$$
and the two rows of (4) there vanish on all columns of $Z$. Here $U_{\rm low}$ is the low square. None of these assertions requires a bound on $\nu(b)$.

**Lemma.** We have $E=H_1+E_I$ and $Z_{I,I}=0$. In particular for every $v\in E$ there is $u\in H_1$ such that
$$
                            (Zv)|_I=(Zu)|_I.                             \tag{1}
$$
If $Z_{I,:}=0$, then $Z=0$.

**Proof.** Set $a=3^{\max(\lceil\log_3 b\rceil,\lceil\log_3(t/2)\rceil)}$ as in §3 of the growing-kernel proof. Let $J$ consist of the $b$ coordinates $b+2a+j$ for $0\le j<b$. They belong to $I$. The first part of that section proves $E=H_1\oplus E_J$ independently of (10). Its carry argument gives $Z_{J,J}=0$ as well. In fact the estimate there on the off-diagonal multipliers uses only $N_i=0$ for $i\in J$, which holds since $i<n$. The diagonal residues already have the required parity.

It remains to prove $E_I\subset H_0+E_J$. Identify $E$ with polynomials of degree $<g$ in $X$. The columns in $H_0$, after changing the input basis to $(z+1)^j$, are given by
$$
  (1-X^2)^{-b}\big(T(X^{2b} f)+X^P(S^{-1}-S)(X^{2b} f)\big)
               \pmod{X^g},\qquad \deg f<n,
$$
where $S f(X)=f(X+1)$ and $T=S+S^{-1}$. This is (9) of the growing-kernel proof, valid for these inputs by the same expansion. For $2b\le i<n$ take $f=(X^2-1)^b X^{i-2b}$. Direct substitution gives
$$
       (-1)^b X^b \big((X+1)^{i-b}+(X-1)^{i-b}\big)
$$
since the $X^P$ term is divisible by $X^{P+b}$. These polynomials are supported in $I$ and have successive degrees $2b,\ldots,n-1$ with nonzero leading coefficients. Thus the image of $E_I$ in $E/H_0$ has dimension at most $b$. The $b$ coordinates of $J$ are independent even modulo $H_1$, proving the inclusion.

Since $Z H_0=0$ and $Z$ is alternating, $Z_{J,J}=0$ now gives $Z_{I,I}=0$. Decomposing $v$ in $H_1+E_I$ proves (1). Finally $Z_{I,:}=0$ implies $Z H_1=0$ since $\mathcal R$ annihilates $H_1$ and $E=H_1+E_I$. Alternation and the same sum then give $Z=0$.

In particular, the successive tests in [the pole argument](general-pole.md) can be applied to each individual column of $Z$. Combining entries of different columns before applying the test could lose its restriction to a single binomial.
