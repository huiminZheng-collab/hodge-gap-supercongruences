# Digit normalization and simultaneous observations

Use the upper parameters, $A_n$ and $F$ of [the main note](ternary-theorem.md). We work at general good odd $p$, with $a\ge1$ upper entries divisible by $p$. In this note a subscript $b$ on a digit ranges from zero to $p-1$. Write $\mathcal O=\mathbf Z_p\langle z\rangle$, $Z=z\mathcal O$ and $cf=f-f(0)$. By [geometric descent](../hodge-gap-descent-at-one-2026-12-20/descent.md), §2, the digit weights and transfer satisfy
$$
 \phi_b(X)=P(X)\prod_{u\in\alpha}\frac{(X+u)_b}{(1+X)_b}
       \in\mathbf Z_p[[X]],\quad P(0)=1,\quad \phi_b(pn)=A_{pn+b}/A_n ,
 \qquad Uf(z)=\sum_b\phi_b(pz)f(pz+b).
$$
The operator $\mathcal L_N f=\sum_{n<N}A_n f(n)$ satisfies $\mathcal L_N U=\mathcal L_{pN}$. The $i$th row of $U$ is divisible by $p^i$ by expansion at each $b$. All positive digit weights at $pz$ are divisible by $p^a$, so $Uf\equiv f(0)\bmod p$.

On continuous integral linear functionals with value one at the constant one, iteration of $\ell\mapsto\ell U/\ell(U1)$ is a strict contraction. Denominators are units, and a difference of two such functionals kills constants, so composing that difference with $U$ gains one digit. Completeness gives a unique fixed point $\lambda$. Thus $\lambda U=\gamma\lambda$ with $\gamma=\lambda(U1)\equiv1\bmod p$. On $\ker\lambda$ the operator contracts, since $\lambda(f)\equiv f(0)\bmod p$. This identifies the same unique unit eigenvalue as in descent. On $Z$ one even has $\lambda(Z)\subset p^a\mathbf Z_p$ by iterating the eigenfunctional equation using $(Ug)(0)\in p^a\mathbf Z_p$ and $cUg\in pZ$.

Use $Jg=g-\lambda(g)$, $T=cUJ$ on $Z$, and $v=cU1$. Then $J$ identifies $Z$ with $\ker\lambda$, with inverse $c$. The equalities $JT=UJ$ and $Jv=(U-\gamma)1$ give
$$
 E_{N,s}=F(Np^s)-\gamma F(Np^{s-1})
       =\mathcal L_N J T^{s-1}v .
$$
For each $N$ one has $\mathcal L_N JZ\subset p\mathbf Z_p$. If $p\nmid n$, the weight $A_n$ has a positive final digit and is divisible by $p$. Otherwise $g(n)\equiv0\bmod p$ for all $g\in Z$. The subtracted constant $\lambda(g)$ is divisible by $p$ in both cases.
