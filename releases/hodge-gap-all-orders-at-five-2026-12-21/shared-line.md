# A stable image test and the last three progressions at five

We use the [geometric assumptions](../hodge-gap-ternary-reflection-2026-12-20/README.md) §1, the bounded operators of [descent](../hodge-gap-descent-at-one-2026-12-20/descent.md) §§1–2 and the notation of [the no-deletion calculation](five-empty.md) §§1–3. The letter $W$ denotes the orthogonal complement of $A$ in $V$.

**Conclusion.** For $p=5$, $d>50$ and $a=0$, the estimate $v_5(E_{N,s})\ge 2s$ holds for all $N,s\ge1$ whenever the gap is at least two. In the three exceptional progressions in the opening table of five-empty.md, the local geometric hypotheses force $r=1$.

## A test valid at every odd prime

Write $\mathcal O=\mathbf Z_p\langle z\rangle$, $Z=z\mathcal O$, $cg=g-g(0)$, $Jg=g-\lambda(g)$ where $\lambda(1)=1$ and $\lambda U=\gamma\lambda$. Here $J$ denotes **centering**, distinct from the assembly map of descent. Write $T=cUJ$, $v_*=cU1$ and $S_0 f=\phi_0(pz)f(pz)$. The relations are
$$
 JT=UJ,\qquad Jv_*=(U-\gamma)1,\qquad U\mathcal D=p^d\mathcal D S_0 .
$$
In particular $\lambda\mathcal D=0$ by iteration, since $\gamma$ is a unit. On polynomials in $H$, $\lambda B=\gamma\lambda$ follows by division of $Uh$. The unique unit root is on $A$ since $\lambda(1)=1$, and $\lambda(W)=0$. For $1\le j<\min(r,g)$ where $g=\lfloor(d-1)/2\rfloor$, the monomial $z^j$ belongs to $V$. Its orthogonal projection to $A$ lies in the top line by the opposite flag pairing and the gap. See the first paragraph of [the projection proof](../hodge-gap-ternary-reflection-2026-12-20/README.md) §2. Applying $\lambda$ gives
$$
                         Jz^j\in W .
$$
Only the rational splitting is used here.

Fix an integer $h<d$ and a closed lattice $L$ commensurable with $Z$, preserved by $S=T/p^h$. Use the bounded map
$$
 \Psi=\Pi UJ,\qquad \Psi S=p^{-h}B\Psi .
$$
Indeed the term $\mathcal D\Delta UJ$ is killed after applying $\Pi U$, by the bounded block calculation in descent (3). In particular
$$
 \Psi z^j=BJz^j\in W\quad(1\le j<\min(r,g)),\qquad
 \Psi v_*=B(B-\gamma)1\in A .
$$

**Stable image test.** Let $M$ be the eventual image of $\bar S$ on $L/pL$. It has finite dimension. Choose any two sets of vectors in $L$ whose $\Psi$-images belong respectively to $A$ and $W$. Apply a sufficiently large common power of $\bar S$ to their reductions and let $b_A,b_W$ be the dimensions of the two spans separately. One may include any number of forward iterates in the sets. Then
$$
                            b_A+b_W\le\dim M.                    \tag{1}
$$

To prove it, $S$ has relatively compact image on $L$ by row divisibility and equivalence of lattice norms. Modulo each $p^nL$ it therefore has finite image. Its positive powers are eventually periodic there, so $S^{m!}$ converges in operator norm to a commuting idempotent $e$ as $m\to\infty$. Reduction of $e$ projects onto $M$. The module $eL$ is free of rank $\dim M$: lift a basis of $M$ there, expand successively modulo powers of $p$ using completeness and $eL\cap p^nL=p^neL$, and check independence by reduction. On $eL$ the map $S$ is invertible modulo $p$.

The restriction of $\Psi$ to $eL$ is injective. If $\Psi f=0$, then $UJf=\mathcal D b$ with $b=\Delta UJ f$ in the Tate algebra. For every $n\ge1$,
$$
            JS^n f=p^{d(n-1)-hn}\mathcal D S_0^{n-1} b\longrightarrow0 .
$$
Applying $c$ shows $S^nf\to0$, impossible for nonzero $f\in eL$ by invertibility modulo $p$ after division by its exact power of $p$. This proves injectivity also on the rational span. Projection by $e$ preserves both preimage conditions since they are closed and $S$-stable. Each reduced rank lower bounds the corresponding rational dimension after applying $e$. The two rational spans are disjoint by injectivity and $A\cap W=0$. This proves (1). The two reductions themselves need not be disjoint.

## Five, no deletion

Use [five-empty.md](five-empty.md) through §4. In each remaining class $d$ is odd, $g>1$. Assume $r\ge2$ and use $h=2$. The two lattices, in order of powers of $z$, are
$$
 L_1=\mathbf Z_5 z+5z^2\mathcal O,\qquad
 L_2=\mathbf Z_5 z+\mathbf Z_5 z^2+5z^3\mathcal O .
$$
The three-row criterion there shows that the following lattices are stable and all of $\bar S$ lands in the first three coordinates. The indicated matrices restrict to those coordinates. They use the second digit of $D_{11}$ in addition to the data there.

| $(u,v,k\bmod100)$ | lattice | matrix of $\bar S$ | $v_*/5$ |
|---|---|---|---|
| $(0,1,23),(1,0,23)$ | $L_1$ | $\left(\begin{smallmatrix}2&2&2\\0&0&0\\0&0&0\end{smallmatrix}\right)$ | $(2,0,0)^t$ |
| $(1,2,1)$ | $L_2$ | $\left(\begin{smallmatrix}1&0&1\\2&0&0\\0&0&0\end{smallmatrix}\right)$ | $(1,0,0)^t$ |

The matrices are computed in [line_check.py](line_check.py) using the exact period justification of five-empty.md §3. The smallest representative in the last row has four vanishing linear factors at each omitted digit, sufficient even for the degree-two coefficient modulo 25. The stable image of either matrix has dimension one. Both $z$ and $v_*/5$ have nonzero images under every power. These two vectors therefore give $b_W=b_A=1$ in (1), a contradiction. This completes the proof.

The same argument at $(0,3,1)$ and $(2,1,1)$ works with the upper left entry replaced by $4$ and $3$ respectively. At $(3,0,1)$ that entry is zero and the restricted matrix is nilpotent. This is a genuine limit to this test, and §4 of five-empty.md supplies a separate estimate there.
