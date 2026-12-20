# The endpoint $p=d-1$ and one residual test in rank two

We use the notation, geometric inputs and stable subspace $A$ of the descent theorem. In this supplement $p$ is odd, $d=p+1=2e$, $w=p$, $p\nmid m$, and $\gamma$ is the unit root in the ordinary case. Let $L=\mathbf Z_p[z]_{<w}$, $L_A=L\cap A$. The symbols $B,R_0,\mathcal D,S$ are those of the finite-plus-tail block in the descent theorem. Thus

$$
 Uh=Bh+\mathcal D R_0 h\quad(h\in L),\qquad
 U\mathcal D=p^d\mathcal D S,\qquad
 \mathcal L_N h=\sum_{i<N} A_i h(i).
$$

**Proposition.** If $r\le w-1$ the sharp congruences hold for all $N,s\ge1$. In the remaining case $r=w$, necessarily $\dim A=2$. There is a unique $\Phi$-eigenvector $a\in L_A$ of eigenvalue $\gamma$ with coefficient of $z^{w-1}$ equal to one. In rank two,

$$
 \boxed{\quad F(Np^s)-\gamma F(Np^{s-1})
    \equiv e\gamma^{2-s}p^{ws-1}\mathcal L_N a
                   \pmod{p^{ws}}\quad (N,s\ge1).\quad}                 \tag{1}
$$

Consequently the first layer suffices for every fixed multiplier. If it fails, the precision is exactly $ws-1$ in every layer. For simultaneous multipliers, set $q=\min_{u\in\alpha}[-u]_p$. It suffices to check the first layer for $N=1,\ldots,q+1$, where $q+1\le e$. Equivalently, the polynomial $a$ must vanish modulo $p$ on $0,\ldots,q$.

## 1. A one-row defect

Let $h_j=j+\mathbf1_{j\ge e}$ for $0\le j<w$, $D=\operatorname{diag}(p^{h_j})$ and $E=E_{w-1,0}$, with rows and columns numbered from zero. We claim

$$
 R_0L\subset p^w\mathbf Z_p\langle z\rangle,\qquad
 B=(1+cE)D M,\qquad c=e p^{w-1},\quad M\in\mathrm{GL}_w(\mathbf Z_p).       \tag{2}
$$

For the division of $z^{w+n}$ the cumulative loss is bounded by $v_p((e+n)!/(e-1)!)$. It is zero for $n=0$, and for $n\ge1$ bounded by

$$
 \frac{e+n-1}{p-1}=\frac12+\frac n{p-1}\le n .
$$

This proves the tail claim and shows that all terms requiring division contribute only within $p^w$ to $B$.

For $h\in L$ write $Uh(z)=\mathcal H_h(pz)$. The finite-field translation formula of the descent theorem reads

$$
 \mathcal H_h(X)\equiv(1-X^{p-1})^{-e}
  \sum_{t\in\mathbf F_p}\left(\prod_{u\in\alpha}
  \binom{X+t+[u-1]_p}{[u-1]_p}\right)h(X+t)\pmod p.
$$

The polynomial sum is $C_h(X^p-X)$ and has degree at most $(e-1)(p+1)<ep$ in $X$. Hence $\deg C_h<e$. In degrees $e,\ldots,p-2$ the normalized coefficients vanish. In degree $p-1$ only the prefactor contributes, giving $e\mathcal H_h(0)$ modulo $p$. This last assertion includes $p=3$ since any nonleading term of $(X^p-X)^i$ other than $(-X)^i$ with $i\ge1$ has degree at least $p$. Therefore $(1-cE)B$ has the designated row divisions by $D$. The determinant valuation of $B$ is $\sum_{j<w}h_j$ by the pure pairing and the quotient line of slope $e-1$, and $E^2=0$. This proves (2).

## 2. Correcting the highest vector

Write $d_j=w-h_j$ for the filtration degrees. Inverting (2) gives

$$
 \Phi=M^{-1}\operatorname{diag}(p^{d_j})(1-cE).                         \tag{3}
$$

This preserves $L$. Modulo $p$ the output depends only on the final coordinate of the input, since $d_{w-1}=0$ and all other $d_j$ are positive. A primitive eigenvector in $L_A$ of unit eigenvalue $\gamma$ therefore has last coefficient a unit. Normalize it to obtain $a$ as in the proposition. The eigenline is simple by ordinarity and the pairing. This argument works in either rank case.

Take a basis of $L_A$ adapted to its intersections with the Hodge filtration, using $1$ at the top and $a$ at the bottom. The latter choice is legitimate because the last coordinate induces a surjection of $L_A$ onto $\mathbf Z_p$ with kernel $L_A\cap\operatorname{Fil}^1$. Write $k_i$ for the filtration degrees in this basis. By (3) each vector of degree $k_i<w$ has image in $p^{k_i}L_A$, since $c\in p^{w-1}\mathbf Z_p$. For the remaining vector set $v=1+c a$. In $(1-cE)v$ the last coordinate is $-c^2a(0)$, and the intervening ones are divisible by $p^{w-1}$. Thus $\Phi v\in p^wL_A$ by (3). This is a change of lattice basis. It is not asserted to preserve the highest filtered line.

Keep the original numbers $k_i$ with $k_0=w$, and denote the changed basis by $v_0=v,v_i$ for $i>0$. The vectors $p^{-k_i}\Phi v_i$ lie in $L_A$. Weak admissibility gives the determinant valuation $\sum k_i$ in any lattice basis, hence these normalized vectors are a basis. On applying $B=p^w\Phi^{-1}$,

$$
 B L_A=\sum_i p^{w-k_i}\mathbf Z_p v_i\subseteq\mathbf Z_p v+p^r L_A.
$$

For $r\le w-1$ one has $v\equiv1\bmod p^rL_A$. Together with (2) this is exactly the integral inclusion for normalized contraction in §4 of the descent theorem. For clarity, on $L_A\oplus\mathbf Z_p\langle z\rangle$ use the operator $(h,f)\mapsto (Bh,R_0h+p^dSf)$ and the functional $(h,f)\mapsto(h+\mathcal D f)(0)$. Each image minus its functional value times $(1,0)$ is in $p^r$ times the integral kernel. Normalization by that value on the ball around $(1,0)$ contracts by $p^{-r}$, giving the claimed all-multiplier result as in that theorem.

## 3. Rank two

If $r=w$, symmetry and multiplicity one force the two filtration degrees to be $0,w$. Put $\lambda=p^w/\gamma$. Then $Ba=\lambda a$ and $B1=\gamma1+\beta a$ with $\beta$ the last coefficient of $B1$. Here we used that the characteristic polynomial of $B$ on $A$ is that of $\Phi$ on $A$. The preceding inclusion gives $\beta\in p^{w-1}\mathbf Z_p$, and the last row of (2) gives

$$
               \beta\equiv c(\gamma+\beta a(0))
                         \equiv e\gamma p^{w-1}\pmod{p^w}.
$$

For the tail we need one more digit on $a$. Already $Ua=\lambda a+\mathcal D R_0a$ has all coefficients divisible by $p^w$. Therefore $\mathcal H_a(X)\equiv0\bmod(p,X^w)$. By the translation formula of §1 this forces $C_a=0$ in $\mathbf F_p[Y]$, since $\deg C_a<e\le w$ and $X^p-X$ has order one at zero. Hence $\mathcal H_a\equiv0\bmod p$ in **all** degrees. The division bound in §1 now gives $R_0a\in p^{w+1}\mathbf Z_p\langle z\rangle$.

Put $T=p^d S$. Iterating $U\mathcal D=\mathcal D T$ yields

$$
 (U^s-\gamma U^{s-1})1=
 \beta\lambda^{s-1}a+\mathcal D T^{s-1}R_0 1
  +\beta\mathcal D\sum_{k=0}^{s-2}\lambda^{s-2-k}T^kR_0a .
$$

The second term has valuation at least $d(s-1)+w\ge ws$. The summands in the last term have valuations at least $(w-1)+w(s-2-k)+dk+(w+1)=ws+k$. Applying $\mathcal L_N$ proves (1).

Finally $A_j$ is divisible by $p$ whenever $[j]_p>q$ by its rising-factorial valuation, while $A_j$ is a unit for $0\le j\le q$. Thus all $\mathcal L_N a$ vanish modulo $p$ precisely when $a$ vanishes on $0,\ldots,q$ modulo $p$. Complementary thresholds sum to $p-1$, proving $q+1\le e$. This identifies the only possible loss at this endpoint with a first-layer polynomial condition. It does not assume arbitrary rank-two subspaces occur geometrically.

## 4. A separate short-block criterion at any allowed prime

Here $d\ge3$ and $p$ is **arbitrary** in the descent theorem, without the relation $p=d-1$. Retain all its geometric and ordinarity hypotheses. Put

$$
 m_0=\#\{u\in\alpha:u\in p\mathbf Z_p\},\qquad
 H_i=\binom{i+1}2,\qquad K=\binom r2-\ell ,
$$

where $\ell$ is the loss removed by exact geometric cancellation, as defined in the main statement. The letter $m_0$ counts multiplicities and is unrelated to the common denominator.

**Proposition.** If $K\le m_0$, the sharp congruence holds for every multiplier at every layer. In particular this suffices for $r=2$ whenever at least one of the denominators in lowest terms is larger than $p$. It also suffices when $m_0\ge r-1$ for any $r$.

**Proof.** Write $\mathscr A=\det(1-TU)$ and $\mathscr C=\mathscr A/(1-\gamma T)$. For a bounded integral linear functional $L'$ on the unit ball of the Tate algebra write

$$
 \mathscr B(L')=\mathscr A\,L'(1-TU)^{-1}1,\quad
 B_{N,i}=[T^i]\mathscr B(\mathcal L_N),\quad
 \mathscr A_i=[T^i]\mathscr A .
$$

The cofactor identity in the descent theorem shows $v_p([T^i]\mathscr B(L'))\ge H_i$ for every such functional. If $M=\lceil N/p\rceil$, then $\mathcal L_M U-\mathcal L_N$ sums just the missing tail of the final digit block. Every index in this tail is of the form $pn+b$ with $1\le b<p$. Its weight $A_{pn+b}$ is divisible by $p^{m_0}$, since $\phi_b(pn)/\phi_0(pn)$ contains the factors $pn+u$ for all $u\in\alpha$ and the denominators are units. The resolvent identity $TU(1-TU)^{-1}=(1-TU)^{-1}-1$ now gives

$$
 B_{N,i}= B_{M,i+1}-F(M)\mathscr A_{i+1}
                  +O\big(p^{H_i+m_0}\big).                              \tag{4}
$$

We prove $v_p(B_{N,i})\ge ri-\ell$ by downward induction on $i$, simultaneously for all $N$. This holds for $i\ge 2r-1$ by the ordinary cofactor bound. In (4) the first term meets the target by induction. For the second, $\mathscr A=(1-\gamma T)\mathscr C$ and $p^\ell\mathscr C(t/p^r)$ is integral by the descent theorem. Finally $H_i-ri+\ell\ge-K$ for every $i$. The last term therefore suffices if $m_0\ge K$. As in §5 of the descent theorem, removing the polynomial of Gauss valuation zero from $p^\ell\mathscr B(\mathcal L_N)(t/p^r)$ gives the sharp congruence.

If $r=2$, then $K\le1$. An upper parameter of denominator $s>p$ brings the whole orbit of primitive fractions of denominator $s$, including $p/s$, since $p\nmid s$. This gives $m_0\ge1$. Conversely $m_0>0$ forces some denominator greater than $p$.

To see the last assertion, consider $p^{-i}[z^i]U(z^j)$ modulo $p$ for $i<m_0$. Every nonzero digit contributes zero, since its weight in the variable $X=pz$ is divisible by $X^{m_0}$ modulo $p$. Thus these normalized rows are precisely the low coefficients of $\phi_0(X)X^j$. The leading $k$-row principal minor has valuation $k(k-1)/2$ for $k\le m_0$, and all other such minors have strictly greater valuation. Higher coefficients have at least the usual triangular valuations. The first $m_0$ Newton slopes are consequently $0,\ldots,m_0-1$. By the slope bound on $A$, every positive slope here that is strictly below $r$ lies on $H/A$. For $1\le m_0\le r$ this gives

$$
 K\le\binom{r-m_0+1}{2}.
$$

For $m_0\ge r$ we have $K=0$. Consequently $m_0\ge r-1$ suffices, including the trivial case $r=1$. The same argument works whenever $1\le m_0<r$ and $\binom{r-m_0+1}{2}\le m_0$.

## 5. Endpoint checks

Run [edge.py](edge.py) as python -B edge.py in the same directory as descent.py. The program expands all columns of the normalized translation formula at the allowed pairs $p=d-1$ for $p=3,5,7,11$. The exceptional row was nonzero in all $6+32+98+574=710$ tested cases, and subtracting $e$ times row zero annulled it. This test checks the finite-field calculation prior to division.

For the six eligible $d=4,p=3$ parameters and the all-half $d=6,p=5$ entry, use the rank-two hypothesis. Since $B1$ and $U1$ agree modulo $p^w$, we have $a(j)\equiv((U1)(j)-\gamma)/(e\gamma p^{w-1})\bmod p$. To evaluate this expression the script sums directly up to $p^w-1$, using the ordinary one-digit bound $\gamma\equiv F(p^w)/F(p^{w-1})\bmod p^w$. That bound follows by taking target slope 1, independently of any larger gap. All ten support values were zero modulo $p$. See the [recorded output](edge.txt).
