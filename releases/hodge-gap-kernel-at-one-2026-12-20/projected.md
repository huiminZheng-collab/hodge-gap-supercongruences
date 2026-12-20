# Contraction on the image of the projector

We give a second route to the first-layer conclusion which tolerates denominators in the projector. It requires no hypothesis on the higher elementary divisors of the row normalization. Use the local setting and notation in the [introduction](README.md) with an odd prime, $\dim A\ge4$ and $1\le r\le g-1$. Write $P$ for the filtered orthogonal projection onto $A$, $L=L^\natural$, and let $u$ be the smallest nonnegative integer for which $p^uP L\subseteq L$. Let $\lambda$ be the integral left unit functional with $\lambda(1)=1$ and $\lambda P=\lambda$.

**Proposition.** For every $N,s\ge1$,
$$
                 E_{N,s}=F(Np^s)-\gamma F(Np^{s-1})
                         \in p^{rs-u}\mathbf Z_p .
$$
If $u\le1$, all conclusions of [the first-layer theorem](first-layer.md) hold. In any order and for any $u\ge1$, the polynomial
$$
                f_u=p^{u-r}(U1-\gamma)\bmod p
$$
has degree $<r$, belongs to $\ker\mathcal J$ and satisfies
$$
       p^{u-rs}E_{N,s}\equiv
            \big(q_r(b_r)-\overline{\lambda(b_r)}q_r(1)\big)^{s-1}\mathcal L_N f_u \pmod p,\qquad b_r=z^r.      \tag{1}
$$
Here $q_r$ is the normalized digit row as in the earlier small-prime note, $\mathcal L_N f=\sum_{n<N}A_n f(n)$, and at $s=1$ the factor on the right is 1. In particular the coefficient carrying the largest possible loss cannot first appear at a later layer.

## Proof

Separate the constant line by $\rho=P-1\lambda$. The projected lattice
$$
                    Y=\rho L=P(L\cap\ker\lambda)
$$
may be larger than $L_A\cap\ker\lambda$. This is useful because $\rho$ kills all basis vectors $b_j$ of indices $j<r$. For $x\in L\cap\ker\lambda$ we have
$$
      B(Px)=\rho Bx,\qquad (B-\gamma)1=\rho B1 .
$$
These identities follow from $PB=BP$, $\lambda B=\gamma\lambda$ and $1\in A$. They do not require $\rho$ to commute with $B$ on arbitrary inputs.

From the row bounds $p^{\min(i,g)}$ of the small-prime lattice theorem we obtain for every $x\in L$
$$
        p^{-r}\rho Bx\in Y,\qquad
        p^{-r}\rho Bx\equiv q_r(x)\rho b_r\pmod{pY}.                   \tag{2}
$$
Indeed all terms above row $r$ have at least $r+1$ digits. Thus $p^{-r}B$ preserves $Y$. Iterating (2) on $\rho b_r$ uses $x=b_r-\lambda(b_r)1$. Put
$$
                       a=q_r(b_r)-\overline{\lambda(b_r)}q_r(1).
$$
The iteration multiplier on $\rho b_r$ modulo $pY$ is $a$, even if that vector is zero modulo $pY$.

For the tail use the earlier triangular transfer on $Y\oplus p^{-u}\mathcal T^0$,
$$
        \widehat U(y,h)=(By,R_0y+p^d Sh),\qquad J(y,h)=y+\mathcal D h.
$$
We have $R_0Y\subset p^{g-u}\mathcal T^0$ and $g\ge r+1$. Hence $p^{-r}\widehat U$ preserves this lattice and has zero tail there modulo $p$. Also $p^{-r}((B-\gamma)1,R_0 1)$ belongs to it and reduces to $(q_r(1)\rho b_r,0)$. Applying $(p^{-r}\widehat U)^{s-1}$, then $p^u\mathcal L_NJ$, which is integral on this lattice, gives the bound and the leading residue with multiplier $a^{s-1}$. In fact for $u\ge1$,
$$
                     f_u=q_r(1)\overline{p^uP b_r}.
$$
The projection is filtered and its diagonal entries are 0 or 1, proving the degree bound. If $N_0=\overline{p^uP}$, the low normalized digit rows annihilate $N_0$ by the truncated row scaling argument of §4 of the earlier lattice note. In detail, set $D_*=\operatorname{diag}(p^{\min(i,g)})$. In a low row the corresponding row of $D_*^{-1}(p^uP)D_*$ vanishes modulo $p$. Commuting the matrices gives $\overline{D_*^{-1}B}N_0=0$ in those rows. On degree $<r$ this is the full translation kernel by the degree bound for $\mathcal J$.

When $u=0$ the assertion with precision $rs$ follows outright. When $u=1$ the last residue formula reduces every fixed multiplier to the first layer, and the rest follows exactly as in §4 of the first-layer proof. If $r=1$, $P b_1$ has degree at most one and the coefficient of $1$ is integral by $\lambda P=\lambda$, so the formula gives zero for $f_u$ as expected.
