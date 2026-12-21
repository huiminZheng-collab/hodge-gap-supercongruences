# Two low columns and a simultaneous lift at odd primes

Use the assumptions in the [overview](README.md). Write $a$ for the number of parameters $\nu$ reducing to zero, remove the pairs $\nu,1-\nu$ and denote the remaining parameters by $\beta$. Their individual counts are $n_x=n_{1-x}$ at residues $x=2,\ldots,p-1$, with $t=n_{p-1}$. Write $h=\sum n_x$, $d=2a+h$ and $m=(p-1)/2$. The first positive Hodge degree of the actual stable extreme factor $A$ is $r$. Set
$$
 \Pi(X)=\prod_\nu(X+\nu),\quad
 G(X)=1+\prod_\nu\left(1-\frac{\nu^2}{(1+X)^2}\right)
                 \prod_\beta\frac{X+\beta}{1+X}.
$$
The operator $U$, the centered operator $T=cUJ$, its seed $v=cU1$, and $Y_s=JT^{s-1}v$ are as in [the slope test](../hodge-gap-all-orders-at-five-2026-12-21/left-spectrum.md). Write $\mathcal U f$ for $Uf$ in the unscaled output variable $X=pz$.

**Proposition.** Suppose $p\ge5$, $a\ge3$, $t>0$, $r\ge a+1$ and
$$
       p\mid n_x\ \text{for all }x,\qquad \operatorname{ord}Y_1=a.       \tag{1}
$$
Then every positive slope on $A$ is at least $a+p-1$. For each residue $x$ and any integer representative $\tilde x$,
$$
        n_x\equiv0\pmod{p^2},\qquad
        \sum_{\beta\equiv x}(\beta-\tilde x)\equiv0\pmod{p^2}.          \tag{2}
$$
Moreover if $p\nmid a$ and $p^2\nmid a+1$, then for $1\le j\le p-2$ we have
$$
 E_j=\sum_\beta(\beta^{-j}-1)+
      \sum_\nu((1-\nu)^{-j}+(1+\nu)^{-j}-2)\equiv0\pmod{p^3}.          \tag{3}
$$
This is a necessary condition. It makes no assertion about existence of the factor.

The order condition in (1) is automatic if $p\nmid a$ or $a$ is even. Indeed [the centered estimates](odd-residues.md) give $\phi_0(pz)\equiv1\bmod p^a$ and $\bar\phi_0\in 1+X^p\mathbf F_p[[X^p]]$ when $p\mid n_x$. The degree $a$ coefficient of $\bar\phi_0$ then vanishes if $p\nmid a$. In even degree $a$ use $\phi_0(pz)\phi_0(-pz)=1$ instead. The first positive digit contributes a unit at degree $a$ and the later digits do not contribute. Since $cJ$ is the identity on zero-constant series, this proves the assertion.

## 1. Rank from two columns

Use the centered normalized rows $D_{ij}=p^{-i}[z^i]Tz^j$ with $i,j>0$. Their reductions agree with the corresponding entries of $\mathcal U$ since $\lambda(z^j)=0\bmod p$. In the uncentered matrix rows $0,\ldots,a-1$ form a lower triangular initial block of determinant one modulo $p$, with zero upper right rectangle. The initial determinant ending at row $a$ reduces to $1+\prod_x x^{n_x}$. If this were nonzero, the [cofactor bound](../hodge-gap-all-orders-at-five-2026-12-21/left-spectrum.md) at $a+1$ would give $\operatorname{ord}Y_1\ge a+1$. Thus the product is $-1$.

Now $t\ge p$, $h\ge 2p$. Up to and including row $a+p-1$ the only positive digit modulo $p$ is one. Its ratio to digit zero is
$$
 \frac{X^a}{(1+X)^a}\prod_x\left(\frac{X+x}{1+X}\right)^{n_x}
                    \equiv-\frac{X^a}{(1+X)^a}\pmod{X^{a+p}}.
$$
For $1\le s\le p-3$ the rows at $a+s$ on the two columns $a-1,a-2$ are therefore
$$
       (-1)^{s+1}(1,s+1).
$$
Indeed the zero digit would need a positive coefficient of $\bar\phi_0$ in degree $s+1$ or $s+2$, both less than $p$. On column $a+i$ for $1\le i\le p-2$ the entry is $[X^s]\,(X^i-(1+X)^i)$.

For $1\le k\le p-3$ take rows $a+1,\ldots,a+k$ and columns $1,\ldots,a+k-1$. At $k=1$ the first low column already suffices. Otherwise columns $a+2,\ldots,a+k-1$ have pivots in the first $k-2$ rows, with coefficients $-2,\ldots,-(k-1)$, and vanish on the last two. The two low columns on those rows have determinant a unit. The left-eigenvector test with $R=a+1$ now excludes every slope in $[a+1,a+p-2)$. Indeed $R\le\lfloor(d-1)/2\rfloor$ and $a+p-1\le\lfloor d/2\rfloor-1$. The geometric gap already excludes smaller positive slopes.

For now put $Q=a+p-2$. We return to the next interval after proving (2).

## 2. A determinant with one variable column

Write $H_j=j(j+1)/2$ and $A_{j+1}=[u^{j+1}]\det(1-uU)$. At any integer $q\le Q$, $q\ge1$, the same [cofactor calculation](../hodge-gap-all-orders-at-five-2026-12-21/left-spectrum.md) gives
$$
 v_p(A_{j+1})-H_j\ \ge\
 qs-\operatorname{ord}Y_s-\frac{(q-j)(q-j-1)}2.                    \tag{4}
$$
Indeed dividing the determinant by $1-\gamma u$ removes the unit slope and changes the negative Gauss order by $q$. For $j=a+l$, $1\le l\le p-2$, use $s=1$ and $q=a+\max(l,2)$. Thus the surplus on the left is at least two.

Divide row $i$ by $p^i$ before expanding the principal minors of size $j+1$. Relative to the initial set $0,\ldots,j$, one extra digit of row weight permits only the set with $j$ replaced by $j+1$. In each set replace column $a$ by the monic polynomial $\Pi$. Combining digits zero and one gives
$$
          \mathcal U\Pi=\phi_0\Pi G+O((p,X)^{a+t}).                   \tag{5}
$$
Every later digit carries $a+t$ factors in $(p,X)$. The deleted factor of the digit-one ratio contributes $(X+\nu)(X+1-\nu)/(1+X)^2$, and the input at digit one contributes $X+1+\nu$. This proves (5). Modulo $p$ the changed column vanishes through row $a+p-1$, since $\Pi=X^a\bmod p$ and $G=0\bmod(p,X^p)$. The set of extra weight one therefore contributes zero to the normalized coefficient modulo $p^2$.

In the initial set divide that column by $p$. Its low rows $i<a$ are zero modulo $p$ after division, since $\Pi_i\in p^{a-i}\mathbf Z_p$ there. Row $a+l$ now equals $[X^l]G/p\bmod p$. In fact the lower terms of $\Pi$ gain a digit per step and $G$ is zero modulo $p$ through $l+1$. Also $\phi_0$ has no positive term modulo $p$ through $l+1$, and the remainder in (5) costs at least two digits. Columns $a+i$, $1\le i\le l$, vanish in the low rows and below their pivots $-i$ in rows $a+i-1$ modulo $p$. Hence the only possible contribution to the divided determinant comes from the last entry in the changed column. We obtain
$$
                 [X^l]G=0\bmod p^2\qquad (1\le l\le p-2).
$$
Logarithmically differentiating $G-1$, whose constant coefficient is a unit, gives $E_j=0\bmod p^2$ in this range. The deleted sum in (3) already vanishes to this precision.

## 3. Why the inverse moments determine the second digit

Group the retained entries into complementary pairs, assigning weight $1/2$ to a single half. For each residue pair $x,1-x$ put $s_x=1/(x(1-x))$ in $\mathbf F_p$. The $m$ distinct values include $4$ at the central residue. Choose integral lifts $\hat s_x$, with $\hat s_x=4$ at the center. For each actual pair let $S=1/(\beta(1-\beta))$. In each group let $c_x$ be the number of pairs divided by $p$, and $b_x$ the sum of $(S-\hat s_x)/p$ over its pairs, both reduced modulo $p$. These are well defined by (1), and $b_x=0$ at the center because $S-4$ is quadratic in $\beta-1/2$. Write $C=\sum c_x$.

Put $Y=X(1+X)$. The pairwise identity
$$
       (1+X/\beta)(1+X/(1-\beta))=1+SY
$$
turns the vanished logarithmic derivatives, after division by $p(1+2X)$, into
$$
 L(Y)=\sum_x\left(\frac{c_x s_x}{1+s_xY}+
                  \frac{b_x}{(1+s_xY)^2}\right)
 \equiv \frac{C}{Y}\big(1-(1+4Y)^{-1/2}\big)\pmod{Y^{p-2}} .         \tag{6}
$$
Here the term on the right comes from $h/(1+X)$, using $h/p=2C\bmod p$. All computations following the division are in $\mathbf F_p[[Y]]$, where the change of variable has linear coefficient one.

Clear denominators by
$$
 D(Y)=(1+4Y)\prod_{s_x\ne4}(1+s_xY)^2
      =\frac{(1+4Y)((1+4Y)^m-1)^2}{4Y^2}.
$$
Indeed the roots on the left satisfy $1+4Y=(2x-1)^2$, with multiplicities two except at zero of that square. The right side has the same roots and constant one. Its degree is $p-2$. The polynomial $D(Y)(Y L(Y)-C)$ has degree at most $p-3$ since $YL$ takes the value $C$ at infinity. But
$$
 [Y^{p-2}]D(Y)(1+4Y)^{-1/2}
   =\tfrac14[Y^p]\left((1+4Y)^{p+m}-2(1+4Y)^p+(1+4Y)^{m+1}\right)
   =-1 .
$$
We used $(1+4Y)^{-1/2}\equiv(1+4Y)^m\bmod Y^p$ before clearing $4Y^2$. Multiplying (6) by $YD$ forces $C=0$. Now $DL$ has degree at most $p-3$ and vanishes modulo $Y^{p-2}$, hence is identically zero. Uniqueness of partial fractions gives every $b_x=c_x=0$.

Away from the center the derivative of $1/(\beta(1-\beta))$ is a unit. Choose the lift coming from $\tilde x$ there. Thus $b_x=0$ is exactly the second condition in (2) at the chosen residue, and complementation gives its partner. At the center use symmetry and the vanishing of the counts modulo $p^2$. This proves (2) for all representatives.

Now $\bar\phi_0\equiv1\bmod X^{p^2}$, so the same two columns in §1 also work at $s=p-2$. This proves the claimed slope bound.

## 4. One more digit

Equation (2) and the phase $\prod x^{n_x}=-1$ give $G(0)=0\bmod p^2$. Indeed $\prod\beta$ agrees modulo $p^2$ with the product of the Teichmüller lifts, by (2) using those lifts. The deleted factors do not change this precision. Also
$$
     G=0\bmod(p^2,X^p),\qquad G=0\bmod(p,X^{p^2}).
$$
The first follows by grouping the linear factors with each residue lift. The terms from deviations of the lifts to first order cancel, and the powers with multiplicity divisible by $p^2$ are constant modulo $p^2$ below degree $p$ in $X$. The second follows from Frobenius. In particular $t\ge p^2$.

Assume $p\nmid a$ and $p^2\nmid a+1$. Set $g=v/p^a$ and $b=Tg/p^a$. By the initial triangular slopes and the cofactor bound at $q=a$, $\operatorname{ord}Y_s\ge as$. Thus $g,b$ are integral and both $Tg,Tb$ are divisible by $p^a$. Modulo $p^a$ the centered action on zero-constant inputs reduces to the zero digit acting by $f\mapsto\phi_0(pz)f(pz)$, since $\lambda$ on these inputs is divisible by $p^a$ (iterate its left eigenvector equation). Therefore the degree $i<a$ coefficients of $g,b$ have order at least $a-i$. We have
$$
          g\equiv g_a\Pi+pa z^{a+1}\bmod p^2,\qquad g_a\equiv-1\bmod p .
$$
For degree $a+1$ use the digit-one term and $[X^{a+1}]\bar\phi_0=0$ by the assumption and (2). For degree $a-1$ the normalized output of $Tg$ is $p b_{a-1}=0\bmod p^2$. The same row of $\mathcal U\Pi$ vanishes modulo $p^2$ by (5). Column $a+1$ contributes zero there modulo $p$ and the diagonal entry is a unit. All other degrees follow from the bounds above and the row weights. In row $a$ use (5) again, along with $[X^a]\mathcal U(z^{a+1})=-1\bmod p$, to obtain $b_a=-pa\bmod p^2$. In particular $\operatorname{ord}Y_2\le2a+1$.

Now (4) with $s=2$, $q=a+\max(3,l)$ gives a surplus of at least three for every $1\le l\le p-2$. Repeat §2 through two extra digits. In the one-extra-weight set the changed column vanishes modulo $p^2$ through $a+l+1$, since $G$ vanishes modulo $p^2$ through degree $p-1$ and modulo $p$ through degree $p$. At two extra weights the changed column vanishes modulo $p$ in both possible sets when present. The only exception is $l=1$ with the last two indices $a+1,a+2$ instead of $a,a+1$. The first $a$ rows vanish on those two columns modulo $p$, and so does the last row by the formula in §1. Hence that determinant is zero modulo $p$ as well.

In the initial set divide the changed column by $p^2$. Its first $a$ entries still vanish modulo $p$, and its row $a+l$ reduces to $[X^l]G/p^2$ since $G_{l+1}$ costs at least two digits and $G_{l+2}$ at least one. The same pivots show $G_l=0\bmod p^3$ for $1\le l\le p-2$. Logarithmically differentiating proves (3).

## 5. Consequences and finite checks

For instance, suppose $a\ge p-1$, $t>0$, $r>a$ and either $a$ is even or $p\nmid a$. The [harmonic argument](odd-residues.md) then supplies all of (1) together with the observations preceding §1. Thus (2) and the new slope bound apply. This lowers the required threshold for $p^2$ in this branch from $a>(p-2)p$ to $a\ge p-1$ at the expense of a geometric condition and the indicated restrictions. In particular, if $0<t<p^2$ in that range, the gap must be at most $a$ and the desired all-layer estimate follows by the centered iterates. At seven §4 applies already when $3\le a\le5$ and all three retained counts are divisible by seven, provided $r>a$ and $t>0$.

The [arithmetic check](paired.py) independently forms the linearized matrix directly in the parameter coordinate, and multiplies out the polynomial coefficient for primes from 5 through 127. The proof of §3 is independent of this check.
