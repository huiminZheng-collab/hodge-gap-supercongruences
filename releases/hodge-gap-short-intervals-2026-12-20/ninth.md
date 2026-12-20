# Projection through the first ninth

Use the notation and lattice in the [introduction](README.md). References to the second-digit notes mean the previous package listed there. Put $P=3^t$, $h=2P+2b$, $p=3$. Here $h$ is the order after removing all residue pairs $(0,1)$.

**Theorem.** For $t\ge2$ and $1\le b\le P/9$, every filtered self-adjoint endomorphism commuting with the actual transfer and integral on the graded pieces preserves the pure lattice. There is no bound on the number of deleted pairs. The projection and all-layer conclusions of the introduction follow.

**Proof.** For $b=1$ use single-entry.md of the second-digit notes. For $b=2,3$ use growing.md there with $t\ge3$. Put $k=\lceil\log_3 b\rceil$ and $\eta=3^k$. If $t\ge k+3$, the periodic extension there applies, with the smaller sizes also covered by its uniform theorem. It remains to consider
$$
      k\ge2,\quad \eta/3<b\le\eta,\quad P=9\eta,\quad
      n=P-2b,\quad g=P+b-1,\quad I=\{b,\ldots,n-1\}.
$$

Suppose there is a denominator. The previous central reduction gives a nonzero alternating matrix $Z$ with $g$ rows. Put $x_j=g-j$ for low indices. Use the [shorter middle interval proof](short-middle.md). Its initial reduction and $Z_{I,I}=0$ give the hypotheses needed for the last paragraph of the previous middle.md proof. Let $H_1$ be the image of the low square, $H_0$ the span of its first $n$ columns, and $E_I$ the coordinate space on $I$. Then
$$
      ZH_0=0,\quad E=H_1+E_I,\quad
      ZH_1\subset\mathcal R\subset H_1^\perp .
$$
Here $E$ is the coordinate space of the low output, $\perp$ means annihilator, and $\mathcal R$ consists of the covectors on the cokernel killing the image of the Bockstein. The inclusion of $ZH_1$ in $\mathcal R$ uses the low commutation and transposition of the second digit as in singular.md §§1–3. The parity argument there and in growing.md uses only $P\ge9\eta$, $n\ge6\eta$. Each column of $Z$ restricts on $I$ to the restriction of some element of $\mathcal R$, since the component of the input in $E_I$ contributes zero. If $b=\eta$, the nullity formula gives $\mathcal R=0$, so $Z_{I,:}=0$. This implies $Z=0$ as explained at the end of the proof.

## 1. The shorter interpolation

Let $b<\eta$. Fix a column $j$ with $1\le x_j<\eta$ or $P\le x_j\le P+b-1$. Let $a\in\ker K_b$ correspond to the chosen element of $\mathcal R$ by the interpolation of the second-digit notes. Use the rows
$$
 y=M\eta-\delta,\qquad M=4,5,\qquad 1\le\delta<\eta,\qquad
 i=g-y=b+l,\qquad l=P-y-1 .
$$
For each $\delta$ the choices give both parities of $l$, which has the parity of $y$. These indices are in $I$ and $b\le l<P-1$. Since $l\equiv\delta-1\bmod\eta$, on parity $\epsilon$ we have, up to a fixed unit on that parity,
$$
           Z_{ij}=F_\epsilon(\delta)
              =\sum_{\substack{m<b\\m\equiv\epsilon\ (2)}}
                              a_m\binom{\delta-1}m .                    \tag{1}
$$
Use the [boundary column calculation](rows.md) on this individual column.


We give the changes to the previous all-radical.md proof. The range of $\delta$ is shorter by a factor of three. At the start of level $q$, $0\le q<k$, the two functions have vanished at lower levels and $a$ is supported on $m=Q(u+1)-1$, $Q=3^q$. This is vacuous initially. Set $v_u=a_{Q(u+1)-1}$ with zeros beyond the range, and fix one parity, setting $w$ to $v$ on that parity and zero elsewhere. Write $R=\eta/(3Q)$. At $\delta=Qd$, for $d=3l'+1,3l'+2$ and $0\le l'<R$, the two respective values in (1) are
$$
       \sum_{j'<R}w_{3j'}\binom{l'}{j'},\qquad
       \sum_{j'<R}(w_{3j'}+w_{3j'+1})\binom{l'}{j'} .                 \tag{2}
$$
This follows by extracting the coefficient of $X^{Q(u+1)-1}$ in $(1+X)^{Q-1}(1+X^Q)^{d-1}$. All possible positions occur here since $u<\eta/Q=3R$. At level zero both values vanish by the boundary column calculation. Hence $w_{3j'}=w_{3j'+1}=0$ by Pascal triangularity.

At subsequent levels write $c'=\lceil b/Q\rceil$. Rows $Qr$ of $K_b a=0$ give $C_{c'} w=0$, where $C_{c'}(r,u)=[r+u\text{ even}]\binom{r+u}r$. This follows by extracting degree $Qr$ in $(1+X)^{Q(r+u)+Q-1}$ since $Qr+m+2\equiv1\bmod3$. If $R=1$ we have $c'\le3$, and $C_{c'}$ is invertible by inspection. Otherwise $R\ge3$.

* In the first alternative of (1) of the boundary column calculation the right side is a multiple of $\binom ds/d$. Writing $s=3j_0+t_0$, $0\le t_0<3$, makes both values scalar multiples of $\binom{l'}{j_0}$. Thus only positions $3j_0,3j_0+1$ among the tested positions can be nonzero, and their parities differ. The last row selection in all-radical.md excludes a single such position. Explicitly, use row $1$ or $2$ of matching parity for $3j_0$, and row $1$ for $3j_0+1$ with even $j_0$. In the remaining case use $3^{1+v_3(j_0+1)}+1\le3j_0+1$. These rows give a nonzero entry at the selected position and kill all positions $2\bmod3$. For $c'\le2$ use invertibility directly.
* In the second alternative the value is a scalar multiple of $(9-M)/d$. At $d=3l'+1$ this is a fixed multiple of $(-1)^{l'}$. Indeed $M$ is prescribed by the parity of $y=M\eta-Qd$, and $9-M$ takes the two opposite unit values. Over the field, $(-1)^{l'}=(1+1)^{l'}=\sum_{j'<R}\binom{l'}{j'}$. Hence every $w_{3j'}$ would have the same value. The parity condition forces that value to be zero since $R\ge3$. The scalar vanishes and (2) then kills all $w_{3j'+1}$ as well.

This proves the induction step. Both functions vanish on the level and $3Q\mid m+1$ on the remaining support. At the end $\eta\mid m+1$ is impossible, so $a=0$. Consequently the whole restriction $Z_{I,j}$ vanishes for this column.

## 2. Recovering the omitted columns

It remains to treat $\eta\le x_j\le3b-1$. The row functional of $Z$ at any index in $I$ is now supported on these positions only. In ordinary indices they form a subinterval of $[n,P-1]$, of length at most $2b$. The square on rows $[n,P-1]$ and the first $2b$ low input columns is invertible by the consecutive-row argument at the end of §4 of the archived parity.md. Although stated there for runs below $n$, the same proof works here. Through index $P-1$ the shifted columns are the coefficients of
$$
       \frac{T(X^{2b}f)}{(1-X^2)^b},\qquad
       T u=u(X+1)+u(X-1),\qquad\deg f<2b .
$$
A zero run of length $2b$ starting at $n\ge2b$ forces all later coefficients of this rational function to vanish by its recurrence, since the numerator has degree at most $4b-1$. Thus it is polynomial. At $1,-1$ the numerator condition forces $f$ to vanish to order $b$ at $-1,1$ respectively, proving $f=0$. The shifted inputs differ by a unitriangular basis change. Since $ZH_0=0$ and $2b<n$, the row functional must vanish on the remaining positions too.

Thus $Z_{I,:}=0$. By alternation $Z$ kills $E_I$. Also $ZH_1$ annihilates both $H_1$ and $E_I$, hence is zero. This contradicts $Z\ne0$ and finishes the proof.
