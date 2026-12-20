# Periodic representatives in the middle interval

**Theorem.** In the [uniform theorem](uniform.md) one may replace $t\ge\max(3,2k)$ by $t\ge k+3$, equivalently $P\ge27\eta$ with $\eta=3^k$ and $k=\lceil\log_3 b\rceil$. The other hypotheses and conclusions are unchanged. In particular there is no bound on the number of deleted pairs or on either nullity.

For $k\le3$ the uniform theorem already applies. We give the proof for $k\ge4$. We use
$$
        3^{k-1}< b\le\eta,\qquad P=3^t\ge27\eta,\qquad
        n=P-2b,\quad g=P+b-1,\quad I=\{b,\ldots,n-1\}.
$$
Suppose there is a denominator and use the resulting nonzero alternating matrix $Z$ of the central reduction. In [the middle interval lemma](middle.md) the estimate requiring $t\ge2k$ was the carry argument for a square of $b$ selected coordinates. We will prove that vanishing using a weaker consequence of the correction equation and periodicity of the coordinates modulo the initial digit span. The full pole argument will only be used after the middle square has been proved zero.

## 1. What holds before the middle square vanishes

Keep $E,H_0,H_1,U_j,N$ and $\mathcal R$ from the middle interval lemma. The following steps use only the new size bound.

* The low kernel formula (9) of [the single-entry calculation](single-entry.md) uses $2b<P$. The [diagonal lemma](parity.md) uses $n\ge6\eta$. The proof in §2 of [the growing-kernel argument](growing.md) through the sentence before (10) uses $P\ge9\eta$ and the second-digit identity on all low rows. Thus $N_j=0$ for $j\le n$, $ZH_0=0$, the low diagonal is constant on each parity, the first low superdiagonal vanishes, and $\partial(N_j)=0$ for $j<g$.
* The symmetry and interpolation steps in §§1–3 of [the two-row argument](singular.md) give $ZH_1\subset\mathcal R$ and the description of $\mathcal R$ by $\ker K_b$. The interpolation theorem uses $2b<P$. These steps do not need any restriction on the nullity.
* Set
$$
                       J=\{b+2\eta+j:0\le j<b\}.
$$
These coordinates lie in $I$. The complement argument at the beginning of §3 of the growing-kernel proof, with $a=\eta$, gives $E=H_1\oplus E_J$. Indeed that argument only uses $a$ a power of three with $a\ge b$ and $P\ge9a$. In (3)–(4) there, $r=(1-X^2)^b v$ for a vector on $J$ has degree below $P$, and the translates vanish to order at least $b$. Dividing the resulting relation by $X^b(1-X^2)^b$ gives the triangular columns $(X+1)^j+(X-1)^j$ modulo $X^b$. The condition $2a\ge t$ was used only in the later carry estimate.

Here $E_J$ denotes the coordinate space on $J$, and similarly for $E_I$. For a polynomial variable $X$ put $S f(X)=f(X+1)$ and $T=S+S^{-1}$ over $\mathbf F_3$. The calculation in the middle interval lemma places
$$
                    X^b T(X^l)\in H_0\qquad(b\le l<n-b)
$$
by using the input $(X^2-1)^b X^{l-b}$ in its shifted coordinates. This only uses $b+l<n$. Since $T$ preserves degree and $T^{-1}=(T-1)/2$, the class of $X^{b+l}$ modulo $H_0$ is determined by $T^{-1}(X^l)\bmod X^b$. Indeed if two such truncated values agree, the difference of their full inverse images is a combination of $X^j$ for $b\le j<n-b$, and applying $X^b T$ gives a vector in $H_0$.

For $b\le l<n-b$, the coefficient of $X^j$ in this truncation is $[l-j\text{ even}]\binom lj$ for $0\le j<b$. By $(1+X)^\eta=1+X^\eta$ it depends only on $l\bmod 2\eta$. Consequently for $2b\le i,i'<n$,
$$
       i\equiv i'\pmod{2\eta}\quad\Longrightarrow\quad
                  e_i-e_{i'}\in H_0 .                                \tag{1}
$$
The same argument shows $\dim(E_I/(E_I\cap H_0))\le b$, since all classes factor through truncation at $X^b$. The coordinates of $J$ are independent even modulo $H_1$, so $E_I\subset H_0+E_J$. As $Z$ is alternating and kills $H_0$, either index of a matrix entry can be replaced as in (1).

## 2. A consequence of integrality alone

Use the definitions and equations of [the pole argument](general-pole.md) for $0\le q<k$, but do not yet assume that $Z_{I,I}=0$. Its §§1–3 use only $P\ge27\eta$ for the size estimates. In particular $P/(3\eta)$ is divisible by three. They also allow $b=\eta$ here, since all their test arguments are in $[3\eta,P-1]\subset[3b,P-1]$, including the possible endpoint $3\eta=3b$. The shifted convolution (3), the multiplier bounds (4) and the pole test (5) there hold without any vanishing on the middle square. The right side of the convolution is integral for every pair of low indices. Its reduction can still be unknown.

For a row $i\in\mathcal I_q$ write $y=g-i=3M\eta-\delta$ as there, and let $\pi$ be the parity of $y$. We claim the following weaker versions of the calibration and shift estimates in that argument:
$$
 \begin{aligned}
     L_{ii}&\equiv\sigma_{\pi,q}\pmod{3^q},\\
     L_{g-X_m^\pi,g-X_m^\pi}&\equiv\sigma_{\pi,q}\pmod{3^q}
                                            &&(q\le m\le k+1),\\
     \Lambda_{ia}&\in3^{m_a}\mathbf Z_3
                         &&(a>0,\ m_a=v_3(y+a)\ge a).
 \end{aligned}                                                       \tag{2}
$$
Here $X_m^\pi$ is (7) there and $\sigma_{\pi,q}=L_{g-X_q^\pi,g-X_q^\pi}$. For $x_j=g-j=X_q^\pi$, all positive column shifts disappear by the estimates after (7). Every possible exceptional row shift satisfies $a\ge3^q>q$, so these terms also disappear. The unshifted entry has valuation exactly $-q$. Integrality of the product with $L_{ii}-\sigma_{\pi,q}$ gives the first estimate. For the second use the row (9) there of parity $\pi$, with argument
$$
                  y'=3(M'-1)\eta+3^q,\qquad M'\in\{4,7\}.
$$
It has no exceptional shifts. The digits of $P-y'$ from positions $q$ through $k+1$ are all two. This follows from
$$
                 P-y'=3\eta\big(P/(3\eta)-M'\big)+(3\eta-3^q).
$$
Thus the unshifted entry on each $X_m^\pi$ with $m\ge q$ has valuation $-q$. Integrality at those columns gives the second estimate.

For the third estimate follow §3 of the pole argument in increasing order of $m_a$. The elementary bounds $3^q\le a\le m_a\le k+1$, $a\le\delta$ and the strict separation of the exceptional shifts use only $P\ge27\eta$. On the column with argument $X_{m_a}^{\pi'}$, $\pi'$ the parity of $y+a$, the unshifted term is integral by the first two estimates or zero by parity. All terms from earlier shifts are integral by induction, and later shifts have multiplier valuation greater than $m_a$. Positive column shifts disappear as before. The entry at shift $a$ has valuation exactly $-m_a$ by the digit test in that section. The entire right side is integral, so the term with this entry is integral as well. This proves (2) without using a zero entry of $Z$.

## 3. Vanishing on the selected square

Consider two distinct coordinates of $J$. Their arguments, obtained by subtracting the indices from $g$, are of the form $P-1-2\eta-j$ for distinct $0\le j<b$. In particular the residues modulo $\eta$ are distinct, so the smaller of the two valuations is $q<k$. By alternation place an argument of valuation $q$ first.

Replace the first argument by $y$ and the second by $x$ as follows:
$$
    y=3M\eta-\delta,\qquad M\in\{4,7\},\quad 0<\delta<\eta,
        \qquad x=C\eta+x_0,\qquad C\in\{5,8\},\quad 0\le x_0<\eta.
$$
Choose $\delta,x_0$ to preserve the two residues modulo $\eta$ and $M,C$ to preserve the respective parities. The choices are possible since the first residue is nonzero and $\eta$ is odd. Both arguments are at least $3b$ and below $P-b$, so $i=g-y$ and $j=g-x$ satisfy $2b\le i,j<n$. Thus (1) preserves the desired entry. We have $i\in\mathcal I_q$ and $3^q\mid x$.

Use the convolution (3) of the pole argument on this pair. For the first sum, a positive column shift $l>q$ vanishes by the bound $v_3(B_l)\ge l$ in the middle. For $1\le l\le q$, $v_3(x+l)=v_3(l)<l$, so these terms also vanish. In the second sum every term with positive column shift vanishes by (2), since the extra factor $3^l$ gives strict divisibility. Nonexceptional positive row shifts vanish by the original bound on $\Lambda_{ia}$.

If $x,y$ have the same parity, then
$$
                         L_{ii}-L_{jj}\in3^q\mathbf Z_3 .              \tag{3}
$$
Indeed use the row $y'$ of §2 with their common parity. Its digit test attains valuation $-q$ at $x$. The digits below position $q$ of $x$ are zero and $x<9\eta$, so the digits of $P-y'$ described in §2 dominate all its digits, including those at positions $k$ and $k+1$ when $C=8$. For this column every positive shift again disappears, since $3^q\mid x$ and the row has no exceptional shifts. Thus integrality gives $L_{g-y',g-y'}\equiv L_{jj}\bmod 3^q$, and (2) gives (3). If the parities differ the unshifted entry vanishes.

Finally for $a=0$ or any exceptional shift $a>0$ we have
$$
                 P-y-a=3\eta\big(P/(3\eta)-M\big)+(\delta-a),
                          \qquad 0\le\delta-a<\eta .
$$
The digit in position $k$ is zero, while that of $x$ is two since $C=5$ or $8$. Thus the binomial in the pole test vanishes modulo three. The unshifted entry has valuation strictly greater than $-q$, and the shifted entries have valuation strictly greater than $-m_a$. Equations (2)–(3) now give $Z_{ij}=0$. This proves $Z_{J,J}=0$, hence $Z_{I,I}=0$ by §1.

## 4. Returning to full precision

The remainder of the middle interval lemma now holds at $P\ge27\eta$. Each fixed column of $Z$ on $I$ agrees with the restriction of some element of $\mathcal R$, and $Z_{I,:}=0$ implies $Z=0$. We may apply the full pole argument, including its §4, since its zero middle square is now known. The inequalities used there are unchanged at $P\ge27\eta$, in particular $s>i\ge P-21\eta$ implies $s>t$ for the convolution remainder.

If $b=\eta$, the nullity formula gives $\mathcal R=0$ immediately. For $b<\eta$, use the simultaneous induction of the uniform proof with $T=3\eta$. Its row choices have $l=P-y-1\ge P-21\eta>b$ and the two parities are still available. The [binomial criterion](all-radical.md) has no dependence on $P$. Thus $Z_{I,:}=0$ and $Z=0$ in either case, a contradiction. The sharp congruence corollary follows with the same geometric hypotheses as before.
