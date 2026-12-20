# The logarithmic kernel of the row correction

Throughout $p$ is odd. Use the notation of the row correction and the kernel filtration. Write
$$
 D=d-2,\quad c=D/2,\quad g=\lfloor(d-1)/2\rfloor,\quad
 e=\lfloor d/2\rfloor,\quad n=p-1,\quad
 \mathcal I=\{t\in c+\mathbf Z:0<t\le c\}.
$$
The low indices are $0\le k<g$ and the high indices are $e\le i\le D$. We write $x=c-k$, $y=i-c$, so both run over $\mathcal I$. Let $R$ be the explicit correction before the optional averaging, and put
$$
 S_{ik}=p^{k-i}R_{ik},\qquad A_{yx}=(-1)^i S_{ik}.
$$
Thus the full row normalization is $M=\left(\begin{smallmatrix}1&0\\S&p\end{smallmatrix}\right)M_0$ with $M_0$ integral unimodular. Let $P_b=[T^b]P(T)$ for the Laurent series $\Psi(z)=z^{-d/2}P(1/z)$ of the row correction note.

**Main conclusions.** The largest loss among the elementary divisors of $M$ is
$$
 a=\max\big(\{0\}\cup\{s\ge1:D\ge d_s\}\big),\qquad
 d_s=
 \begin{cases}
 (p-1)p^s& d\text{ even},\\
 p^{s+1}&d\text{ odd}.
 \end{cases}                                                       \tag{1}
$$
For $a\ge1$, §3 gives the complete leading matrix $p^a S\bmod p$ and its rank by Cauchy blocks. In particular it describes the entire denominator contribution when $a=1$, which holds up to $D<p^2(p-1)$ in even order and $D<p^3$ in odd order once a denominator occurs. In odd order $d=p^{a+2}$ a boundary term depends on $P_1\bmod p$ but leaves the rank unchanged. Section 4 gives the corresponding tests in the kernel filtration and a finite calculation of the lower layers for arbitrary $a$. These are assertions about the row normalization. They do not assume the existence of an extreme factor.

## 1. A coefficient formula in two variables

Define
$$
 F(t)=t(1-t^{2n})^{1/2},\qquad
 G(z,w)=\frac{F(w)-F(z)}{w-z},\qquad
 H(y,x)=2[z^{2x}w^{2y}]\log G(z,w)                                  \tag{2}
$$
for any positive integer or half-integer arguments. We have $G\in1+(z,w)\mathbf Z_p[[z,w]]$ by oddness of $p$. The coefficients of its logarithm are rational. In particular $H(y,x)=H(x,y)$ and $H(y,x)=0$ unless $x+y=nq$ for a positive integer $q$.

**Convolution identity.** For $x,y\in\mathcal I$,
$$
             A_{yx}=\sum_{m,b\ge0}(-p)^m p^b P_m P_b H(y+m,x+b).       \tag{3}
$$
It follows that $R_{ik}=(-1)^d R_{D-k,D-i}$ exactly. Hence in the exactly paired basis the original correction already has the symmetry required in §5 of the row correction note.

To prove (3) first observe that $P(T)P(-T)=1$. Indeed the equation $(z+1)^d\Psi(z+1)=Q(z)\Psi(z)$ and $Q(-1-z)=(-1)^dQ(z)$ imply
$$
 P(1/(z+1))P(-1/(z+1))=P(1/z)P(-1/z).
$$
This calculation can be made using the equation for $P$ alone, by replacing $z$ by $-1-z$ in $(1+1/z)^{d/2}P(1/(z+1))=z^{-d}Q(z)P(1/z)$. A nonconstant Laurent series of order zero over characteristic zero cannot be invariant under translation, by its first nonconstant coefficient. The leading coefficient is one. Thus the coefficients $V_m$ of $1/P(T)$ equal $(-1)^mP_m$.

Expand the logarithm in (2) in powers of $z$ with Laurent coefficients in $w$:
$$
 \log G=\log(F(w)/w)-\sum_{j\ge1}\frac{F(z)^j}{jF(w)^j}
                             +\sum_{j\ge1}\frac{z^j}{jw^j}.
$$
For positive $x,y$ only the middle term contributes. Write $t=j/2$, $x-t=nu$, $y+t=nr$, with $u\ge0$, $r\ge1$. We obtain
$$
 H(y,x)=
 -\sum_{\substack{t=x-nu>0\\r=(y+t)/n\in\mathbf Z}}
  \frac{(-1)^{u+r}}{t}\binom tu\binom{-t}r
 =
 \sum_{\substack{t=x-nu>0\\r=(y+t)/n\in\mathbf Z}}
  \frac{(-1)^r}{r}\binom{-t-1}{r-1}\binom{-t+u-1}{u}.
$$
For $H(y+m,x+b)$ the low index in the row correction formula (8) is $\ell=c-t=k-b+nu<g$, and $\alpha_\ell=-t$. Thus the formula there is exactly (3), with the row sign removed. Equivalently, for $x+y=nq$ the grouped formula is
$$
 H(y,x)=\frac{(-1)^q}{q}
        \sum_{0\le u<x/n}(-1)^u\binom qu\binom{-x+pu-1}{q-1}.          \tag{4}
$$
In particular $v_p(H(y,x))\ge-v_p(q)$, so (3) converges. Symmetry of $H$ exchanges the two weights in (3). Each surviving term has $i-k+m+b$ even, giving $A_{xy}=(-1)^{i-k}A_{yx}$ and the claimed opposite-entry identity.

When $x,y$ are positive integers there is also a direct congruence, with no range restriction,
$$
  H(y,x)\equiv -\frac{(-1)^x}{q}\binom{x+y}{x}\pmod{p\mathbf Z_p},
                    \qquad x+y=nq.                                    \tag{5}
$$
In fact $G(z,w)G(-z,w)=(Y(w^2)-Y(z^2))/(w^2-z^2)$ with $Y(X)=X-X^p$. Taking logs identifies $H(y,x)$ with $[z^xw^y]\log((Y(w)-Y(z))/(w-z))$. The argument of this logarithm agrees modulo $p$ with $1-(w-z)^n$. Their log difference belongs to $p\mathbf Z_p[[z,w]]$ by expanding the log of the ratio. This proves (5), including when either displayed scalar has a denominator at $p$.

## 2. Scaling and the largest possible loss

The congruence $G(z,w)^p/G(z^p,w^p)\equiv1\bmod p$ gives by the same logarithm argument
$$
 \begin{aligned}
 pH(py,px)&\equiv H(y,x)\pmod{p\mathbf Z_p},\\
 H(y,x)&\in\mathbf Z_p\quad\text{if }p\nmid 2x\text{ or }p\nmid2y.
 \end{aligned}                                                        \tag{6}
$$
The first congruence also holds with $p$ on the left replaced throughout by $p^s$ for every positive $s$, keeping modulus $p\mathbf Z_p$. Equivalently $p^s H(p^s y,p^s x)-H(y,x)\in p\mathbf Z_p$. In particular a loss of at least $s\ge1$ in $H$ implies that $x,y$ are both multiples of $p^s$ in the half-integer grid and $x+y$ is a multiple of $n p^s$. The last assertion uses the support of $H$ and $(p,n)=1$.

For two positive integers of sum a multiple of $n$, twice the larger is at least $n$. For two positive strict half-integers of such a sum, twice the larger is at least $n+1=p$ since $n$ is even. Hence a loss of at least $s$ in $H(y+m,x+b)$ requires
$$
                           D+2\max(m,b)\ge d_s.                          \tag{7}
$$
By (1), $D\le d_{a+1}-2$ with the difference even. For $s\ge a+1$ we have $d_s-D\ge2(s-a)$, strictly for $s>a+1$, because the thresholds increase by more than two. Thus a term of (3) of loss $s$ in $H$ contributes loss at most $a$ after the weights. This proves integrality of $p^a S$. A term with $m+b>0$ can contribute to $p^a S\bmod p$ only if
$$
          s=a+1,\qquad m+b=1,\qquad D=d_{a+1}-2.
$$
In even order equality at the threshold requires both extended arguments equal to $d_{a+1}/2$, impossible with just one shift. In odd order this leaves exactly
$$
           d=p^{a+2},\qquad \{x,y\}=\{c,y_*\},\qquad
                            y_*=p^{a+1}(p-2)/2.
$$
Indeed the two scaled arguments must then be $p/2,(p-2)/2$. Their $H$ equals $-1$ by (4). Thus in the exceptional odd order add $-P_1$ at $(y,x)=(y_*,c)$ and $+P_1$ at $(c,y_*)$ to the unshifted answer for $p^a A\bmod p$.

For $a\ge1$ the unshifted answer is supported on $x=p^a X$, $y=p^a Y$, and is $H(Y,X)\bmod p$ by (6). Here $X,Y$ are positive integers in even order, strict half-integers in odd order, and $X,Y\le c/p^a$. That $H(Y,X)$ is integral follows from (7) or from the same minimum-size argument on this smaller grid. The description works at $a=0$ as well, with the whole grid retained.

## 3. Cauchy blocks and the rank

Put $L=c/p^a$. Use the integer or strict half-integer grid according to parity, and let $\mathcal B$ consist of all its elements $x_0$ with $0<x_0<n$. For $x_0\in\mathcal B$ define
$$
 t(x_0)=[x_0]_p,\qquad
 m(x_0)=\#\{u\in\mathbf Z_{\ge0}:u\le t(x_0),\ x_0+nu\le L\}.
$$
The residue is the least nonnegative one, also for a half-integer. In the unshifted matrix each column class $X=x_0+nu$ couples only to rows $Y=y_0+nv$ with $y_0=n-x_0$. The integer class $X\equiv0\bmod n$ contributes zero. The active block consists of
$$
                 0\le u<m(x_0),\qquad 0\le v<m(y_0).
$$
On this rectangle, with $\lambda=-x_0\bmod p$, one has
$$
             H(Y,X)=(-1)^{v+1}
               \frac{\binom{\lambda+u-1}u\binom{\lambda-1}v}{u+v+1}
                       \pmod p.                                       \tag{8}
$$
Both numerator factors are units. All entries of this class off the rectangle vanish.

Indeed $2L<np$ in even order, so each relevant $q=(X+Y)/n$ is less than $p$. In odd order $2L<p^2$, and each of $u,v$ is at most $(p-1)/2$ since $X,Y\ge1/2$ and $X,Y<p^2/2$. Thus $q=u+v+1\le p$. For $q<p$ the last binomial of (4) reduces to $\binom{-X-1}{q-1}$ independently of the summation variable. The partial alternating sum gives $(-1)^u\binom{q-1}u$. Substituting $-X=\lambda+u\bmod p$ proves (8), and the same formula before discarding zero factors proves the support restriction. In fact $\binom{\lambda+u-1}u=(-1)^u\binom{x_0}u$ and $[\lambda-1]_p=[y_0]_p$. For the integer class with least positive representative $n$ on both sides we get the same formula with $v$ replaced by $v+1$ and $\lambda=1$, so the row factor is zero.

It remains to treat $q=p$ in odd order. Then $u=v=(p-1)/2$. We have $X=(p-1)^2/2+x_0$ and
$$
             X+j_0=p^2/2,\qquad j_0=p-1/2-x_0\in\{1,\ldots,p-1\}.
$$
Consequently $\binom{-X-1}{p-1}$ is divisible by $p^2$. In the other terms of (4), $\binom p l$ for $1\le l\le u$ is divisible by $p$ and the last binomial is still divisible by $p$. Hence $H(Y,X)=0\bmod p$. At least one of $u>t(x_0)$ and $v>t(y_0)$ holds here, since the residues sum to $p-1$ and a strict half-integer between zero and $n$ cannot have residue $(p-1)/2$. Thus (8) only uses nonzero denominators.

The rank is therefore
$$
                  \operatorname{rank}_{\mathbf F_p}(p^a S\bmod p)
                     =\sum_{x_0\in\mathcal B}
                           \min(m(x_0),m(n-x_0)).                       \tag{9}
$$
For the unshifted answer this follows from the Cauchy determinant formula, since each square submatrix on the active rectangle is nonsingular. To check the boundary in §2, write $l=(p-1)/2$. The row $y_*/p^a=n-1/2+n(l-1)$ belongs to the class $y_0=n-1/2$, with $m(y_0)=l$. The opposite class $x_0=1/2$ has $m(x_0)=l+1$. In particular the unit vector at $y_*$ lies in the image of the unshifted matrix. The row and column at $c$ are initially zero. For $a>0$ they are outside the scaled grid, and for $a=0$ they are inactive since $c=y_0+nl$. Since the unshifted answer is symmetric, an elementary column operation supported on the class $x_0=1/2$ creates the required entry at $(y_*,c)$. The opposite row operation creates the entry at $(c,y_*)$ without changing the corner $(c,c)$, since the supporting class is disjoint from $y_0$. This proves (9) also at the boundary. The two signed entries from §2 must still be retained when computing the actual image.

For $a\ge1$ the rank is positive. In even order take $X=Y=n/2$, and in odd order take $X=p/2$, $Y=(p-2)/2$. These entries have $q=1$ in (4) and are unchanged by the boundary correction. Since the low rows of $M_0$ are surjective, the largest denominator exponent of $M$ is the same as that of $S$ if the latter is positive. Otherwise $M$ is integral. This finishes the proof of (1).

## 4. The filtration and tests on the digit rows

For $j\ge2$ let
$$
 E_j=\{p^{j-1}S z\bmod p:z\in\mathbf Z_p^g,\ p^{j-1}S z\in\mathbf Z_p^g\}.
$$
For the kernel filtration of the full row normalization one has
$$
 K_j=\overline M_0^{-1}(0\oplus E_j).
$$
Indeed in $M_0$ coordinates a lift with output divisible by $p^j$ must have low input $p^j z$ and high input congruent to $-p^{j-1}S z$ modulo $p^{j-1}$. Conversely these choices suffice. In particular $K_{a+2}=0$, and if $a\ge1$ then $E_{a+1}$ is the image of the explicit matrix of §§2–3 after restoring the row signs. The rank in (9) counts the elementary divisors of exponent $-a$ in $M$ by the paired symmetry of the kernel filtration. For $a=1$ it is the full negative loss and the calculation gives $K_2$ itself.

For a proposed ordinary extreme gap $r$ put
$$
                 Q_r=(q_i(z^j))_{0\le i<g,\ 0\le j<r}.
$$
Work in the exactly paired basis, where $M_0$ preserves the opposite-diagonal pairing. An element $\overline M_0^{-1}(0,v)$ pairs against the first $r$ monomials by the row $v^t J Q_r$, up to a fixed sign, with $J$ the reversing matrix. If $a=1$, the criterion for visibility of the entire $K_2$ on these monomials is exactly
$$
        \operatorname{rank}_{\mathbf F_p}
               \big((pS\bmod p)^t J Q_r\big)
                    =\sum_{x_0\in\mathcal B}\min(m(x_0),m(n-x_0)).
                                                                        \tag{10}
$$
For $a>1$ replacing $pS$ by $p^aS$ tests only $K_{a+1}$. The remaining layers can be recovered by finite arithmetic as follows.

For $2\le j\le a+1$, write $h=a+1-j$ and $C=p^aS$. Solve
$$
          Cz\equiv0\pmod{p^h},\qquad z\bmod p^{h+1}.
$$
Then the values $Cz/p^h\bmod p$ give $E_j$. Thus $C\bmod p^a$ suffices for all $j\ge2$. For this precision (3) needs just the pairs $m,b$ for which $q=(x+y+m+b)/n$ is a positive integer with $m+b<v_p(q)$, using (4). There are finitely many since $q\le(D+m+b)/n$. For example one may stop at the first integer $t$ with $np^t>D+t$, since this strict inequality persists thereafter. In even order (5) can replace the finite sums in (4). Given any spanning matrix for $E_2$ one uses its columns in place of $pS\bmod p$ in (10), with the right side replaced by $\dim E_2$. Injectivity excludes a nonzero common reduction in $K_2$ by the kernel filtration theorem. Failure of injectivity by itself does not produce a geometric factor or a failed supercongruence.

## 5. Two examples of the visibility test

**A signed boundary.** At $p=3,d=27$ we have $a=1$, $c=25/2$, $y_*=9/2$. Write $\mathbf e_j$ for a low coordinate vector. The two active classes have representatives $1/2$ and $3/2$. In the row of index $y_*$ the unshifted entries at $x=3/2$ and $15/2$ are $-1$ and $1$ by (8). Restoring signs and the boundary entries gives
$$
    J E_2=\operatorname{span}_{\mathbf F_3}
        \{\mathbf e_8,\ \mathbf e_5-\mathbf e_{11}-P_1\mathbf e_0\}.
$$
Thus the two rows to test are $q_8$ and $q_5-q_{11}-P_1 q_0$ on the proposed low monomials. Even when the rank is independent of the parameters, the subspace used in the test can move.

**An ordinary family invisible on many initial degrees.** Let $d=2p^t$ with $t\ge2$ and take all upper parameters equal to $1/2$. Then $D=2p^t-2$ and $a=t-1$. We have $L=p-p^{1-t}$, so the active scaled positions are exactly $1,\ldots,p-2$, one per nonzero class modulo $p-1$. Formula (9) yields
$$
             J E_t=\operatorname{span}
           \{\mathbf e_{p^t-1-p^{t-1}v}:1\le v\le p-2\}.
$$
For $t=2$ this is the full exceptional space $J E_2$, already beyond the range $D<2p(p-1)$.

Let $A_b$ be the hypergeometric coefficients. The datum is ordinary: with $m=(p-1)/2$, the value of $(1/2)_b/b!$ modulo $p$ for $0\le b<p$ equals $(-1)^b\binom mb$. Raising to $2p^t$ and summing gives $F(p)\equiv\binom{2m}m\equiv(-1)^m$. Moreover, for all $0\le i,j<g=p^t-1$,
$$
 q_i(z^j)=
 \begin{cases}
    \binom ji \displaystyle\sum_{b=0}^{p-1}A_b b^{j-i}\bmod p & i\le j,\\
    0 & i>j.
 \end{cases}
$$
Indeed the translated digit weight is a $p^t$-th power in $\mathbf F_p[X]$, and the prefactor $(1-X^{p-1})^{-p^t}$ has no nonconstant term in degrees below $p^t$. Only $(X+b)^j$ supplies the positive degrees in this range.

Consequently $K_t\ne0$ pairs to zero against every monomial $z^j$ of degree $j<2p^{t-1}-1$. The visibility test for $K_2$ therefore fails on any proposed initial segment of that length or shorter. This does not give a projector with a denominator. In fact the entire low square of the digit matrix is invertible here. In the exactly paired basis any nonintegral projector would give $N=p^u P\bmod p\ne0$ for its minimal denominator exponent $u>0$. The low normalized rows annihilate $N$ by commutation and triangularity as in the projected lattice argument. Since $N$ preserves the low space and these rows are injective on it, $N$ vanishes there. By self-adjointness its image is then contained in the orthogonal complement of the low space, which is the low space itself. The same injectivity gives $N=0$, a contradiction. In particular every actual stable symmetric factor in this family has integral projection. This separates the sufficient visibility criterion from actual integrality.

## 6. Passing to repeated residue data

The integrality in §5 has an extension to unrestricted even base order. Let $P_0=p^t$ with $t\ge1$ and let $d=2hP_0$ with $h\ge1$. Suppose each residue of an upper parameter occurs with multiplicity divisible by $P_0$. Divide those multiplicities by $P_0$ to get a multiset $\beta$ of $2h$ residues. It remains complementary in $\mathbf F_p$. We use only these residues in the compressed calculation.

For a complementary residue multiset $\nu$ of size $2b$ write
$$
 D_\nu(X)=\prod_{v\in\nu}\binom{X+[v-1]_p}{[v-1]_p},\qquad
 \mathcal J_\nu(z^j)=\sum_{c'\in\mathbf F_p}
                      D_\nu(X+c')(X+c')^j.
$$
Let $U_s(\nu)$ be the $s$-by-$s$ matrix over $\mathbf F_p$ with rows and columns $0,\ldots,s-1$ and entries
$$
            [X^i]\,(1-X^{p-1})^{-b}\mathcal J_\nu(z^j).
$$
The determinant of the empty matrix is one. For the original residue data $\alpha$ and $s\le g=hP_0-1$, these are the normalized low rows on the first $s$ monomials.

**Proposition.** One has the exact equality in $\mathbf F_p$
$$
                   \det U_{hP_0-1}(\alpha)=\det U_{h-1}(\beta).         \tag{11}
$$
If the right side is nonzero, every actual stable subspace with symmetric leading indices has integral orthogonal projection. In particular this holds for all such repeated data of order $2P_0$, and at every ordinary datum of this type of order $4P_0$. For actual ordinary extreme factors of dimension at least four the projected lattice theorem then gives sharp precision at every multiplier and layer.

Indeed $D_\alpha=D_\beta^{P_0}$ and the prefactor is a $P_0$-th power as well. In column $j=P_0v+f$, $0\le f<P_0$, the series is
$$
 \sum_{c'\in\mathbf F_p}
 \left((1-X^{p-1})^{-h}D_\beta(X+c')(X+c')^v\right)^{P_0}(X+c')^f .
$$
In row $i=P_0u+e'$ with $0\le e'<P_0$, this gives zero for $e'>f$. For $e'=f$ it gives precisely entry $(u,v)$ for $\beta$. Ordering rows and columns by their remainders modulo $P_0$ therefore gives, for $s=P_0m+l$ with $0\le l<P_0$,
$$
              \det U_s(\alpha)=
                 \det U_{m+1}(\beta)^l\det U_m(\beta)^{P_0-l},
$$
where an absent block gives a factor of one.

To compare the two compressed sizes at $s=hP_0-1$, first remove the common prefactor and use coefficients in $Y=X^p-X$. The translation sum is a polynomial in $Y$ by invariance under $X\mapsto X+1$. Indeed division by the monic polynomial $X^p-X$ preserves invariance of quotient and remainder, and an invariant polynomial of degree below $p$ is constant. The map from coefficients in $Y$ to the original rows in $X$ after restoring the prefactor is lower triangular with diagonal $(-1)^i$.

Since $\deg D_\beta=h(p-1)$, summing over translations lowers the degree by at least $p-1$. Thus for $0\le j\le h-2$ the polynomial $\mathcal J_\beta(z^j)$ has $Y$-degree at most $h-2$. For $j=h-1$ the coefficient of $Y^{h-1}$ is the coefficient of $X^{p(h-1)}$, equal to
$$
                -\binom{ph-1}{p-1}\operatorname{lc}(D_\beta)
                 =-\operatorname{lc}(D_\beta)\ne0 .
$$
Here the sum of the $(p-1)$-st powers of the residues is $-1$, and the binomial coefficient reduces to one by its product formula. Thus
$$
           \det U_h(\beta)=(-1)^h\operatorname{lc}(D_\beta)
                                      \det U_{h-1}(\beta).
$$
The block determinant is $\det U_h(\beta)^{P_0-1}\det U_{h-1}(\beta)$. This gives (11) whether the smaller determinant vanishes or is a unit. The low-space argument of §5 now gives integrality of the projection. For $h=1$ the determinant on the right of (11) is one. For $h=2$ it is the constant entry of $U_1(\beta)$, equal to that of $U_1(\alpha)$ by the block calculation, hence nonzero by ordinarity.

## 7. Finite checks

Run `python -B check_log_kernel.py` with Python 3.10 or newer. The [script](check_log_kernel.py) obtains coefficients of $z\partial_z\log G$ by triangular series division and compares them with the ungrouped sum of §1. It checks the symmetry, scaling and integer-index congruence on those coefficients. To check the leading matrix it uses the same ungrouped sum with the original two weights $V_m,P_b$ and compares with the Cauchy rectangles and boundary of §§2–3. The formal units in this test are $P(T)=(1+c_0T)/(1-c_0T)$ with $c_0=1$ and also $c_0=0$ in the boundary cases. This tests the row identities, which require only $P(T)P(-T)=1$, independently of an arithmetic realization. For $p^aS\bmod p$ the ungrouped sum can stop when $np^{a+m+b}>D+m+b$, since then $r\le q<p^{a+m+b}$. The [log](check_log_kernel.txt) records 5,381 series coefficients and 1,475,068 matrix entries over 700 cases, including 20 boundary cases and loss up to four. These computations are independent of the proof.
