# The interval beyond the third

Continue with the notation of [the triangle proof](triangle.md) and [the short interval tests](short-pole.md). We now put
$$
       P=3A,\quad A=3^k,\quad k\ge2,\quad b=A+c,\quad
       1\le c<A/2,\quad g=P+b-1,\quad B=A/3.
$$
All vector spaces without an indicated lift are over $\mathbf F_3$. Use $E$ for the low output space with argument coordinates $x=g-i$ and $H$ for the image of the low square. Write $W=H^\perp$ for the annihilator. Use $\mathcal R\subset W$ for the annihilator of the image of the Bockstein as in singular.md of the preceding second-digit notes. The following argument uses the consequences of the second digit in the form
$$
           ZH\subset\mathcal R,\qquad
           d_y\bmod3\ \text{constant on each parity of }y,\qquad
           N_{i,i+1}=0\quad(0\le i<g-1).
                                                                        \tag{1}
$$
As before $d_y=L_{g-y,g-y}$. In addition we use the central correction equation and weight bounds of the triangle proof.

**Proposition.** Under these hypotheses $Z=0$.

## 1. The radical on two intervals

At $1\le x<P$ write $l=P-1-x$. In the coordinates of singular.md §3 of the second-digit notes, an element $\lambda$ of $W$ has coefficients $a_m$, $0\le m<b$, with
$$
 \lambda(x)=(-1)^{l-P}\left(
     \sum_{\substack{m<b\\m\equiv l\ (2)}}\binom lm a_m
                            +[l<b]a_l\right) .                          \tag{2}
$$
One overall unit is absorbed in $a$. This holds also when $l<b$. Indeed the contribution of $m=l$ to the unscaled evaluation is $-1$, accounting for the extra diagonal in the field, and that of $m>l$ is zero. The interpolation equivalence on the cokernel in bockstein.md §1 of the same package identifies $W$ with the full coefficient space. It identifies $\mathcal R$ with the vectors $a\in\ker K_b$, using §2 there and the complementary-pair congruence modulo nine.

For $L$ a power of three write $T_L(i,j)=\binom ij$ in size $L$, and put
$$
          E_L=(T_L+T_L^2)/2,\qquad O_L=(T_L-T_L^2)/2.
$$
These matrices select respectively even and odd differences. We have $E_L=I-O_L^2$, $O_L E_L=O_L$ by $T_L^3=I$. For $\lambda\in\mathcal R$, write $w=(a_{A+j})_{0\le j<c}$ padded by zeros to length $A$. Then
$$
                    a_{<A}=(O_B\otimes I_3)w.                          \tag{3}
$$
Indeed the first $A$ rows of $K_b a=0$ give the equation
$(C_B\otimes K_3)a_{<A}+(S_B\otimes K_3)w=0$ by nullity.md §2 of the preceding package. There $C_B=R_B E_B$ and $S_B=-R_B O_B$ for signed reversal $R_B$, giving (3). We may assume $w_j=0$ for $j\ge(A-3)/2$. In fact the only possible extra position is $(A-3)/2$ when $c=(A-1)/2$. The leading part of the Schur complement $-R_B\otimes K_3$ then has precisely one nonzero entry, its last diagonal, forcing that coefficient to vanish.

We record two consequences of (2)–(3). First, the restriction of $\mathcal R$ to $P-x=1,\ldots,A-1$ is injective. Vanishing on these arguments implies $a_0,\ldots,a_{A-2}=0$ by triangularity with nonzero diagonal. For each residue $r=0,1,2$, the vector $u=(w_{3j+r})_{0\le j<B}$ therefore satisfies $O_B u$ supported only at the final coordinate. Since $T_B^2-T_B=O_B$, $(T_B-I)u$ is also supported at that coordinate. For the polynomial
$$
                       f(z)=\sum_{j<B}u_j z^{B-1-j}
$$
this says $f(z-1)-f(z)$ is constant by $(-1)^{j-i}\binom{B-1-i}{j-i}=\binom ji$ in the field. The support bound $3j+r<(A-3)/2$ implies $j<(B-1)/2$. Hence $f$ vanishes to order at least $(B+1)/2$ at zero. Its derivative has zeros of order at least $(B-1)/2$ at each of $0,\pm1$, forcing the derivative to be zero by degree. Write $f(z)=f_1(z^3)$ and repeat with $B/3$, since $f_1$ still has constant translation difference and vanishes to order at least $(B/3+1)/2$. At size one the assertion is immediate. Thus $u=0$ for all residues and $\lambda=0$.

Second, take $y=2A-\delta$ with $1\le\delta\le A$ and remove the row sign in (2). The resulting vector, with positions indexed by $\delta-1$, is
$$
   O_A a_{<A}+(E_A+I)w
             =\big(I_B\otimes(E_3+I_3)-O_B\otimes O_3\big)w.           \tag{4}
$$
Indeed $l=A+\delta-1$, so the lower and higher coefficients have opposite parity tests. The second equality follows from (3) and
$$
 E_A=E_B\otimes E_3+O_B\otimes O_3,\qquad
 O_A=O_B\otimes E_3+E_B\otimes O_3
$$
by the last ternary digit. In particular if (4) vanishes at $3\nmid\delta$ then only entries $w_{3j+2}$ can remain. The first residue of each block gives $2w_{3j}$, and after these vanish the second gives $2w_{3j+1}$. In that event (4) equals $2w$ on the entire interval.

## 2. A larger zero square

Let $J=[P-b,P-1]$ in argument coordinates and denote its coordinate space by $E_J$. By (2), $E=H\oplus E_J$ because the restriction of $W$ to $J$ is a triangular isomorphism. The triangle proof gives $Z_{J,J}=0$. For any argument $x$, write $e_x=u_x+v_x$ in this direct sum. Then
$$
                    Z_{J,x}=(Z u_x)|_J,\qquad Z u_x\in\mathcal R.
$$
If $Z_{J,x}=0$ it follows that $Z e_x=Z v_x$. By alternation any two such arguments pair to zero under $Z$.

For $A\le x<P$ the triangle proof makes $Z(P-\delta,x)=0$ for $1\le\delta<A$. We next show the same for $P+A\le x\le g$. The outer-column lemma of [the short interval argument](short-pole.md) §4 applies here with the following size checks. Write $x=P+s$, so $A\le s<b$. For the row $P-\delta$ we now have $q=v(\delta)<k$ and still $3^q<b$. All its positive shifts have argument above $2A$, so the exceptional weak bound is absent. In (7) there the shifted argument $X=x+l$, $l\le r\le q$, can now exceed $P+A$. But $s+l<2A$ since $s<b<3A/2$ and $l\le k-1<A/2$. Thus $P-s-l>A>3^r$ and the same comparison column $Y<P$ exists, even for the shifted index. If a test uses an exceptional shift to $2A$, its multiplier already has valuation at least $k$ by §3 of the triangle proof with $b>A$. The final vanishing argument there uses only $\delta<s$ and $s+q+1<P$, which hold here.

Injectivity on $1\le\delta<A$ from §1 therefore implies $Z_{J,x}=0$ throughout
$$
                       D'=[A,P-1]\ \cup\ [P+A,g].
$$
Indeed these first $A-1$ arguments $P-\delta$ all lie in $J$. Thus $Z_{D',D'}=0$, and **every** column $Z e_x$ agrees on $D'$ with a fixed vector $Zu_x\in\mathcal R$.

## 3. Column tests and their highest pole

For $1\le x<A$ or $P\le x<P+A$ we now obtain (1) of the short interval argument at $y=2A-\delta$, $1\le\delta<A$, with the same lower-layer hypothesis. All test columns in (4) there belong to $D'$, and all the diagonal comparisons of its §1 still hold. At $y+a=2A$ the weak bound is now $v(\Lambda_{y,a})\ge k$. **First** remove every possible shift with $m_a=v(y+a)<k$ in increasing order as in §2 there. When the test column has valuation $m_a$, the shift to $2A$ disappears by the bound $k>m_a$. If the test column is $A$, that shift vanishes by opposite parity. In either case the additional positive column shifts disappear by their extra factor of three. Thus the multiplier at each such lower shift has valuation at least $m_a+1$ before the final test.

To raise the weak bound at $2A$ to $k+1$, use the additional column $P+A\in D'$. At matching parity we have
$$
                      d_{P+A}\equiv d_y\pmod{3^{q+1}},
                     \qquad q=v(y).
$$
Indeed $P+A$ is even. For $q>0$ compare it to $A+3^q$ using the latter as row. This row has no positive row shift that matters, and the positive column shifts disappear by the estimates in §1 of the short interval argument. The entry has valuation $-q$ by the negative binomial test with lower index $P+A$, giving $-\binom{2A-3^q}A\ne0$ in the field. Use (3) there to conclude. At $q=0$ use (1) above. Hence the unshifted term vanishes modulo three at this column, and the positive column shifts disappear by the same estimates. For the shifted row $2A$ itself the binomial is $-\binom A A=-1$, so $v(f(2A,P+A))=-k$. All lower shifts are already removed. Therefore $Z(y,P+A)=0$ forces $v(\Lambda_{y,\delta})\ge k+1$.

Consequently (5) of the short interval argument holds. Its §3 applies throughout the stated range of $x$ because now $x\in[1,A-1]$ or $x\in[P,P+A-1]$. We will also use its information on the coefficient of the possible surviving shift.

## 4. The final odd coordinate

Fix a column $x$ outside $D'$. Use (4) for its covector $Zu_x$. The layer $q=0$ vanishes by §3, so the sign-adjusted values are $2w_{\delta-1}$, supported on $1\le\delta\le c$, $3\mid\delta$. In particular
$$
                             Z(A,x)=0.                                \tag{5}
$$
Now use the column test at successive layers $q=1,\ldots,k-1$, for each parity separately. Put $Q=3^q$, $M=A/Q$, $d=\delta/Q$. The sign in (2) is constant on each parity, so we have a multiple of $\binom ds/d$, $0\le s<M$, on the units $1\le d<M$ of the specified parity. The entries vanish for all $d>M/2$ by $c<A/2$.

If $M\ge9$ the multiple is identically zero. Indeed a nonzero value would require $s<M/2$. For even $d$ use $d=M-1$, a unit with all digits two. For odd $d$ put $D_0=3^{v_3(s+1)}$ and take $d=M-1-D_0$. Since $D_0\le M/3$ and $M\ge9$, this is an odd unit above $M/2$. The digit of $s$ at the position of $D_0$ is below two, so this argument still dominates $s$ digit by digit. This proves the assertion, completing each induction step down to $M=3$.

At $M=3$ only the odd $d=1$ can remain. Here $Q=A/3=B$ and $q=k-1$. Suppose $Z(2A-Q,x)\ne0$. The only possible nonzero coefficient of $w$ is $w_{Q-1}$. By (3) this gives
$$
              a=w_{Q-1}(e_{2Q-1}+e_{4Q-1}).
$$
Indeed $Q-1=3(Q/3-1)+2$, and the column of $O_B$ at $Q/3-1$ has only the entry one at $2Q/3-1$, by the parity and digit rules. In particular $Z(P-2Q,x)\ne0$ by (2). If $x<A$ this gives $x\le2Q$ by the triangle proof.

For this final layer the only contributing shift $l$ has $0\le l\le q+1<Q$, with $X=x+l$ odd and divisible by $Q$. For $x<A$, $x\le2Q$ implies $X=Q$. For $x\ge P$, the options are $X=P$ or $P+2Q$ by $X\le P+A$, and the latter has zero binomial at $d=1$. Thus $x=P$ in this case.

Use the one-sided equation at row argument $A$ and the same column $x$. No positive row shifts matter, since $v(A+a)=v(a)<\max(1,a-1)$ for $1\le a\le k+2$, and larger shifts disappear by size. The coefficients in the first sum are the **same** as for the odd layer above, since $\sigma_{\mathrm{odd},q}=d_A$. For $x=P$, positive column shifts vanish because $v(P+l)=v(l)<\max(1,l-1)$ for $1\le l\le k+1$, followed by the row bound for larger $l$. The entry $f(A,P)$ has valuation $-k$, so (5) gives $v(B_0(d_A,j))\ge k+1$, precluding a contribution at the preceding layer.

For $X=Q$ we have $x\le Q$. Column shifts $l'>k+1$ vanish by the row bound. All the arguments $x+l'$ with $0\le l'\le k+1$ are below $3Q$ since $k+1<2Q$. The only odd one divisible by $Q$ is $Q$ itself. For every other odd argument in this range the corresponding multiplier has valuation strictly greater than $v(x+l')$ by the lower-level induction of §3 of the short interval argument. The exceptional loss there is confined to arguments above $P$. Finally $f(A,Q)$ has valuation $-q$ since $\binom{P-Q}A\equiv\binom83\ne0\bmod3$. Thus (5) forces $v(B_l(d_A,j))\ge q+1$, again a contradiction.

This proves that $w=0$ on every column outside $D'$, and hence $Z_{D',:}=0$. Since $J\subset D'$ we have $Z E_J=0$, and $ZH\subset W$ annihilates $E_J$ as well. The direct sum $E=H\oplus E_J$ now gives $Z=0$.

## 5. Finite checks

Run `python -B check_extension.py` for the [arithmetic check](check_extension.py) and its [output](check_extension.txt). For every $A<b<P/2$ at $P=27,81,243$ it computes the nullity directly, evaluates the interpolation vectors $h_m$ by integer binomial expansion, and checks the generator formulas and injectivity. For $2\le k\le8$ it checks the calibration at $P+A$, the upper half tests, and the poles used at the final coordinate by factorial valuations. These checks are independent of the proof.
