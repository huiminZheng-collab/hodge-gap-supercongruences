# A degree-preserving lift of reflected kernel columns

Use the notation of the short-interval notes, particularly filtered-reflection.md, and the second-digit notes, particularly second.md (3). Fix $P=3^t$, $t\ge1$. Put
$$
  h_-=2m,\quad h_+=6P-2m,\quad n=3P-2m>0,\quad
  e_-=m,\quad e_+=m+n,\quad g_\pm=e_\pm-1,\qquad m\ge1 .
$$
All retained residues are $2$ at three and occur in complementary pairs. Let $X=z+1$ denote the shifted input variable, $x$ the output variable and $Y(X)=X^3-X$. Write $Y$ for the corresponding indeterminate, evaluated as $Y(X)$ or $Y(x)$ according to context. Use the normalization
$$
 \phi_0(x)=(1-x^2)^{-e}(1+x)^{2e}
$$
for the lift $\mathcal Q_e$ of the low digit square. This is an allowed lift since the digit numerator reduces to $(1+x)^{2e}$. We apply $\mathcal Q_e$ to shifted polynomials $F(X)$, that is, to $F(z+1)$. For $g=e-1$ we have
$$
 (1-x^2)^e \mathcal Q_e F=
    (1+x)^{2e} F(x+1)+(x+1/2)^{2e}F(x+2)
                \pmod {9,x^g}.                                        \tag{1}
$$
Indeed each complementary pair has parameter polynomial $(x+1/2)^2$ modulo nine. In the third digit term the factor $(x+3/2)^{2e}$ kills the truncation. Write $\mathcal Q_\pm$ for these two lifts and $U_\pm$ for their reductions.

**Theorem.** There is a linear reflection on the low inputs over $\mathbf F_3$, taking a monic polynomial $F$ of degree $j<g_-$ to a monic polynomial $\Psi F$ of degree $n+j$, with
$$
              U_+(\Psi F)=(-x)^n U_-(F).                             \tag{2}
$$
Its restriction to the kernel is the reflection
$\Phi_n F=[(X-X^{-1})^n F]_{\ge0}$ of filtered-reflection.md, with brackets denoting Laurent polynomial part. For every kernel vector $F$ of degree $j<g_-$ and every integral lift $\widehat F$ of the same degree, there is an integral lift $\widehat G$ of $\Phi_n F$ of degree $n+j$ satisfying
$$
             \mathcal Q_+\widehat G=(-x)^n\mathcal Q_-\widehat F
                             \pmod {9,x^{g_+}}.                       \tag{3}
$$
The zero vector uses zero lifts. In (2) and (3), multiplication by $(-x)^n$ identifies the lower output space with the last $g_-$ rows of the upper space. The upper image splits into the shifted lower image and the span of its first $n$ columns, which restrict bijectively to the first $n$ rows.

Thus (3) transports the Bockstein to the full cokernel and also modulo earlier columns. Indeed changing a lift through degree $j$ adds a combination of digit columns through index $j$ after division by three, and the kernel relation expresses column $j$ in terms of earlier ones. The same holds upstairs. The quotients on kernel vectors are independent of the choice of unit lifts for $\phi_0$, by second.md §1. We only claim (3) on kernel vectors in general.

## 1. The shift and a special exact identity

Put $V(X)=X(X-1)(X-2)$ over the integers. For $F$ divisible by $X^n$ and lifted with that divisibility one may take
$$
                  \widehat G=V(X)^n X^{-2n}\widehat F .               \tag{4}
$$
Here (3) holds even without kernel membership. In fact, in the two terms on the right of (1) one may use (4) as a rational expression for arbitrary $\widehat F$, since $X=x+1,x+2$ are units. The common factor on the unnormalized right side is $Y(x)^n$. The first term gives this directly, and the second uses
$$
                (x+1/2)^2=(x-1)(x+2)+9/4 .
$$
The truncation of the lower expression to the first $g_-$ coefficients suffices by $g_+=g_-+n$. Dividing by $(1-x^2)^{e_+}$ proves the identity. In particular this already covers all kernel vectors at $h_\pm=3P\pm n$ when $n<P$, using an adapted lift of $F$ from the kernel formula in hankel.md §3 of the short-interval notes.

For an arbitrary integral $\widehat F$ of degree $j<g_-$ form the polynomial
$$
     A(X)=V(X)^n X^{-n}\widehat F(X).
$$
Let $\widehat H$ be the unique polynomial in one variable of degree $<n$ such that $A(X)+\widehat H(V(X))$ is divisible by $X^n$. This exists over $\mathbf Z_3$ because $V'(0)=2$. Moreover
$$
              3\deg\widehat H\le 2n+j,\qquad
              3\deg\overline{\widehat H}\le 2n+j-2.                  \tag{5}
$$
To prove this, reduce to a monomial $X^i$. For $1\le r\le n$ the negative of the coefficient at $n-r$ is
$$
                 [X^{n-i-1}]\, V(X)^{r-1} V'(X)
$$
by the formal residue change of variable. This change follows in characteristic zero by checking each Laurent monomial times its differential. Apart from exponent $-1$ these are exact differentials, and $V'/V$ has residue one. The displayed coefficients are integral, with negative indices zero. The polynomial has degree $3r-1$ and degree at most $3r-3$ modulo three. Nonvanishing requires these bounds to reach $n-i-1$, giving (5).

Take
$$
        G_0=(A+\widehat H(V))/X^n,\qquad \Psi F=\bar G_0 .
$$
The degree and leading coefficient after reduction are as asserted. The extra term relative to (4) contributes modulo three before normalization the sum of the three translates of $X^{3P}\overline{\widehat H}(Y)$, which vanishes. The translate at $X=x$ has order at least $3P>g_+$, so this also proves (2) using (1). Since $\deg_X \overline{\widehat H}(Y)<n$ on kernel inputs, as shown in §2 below, there $\Psi$ agrees with $\Phi_n$.

To prove the splitting let $W=X^n F_0$ with $\deg F_0<n$. For the first $n$ output rows of $U_+ F_0$, vanishing requires $W(x+1)=W(x-1)\bmod x^n$ by (1), using $2e_+=3P+n$. The sum $\operatorname{Tr}W$ of the three translates is translation invariant. Since $W(x)$ vanishes modulo $x^n$, $W+\operatorname{Tr}W$ vanishes to order at least $n$ at both $1,-1$. Its degree is below $2n$ so it is zero. Thus $W$ is translation invariant and vanishes to order at least $n$ at $0,1,-1$, forcing $W=0$. This proves the bijectivity. The upper input basis given by the first $n$ monomials and the images by $\Psi$ of the lower monomials is triangular with unit diagonal. This gives the stated direct sum and also identifies the two kernels via $\Psi$. The same proof applies to every prefix ending at an index $n+j$.


## 2. The error on the kernel

Let $F$ be a nonzero kernel vector. As above, when $m>P$ one has $X^n\mid F$. Then $\overline{\widehat H}=0$, so $\Psi F=\Phi_n F$, and (4) applies to an adapted lift. An arbitrary lift differs by $3$ times a polynomial of degree at most $j$. Lifting its image under $\Psi$ and multiplying by $3$ transfers this difference by (2). At $m=P$ the kernel is zero.

Now take $m<P$. We may work with one parity at a time, since the kernel is stable under $X\mapsto-X$ by the three-translate criterion. As in filtered-reflection.md, let
$$
      L(Y)=\sum_{3^a\le P}Y^{3^a},\qquad
      X^{2m}F(X)=C(Y)+XD(Y),\qquad
      H=(C-LD)/Y^{2m}.
$$
Here $C,D$ have degrees $<m$, $X=X^{3P}-L(Y)$, and $H$ is polynomial by divisibility at zero. Also $D\ne0$, since $D=0$ would give $C=0$ by the same divisibility. Set
$$
       d=(2m+j)/3,\qquad B=P+d-2m,\qquad Q=P+B=(2n+j)/3 .
$$
The leading degrees of the even-order kernel in filtered-reflection.md show $j\equiv m\bmod3$, so $d$ is an integer. Hence $\deg C=d<m$, $\deg D<d$. In particular $\deg H<B$ and $B>0$, as $\deg LD\ge P>\deg C$. We have $3\deg H<n$ since $3(P+d-2m)<3P-2m$. In this range
$$
 (X^2-1)^n F+H(Y)\equiv0\pmod{X^n}.
$$
Indeed multiply $X^{2m}F=X^{3P}D+Y^{2m}H$ by $Y^n/X^{3P}$ and use $Y^{3P}=X^{9P}-X^{3P}$. This proves $\overline{\widehat H}=H$, completing the identification of $\Psi$ on the kernel.

In using $G_0$ in (3), the extra numerator $\widehat H(V)$ contributes before normalization
$$
 (x+1)^{3P}\widehat H(V(x+1))+
          \frac{(x+1/2)^{3P+n}}{(x+2)^n}\widehat H(V(x+2)).
$$
Since $V(x+1)=Y(x)$, $V(x+2)=Y(x)+3x(x+1)$ and
$$
   \frac{(x+1/2)^{3P+n}}{(x+2)^n}
              \equiv(x-1)^{3P}\big(1+3n/(x-1)\big)\pmod9,
$$
division of this contribution by three and reduction modulo $(3,x^{g_+})$ give
$$
  E=Y^P H+\frac{S}{1-x},\qquad S=nH+Y H',\qquad Y=Y(x).               \tag{6}
$$
Here the sum of the two powers $(x\pm1)^{3P}$ is $6x^P$ modulo $(9,x^{g_+})$ by cubing the Frobenius congruence, $2x^P\equiv Y^P\bmod(3,x^{g_+})$, and $-x(x+1)=Y/(1-x)$.

## 3. An earlier-column correction

We work over $\mathbf F_3$ and seek
$$
    R(X)=U(Y)+X V_1(Y)+X^2 W_1(Y),
    \qquad X^n\mid R,\qquad \deg_X R\le 2n+j .
$$
For the input $R/X^n$, formula (1) before normalization gives
$\operatorname{Tr}(X^{3P}R)=-V_1-L W_1$ modulo $x^{g_+}$, since $X^{3P}=X+L$. Thus we need $V_1+LW_1=E$ to remove (6). To meet the divisibility and degree requirements simultaneously, choose
$$
\begin{aligned}
  J&=[Y^{P+1-2m}D]_{\ge0}+[j\text{ even}]\,nH,\qquad T=(J-S)/Y,\\
  V_1&=Y^P H+(L/Y)S-LT,\qquad
  W_1=-(L/Y)S+T,\\
  U&=(L V_1-L^2 W_1)\bmod Y^n
\end{aligned}                                                         \tag{7}
$$
using the least-degree representative in the last line.

Write $L_0=L-Y^P$, of degree $P/3$. For $i<2m-P$, taking coefficients of $C-LD=Y^{2m}H$ at $P+i$ gives
$$
     [Y^i]D\ne0,\quad 0\le i<2m-P
            \ \Longrightarrow\ i\le d-1-2P/3,                       \tag{8}
$$
since $P+i>d$ and $\deg L_0D\le P/3+d-1$. In particular the coefficient at $i=2m-P-1$ vanishes if this index is nonnegative. Indeed $2m\ge P+1$ then gives $2m-d>P/3$. The first term of $J$ therefore has constant coefficient zero. The polynomial $H$ has the parity of $j$ since $C,D$ have the parities of $j,j-1$ respectively. Hence $J(0)=S(0)$, making $T$ polynomial. We have $\deg J\le B$, so $\deg T<B$, and $\deg V_1,\deg W_1<Q$.

With $Y=Y(x)$, $(L-L^2)/Y\equiv1/(1-x)\bmod x^{g_+}$ since $L=x^{3P}-x$ and $3P-1\ge g_+$. Thus (7) gives $V_1+LW_1=E$ at the required precision. Also $X^n\mid R$ by the definition of $U$. It remains to check $\deg U\le Q$.

In the field,
$$
     L V_1-L^2 W_1=Y^P L H+L^3 S/Y+L^2 J/Y .
$$
The middle term has no degrees strictly between $Q$ and $n$, since $L^3=L-Y+Y^{3P}$ and $\deg S<B$. To check the other terms multiply by $Y^{2m+1}$, so we must exclude all degrees $2P+d+2$ through $3P$. We obtain
$$
   Y^{P+1}LC+ L^2\big(Y^{2m}J-Y^{P+1}D\big).
$$
The first term has degree at most $2P+d+1$. The part of the second term from $nH$ for even $j$ is $n(L^2 C-L^3 D)$. It avoids the excluded range by the formula for $L^3$ and $D(0)=0$ when $j$ is even. Finally the polynomial part in $J$ cancels all but
$$
          -L^2 Y^{P+1}\sum_{0\le i<2m-P-1} D_i Y^i ,
          \qquad D_i=[Y^i]D .
$$
The contribution of $Y^{2P}$ in $L^2$ starts above $3P$. The rest of $L^2$ has degree at most $4P/3$, so its contribution has degree at most $4P/3+P+1+d-1-2P/3<2P+d+2$ by (8). This proves the required bound.

Take $\widehat G=G_0+3\widehat{R/X^n}$, lifting the polynomial without increasing degree. This has degree $n+j$ by (5) and the bound just proved, and solves (3). For a sum of the two parities, add their lifts and transfer any change of lift by (2) as in §2. This proves the theorem.

## 4. A limitation and finite checks

An extension of (3) to all inputs with this normalization already fails for $P=3,m=4,n=1$ at $F=1$. Indeed $\Psi F=X$. In the unnormalized output coordinates of (1), the upper digit columns modulo nine, ordered by shifted input degree, are
$$
 (5,0,0,0)^t,\quad (0,4,0,6)^t,\quad (8,6,3,0)^t,\quad (6,8,0,8)^t.
$$
The first lower column is $(8,3,2)^t$. Multiplying it by $Y(x)$ gives $(0,1,6,6)^t$. Its difference from the upper column at $X$, divided by three, has nonzero coordinate of index two modulo three. That coordinate vanishes on every upper column after reduction, so changing the upper lift cannot repair the difference. Even changing the lift of the lower input cannot do so, by (2). This obstruction concerns nonkernel inputs only.

The [direct check](check_lift.py) compares the digit matrices in (1), the initial ranks, all low columns for $P=3,9,27$, and the lifted kernel vectors, with additional kernel tests at $P=81$. It constructs $\widehat H$ by triangular cancellation over $\mathbf Z/9$ and checks (7) with direct digit multiplication, retaining cases with a nonzero correction. See the [output](check_lift.txt).
