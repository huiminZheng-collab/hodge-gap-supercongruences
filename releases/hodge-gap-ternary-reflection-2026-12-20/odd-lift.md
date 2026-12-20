# Odd orders and a uniform pairing argument

We extend the [reflection and lifting theorem](lift.md) to odd orders and give a pairing argument valid in both parities. Work with $P=3^t$, $t\ge1$, and
$$
  \epsilon\in\{0,1\},\qquad h_-=2m+\epsilon,\qquad
  n=3P-h_->0,\qquad h_+=3P+n,\qquad
  g_-=m+\epsilon-1,\qquad g_+=g_-+n=3P-m-1 ,
$$
where $h_-\ge1$. All retained upper residues are $2$ at three. For odd order these are complementary pairs together with one copy of $1/2$. Use the shifted low inputs $F(X)$ with $X=z+1$ and the notation of the lifting theorem. Use $U$ for the reduced low output rows on the full paired basis and $U_{\rm low}$ for the low square.

Each order uses the pairing of the retained list itself. The signs from comparison with an original list before pair deletion belong to second.md §3 of the second-digit notes. At $h_-=1,2$ the lower spaces, including $W$, are zero and the pairing assertion is empty.

**Theorem.** The conclusions of the lifting theorem, including its equations (2) and (3), hold also when $\epsilon=1$, using the unit lift
$$
            \phi_0(x)=(1-x^2)^{-h/2}(1+x)^h
$$
at order $h$. For both parities, write $W=\ker U_{\rm low}^t$ and $f(w)=C_*U^tw$ with $C_*$ the inverse pairing. The reflection identifies the two spaces $W$ by
$$
            w_-(v)=w_+(x^n v),\qquad \deg v<g_- .                    \tag{1}
$$
Under this identification, $f(w_+)=\Phi_n f(w_-)$ in shifted input coordinates, and the paired Bocksteins agree up to the factor $(-1)^n$.

## 1. Odd digit columns and the degree bounds

Suppose $\epsilon=1$. The binomial series used here is integral at three because $h/2$ is a $3$-adic integer. The unpaired upper parameter contributes $x+1/2$ to the digit numerator after the first step. Thus the two terms of (1) of the lifting theorem hold with exponent $h$ in place of $2e$, and with the left multiplier $(1-x^2)^{h/2}$. The third digit term contains $(x+3/2)^h$, which still vanishes modulo $(9,x^g)$ for $g=(h-1)/2$.

The difference of the two exponents is again $2n$, so the rational identity (4), the polynomial lift $G_0$, the estimates (5), and the initial splitting in §1 of that proof are unchanged. If $m=0$, the smaller input space is empty and the initial splitting proves the assertion. If $m\ge P$, then $2P<h_-<3P$. By hankel.md §3 of the short-interval notes the kernel is divisible by $X^n$. Thus (4) suffices, along with the same change-of-lift argument as there.

For $1\le m<P$ the highest possible input degree is $m-1$. For a nonzero kernel input of one parity with leading degree $j$, use
$$
      d=(h_-+j)/3,\qquad B=P+d-h_-,\qquad Q=P+B=(2n+j)/3.
$$
The leading-degree formula in filtered-reflection.md of the short-interval notes gives $j\equiv m+2\bmod3$. Thus $d$ is integral and $d\le m$. The equality case is allowed here. Put
$$
      X^{h_-}F=C(Y)+XD(Y),\qquad
      H=(C-LD)/Y^{h_-},\qquad L=\sum_{3^a\le P}Y^{3^a}
$$
with $Y=X^3-X$. Then $\deg C=d$, $\deg D<d$, by the same translation criterion and the leading degree. The divisibility defining $H$ follows by $X=X^{3P}-L$. As $d\le m<P$, we have $D\ne0$, $\deg LD>d$, $B>0$ and $\deg H<B$. Now $3B<n$ since $3d<2h_-$. The identity
$$
         X^{h_-}F=X^{3P}D+Y^{h_-}H
$$
gives the same cancellation modulo $X^n$ as in §2 of the lift proof. Thus $H=\overline{\widehat H}$, and for both parities of the order we have
$$
      X^n\Phi_n F=(X^2-1)^n F+H(Y)                                  \tag{2}
$$
with $\deg_X H(Y)<n$, taking $H=0$ in the divisible case.

## 2. The correction in odd order

The unnormalized error after dividing by three is still (6) of the lifting theorem. In fact the powers in its calculation are $h_+=3P+n$ and $h_+-n=3P$. To use (7) there, keep $S=nH+YH'$ and replace $J$ by
$$
             J=[Y^{P+1-h_-}D]_{\ge0}+[H(0)\ne0]\, nH .
$$
The parity step of the even proof requires care. Here $H$ and $D$ can have the same parity, because $C-LD$ is divided by the odd power $Y^{h_-}$. We instead differentiate the identity for $H$. Since $L'=1$,
$$
    (Y^{h_-} H)' D-Y^{h_-}H D'
                    =C'D-D^2-CD'.
$$
The right side has degree at most $2d-2<h_{-}-1$. The coefficient at degree $h_{-}-1$ gives $h_- H(0)D(0)=0$ and therefore $nH(0)D(0)=0$. This is the endpoint condition needed below.

* For $0\le i<h_{-}-P$ with $D_i\ne0$, the coefficient at $P+i$ of $C-LD$ gives $i\le d-1-2P/3$, since $P+i>d$ and $\deg (L-Y^P)D\le P/3+d-1$. Thus if $i=h_{-}-P-1$ is nonnegative its coefficient is zero, since then $h_{-}-d\ge m+1>P/3$. It follows that $J(0)=S(0)$ and $\deg J\le B$.
* Therefore the same $T,V_1,W_1,U$ of (7) in the lifting theorem are polynomials with $\deg V_1,\deg W_1<Q$. For $U$ one must exclude degrees strictly between $Q$ and $n$ in $LV_1-L^2W_1$. The term $L^3 S/Y$ avoids these degrees. Multiplying the rest by $Y^{h_-+1}$ requires exclusion of degrees $2P+d+2$ through $3P$ from
$$
               Y^{P+1}LC+ L^2(Y^{h_-}J-Y^{P+1}D).
$$
The first term has degree at most $2P+d+1$. If the $nH$ term occurs, $nD(0)=0$, so $n(L^2 C-L^3 D)$ avoids the excluded degrees. The remaining terms are $-L^2 Y^{P+1}$ times the terms of $D$ of indices below $h_{-}-P-1$, which avoid the excluded range by the first bullet and $L^2-Y^{2P}$ of degree at most $4P/3$.

This proves $\deg U\le Q$. The correction and final lift of §3 of the lifting theorem now apply verbatim, using $2n+j=3Q$.

## 3. A rational function for the full pairing

Return to either parity. By the initial splitting, restriction (1) is an isomorphism of the annihilators. We show directly how it acts on the low inputs $f(w)$.

At either order write $\eta=(-1)^{h-1}$. In the original input variable $z$, put
$$
    A(t)=w\big(U(1/(t+z))\big)
$$
by expansion at infinity, using the digit formula on arbitrary monomials. Define
$$
       E(x)=(1-x^2)^{-h/2}\sum_{i<g}w_i x^{-1-i}.
$$
This is a Laurent series in the output variable, and the pairing with the digit output uses its residue after multiplication by the unnormalized digit sum. Hence $A$ is a rational function with poles only at $0,-1$, each of order at most $g$. Its principal parts at $0,-1$ are respectively those of
$$
           -(1-t)^h E(-t),\qquad -(1-t)^h E(-t-1).                  \tag{3}
$$
Indeed the two translates with denominators $t+x,t+x+1$ have numerators $(1+x)^h,(x-1)^h$, and the third term is absent. The expansion at infinity starts at order $t^{-g-1}$ since $w\in W$.

We claim that the polynomial $f(w)$ in the variable $t$ is
$$
       f(w)(t)=\eta\left(t^h A(t)-(t-1)^h A(t+1)\right).               \tag{4}
$$
The expression is regular at $0,1$ by $h\ge g$ and at $-1$ by (3). Its terms in $E(-t-1)$ cancel exactly. Its degree is at most $h-g-2$ by cancellation of the first Laurent terms at infinity. This is below $g$ for odd order. For even order the next term cancels as well since its coefficient is $h+g+1=3h/2$ times the first coefficient of $A$.

To identify those coefficients with $f(w)$, use the high basis polynomial from the introduction with second variable $t$. Its coefficients through $g-1$ are the reversed high basis inputs up to low terms, which $w$ annihilates after applying $U$. Since the parameter polynomial is $(z-1)^h$ modulo three, the polynomial part of its image under $w U$, with factor $\eta$, is exactly the right side of (4). Indeed the two fractions with numerators depending only on $z$ contribute strictly negative powers at infinity. This proves (4), using the sign in $C_*$.

For completeness, put $D(t)=(t(t+1))^h A(t)$, a polynomial of degree at most $2h-g-1$. Then $(t+1)^h f(w)(t)=\eta(D(t)-D(t+1))$, so the three translates sum to zero and $f(w)$ lies in the low kernel. If $f(w)=0$, then $D$ is translation invariant with zeros of order at least $h-g$ at $0,1,-1$. Since $3(h-g)>2h-g-1$, this gives $D=A=0$ and $w=0$ by (3). The dimensions agree, proving bijectivity without any additional realization hypothesis.

## 4. Transport

For covectors related by (1), define
$$
       R(t)=\big(t(t+1)\big)^n A_+(t)-(t-1)^n A_-(t).
$$
The expression is polynomial of degree below $n$. In fact (1) gives
$$
       E_+(x)-\big(x(1-x^2)\big)^{-n} E_-(x)
                     \quad\text{of pole order at most }n .
$$
At either $x=-t$ or $x=-t-1$ we have $x(1-x^2)=t^3-t$. Thus (3) and $h_+-h_-=2n$ cancel both possible principal parts of $R$ after the multiplication by $(t(t+1))^n$. At infinity its degree is at most $n-g_{-}-1$.

Write $f_\pm(t)=f(w_\pm)(t)$. Equation (4) yields
$$
    (t+1)^n f_+(t)-\big(t(t-1)\big)^n f_-(t)
                 =\eta\left(t^{3P} R(t)-(t-1)^{3P}R(t+1)\right).
$$
Modulo $(t+1)^n$, the left side equals $H(Y)$ by (2) with $X=t+1$, and the right side is $-\eta(R(t)+R(t+1))$. Both expressions after this reduction have degrees below $n$, so
$$
               -\eta(R(t)+R(t+1))=H(Y)
$$
as polynomials. The right side is translation invariant. Thus $R(t)=R(t+2)$ by subtraction and $R(t)=R(t+1)$ as well. Consequently $\eta R=H(Y)$, and the unreduced equality gives $f_+=\Phi_n f_-$ by (2). The paired Bockstein statement follows by (3) of the lifting theorem and (1).

The [direct check](check_odd.py) compares the odd reflection, its kernel-column corrections and the action of the actual high basis on annihilators. See the [output](check_odd.txt).
