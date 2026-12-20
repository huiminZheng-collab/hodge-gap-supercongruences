# The canonical pairing under reflection

Use the notation and shift of [the lift theorem](lift.md). In particular $X=z+1$, $Y=z^3-z$, $e_-=m$, $e_+=3P-m$, $n=3P-2m$. Work in characteristic three except for the digit lift and the interpolation matrix modulo nine. At either size let $U$ denote all the low rows on the exactly paired basis of the retained data, including its high columns. Write
$$
 W=\ker U_{\rm low}^t,\qquad f(w)=C_* U^t w\quad(w\in W).
$$
Here $C_*$ is the inverse pairing in second.md of the second-digit notes. Thus the low coordinates of $f(w)$ are the negatives of the reversed high coordinates of $U^t w$, and its high coordinates are zero. Use polynomial coordinates in $z$, so that $\Phi_n F$ below takes an input $F(X)$ in shifted coordinates. Empty spaces pose no conditions.

**Proposition.** The map $f$ identifies $W$ with the low kernel. If $f(w_-)=F$ and $f(w_+)=\Phi_n F$, then
$$
           w_+(x^n v)=w_-(v)\qquad (\deg v<g_-).                     \tag{1}
$$
In particular this restriction identifies the two $W$ spaces bijectively, and the paired Bocksteins $w^t\partial(f(w'))$ agree up to the factor $(-1)^n$. In the interval $m=P+b$, $1\le b<P/2$, both sides have the same interpolation basis and the same matrix $K_b$ after the sign normalization in §3.

## 1. Recovering the input from a covector

At either size $e$, use the rational functions from bockstein.md §1 of the second-digit notes. Every low kernel polynomial $f_0$ in the original variable $z$ has a unique function
$$
         H_0(z)=\sum_{i=0}^{e-1}\frac{h_i}{(z-1)^{i+1}}
$$
satisfying
$$
             H_0(z)-H_0(z+1)=
                  \left(\frac{z+1}{z(z-1)}\right)^e f_0(z).          \tag{2}
$$

Indeed (2) is precisely the partial fraction formula there. The interpolation output paired against $h=(h_i)$, without the common unit of bockstein.md (2), gives an element $w$ of $W$ by the cokernel isomorphism, and
$$
 \begin{aligned}
  w(v)&=\sum_{i<e} h_i(-1)^i [u^i]\frac{v(u-1)}{(u-1)^e}\\
      &=-\operatorname{Res}_{x=-1} H_0(-x)v(x)/x^e\\
      &=\operatorname{Res}_{x=0} (H_0(-x)-H_0(0))v(x)/x^e .
 \end{aligned}                                                         \tag{3}
$$
Residues refer to the indicated coordinate differential. The last line uses $\deg v\le e-2$, which removes the term at infinity and allows subtraction of the constant. It extends the formula to untruncated series without changing the tested output, as the coefficient at $e-1$ no longer contributes.

To identify $f(w)$ exactly, write $q$ for $w$ applied to the reduced digit map on arbitrary input polynomials in $z$, and set
$$
     A(t)=q\big(1/(t+z)\big)
$$
using expansion at infinity in $t$. For $e\ge2$, changing variables $x=-z$ in the last line of (3) for the first translate, and $x=-z-1$ for the second, gives
$$
     A(t)=-\sum_{z=0,-1}\operatorname{Res}
      \frac{H_0(z)-H_0(0)}{t-z}
         \left(\frac{z-1}{z(z+1)}\right)^e .                           \tag{4}
$$
Indeed the two digit weights are $((1+x)/(1-x))^e$ and its inverse. The second residue first has $H_0(z+1)$ in place of $H_0(z)$. Their difference has order at least $e$ at $-1$ by (2), so this replacement is valid. There is no pole at $z=1$ or residue at infinity. Summing the residues including $z=t$ yields
$$
        A(t)=-(H_0(t)-H_0(0))
                     \left(\frac{t-1}{t(t+1)}\right)^e .
$$

In the high basis polynomial from the introduction, halving the low-degree terms has no effect since $q$ kills them. Thus $f(w)(t)$ is given through degree $g-1$ by the negative of $q$ on that two-variable polynomial with second variable $t$. The terms with numerators depending only on $z$ have strictly negative Laurent powers at infinity separately, so we obtain the polynomial part of
$$
      -t^{2e}A(t)+(t-1)^{2e}A(t+1)
        =\left(\frac{t(t-1)}{t+1}\right)^e
                            (H_0(t)-H_0(t+1))=f_0(t).
$$
This verifies $f(w)=f_0$ with no scalar ambiguity. The input and output isomorphisms also prove bijectivity.

## 2. Restriction and Bocksteins

Use the polynomial $H(Y)$ from [the lift proof](lift.md) §2, taking $H=0$ for $m\ge P$. From that proof
$$
             \Phi_n F=(X-X^{-1})^n F+X^{-n}H(Y).
$$
The rational function corresponding to the reflected vector by (2) is
$$
               H_{0,+}(z)=H_{0,-}(z)+\frac{Y^m H(Y)}{(z-1)^{3P}} .    \tag{5}
$$
Indeed the added fraction is proper since $\deg H<P-m$ when nonzero, and it has pole order at most $3P-m=e_+$ since $z-1$ divides $Y$. Its difference at $z,z+1$ equals
$$
             \frac{Y^m H(Y)}{(z(z-1))^{3P}}
                =\frac{X^{3P}H(Y)}{Y^{e_+}},
$$
exactly the contribution required by (2) for the second term of the reflected vector.

The difference in (5) vanishes to order at least $m$ at zero. Applying (3) therefore gives (1). By (3) of the lift theorem,
$$
      w_+^t\partial_+(f(w'_+))
                     =(-1)^n w_-^t\partial_-(f(w'_-))
$$
for both covectors transported as in the proposition. The square on the cokernel is an isomorphism by the splitting there. In particular the radical corresponds exactly and the first kernels admit simultaneous degree-adapted coordinates.

## 3. Explicit coordinates for the interval

For $m=P+b$, $1\le b<P/2$, let
$$
  h_j=e_{P+j}+\sum_{\substack{i<P\\i-j\ {\rm odd}}}\binom ij e_i
          \qquad(0\le j<b)
$$
in interpolation coordinates at either size. The $e_i$ in this formula are standard basis vectors. Both sizes admit the same $h_j$ by (5). They span the interpolation kernel by bockstein.md §2 at the smaller size and the lift theorem. The matrix of $w_i^t\partial(f(w_j))$ at either size, with (3) defining $w_i$, is
$$
       -(-1)^e K_b,\qquad
  K_b(i,j)=[i+j\text{ even}]\,(i+j+2)\binom{i+j}i .
$$
Indeed the paired interpolation Bockstein is unchanged by zero extension because only the original leading block of bockstein.md (1) enters. The minus sign comes from (3) of that note, and the factor $(-1)^e$ from its (2). It follows that the radical at the larger size is again parametrized by $a\in\ker K_b$. At any argument $y=g-i$ retained on both sides, the evaluations on the two monomials at $i=g-y$ are identical by (1). Formula (3) also applies at the additional arguments upstairs, giving
$$
         w_j(x^{g-y})=(-1)^{-1-y}\sum_{i<e}(h_j)_i \binom{-1-y}i .
$$

For clarity, define
$$
             D_j(Y)=-[u^j]\frac{Y^b}{Y+u-u^3}\qquad (0\le j<b).
$$
The inputs corresponding to $h_j$ are
$$
        f_-(w_j)=X^nD_j(Y),\qquad f_+(w_j)=(X^2-1)^nD_j(Y).
$$
To check this put $a=X+1=z-1$ in the field. The function from $h_j$ is
$$
       H_0(z)=\frac{X^{P-1-j}-(X-1)^{P-1-j}}{2a^P}
                     +a^{-P-1-j}.
$$
Indeed the initial-block sum follows by extracting $u^j$ in the half-difference at $s=1,-1$ of
$\sum_{i<P}(s+u)^i a^{-1-i}=(1-(s+u)^P/a^P)/(a-s-u)$.
Subtracting the expression at $z+1$ and collecting the three powers gives
$$
       H_0(z)-H_0(z+1)=
           \frac{X^{2P}}{(X^2-1)^P}\sum_{s=0,\pm1}(X+s)^{-1-j}.
$$
The last sum is the coefficient of $u^j$ in $-1/(Y+u-u^3)$ by logarithmic differentiation of $(X-u)^3-(X-u)$. Now (2) gives the two input formulas. The lowest term of $D_j$ is $(-1)^{j+1}Y^{b-1-j}$, exhibiting the common triangular change of basis.

The [pairing check](check_pairing.py) uses the high columns and the two unnormalized digit terms to check the exact map and the sign of the Bockstein in this interval. See the [output](check_pairing.txt).
