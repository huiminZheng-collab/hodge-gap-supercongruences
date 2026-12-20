# A power series trace on the residue disks

We use $p$ odd, $d\ge3$, $\delta=d/2$, and the notations $Q,\Psi,U,\phi_b$ in the two-dimensional note. The computation here applies to **every integral polynomial $f$**, without a gap or ordinarity assumption. Write
$$
 \Psi(z)=z^{-\delta}P(1/z),\qquad
 \mathcal H_f(X)=\sum_{b=0}^{p-1}\phi_b(X)f(X+b),\qquad
 D_f=\left\lfloor\frac{(\delta-1)(p-1)+\deg f}{p}\right\rfloor.
$$

**Trace lemma.** For $i>D_f$, put $\alpha=i+1-\delta$. Then
$$
 \boxed{\ [X^i]\,(1-X^{p-1})^{-\alpha}P(p/X)\mathcal H_f(X)
                    \in p\alpha\mathbf Z_p .\ }                            \tag{1}
$$
The coefficient is convergent since the $X^{-j}$ term of $P(p/X)$ is divisible by $p^j$. For $\alpha=0$ this means exact vanishing. The factor $(1-X^{p-1})^{-\alpha}$ is important. Row divisibility in the original monomial basis does not follow formally from (1) when $p$ is small.

## 1. Twisted local expansions

Work modulo $p^M$ for an arbitrary positive integer $M$. Put $Y(X)=X-X^p$ and
$$
 R_t(T)=
 \prod_i\prod_{j=1}^{[a_i-1]_{p^t}}(T+j)
    \left(\prod_{0\le j<p^t}(T+j)\right)^{-\delta}.
$$
We use the formal twist $R_t(T)=Y(T)^{-\delta}A_t(T)$ with $A_t$ rational modulo $p^M$. Here are precise conventions, including half-integral $\delta$. Let $H_t=\prod_{0\le j<p^t}(T+j)$. Then $H_t/(-Y)^{p^{t-1}}\equiv1\bmod p$ in $\mathbf Z_p[T,1/Y]$. Expand its power $-\delta$ by the binomial series. Define
$$
 A_t(T)=
 \prod_i\prod_{j=1}^{[a_i-1]_{p^t}}(T+j)\,
 (-Y(T))^{-\delta(p^{t-1}-1)}
 \left(\frac{H_t(T)}{(-Y(T))^{p^{t-1}}}\right)^{-\delta}.
$$
This convention fixes the constant sign of the twist. The middle exponent is an integer. Thus $A_t$ lies modulo $p^M$ in $\mathbf Z_p[T,1/Y]$ and has degree at infinity at most $\delta(p-1)$, by the degrees of the products and the degree-zero final factor. The symbol $R_t$ below uses this convention, which differs from the untwisted display only by a common constant choice of fractional power.

On the disk of index $b$ write $T=X+b$. Use the Laurent expansion with $X$ a unit for $p$-adic congruences, and with factors prime to $X$ expanded at zero. More precisely the coefficient ring modulo $p^M$ is $(\mathbf Z/p^M)((X))$, with only finitely many negative powers at each precision. Define the local expression of $Y(T)^{-\delta}$ by $X^{-\delta}(Y(X+b)/X)^{-\delta}$. The exponent here is applied first to the unit $1-X^{p-1}$ by formal binomial expansion and then to the remaining quotient congruent to 1 modulo $p$. For $p\nmid2$ this is the unique branch reducing to the chosen branch at $X=0$ modulo $p$. All derivatives below include the formal power $X^{-\delta}$.

With this convention,
$$
 R_t(X+b)=X^{-\delta}c_t P_{t-1}(p/X)
                  V_t(X)\prod_{j=0}^{b-1}
 \frac{\prod_i(X+j+1+[a_i-1]_{p^t})}{(1+X+j)^d}
 \left(\frac{X+j}{X+j+p^t}\right)^\delta,                                 \tag{2}
$$
where the final power is included for each $j$ in the product, $c_t$ is a $p$-adic unit, $P_{t-1}$ is the normalized expansion of the previous approximant at infinity and $V_t(0)=1$. In fact, at $b=0$ separate the factors indexed by multiples of $p$ in numerator and denominator. The counts in each numerator are $[a_i'-1]_{p^{t-1}}$ for the primed parameters, so these factors give $X^{-\delta}P_{t-1}(p/X)$. Normalizing the units from the remaining factors by their constant terms gives
$$
 V_t(X)=
 \frac{\prod_i\prod_{1\le j\le[a_i-1]_{p^t},\,p\nmid j}(1+X/j)}
      {\prod_{1\le j<p^t,\,p\nmid j}(1+X/j)^\delta}.
$$
For absolute clarity, the denominator in the twist at $b=0$ can be factored using $H_t=X^{p^{t-1}}H^*_t(X)\prod_{1\le j<p^t,\,p\nmid j}(1+X/j)\prod_{1\le j<p^t,\,p\nmid j} j$, with $H^*_t\equiv1\bmod p$ the product of $1+j/X$ over positive multiples of $p$. The product of the unit constants divided by $(-1)^{p^{t-1}}$ is congruent to $1\bmod p$, allowing the binomial power. All resulting constants and integral signs are in $c_t$.

For the other disks the ratio $R_t(T+1)/R_t(T)$ is exactly the factor displayed for one $j$ in (2). This follows by shifting the products. In the half-integral case the squares agree and the sign is fixed by reduction modulo $p$, since $Y(T+1)/Y(T)\equiv1\bmod p$ and $H_t(T+1)/H_t(T)\equiv1\bmod p$ on the Laurent annulus. Passing to the coefficientwise limit after division by $c_t$ gives
$$
       c_t^{-1} R_t(X+b)\longrightarrow X^{-\delta}P(p/X)\phi_b(X).
$$
For $V_t$, the denominator tends to 1 by complete blocks modulo every fixed power of $p$ and the numerator tends to $\phi_0$ by the digit formula. The negative-power tails are uniformly small in each fixed $p$-adic precision. This justifies the coefficientwise limit also after multiplication by an integral power series.

## 2. Replacing translates by the roots of a single equation

For $0\le b<p$, let $T_b$ be the unique solution in $\mathbf Z_p[[X]]$ of
$$
              Y(T_b)=Y(X),\qquad T_b\equiv X+b\bmod p.
$$
Existence and uniqueness follow from the $p$-adic lifting criterion, since $Y'(T)\equiv1\bmod p$. Let $W(T)=R_t(T)f(T)$ with the above twist. Write $T_b=X+b+h_b$ with $h_b\in p\mathbf Z_p[[X]]$. Then
$$
 W(T_b)dT_b-W(X+b)dX=d\left(\sum_{j\ge0}
        \frac{h_b^{j+1}}{j+1}\,\frac{W^{(j)}(X+b)}{j!}\right).             \tag{3}
$$
This is Taylor's formula followed by differentiation, with $h_b$ also varying. The divided derivatives are integral Laurent series with the same twist, since each generalized binomial coefficient has integral upper argument in $\mathbf Z_p$. The displayed primitive therefore lies in $pX^{-\delta}$ times the integral Laurent ring, as $j+1-v_p(j+1)\ge1$ and this bound tends to infinity. The formula can be applied at all finite precisions using the compatible lifts of the expansions. In particular there is no assumption that an arbitrary integral differential has an integral primitive.

On summing the first terms on the left of (3) one obtains
$$
  Y(X)^{-\delta}\,C_{t,f}(Y(X))\,dY(X),\qquad
  C_{t,f}(Y)=\sum_{Y(T)=Y}\frac{A_t(T)f(T)}{1-pT^{p-1}} .
$$
Modulo $p^M$ this is a Laurent polynomial in $Y$ of degree at most $D_f$. Indeed $C_{t,f}$ is the negative of the coefficient of $T^{p-1}$ in the remainder of $A_t(T)f(T)$ modulo $T^p-T+Y$, by Lagrange interpolation at the roots, which have unit pairwise differences. To handle denominators, clear a power $Y^q$ and use the numerator of degree at most $\delta(p-1)+\deg f+pq$. Reducing $T^p$ to $T-Y$ does not increase the weight for $T$ of weight one and $Y$ of weight $p$. Taking the indicated coefficient and removing $Y^q$ proves the degree bound.

To extract (1), multiply the sum identity of (3) by $Y(X)^{-\alpha}$ and take $[X^{-1}]$ on differentials. The Laurent polynomial term contributes $[Y^i]C_{t,f}=0$ by invariance of formal residue under the change of parameter $Y=X-X^p$. For a primitive $H$ on the right of (3), integration by parts gives
$$
   \operatorname{Res}\big(Y^{-\alpha}dH\big)=
      \alpha\,\operatorname{Res}\big(HY^{-\alpha-1}dY\big)
          \in p\alpha\mathbf Z_p .
$$
All total exponents at this point are integers because $\delta+\alpha=i+1$. Divide by $c_t$ and pass to the limit in (2) to obtain (1).

## 3. Where a monomial row may still lose a digit

For $\alpha\ne0$ put $J_j=[X^j]P(p/X)\mathcal H_f(X)$. Then (1) reads
$$
     J_i+\sum_{k\ge1}\binom{\alpha+k-1}{k}J_{i-k(p-1)}
                                  \in p\alpha\mathbf Z_p .
$$
The coefficients in the sum equal $\alpha\binom{\alpha+k-1}{k-1}/k$. If $k$ is prime to $p$ the term is already in $\alpha\mathbf Z_p$. Also $v_p(J_j)\ge\max(0,-j)$, so a term for $p\mid k$ can cost precision only if $i-k(p-1)>-v_p(k)$. In particular
$$
  i>D_f,\quad i<p(p-1)\quad\Longrightarrow\quad J_i\in\alpha\mathbf Z_p .
$$
The same conclusion holds when $\alpha=0$ by (1). Beyond this range the lower terms with $p\mid k$ require a separate argument.

## 4. Extension to the self-dual lattice

The same conclusion (1) holds for **every $i>\delta-1$** and every input in the lattice generated by $z^j$ for $j<g=\lfloor(d-1)/2\rfloor$ and the columns $C_j(z)=[y^j]C(z,y)$ for $0\le j<g$ of the pairing kernel. There is no upper bound on $d$ here.

For the low monomials $D_f<\delta-1$ already. For a column put $\epsilon=(-1)^d$ and $\kappa=-\epsilon(-1)^j$. Expanding in $y$ at zero gives
$$
 C_j(T)=\kappa\left(T^{d-1-j}-\frac{Q(T)}{(T+1)^{j+1}}\right)+r(T),
 \qquad
 r(T)=[y^j]\left(\frac{y^d}{T+y}-\frac{Q(y)}{T+1+y}\right).
$$
The remainder has degree at infinity at most $-1$ and poles only at $T=0,-1$, hence belongs to $\mathbf Z_p[T,1/Y]$. With the half-power conventions in §1 and any $t\ge M$ we have
$$
       (T+1)^d R_t(T+1)\equiv Q(T)R_t(T)\pmod{p^M}
$$
in the twisted rational ring. Indeed this is the ratio in (2), using $T$ and $T+1$ invertible after inverting $Y$. Consequently, with $Z_t(T)=\kappa T^{d-1-j} R_t(T)$,
$$
      R_t(T) C_j(T)\equiv Z_t(T)-Z_t(T+1)+R_t(T)r(T)\pmod{p^M}.
$$
On summing over $T=X+b$, the difference telescopes to $Z_t(X)-Z_t(X+p)$. As a differential this is the derivative of a primitive divisible by $p$, by (3) with the constant displacement $p$. For the remaining rational term the same trace proof applies after clearing a power of $Y$ in the numerator calculation. Its bound is $\lfloor((\delta-1)(p-1)-1)/p\rfloor<\delta-1$. Taking residues as in §2 proves the stronger assertion.

The low terms in §3 cannot always be deleted even on this lattice. For example take $p=3$, $d=8$, $f=1$ and any allowed ordinary data. At $i=6$ we have $\alpha=3$. Modulo 3 the terms with $k=1,2$ vanish and the term with $k=3$ is $10J_0$. All higher terms have negative index, so $J_6\equiv-J_0\ne0\bmod 3$. The obstruction starts exactly at the endpoint $i=p(p-1)$ of §3. For instance eight half parameters are ordinary there. Failure of this stronger row divisibility does not imply failure of the congruence of truncated sums.

## 5. Numerical checks independent of the trace construction

Run [check_trace.py](check_trace.py) with Python 3.10 or later. The [output](check_trace.txt) records 3,686 coefficient checks for sixteen choices of $(p,d,\alpha)$, including 73 covered specifically by §4. The inputs are the constant, linear and highest monomials and three columns of the kernel. No two-dimensional factor hypothesis is used. The last column counts 181 instances in which removing $(1-X^{p-1})^{-\alpha}$ would even violate the weaker divisibility by $\alpha$ at the tested precision.

The script computes $P_j$ from the triangular equations for $(1+T)^\delta P(T/(1+T))=P(T)\prod_i(1+a_iT)$ over the rationals. It recovers the digit series from the values of $Uf$ at $0,\dots,n-1$ by Newton interpolation, using $n+v_p((n-1)!)$ digits. The omitted terms of degree $\ge n$ have coefficients divisible by $p^n$, so reduction modulo the monic product of node factors keeps that precision. The interpolation polynomial is thus correct modulo $p^n$. Division of row $i$ by $p^i$ leaves at least six digits on all the rows used. The products are evaluated modulo $p^6$, sufficient for the indicated tests with required depth capped at six, including the zero condition when $\alpha=0$. The numerical checks are independent of the polynomial trace argument, but they do not check an identity to infinite precision.
