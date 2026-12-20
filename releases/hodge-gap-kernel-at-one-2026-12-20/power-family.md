# A linear kernel at prime-power orders and the geometric obstruction

**Proposition.** Let $(p,m)$ be one of $(5,3),(5,4),(7,3)$. Put $d=p^k$, $k\ge1$, and take $d-2$ halves and the pair $a=1/m,1-a$. Use the digit notation at $+1$. These are ordinary examples with
$$
         \mathcal J(z-1/2)=0,\qquad q_{10}\ne0 .
$$
Both preliminary principal minors in the three-row test vanish, but the standard truncation fails already at precision two in the first layer. In fact **no actual local extreme factor of gap at least two exists** under the hypotheses of the small-prime notes. Thus the linear kernel and the principal minors alone cannot supply a geometric example.

## 1. The reduction modulo $p$

Let $h=(p-1)/2$, $P_h(Y)=\binom{Y+h}{h}$, and $D_0$ the digit polynomial. The two partial block lengths of the exceptional pair are $h-1,h+1$. Therefore
$$
                D_0(Y)=-P_h(Y)^{p^k}\frac{Y+1/2}{Y-1/2}
                  \quad\text{over }\mathbf F_p .
$$
The apparent denominator cancels. In the translates $Y=X+b$, the factor $P_h(Y)^{p^k}$ equals $P_h(X^{p^k}+b)$. Since $h+1<p-1$, summing over $b$ kills the product with $Y+1/2$, proving the claimed kernel. For $\mathcal J(1)$ divide $P_h(X^{p^k}+b)$ by $X+b-1/2$ in the variable $b$. The polynomial quotient contributes zero, and the sum of the reciprocals is $-1/(X^p-X)$ by logarithmic differentiation. Hence
$$
                     \mathcal J(1)=
        \frac{P_h(1/2+X^{p^k}-X)}{X^p-X}.
$$

Write $U1(z)=\mathcal H_1(pz)$. Through degree $d-2$ its normalized series $\mathcal H_1(X)$ reduces to
$$
          \frac{u}{1-X^{p-1}}\prod_{j=1}^{h-1}(1+X/j),
            \qquad u=\frac{(-1)^{h-1}}h .
 \tag{1}
$$
Indeed the usual prefactor $(1-X^{p-1})^{-d/2}$ reduces to one in these degrees by Frobenius. Replacing $X^{p^k}-X$ by $-X$ in the numerator changes the quotient only from degree $d-1$ on. Thus $(q_{00},q_{10})=(2,2)$ at five and $(5,4)$ at seven. Also $q_{i1}=q_{i0}/2$ for all $i$. This proves both principal minor conditions and $q_{11}\ne0$. By the three-row calculation the first standard error divided by $p$ reduces to $-q_{11}$. For $k=1$ the large-prime theorem at $p=d$ therefore rules out an actual gap of at least two.

## 2. A test in the last two rows

For the rest of the proof let $k\ge2$, $w=d-1$, $\delta=d/2$, $s=(a-1/2)^2$ and
$$
 Q(z)=(z+1/2)^d-s(z+1/2)^{d-2},\qquad Q_i=[z^{d-i}]Q(z).
$$
Write $\lambda$ for the unit left eigenfunctional of the polynomial transfer $B$, normalized by $\lambda(1)=1$, and put
$$
 c_0=1-\delta,\qquad L_1=\delta-1-Q_2+(\delta-2)\lambda(z).
$$
By the explicit pairing identity in the small-prime notes, any actual extreme factor of gap at least two requires
$$
 E=c_0[z^{w-2}]B1-L_1[z^{w-1}]B1=0 .                                  \tag{2}
$$
The scalar in the tail contribution satisfies
$$
            v_p(c_0Q_3-L_1Q_2)=1.                                      \tag{3}
$$
Indeed $Q_2\equiv-s$, $Q_3\equiv s\bmod p^2$, and $c_0Q_3-L_1Q_2\equiv s(s-2\lambda(z))\bmod p^2$. By the integral extension of $\lambda$ to the digit operator and the normalized rows,
$$
 \lambda(z)\equiv\frac{\sum_{b<p} b A_b}{F(p)}\pmod{p^2}.
$$
To see this, apply the extended functional to $Uz$ and $U1$. The first-order correction terms are $p q_{11}\lambda(z)$ and $p q_{10}\lambda(z)$, respectively. They cancel in the ratio modulo $p^2$ because $\lambda(z)\equiv q_{01}/q_{00}=1/2$ and $q_{11}=q_{10}/2$. In these short sums the terms at $b>h$ vanish modulo $p^2$. For $b\le h$ the half-factor is a unit and its exponent $p^k-2$ can be replaced by $p-2$ modulo $p(p-1)$. The resulting table is independent of $k$.

| $p$ | $m$ | $s\bmod p^2$ | $\lambda(z)\bmod p^2$ | $(s-2\lambda(z))\bmod p^2$ |
|---:|---:|---:|---:|---:|
|5|3|16|18|5|
|5|4|11|3|5|
|7|3|15|46|21|

## 3. The exact loss in the first tail

In $U1=B1+\mathcal D f$, with $\mathcal D f=z^df(z)-Q(z)f(z+1)$, we claim
$$
             v_p(f(0))=w+1-k,\qquad f-f(0)\in p^w\mathbf Z_p\langle z\rangle .
 \tag{4}
$$
Use the series $\Psi=z^{-\delta}P(1/z)$ and put
$$
        J_i=[X^i]P(p/X)\mathcal H_1(X),\qquad P(0)=1 .
$$
The power series trace lemma from the small-prime notes at $i=w$ gives
$$
        J_w+\sum_{r\ge1}\binom{\delta+r-1}{r}J_{w-r(p-1)}
                         \in p^{k+1}\mathbf Z_p .                       \tag{5}
$$
Indeed $w>(\delta-1)(p-1)/p$ and $w+1-\delta=\delta$. For $r>w/(p-1)$ the index is negative and at most $-(p-1)$, so these terms are zero modulo $p^2$ by $v_p(J_i)\ge\max(0,-i)$. Among the remaining positive $r$, the only one with $v_p(r)\ge k-1$ is $r=p^{k-1}$. Every other term is divisible by $p^2$ by extracting $\delta/r$ from its binomial coefficient. At $r=p^{k-1}$ the binomial is $(\delta/r)\prod_{j=1}^{r-1}(1+\delta/j)\equiv p/2\bmod p^2$. The index is $p^{k-1}-1$, and $J_{p^{k-1}-1}\equiv u\bmod p$ by (1). Consequently
$$
                         J_w\equiv-pu/2\bmod p^2 .
$$

To translate this into (4), apply the Laurent primitive used in the small-prime rank-two proof, without any rank assumption. In degrees at least $\delta-1$ the input $\Psi U1$ has terms $p^{w+n}J_{w+n}z^{\delta-1+n}$ for $n\ge0$. A discrete primitive in degrees at least $\delta$ for $1-\exp(\partial)$ is obtained by retaining those degrees in
$$
        -\frac{\partial}{\exp(\partial)-1}
              \sum_{n\ge0}\frac{p^{w+n}J_{w+n}}{\delta+n}z^{\delta+n}.
$$
Here $\partial=d/dz$. Divide by $z^d\Psi$ and take nonnegative powers to obtain $f$. Derivatives of order $1\le j\le n$ cancel $\delta+n$ and the coefficient of order $j$ in the operator loses at most $j/(p-1)$ digits, so all those contributions are divisible by $p^w$. For $n\ge1$ one has $v_p(\delta+n)\le n$. For $n<k$ this follows from $v_p(n)<k$, and for $n\ge k$ from $p^{n+1}>p^k+2n$. Hence the undifferentiated terms with $n\ge1$ are also in $p^w$. These coefficientwise sums converge since the loss for the undifferentiated terms grows at most logarithmically. Only $n=0$ can contribute below $p^w$, and its contribution is the constant $-p^wJ_w/\delta$. This proves (4).

## 4. Contradiction and the two initial exponents

By (1) the coefficients of $\mathcal H_1$ in degrees $w-2,w-1$ vanish modulo $p$, since their residues $p-3,p-2$ modulo $p-1$ exceed $h-1$. Thus their unnormalized contributions to (2) have valuation at least $w-1$. By (4),
$$
                E=(c_0Q_3-L_1Q_2) f(0)+O(p^{w-1}).
$$
For $k\ge4$ the first term has valuation exactly $w+2-k<w-1$ by (3). This gives the desired contradiction.

For $k=2,3$ the [finite calculation](power_family.py) gives the following [nonzero residues](power_family.txt).

| $p$ | $m$ | $E/p^{w-2}\bmod p^3$ at $k=2$ | at $k=3$ |
|---:|---:|---:|---:|
|5|3|90|75|
|5|4|15|75|
|7|3|168|322|

For reproducibility run **python -B power_family.py**. Here are the precision details.

* The coefficient ring for $\mathcal H_1$ is $(\mathbf Z/p^4)[X]/X^{w+4}$. For $\phi_0$ use the normalized products of $(1+X/j)$ over $1\le j\le [v-1]_{p^4}$ with $p\nmid j$ for each upper parameter $v$, and an additional complete unit block of length $p^4$ with exponent $-\delta$. Indeed reducing the products at level $l\ge4$ to this ring gives exactly $\delta(p^{l-4}-1)$ complete blocks by complementarity. Passing to the limit gives the stated exponent. It suffices to take this exponent modulo $p^{k+4}$ since $w+4<p^{k+1}$ and for $1\le j<w+4$ the coefficient $\binom{p^{k+4}}{j}$ has valuation at least $k+4-v_p(j)\ge4$. The digit recurrence then gives $\mathcal H_1$.
* Scale the polynomial reduction by $p^{-(w-2)}$. The retained terms of degrees $w+j$ lose at most $\lfloor\log_p(d+2j)\rfloor\le3$ digits for $0\le j\le3$. Thus the precision after scaling and division is at least $4+2-3=3$ digits. Omitted terms with $j\ge4$ retain $2+j-\lfloor\log_p(d+2j)\rfloor\ge3$ digits by the same bound at $j=4$ and growth by at most one per step. The direct terms in degrees $w-2,w-1$ have at least four digits.
* The scaled top coefficient is integral by (4) and the original digit-row bound. Compute $\lambda(z)\bmod p^3$ as $\sum_{b<p^3} bA_b/F(p^3)$ by the normalized dual iteration through three steps. This suffices for the table.
