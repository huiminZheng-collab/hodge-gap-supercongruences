# An integral row correction in every dimension

Use the notation of the special fiber at $+1$, with $d\ge3$, $w=d-1$, $D=d-2$, $\delta=d/2$, $g=\lfloor(d-1)/2\rfloor$, $e=\lfloor d/2\rfloor$ and $p$ an odd prime not dividing the common denominator. All upper parameters are in $(0,1)$ and form a full multiset of rational orbits. Set
$$
 I_-=\{0,\ldots,g-1\},\quad I_+=\{e,\ldots,D\},\quad
 I=I_-\cup I_+,\qquad
 \alpha_i=i+1-\delta,\quad h_i=i+\mathbf1_{i\ge e}.
$$
The two index sets are exchanged by $i\mapsto D-i$. The subscript on $\alpha_i$ in this note refers to a shifted index, not an upper parameter.

Recall $Q(z)=\prod_v(z+v)$, $\mathcal D f=z^df(z)-Q(z)f(z+1)$ and the kernel
$$
 C(x,y)=\frac{y^d-(-1)^d x^d}{x+y}
       -\frac{Q(y)-(-1)^d Q(x)}{x+y+1}.
$$
Write $b_i=z^i$ on $I_-$ and $b_i=[y^{D-i}]C(z,y)$ on $I_+$. Let $L^\natural$ denote their $\mathbf Z_p$-span, a lattice of the weight-$w$ part $V$. We use $B^\natural$ for the matrix of the digit transfer $B=\Pi U$ in this basis. The inputs are the kernel, lattice and power series trace lemmas from the small-prime note. In particular for $f\in L^\natural$:
* $Uf(z)=H(pz)$ with $H=\mathcal H_f\in\mathbf Z_p[[X]]$, and $Uf-Bf\in p^g\mathcal D\mathbf Z_p\langle z\rangle$.
* In $Bf=\sum_{i\in I}y_i b_i$ we have $y_i\in p^{\min(i,g)}\mathbf Z_p$.
* The determinant valuation on $V$ is $\sum_{i\in I}h_i$, and the trace divisibilities in §2 below hold for all $i\in I_+$ and above.

**Theorem.** In all dimensions there is a matrix $R$ supported only on rows $i\in I_+$ and columns $k\in I_-$ with
$$
    B^\natural=(1+R)\operatorname{diag}(p^{h_i})M,\qquad
                       M\in\mathrm{GL}_{2g}(\mathbf Z_p).                  \tag{1}
$$
An explicit choice depending only on $d,p,Q$ is given below. It satisfies
$$
\begin{split}
 v_p(R_{ik})&\ge\min_{r\ge1}\{\max(i-k,r(p-1))-v_p(r)\}\ \ge p-1,\\
 v_p(R_{ik})&\ge \max(g-k,i-g+1) .
\end{split}                                                              \tag{2}
$$
The second estimate will use the high output index. No ordinarity or factor assumption occurs. This is a correction of the **output** lattice. The original filtered basis is retained for inputs. In particular (1) alone is not a claim of integral filtered splitting or of the sharp congruence for every gap.

## 1. High coordinates by a Laurent primitive

Use the integral series
$$
  \Psi(z)=z^{-\delta}P(1/z),\qquad
  (z+1)^d\Psi(z+1)=Q(z)\Psi(z),\qquad P(0)=1,\qquad
     V_m=[T^m]P(T)^{-1}.
$$
For a polynomial $h$ define $F_h$ by solving $\mathcal D F_h=h$ in degrees at least $e$, keeping in $F_h$ only degrees at least $e-w$. This finite triangular solution is well defined for Laurent polynomials, since $\mathcal D z^{i-w}$ has leading term $-\alpha_i z^i$ and $\alpha_i>0$ for $i\ge e$. It vanishes on polynomials of degree less than $e$. If $h=\mathcal D f$ with $f$ polynomial, then $F_h=f$. The kernel gives
$$
       b_i=\kappa_i\mathcal D z^{i-w}+O(z^{-1}),\qquad
                      \kappa_i=-(-1)^i                                  \tag{3}
$$
at infinity. Indeed expand the two denominators in the kernel at $y=0$, retaining the numerator terms independent of $y$; the omitted contributions have negative degree in $z$. It follows that $[z^{i-w}]F_h$ for $i\in I_+$ equals $\kappa_i$ times the corresponding high coordinate of $\Pi h$. If $d$ is even we may augment the basis temporarily by the missing monomial $z^g$, which has degree $<e$. This applies to arbitrary polynomial truncations of $Uf$, even when their individual projections are not in $V$.

For a series $H\in\mathbf Z_p[[X]]$ put
$$
                 J_j(H)=[X^j]P(p/X)H(X),\qquad j\in\mathbf Z.
$$
These coefficients satisfy $v_p(J_j)\ge\max(0,-j)$. For the input $H=\mathcal H_f$ and $i\in I_+$ we claim
$$
      \kappa_i p^{-i}y_i
         \equiv-\sum_{m\ge0}p^m V_m\,\frac{J_{i+m}(H)}{\alpha_{i+m}}
                              \pmod{p\mathbf Z_p}.                        \tag{4}
$$
This congruence is in $\mathbf Q_p$; the two sides individually need not be integral.

For polynomial $H$ the terms of $\Psi(z)H(pz)$ of degree at least $e-\delta$ are
$\sum_{j\ge e}p^j J_j(H)z^{j-\delta}$. Since $\Psi\mathcal D=(1-E)z^d\Psi$, with $E$ translation by $1$, a discrete primitive in the required degrees is
$$
              -\frac{\partial}{\exp(\partial)-1}
                    \sum_{j\ge e}p^j\frac{J_j(H)}{\alpha_j}z^{\alpha_j},
              \qquad \partial=d/dz.
$$
Divide by $z^d\Psi$ and keep degrees at least $e-w$ to recover $F_{H(pz)}$. The constant term of the operator in $\partial$ gives the right side of (4). A term of order $s\ge1$ cancels the denominator $\alpha_j$ by differentiation. Its scalar coefficient has valuation at least $-s/(p-1)$ by formal inversion of $(\exp T-1)/T$. To contribute in row $i$ it needs $j\ge i+s$, so even after division by $p^i$ its valuation is at least $j-i-s/(p-1)>0$. This proves the formula for polynomials. For general $H=\mathcal H_f$, apply it to partial sums. The positive-order terms have a uniform linear gain in $j-i$ and the constant-order terms a loss at most logarithmic. The projections of the partial sums converge by the division bound of the small-prime note. This proves (4) with no inverse of $\mathcal D$ on the entire Tate algebra.

## 2. Separating the low terms

Write $Y=X-X^p$. For any $H\in\mathbf Z_p[[X]]$ define
$$
 T_\ell(H)=[X^\ell]\,(1-X^{p-1})^{-\alpha_\ell}P(p/X)H(X)
     =\sum_{u\ge0}\binom{\alpha_\ell+u-1}{u}J_{\ell-(p-1)u}(H).
$$
These are exactly the coefficients in
$$
 X^{-\delta}P(p/X)H(X)\,dX
       =Y^{-\delta}\sum_{\ell\in\mathbf Z} T_\ell(H)Y^\ell\,dY .
$$
This follows by formal residue after multiplying by $Y^{-\alpha_\ell}$. All such Laurent identities are first read modulo an arbitrary power of $p$, where only finitely many negative powers occur. The half-integral prefactors are expanded by the binomial convention. For $H=\mathcal H_f$ with $f\in L^\natural$, the power series trace lemma, §4, gives
$$
            T_\ell(H)\in p\alpha_\ell\mathbf Z_p\qquad(\ell\ge e).
$$
If $d$ is even, the intervening term $T_g(H)=J_g(H)=0$ by the vanishing of the residue $\Lambda(Uf)=p^g J_g(H)$ on the pure part.

For $j\ge e$, comparison of coefficients in this differential identity now gives
$$
 \frac{J_j(H)}{\alpha_j}
      =\sum_{\substack{\ell\le j,\ j-\ell=(p-1)r\\\alpha_\ell\ne0}}
       (-1)^r\frac{\binom{\alpha_\ell}{r}}{\alpha_\ell}T_\ell(H).          \tag{5}
$$
Indeed $Y^{\ell-\delta}dY=d(Y^{\alpha_\ell}/\alpha_\ell)$. Terms with $\ell\ge e$ belong to $p\mathbf Z_p$. Define the remaining sum for arbitrary $H$ by
$$
 \mathcal E_j(H)=
   \sum_{\substack{\ell<g,\ j-\ell=(p-1)r\\r\ge1}}
       (-1)^r\frac{\binom{\alpha_\ell-1}{r-1}}{r}\, T_\ell(H),
 \qquad
 \mathcal W_i(H)=\sum_{m\ge0}p^m V_m\,\mathcal E_{i+m}(H).
$$
Each rational scalar multiplying $T_\ell$ in $\mathcal E_j$ has valuation at least
$$
                 -\min\big(v_p(r),v_p(\alpha_\ell),v_p(\alpha_j)\big).   \tag{6}
$$
Use the two binomial forms in (5) and $\alpha_j=\alpha_\ell+(p-1)r$. This also proves convergence of both sums, since the denominator loss is at most logarithmic in the indices, whereas $T_\ell$ has valuation at least $\max(0,-\ell)$.

We may replace $H$ in $\mathcal W_i(H)$ by
$$
                         H_-(X)=\sum_{k<g,\ k\ge0} p^{-k}y_k X^k
$$
at a cost in $p\mathbf Z_p$. In fact the lattice estimates give
$[X^k]\,(H-H_-)\in p^{\max(0,g-k)}\mathbf Z_p$ for all $k\ge0$, since both the omitted high basis vectors in $Bf$ and the tail in $Uf$ have integral polynomial or series coefficients divisible by $p^g$. Multiplication by $P(p/X)$ and then the nonnegative binomial series yields
$$
               T_\ell(H-H_-)\in p^{g-\ell}\mathbf Z_p
                                      \qquad(\ell<g).
$$
But $v_p(\alpha_\ell)<g-\ell$ there, as $0<2|\alpha_\ell|\le 2(g-\ell)<p^{g-\ell}$. This proves the replacement by (6). Combining with (4)–(5) gives
$$
                \kappa_i p^{-i}y_i\equiv-\mathcal W_i(H_-)
                                          \pmod{p\mathbf Z_p}.
$$

## 3. The explicit correction

Define, precisely for $i\in I_+$ and $k\in I_-$,
$$
                         R_{ik}=-\kappa_i p^{i-k}\mathcal W_i(X^k),       \tag{7}
$$
and set all other entries to zero. Then the high coordinate of $(1-R)B^\natural$ in row $i$ is divisible by $p^{i+1}$ on every input. Its low rows are unchanged and divisible by $p^i$. We have $R^2=0$. By the determinant valuation, division by these exact row factors leaves a unimodular matrix $M$. This proves (1).

For clarity, the individual terms in (7), apart from the constant $-\kappa_i$, have the form
$$
 p^{i-k+m+b} V_m P_b
  \frac{(-1)^r}{r}\binom{\alpha_\ell-1}{r-1}
            \binom{\alpha_\ell+u-1}{u},                                 \tag{8}
$$
where $P_b=[T^b]P(T)$, $m,b,u\ge0$, $r\ge1$,
$$
         \ell=i+m-(p-1)r=k-b+(p-1)u<g .
$$
In particular $i-k+m+b=(p-1)(r+u)$. This proves the first line of (2). The factor with denominator $r$ also has valuation at least $-v_p(\alpha_{i+m})$ by (6), and $v_p(\alpha_{i+m})\le i+m-g$, using $2a+1\le3^a$ for $a\ge0$. Hence (8) has valuation at least $g-k$. The bound $v_p(\alpha_\ell)\le g-\ell-1$ gives at least $i-g+1$ by the formula for $b$. Both remaining bounds follow.

For computations there is a sharper stepwise estimate. Let $q=\lceil(i-k)/(p-1)\rceil$. Then
$$
               v_p(R_{ik})\ge q(p-1)-\lfloor\log_p q\rfloor .             \tag{9}
$$
Indeed $r+u\ge q$ in (8), and $a(p-1)-\lfloor\log_p a\rfloor$ increases strictly for positive integers $a$. Only finitely many blocks $r+u$ are therefore needed for any prescribed precision.

## 4. A finite difference formula for each block

Let $n=p-1$, fix $m,b\ge0$, and suppose $i-k+m+b=nq$. Otherwise no such term occurs. Put
$$
               a=k-b,\qquad L=\left\lfloor\frac{g-1-a}{n}\right\rfloor .
$$
Since $a<g$ and $a+nq=i+m\ge e$, we have $0\le L<q$. Grouping all the terms (8) for these $m,b$ gives, still apart from $-\kappa_i$,
$$
   p^{nq}V_m P_b\,\frac{(-1)^q}{q}
       \sum_{u=0}^{L}(-1)^u\binom qu\binom{\alpha_a+p u-1}{q-1}.          \tag{10}
$$
Indeed $r=q-u$ and $\alpha_\ell=\alpha_a+nu$. The scalar identity used here is
$$
 \frac1r\binom{\alpha_\ell-1}{r-1}
        \binom{\alpha_\ell+u-1}{u}
  =\frac1q\binom qu\binom{\alpha_\ell+u-1}{q-1},
$$
by multiplication of consecutive factors. The total loss in block $q$ is thus at most $v_p(q)$, even when some individual terms of (8) have larger denominators. If $1\le q\le p$ the sum modulo $p$ equals
$$
                  (-1)^L\binom{q-1}{L}\binom{\alpha_a-1}{q-1}
$$
by the partial alternating binomial identity. More generally when $q=p^s$ the sum modulo $p$ equals $\binom{\alpha_a-1}{p^s-1}$, since only $u=0$ can contribute. This is $1$ if $\alpha_a\in p^s\mathbf Z_p$ and $0$ otherwise. These assertions describe terms of the correction before the optional symmetrization below.

## 5. A normalization preserving the pairing exactly

One may use a filtered integral basis in which the inverse pairing matrix is
$$
                 C_*=\begin{pmatrix}0&\eta J\\J&0\end{pmatrix},
          \qquad \eta=(-1)^{d-1},
$$
where $J$ reverses the order of $g$ coordinates. In that basis one can additionally require the correction $1+R$ and the unimodular matrix $M$ in (1) both to preserve $C_*$ exactly.

Indeed the original inverse pairing matrix is
$C^\natural=\left(\begin{smallmatrix}A&\eta J\\J&0\end{smallmatrix}\right)$
with $A^t=\eta A$. Add low basis vectors to high ones using the change of basis
$$
                   W=\begin{pmatrix}1&AJ/2\\0&1\end{pmatrix}.
$$
Then $W^{-1}C^\natural W^{-t}=C_*$. The output low coordinates change by multiples of $p^g$ on the whole input lattice, whereas the high coordinates are unchanged. The original correction still gives (1), because $v_p(R_{ik})\ge i-g+1$ makes this change vanish modulo $p^{i+1}$ in each corrected high row.

Write $D_h=\operatorname{diag}(p^{h_i})$. The original similitude identity in the new basis yields
$$
      M C_* M^t=p^w D_h^{-1}(1-R)C_*(1-R)^t D_h^{-1}.
$$
Integrality of the high-by-high block gives, at row $i$ and column $D-k$,
$$
                R_{ik}+\eta R_{D-k,D-i}\in p^{i-k+1}\mathbf Z_p .
$$
Thus we may replace $R_{ik}$ by $(R_{ik}-\eta R_{D-k,D-i})/2$ without changing the corrected divisibility, because a low output coordinate of index $k$ is in $p^k\mathbf Z_p$. For this replacement $(1-R)C_*(1-R)^t=C_*$. The claimed identity $MC_*M^t=C_*$ follows since $h_i+h_{D-i}=w$. The step bounds in (2) and (9) are retained, also directly from the precision of the replacement.

For even $d$ the second bound of (2) can be strengthened to $\max(g-k+1,i-g+1)$, since $\alpha_{i+m}=i+m-g$ is then a positive integer of valuation at most $i+m-g-1$. For odd $d$ the uniform bound $g-k$ can be attained.

## 6. Weighted Cauchy matrices in the first range

Suppose $d\le p(p-1)$. Put $n=p-1$ and define
$$
                    R^0_{ik}=p^{k-i}R_{ik}\bmod p .
$$
These entries are well defined by (9), since $\lceil(i-k)/n\rceil\le p$ and $i-k\le pn-2$. Indeed if this ceiling is $p$ the bound is $pn-1>i-k$. Symmetrization in §5 does not change the entries $R^0$. The only possible nonzero entries have $i\equiv k\bmod n$.

In a given residue class containing both low and high indices let $a$ be its largest index $<g$. Put $\lambda=\alpha_a\bmod p$. Write $k=a-nt$ and $i=a+n(s+1)$, omitting missing or out-of-range indices. Then
$$
 R^0_{ik}=\kappa_i(-1)^s\,
           \frac{\binom{\lambda+t-1}{t}\binom{\lambda-1}{s}}{s+t+1}.     \tag{11}
$$
In fact a surviving term in (10) has $m=b=0$ and $q=s+t+1<p$. Here $L=t$, $\alpha_k\equiv\lambda+t\bmod p$. The alternating binomial formula from §4 gives (11) using
$\binom{q-1}{t}\binom{\lambda+t-1}{q-1} =\binom{\lambda+t-1}{t}\binom{\lambda-1}{s}$.

After removal of rows and columns with zero factors, the remaining block is a Cauchy matrix up to invertible row and column scalings. **Every square minor of this remaining block is nonzero.** Indeed its Cauchy denominator is $s+t+1$ with $1\le s+t+1<p$. In the Cauchy determinant formula all row differences and all column differences are units as well.

One application concerns an integral filtered projector commuting with $B$. Suppose its pivot indicator is $\chi_i\in\{0,1\}$. Then
$$
                    (\chi_i-\chi_k)R^0_{ik}=0.                          \tag{12}
$$
To see this, work in the basis of §5 and put $T=\operatorname{diag}(p^i)$, $E=\operatorname{diag}(1_{I_-},p\,1_{I_+})$. By (1),
$T^{-1}B=(1+T^{-1}RT)EM$. Reduction shows that its image is the graph of $R^0$ from the low coordinates to the high ones, since $M$ is unimodular. For an integral upper triangular projector $P_0$, the reduction of $T^{-1}P_0T$ is exactly the diagonal of its pivot indicators. Commutation makes this diagonal preserve the graph, proving (12). The integrality hypothesis on the projector is essential to this argument.

## 7. Computation

Both scripts use the Python 3.10 standard library and run from this directory.

* [check_skew.py](check_skew.py) computes the actual digit matrices independently of the Laurent-coordinate formula. It samples at $0,\ldots,N-1$ using products of unit factors and interpolates by ordinary forward differences, reserving $v_p((N-1)!)$ extra digits beyond precision $N$. The true terms of degree at least $N$ have coefficients divisible by $p^N$ and reduction by the monic node polynomial preserves this precision. It then divides successively by the columns $\mathcal D z^j$ and the high basis columns of §5, charging each leading denominator separately. The omitted infinite tail has valuation at least $N-\lfloor\log_p(d+2N)\rfloor$ after division by $\mathcal D$, by the falling factorial estimate. The script checks both precision budgets, including the possible cost of passing to the high basis, before column reduction. It uses (10) for the correction, verifies the integrality before and after symmetrization, and checks $M C_* M^t=C_*$ modulo $p^2$. On [23 examples](check_skew.txt) through $d=56$ this gives 13,244 entry checks. Without the correction, the requested row divisibility by $p^{h_i}$ fails in 4,222 entries. There are 88 entries of $R$ with valuation smaller than $i-k$.
* [check_cauchy.py](check_cauchy.py) uses the ungrouped terms of (8) at $m=b=0$ to check (11), the opposite-entry symmetry, and every square minor on the support by direct elimination. The [output](check_cauchy.txt) covers all $3\le d\le p(p-1)$ for $p=3,5,7,11,13$. There are 37,555 entries within residue classes and 187,588 minors in 2,716 nonempty blocks after discarding zero rows and columns.

These checks test the formulas and precision conventions. No computation is needed in the proof.
