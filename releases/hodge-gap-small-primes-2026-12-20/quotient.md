# Saturated orbits and the quotient determinant at $d=p+2,p+3,p+4$

## 1. Setting and result

Use the notation and hypotheses at $+1$ of *Geometric descent for hypergeometric truncations at one*. In particular $w=d-1$, $e=\lfloor d/2\rfloor$, $\delta=d/2$, $h_j=j+[j\ge e]$, $0\le j<w$. Ordinary cohomology is identified with $H=\mathbf Q_p[z]_{<w}$, and $L=\mathbf Z_p[z]_{<w}$. Write $B=\Pi U|_H=p^w\Phi^{-1}$, with $U$ the digit operator and $\Pi$ polynomial remainder modulo the difference operator. The vector $1$ lies in a stable weakly admissible polarized factor $A$ of the pure part. Assume the induced Hodge gap $r$ is two and $F(p)$ is a unit. Thus the filtration degrees of $A$ are symmetric about $w/2$, with highest two degrees $w,w-2$. In particular $z\notin A$. Put $L_A=A\cap L$.

**Theorem.** If $p\ge5$ is prime and $p+2\le d\le p+4$, then for the unit root $\gamma$,
$$
               F(Np^s)-\gamma F(Np^{s-1})\in p^{2s}\mathbf Z_p
                         \qquad (N,s\ge1).
$$
No integrality of the projector onto $A$ is assumed.

We first give an orbit criterion. At an arbitrary odd prime its only extra hypothesis is the row congruence
$$
 [z^i]B(z^j)\equiv [z^i]U(z^j)\pmod{p^3}\quad (0\le i,j<w).
 \tag{1}
$$
In the three ranges of the theorem the congruence will hold modulo $p^w$.

## 2. A necessary collision for failure

Define $q_{ij}=p^{-i}[z^i]U(z^j)\bmod p$ for $0\le i,j\le2$. Suppose $w\ge3$. Assume (1), and let
$$
             L_* = L\cap \operatorname{span}_{\mathbf Q_p}
                  \{1,B1,B^2 1,\ldots\}\subseteq L_A .
$$
If any multiplier fails in any layer, there exists $a\in L_*$ with $v_p([z]Ba)=1$. Consequently $z\bmod p$ belongs to $L_*\bmod p$. Thus exclusion from the reduction of the **saturated** constant orbit suffices for the all-layer assertion. Primitivity of the class of $z$ in $L/L_A$ is another sufficient condition.

Indeed, for $r=2$ the descent theorem already gives the conclusion when $K=0$. In the remaining case $K=1$ the scaled denominator $\mathscr C(t/p^2)$ is integral. The two- and three-row principal minors of $q$ vanish by the triangular coefficient bounds, as in the three-row test of *A multiplier obstruction for hypergeometric truncations at one*. In particular $q_{00}\ne0$ and $q_{00}q_{11}=q_{01}q_{10}$. When $q_{10}\ne0$ take $a=1$. Otherwise $q_{11}=0$ and failure requires $q_{12}\ne0$ and at least one of $q_{20},q_{21}$ nonzero. If $q_{20}=0$, the determinant of $q$ equals $-q_{00}q_{12}q_{21}$, a contradiction. Thus $q_{12}q_{20}\ne0$. Now take
$$
               a=p^{-2}\big(B1-(B1)(0)\cdot1\big).
$$
By (1), $a\in L_*$ and modulo $p$ it equals a multiple of $z$ plus $q_{20}z^2$. Then $p^{-1}[z]Ba\equiv q_{12}q_{20}\ne0\bmod p$. In either case the claim about $z$ follows by subtracting the constant of $Ba$ and dividing by $p$.

## 3. Bounds for the endpoint rows

For the three ranges of the theorem, all terms of $U(L)$ of degree $\ge w$ contribute inside $p^wL$ to the remainder. To see this, in reducing the monomial of degree $w+n$ one loses at most
$$
                       b_n=\sum_{i=0}^n v_p(d+2i).
$$
This is the descending division bound in the descent theorem. For $d=p+2$ the sum omits the factor $p$ in the factorial, and for $n\ge1$
$$
 b_n\le v_p((p+2+2n)!)-1
       \le (p+1+2n)/(p-1)-1\le n .
$$
For $d=p+3=2e$ we have $b_n\le v_p((e+n)!)\le(e+n-1)/(p-1)\le n$ for $n\ge1$. For $d=p+4$ the first estimate becomes
$$
 b_n\le (p+3+2n)/(p-1)-1\le n
$$
for $(p-3)n\ge4$. The one remaining case with $n\ge1$ is $p=5,n=1$, where $b_n=0$ directly. In all cases $b_0=0$. The original coefficient of degree $w+n$ is divisible by $p^{w+n}$ and the divided terms converge by the same factorial estimates, with the bound $n/2+O(1)$ or better. This proves
$$
 v_p([z^i]Bf)\ge i,\qquad
 p^{-i}[z^i]Bf\equiv p^{-i}[z^i]Uf\bmod p\qquad(f\in L,\ 0\le i<w).
 \tag{2}
$$

Write $q_i(f)$ for these normalized output rows modulo $p$. The translation formula gives, over $\mathbf F_p$,
$$
 \sum_{i=0}^{w-1}q_i(f)X^i\equiv
        (1-X^{p-1})^{-\delta} C_f(X^p-X)\pmod{X^w},\quad
 p\deg C_f\le (\delta-1)(p-1)+\deg f.
$$
Indeed the polynomial in the numerator is the sum of translates of
$\prod_{a\in\alpha}\binom{X+[a-1]_p}{[a-1]_p}f(X)$, lowering the degree by at least $p-1$.

For $d=p+2$, $w=p+1$, the degree of $C_f$ is at most $e$. It is less than $e$ for $\deg f<p$. In fact the general bound at $\deg f=p$ is exactly $ep$. In rows $i\ge e$ only $q_e$, $q_{p-1}=\delta q_0$ and $q_p=(\delta-1)q_1$ can occur. The last is zero since $\delta\equiv1\bmod p$. The first vanishes on all inputs of degree $<p$.

For $d=p+3$, $w=p+2$, one has $p\deg C_f\le(e-1)(p+1)<ep$. Thus the only possibly nonzero normalized rows with $i\ge e$ are
$$
              q_{p-1+j}=(\delta-j)q_j,\qquad 0\le j\le2 .
 \tag{3}
$$
For $d=p+4$, $w=p+3$, the degree of $C_f$ is at most $e$, since $(\delta-1)(p+1)=ep+1$. In rows $i\ge e$ the only possible normalized entries come from the leading row $e$ of $C_f(X^p-X)$ and the corrections $(\delta-j)q_j$ in rows $p-1+j$, $0\le j\le3$. These two contributions must be **added** at row $e=p-1$ for $p=5$. The correction in row $p+1$ vanishes. Moreover
$$
                         q_{e-1}(1)=0,\qquad q_{e-1}(z)\ne0 .
 \tag{4}
$$
Indeed $(\delta-1)(p-1)=p(e-1)-1$. Thus $C_1$ has degree $<e-1$. For input $z$ the polynomial being summed over translates has degree $p(e-1)+p-1$ with nonzero leading coefficient. Its translated sum has degree $p(e-1)$ with leading coefficient the negative of that coefficient, since $\binom{p(e-1)+p-1}{p-1}\equiv1\bmod p$. This proves (4) since $e-1<p-1$.

All these calculations follow by expanding $(X^p-X)^j=(-X)^j(1-X^{p-1})^j$. The quadratic and higher corrections have degrees at least $2p-2>w-1$.

## 4. Quotient minors

Suppose that the assertion fails. Write $E:L\to L/L_A$ in a free integral basis of the quotient, and use $E_j=E(z^j)$. Since $E(Ba)=0$ for the vector in §2 and $E_0=0$, (2) gives the exact integral relation
$$
               E_1=\sum_{j=2}^{w-1}p^{j-1}c_j E_j,\qquad c_j\in\mathbf Z_p .
 \tag{5}
$$
Let $J$ be the index set of columns where the rational rank of $E_0,\ldots,E_j$ increases. Its complement $K_A$ gives the degrees of leading monomials of an adapted rational basis of $A$. The highest two filtration degrees imply $0,2\in K_A$, $1\in J$. By symmetry $w-1\in K_A$. For $d=p+3$ we also have $p\in J$ and $p-1\in K_A$, since these are dual to $1,2$ respectively. For odd $d$ the dual of index $j$ is $w-1-j$, so $w-2\in J$ and $w-3\in K_A$.

The valuation of the determinant on the rational quotient is
$$
                       t=\sum_{j\in J}h_j .
$$
Indeed the total determinant has valuation $\sum_{j<w}h_j$ by the pairing and the extra line when present. On $A$ weak admissibility for $\Phi$ and $B=p^w\Phi^{-1}$ give $\sum_{j\in K_A}h_j$.

Choose integral input columns $X$ mapping to a basis of $L/L_A$. They may all be adjusted by multiples of $1$ so the constant row of $BX$ vanishes, since $(B1)(0)$ is a unit. By Cauchy–Binet,
$$
             \det(EBX)=\sum_{|I|=|J|}\det(E_I)\det((BX)_I).
 \tag{6}
$$
Here $E_I$ takes columns and $(BX)_I$ takes rows. The left side has valuation $t$. Every nonzero term has $I$ componentwise at least $J$ in increasing order by the rank definition of $J$. Write $s(I)=\sum_{i\in I}h_i-t\ge0$. In particular $s(I)\ge[1\notin I]+[w-1\in I]$ as the minimum and maximum of $J$ are $1$ and $w-2$, which are distinct. By (5) a term containing index $1$ has $v_p(\det E_I)\ge1$.

### Case $d=p+2$

If the columns $E_j$ with $j<p$ span the quotient modulo $p$, choose $X$ with all columns of degree $<p$. By §3 all the rows of $BX$ have the full divisibilities $p^{h_i}$. Every term of (6) then has valuation $>t$, since $I=J$ contains $1$.

Otherwise every maximal minor of $E$ excluding column $p$ is divisible by $p$. For such $I$ containing $1$ its valuation is at least two by (5). Indeed every replacement of $1$ by $j<p$ gives a factor $p^{j-1}$ times a minor excluding $p$, and the replacement by $p$ gives at least $p^{p-1}$. For arbitrary $X$ the only possible lost digit in the row bound for $(BX)_I$ is in row $e$. If $p\notin I$ the extra divisibility of $\det E_I$, together with $s(I)\ge[1\notin I]$, more than offsets this digit. If $p\in I$ then $s(I)\ge1+[1\notin I]$ and (5) provides any additional digit needed. This again contradicts (6).

### Case $d=p+4$

By §2 the reduction of $L_A$ contains $1,z$. The unit $q_0(1)$ and (4) therefore allow lifts $X$ for which the constant row of $BX$ is zero and its row $e-1$ has valuation at least $e$. Explicitly adjust each column by an element of $L_A$ reducing to $z$ to kill the normalized row $e-1$ modulo $p$, then subtract a multiple of $1$ to kill the constant row exactly. This removes the row $p-1$ correction, including when $p=5$. In paired rows $p,1$ and $p+2,3$ a single row operation restores the extra digit if both occur. Put $f_I=[e\in I,\ e-1\notin I]$. The extra divisibility in row $e-1$ compensates row $e$ when both occur, so
$$
 v_p\det((BX)_I)\ge t+s(I)-f_I
               -[p\in I,\,1\notin I]-[p+2\in I,\,3\notin I].
$$

For $1\le i<w$ put $n_i=\#\{j\in I:j\ge i\}-\#\{j\in J:j\ge i\}\ge0$. Then
$$
             s(I)=\sum_{i=1}^{w-1}(h_i-h_{i-1})n_i
           \ge [1\notin I]+[p+2\in I]+[p\in I]+2f_I .
$$
Indeed the four terms on the right correspond to the distinct indices $2,p+2,p,e$. The third bound uses $p\notin J$. For the last bound, $e-1$ and $e$ are dual indices and belong to $J$ together or neither does. When $f_I=1$, if neither belongs then $n_e=n_{e+1}+1$. If both belong then $n_e=n_{e-1}+1$. Thus $n_e\ge f_I$. Combining this bound with the extra digit of $\det E_I$ for $1\in I$ gives valuation at least $t+1$ in every term of (6), a contradiction.

### Case $d=p+3$

Using (3), when a high row and its corresponding low row occur together, a row operation restores the high row's extra digit. Row $p-1$ already has this digit by the choice of lifts $X$. Consequently
$$
 v_p\det((BX)_I)\ge t+s(I)-[p\in I,\,1\notin I]-[p+1\in I,\,2\notin I].
$$
If $1\in I$ then (5) makes the valuation of the product in (6) strictly greater than $t$. If $1\notin I$ and $p+1\in I$, equality could only occur for $s(I)=2$ with both deductions present. But $s(I)=2$ in this case requires the first index to be exactly $2$, precluding the second deduction. The sole remaining possibility for valuation $\le t$ is
$$
             I_*= (J\setminus\{1\})\cup\{2\},
                  \qquad \det(E_{I_*})\in\mathbf Z_p^\times .
 \tag{7}
$$
Indeed $1\notin I$, $p+1\notin I$ require $s(I)=1$ to offset the only possible deduction. We next show that (7) itself gives a contradiction.

## 5. The exceptional basis when $d=p+3$

By (7) the classes of the monomials indexed by $I_*$ are an integral basis of the quotient. Since $2\notin J$, the nonzero vectors $E_1,E_2$ are proportional over $\mathbf Q_p$. Since $E_1\equiv0\bmod p$ and $E_2$ is primitive, there exists $c\in p\mathbf Z_p\setminus\{0\}$ with
$$
                         v_2=z+c z^2\in L_A .
$$
For every $j\in K_A$ with $j\ge3$, there exists $v_j\in L_A$ monic of degree $j$, obtained by subtracting a linear combination of the basis monomials indexed by $I_*$ from $z^j$. No higher monomial is needed, since the rational spans of the initial segments of $I_*$ agree with those of $J$ after index two. These vectors, $v_2$ and $1$, form a lattice basis of $L_A$ by projection to the coordinates complementary to $I_*$. In particular $v_{p-1}$ is available.

Write $D=\operatorname{diag}(p^{h_j})$ and let $E_{ij}^{\rm mat}$ denote the elementary matrix in the monomial basis. Set
$$
 R=p^{p-1}\sum_{j=0}^2(\delta-j)E_{p-1+j,j}^{\rm mat}.
$$
Then $R^2=0$ and by (2), (3) and the total determinant valuation,
$$
 B=(1+R)D M,\qquad
 \Phi=M^{-1}\operatorname{diag}(p^{w-h_j})(1-R),\qquad
 M\in\mathrm{GL}_w(\mathbf Z_p).
$$

Replace the basis vector $1$ by $v_0=1+\delta p^{p-1}v_{p-1}$. We claim $\Phi v_j\in p^{w-h_j}L_A$ for every label $j\in K_A$, retaining the old filtration degrees as labels for this changed basis.

* For $j\ge3$ the uncorrected vector has degree $j$ and the correction belongs to $p^{p-1}L$, enough since $w-h_j\le p-1$.
* For $v_2$ the target is $p^p L$. The correction in row $p$ has valuation at least $p-1$ before the extra factor $p^{w-h_p}=p$. The correction in row $p+1$ already contains $p^p$ because $c\in p\mathbf Z_p$.
* For $v_0$ the row $p-1$ of the first-order correction cancels by monicity of $v_{p-1}$. The remaining first-order terms are in $p^{p-1}L$ of degree $\le p-2$, with $h_{p-2}\le p-1$. They gain at least three more digits. The second-order correction has valuation at least $2p-2\ge w$.

These statements land in $L_A$ after division by the target power because $A$ is stable and $L_A$ is saturated. By weak admissibility the sum of the exponents equals the valuation of the determinant of $\Phi$ on $A$. The normalized images therefore form a lattice basis of $L_A$. Applying $B$ yields
$$
                 B L_A=\sum_{j\in K_A}p^{h_j}\mathbf Z_p v_j
                            \subseteq \mathbf Z_p1+p^2 L_A.
$$
This contradicts $v_p([z]Ba)=1$ from §2 and proves the theorem.

## 6. A restriction on the slopes of the quotient

The following necessary condition for failure applies for arbitrary odd $p$ under the descent hypotheses with $r=2$. It does not require (1). If any multiplier fails, then all slopes of $B$ on $H/A$ are at least two and **at most one**, counted with multiplicity, can equal two. Any of the following conditions forces all these slopes to be strictly larger than two.
$$
 q_{10}=0,\qquad
 q_{10}q_{21}-q_{11}q_{20}\ne0,\qquad
 q_{10}\ne0\ \text{ and }\ q_{10}q_{22}-q_{12}q_{20}=0 .
$$
If a slope two occurs, its eigenvalue divided by $p^2$ reduces to
$$
                 \eta=q_{22}-q_{12}q_{20}/q_{10}\ne0 .
$$

Indeed failure requires $K=1$, hence $\ell=0$. All slopes on the quotient are therefore at least two. Put
$$
 \mathscr A(T)=\det(1-TU),\quad P(T)=\det(1-TB\mid H/A),\quad
 \mathscr B_f(T)=\mathscr A(T) f\big((1-TU)^{-1}1\big)
$$
for any continuous functional $f$ integral on the unit ball of the Tate algebra. The same restriction to the constant orbit in the proof of the descent theorem gives $\mathscr B_f=P\mathscr E_f$ with $\mathscr E_f$ entire. In that proof one simply uses $f\circ J$ as output on the finite-plus-tail space, with $J(a,g)=a+\mathcal Dg$. No truncation-specific formula for $f$ enters the divisibility. Triangular bounds give $v_p([T^i]\mathscr B_f)\ge i(i+1)/2$. Thus $p\mathscr B_f(t/p^2)$ is integral and restricted. The Gauss valuation of $P(t/p^2)$ is zero, so $p\mathscr E_f(t/p^2)$ is integral and restricted as well.

Reduction modulo $p$ now gives polynomial divisibility by $\overline{P(t/p^2)}$. Its degree counts the slopes equal to two, as seen by factoring after a finite extension. The reduced dividend has no constant term and has degree at most two by the triangular bounds. For $f_i=f(z^i)\bmod p$ it is exactly
$$
 \begin{aligned}
 R_f(t)={}& (f_1q_{10}-f_0q_{11})t\\
 &+\big[f_0(q_{11}q_{22}-q_{12}q_{21})
       -f_1(q_{10}q_{22}-q_{12}q_{20})
       +f_2(q_{10}q_{21}-q_{11}q_{20})\big]t^2 .
 \end{aligned}
$$
These are the first two cofactor minors with top row $f$ and signs $-,+$ respectively. For the failing multiplier, $R_{\mathcal L_N}\ne0$ by the integral formal unit $\mathscr C(t/p^2)$, where $\mathscr C=\mathscr A/(1-\gamma T)$. Since the divisor has constant coefficient one it has degree at most one.

If $q_{10}=0$, the preliminary two-row determinant gives $q_{11}=0$, so a nonzero dividend is a monomial. If $q_{10}q_{21}-q_{11}q_{20}\ne0$, take $f=[z^2]$ to obtain a nonzero monomial. In either case the divisor must equal one. Otherwise $q_{10}\ne0$ and taking $f=[z]$ gives $q_{10}t(1-\eta t)$. This proves the remaining claims.
