# Two distinct primitive orbits with one deletion each at five

For $m>1$ let $O_m$ contain the reduced fractions in $(0,1)$ of denominator $m$, each once. Put
$$
\begin{aligned}
\mathcal A&=xO_2+yO_3+zO_4+C,\qquad C=O_m+O_n,\qquad w=y+z,\\
\mathcal M&=\{6,7,8,9,12,14,18,24\},\qquad m,n\in\mathcal M,\quad m<n,\\
d&=x+2w+\varphi(m)+\varphi(n),\qquad G=\lfloor(d-1)/2\rfloor.
\end{aligned}
$$
The lower entries are one and the argument is $+1$. The set $\mathcal M$ consists precisely of the denominators above five, prime to five, with one deletion. For a denominator above 25 both 1 and 5 are coprime to it and strictly below one fifth of it. Direct counting gives the displayed set in the remaining range.

**Theorem.** Assume the filtered comparisons specified below. For all nonnegative integers $x,y,z$ the first positive Hodge grade $r$ of the actual stable polarized extreme summand is one. The proof uses comparisons at 5 and 11 for all 28 cores. It uses 23 only for $\{m,n\}=\{14,24\}$, and there only on two residue classes with $z\ge31$.

## 1. Hypotheses and finite tests

All these primes are odd and divide none of the denominators in question. Assume good reduction and the linear comparison of the uncentered quotient lemma at each prime used, for the same Hodge grades. More explicitly, assume the finite transfer $B$ on polynomials of degree below $d-1$ has row $i$ of order at least $\min(i,G)$ and for $i<G$ has normalized reduction
$$
\begin{aligned}
H_{ij}&=p^{-i}B_{ij}\bmod p
=[T^i] (1-T^{p-1})^{-d/2}\sum_{b=0}^{p-1}D(T+b)(T+b)^j,\\
D(T)&=\prod_{\alpha\in\mathcal A}\prod_{h=1}^{[\alpha-1]_p}(1+T/h).
\end{aligned}                                                     \tag{1}
$$
Here $[\,]_p$ denotes least nonnegative residue. Assume the stable pure part contains $1,T,\ldots,T^{G-1}$, and the pairing and opposite degree flag give the projection onto the actual summand containing both endpoints. It commutes with $B$ there, preserves the degree flag and has the Hodge indicators $\chi_i$ on its diagonal. Thus $\chi_0=1$ and a gap $r\ge2$ would give $\chi_1=0$. No ordinary hypothesis or integral splitting of the full lattice is needed.

For any invertible leading square $H_k$ with $2\le k\le G$, the uncentered quotient gives
$$
           H_k E=\operatorname{diag}(\chi_i)H_k,                     \tag{2}
$$
where $E$ is upper triangular with diagonal $\chi_i$. To recall the proof, split $B$ after $k$ coordinates, put $K=B_{11}^{-1}$ and $R=\operatorname{diag}(p^i)_{i<k}$. The equation
$$
 L=K B_{12}+K L(B_{22}-B_{21}L)
$$
contracts integral matrices by at least one digit, since $K B_{12}$ is integral, $\|K\|\le p^{k-1}$ and the tail costs $k$ digits. The quotient $(I,L)$ has operator $S=B_{11}+L B_{21}=RD'$ with $\bar D'=H_k$. Its kernel consists of vectors with iterates $O(p^{-kj})$ after $j$ steps, by the tail matrix and the bound $\|S^{-1}\|\le p^{k-1}$. The projection on the pure part preserves this kernel, and the first $k$ monomials give the original flag on the quotient. Its induced upper triangular projection $F$ satisfies $D'F=R^{-1}FRD'$. It is integral since clearing a nonzero denominator minimally would give zero on the right on reduction and a nonzero left side. This proves (2) with $E=\bar F$.

Write $A_i=H_{i0}$ and $V_i=H_{i1}$. Under a gap, (2) forces
$$
 (1-\chi_i)A_i=0,\qquad \chi_i V_i=\lambda A_i
 \qquad (i<k).
$$
Thus $A_1=0$, $A_0=0$ implies $V_0=0$, and all defined ratios $V_i/A_i$ coincide. A contradiction in these tests suffices.

The full flag also has a short test. Process columns in order, clearing earlier pivot rows and choosing the first nonzero row of each remainder as its pivot. Normalize each pivot to one. If the first $k$ pivots lie in $[0,k)$, then $H_k$ is invertible. For each reduced column $v_j$ restricted to this square, all its nonzero rows $i$ require $\chi_i=\chi_j$. Indeed $(\operatorname{diag}(\chi_i)-\chi_j I)v_j$ lies in the preceding column span by (2) and vanishes on its pivot rows. This forces the vector to be zero. Connect $i$ to $j$ at these entries. A path between 0 and 1 gives the contradiction. Only entries inside a witnessed square are used.

## 2. One phase at five for $w\ge10$

Count the residues $[\alpha-1]_5$ in $C$. Complementarity gives counts $(2,s,t,s,2)$ in order from 0 through 4. Set
$$
    X=x+t,\qquad W=w+s,\qquad N'=X+W,\qquad c=3^{N'}\in\mathbf F_5^\times.
$$
Each deleted pair contributes $1-T^4$ to $D$. Each residue 2 contributes $B_0(T)=(1+T)(1+T/2)$, and each pair of residues 1 and 3 contributes $D_*(T)=(1+T)^2(1+T/2)(1+T/3)$. The third and quarter orbits have this same latter polynomial.

Through degree three only shifts 0 and 1 contribute. All higher shifts cost at least $W$ powers of $T$. The two normalized weights in (1) are
$$
\begin{aligned}
f(T)&=(1-T^4)^{-X/2} B_0(T)^X\left(\frac{1+T}{1-T}\right)^W,\\
g(T)&=c\,(1-T^4)^{-X/2}
  ((1+T/2)(1+T/3))^X
  \left(\frac{1+T/2}{1+T}\right)^W
  \frac{T^2}{(1+T)^2}.
\end{aligned}
$$
Indeed $(1-(1+T)^4)/(1-T^4)=T/(1+T)$ in characteristic five. The leading square of size two is lower unitriangular. Therefore $[T]f=4X+2W=0$ in $\mathbf F_5$. Both factors $B_0(T)$ and $(1+T)/(1-T)$ have zero quadratic logarithmic coefficient, so $[T^2]f=0$ as well.

Now $A_0=1,V_0=0$ while $A_2=V_2=c\ne0$. Any invertible leading square of size at least three gives a contradiction. The determinant of size three is $1+c$, forcing $c=-1$. With this value the bottom right two-by-two block of size four has first row $(0,-1)$ and lower left entry
$$
 [T^3] (T^2 f+(1+T)^2g)=-2W.
$$
The upper right block is zero, so the determinant is $-2W$. Consequently $X\equiv W\equiv0\bmod5$, and $N'\equiv2\bmod4$. This proves the necessary phase
$$
          x\equiv-t\pmod5,\qquad x+y+z\equiv10-t-s\pmod{20}.         \tag{3}
$$
All four rows are available since $d\ge26$.

## 3. Complete residue covers

For a unit formal series over $\mathbf F_p$ the exponent period $p(p-1)$ suffices modulo $T^h$ when $h\le p$, by Frobenius. A nonunit power vanishes there as soon as its exponent reaches $h$. This applies separately to each translated factor with its output unit. All fixed core translates are retained, including nonunits.

**Small range.** For $0\le w<10$ use sizes up to $\min(5,G)$ at 5 and $\min(10,G)$ at 11. Represent $x$ by $0,\ldots,9$ exactly, then $10,\ldots,229$ periodically modulo $\operatorname{lcm}(20,110)=220$. In the periodic range the representative is at most the true value, so its witnessed size fits the true flag. At five one can further reduce $x\ge5$ to $5,\ldots,24$ and combine $y,z$ into $w$. At eleven keep every split. The $28\cdot230\cdot55=354,200$ inputs reduce to 3,897 after the five-adic test. None survives at eleven. The minimum order is six, so even at $x=w=0$ a square of size two is allowed.

**Large range.** At eleven use ten rows. The half, third and quarter factors have unit shifts $0,\ldots,5$, $0,\ldots,3$ and $0,\ldots,2$, respectively. At shifts $b\ge4$ the order is at least $w$. For $b=3$ take $z<10$ exactly or let it vanish from this shift when $z\ge10$. Hence represent $x,y$ modulo 110 and $z$ exactly in $0,\ldots,9$ or periodically in $10,\ldots,119$. For small $z$ increase $y$ by 110 if needed to retain $w\ge10$. Impose (3) on $x$ modulo 5 and on $x+y+z$ modulo 10. These necessary conditions suffice for a cover. Each core has $22\cdot120\cdot11=29,040$ trials. The sizes used fit $G\ge12$.

Across the 28 cores the 813,120 trials leave 129,120, 13,895 and 1,544 after the two-column checks at sizes 2, 4 and 6 in that order. The full flag test through size ten leaves only
$$
 C=O_{14}+O_{24},\qquad (x,y,z)=(53,20,31),\ (108,75,31)
$$
in these representatives. In both cases the actual $z\ge31$.

**Last prime.** At 23 use ten rows. The unit shifts of the quarter factor are $0,\ldots,5$, also unit shifts for the other two variable orbits. All larger shifts cost at least $z$. The three exponents may thus be taken modulo $23\cdot22=506$ with $z$ represented at or above ten. Since $\gcd(110,506)=22$, the two triples restrict to $(9,20,9),(20,9,9)$ modulo 22. Test all $2\cdot23^3=24,334$ lifts. Sizes 2, 4 and 6 leave 1,058, 49 and 2 trials respectively. The full flag through size ten excludes both. This proves the theorem. $\square$

## 4. Reproduction

Run `python -B scan.py` with Python 3.10 or later and NumPy. The program uses [sieve.py](sieve.py) for the exact translated factors and column elimination. [The transcript](scan.txt) records the phase pair (3), the small-range count reaching eleven and the successive large-range counts for every core. The program also checks (3) against the 100 phase representatives at five.

The array computation at sizes 2, 4, 6 forms lower triangular convolution matrices and uses row elimination with swaps, multiplying by the nonzero pivot before subtraction. A missing pivot leaves a zero on the diagonal, so it never certifies invertibility. All entries start below 23, products of up to six residue pairs are summed, and the only unreduced intermediate convolution followed by another convolution is bounded by $6^2\cdot22^3$. The signed 64-bit storage therefore suffices. The full flag test uses ordinary Python integers.

An independent [standard-library implementation](direct.py) runs with `python -B direct.py`. It forms unshifted polynomials and translates them by the binomial formula. The individual output units only change degree four at five within these cutoffs. Each normalized factor is stored with 96 bits per coefficient. Before reduction the sum over all shifts of the product of five factors times $(T+b)^j$ has each coefficient bounded by
$$
             23\cdot10^4\cdot22^5\cdot23^9<2^{96}.
$$
Here at most $10^4$ products contribute to any coefficient of the five factors, and the sum of coefficients of $(T+b)^j$ is at most $23^9$. Hence all extractions are exact. This check keeps every shift, every small split and an actual lift at eleven for which the phase at five holds. To obtain the lift, increase $y$ by 110 if needed and then increase $x$ by 110 if the phase modulo 20 needs toggling.

For cases passing all two-column obstructions, the second implementation inverts the largest available invertible leading square and tests directly whether $H_k^{-1}\operatorname{diag}(\chi_i)H_k$ is upper triangular with diagonal $\chi_i$. It enumerates the $2^{k-2}$ binary choices with initial entries 1 and 0. In [its transcript](direct.txt), positive sizes record two-column exclusions, negative sizes record exclusions by this direct test and zero indicates survival. The sizes tested in the two implementations need not occur in the same order.
