# Using both directions of the digit transfer

## 1. A finite quotient at a unit minor

Use the [geometric assumptions](README.md) at an odd prime. Write $Z=z\mathbf Z_p\langle z\rangle$, $T=cUJ$, $v=cU1$, $W=A^\perp$ in the pure part as in [the flag argument](mixed.md). Here $cf=f-f(0)$, $Jf=f-\lambda(f)$. Write $D_{ij}=p^{-i}[z^i]Tz^j$, $q_i=p^{-i}[z^i]v$, $i,j>0$. Denote reduction by a bar, $C=\bar D$. The reduction of the leading uncentered determinant through index $n$ is the unit $q_{00}$ times the leading $n$ by $n$ determinant of $C$.

**Finite quotient.** Suppose this determinant is a unit and $1\le n<\lfloor d/2\rfloor-1$. The part with slopes at most $n$ of $T$ admits a quotient in integral coordinates with matrix
$$
 S=R D_*,\qquad R=\operatorname{diag}(p,\ldots,p^n),\qquad
 D_*\equiv C_{[n]}\bmod p.
$$
The coordinate projection of $z^j$ is $e_j$ for $1\le j\le n$ and that of $v$ is $R q_*$ with $q_*\equiv q_{[n]}\bmod p$.

To construct it, write $\pi=(1,P)$ on the first $n$ coordinates and the remaining tail. Here $1$ denotes the identity matrix. For any integral bounded matrix $P$ with $n$ rows on the tail set
$$
   (L_P f)_i=f_i+\sum_{j>n}p^{j-i}P_{ij}f_j,\quad 1\le i\le n.
$$
This also works on bounded columns. Define $D_*=(L_P D)_{\rm first}$ and iterate
$$
             P\longmapsto D_*^{-1}(L_P D)_{\rm tail}.               \tag{1}
$$
The subscripts here select columns. The unit determinant makes the inverse integral. Each iteration gains at least one digit on differences in the sup norm, since $j-i\ge1$. The unique fixed point gives $\pi T=S\pi$, $q_*=L_P q$. To precision $p^h$ iterate from zero $h$ times and keep indices through $n+h-1$. The tail of $\ker\pi$ determines its full norm since its first coordinates equal minus $P$ applied to the tail. On this kernel $\|Tf\|\le p^{-n-1}\|f\|$.

Here is why the two rational subspaces below are complementary. Use $\Psi=\Pi UJ$ onto $H_0=H\cap\ker\lambda$ over $\mathbf Q_p$, with $\Psi T=B\Psi$, as in [mixed.md](mixed.md) §1. For $\Psi f=0$ the block identity gives $JT^k f=p^{d(k-1)}\mathcal D S_0^{k-1}b$ for some fixed $b$ and $k\ge1$. Since $\|S^{-1}\|\le p^n$, applying $S^{-k}\pi$ to $T^k f$ gives $\pi f=0$. Thus $\pi$ factors through $H_0$. The kernel there consists precisely of slopes greater than $n$. In one direction a lift in $\ker\pi$ contracts with order at least $(n+1)k+O(1)$ after $k$ steps, so its $\Psi$-image has no component of slope at most $n$. In the other direction $S^{-k}$ costs at most $nk$ digits. These arguments also follow on generalized eigenspaces by the finite Jordan expansion. The residue line when present has slope greater than $n$.

Consequently the quotient splits rationally as $A_n\oplus W_n$, the images of $H_0\cap A$ and $W$. The total slope sum is $H_n=n(n+1)/2$. At two admissible indices the smaller quotient is the corresponding spectral quotient of the larger one. When $r\ge2$ and $g=\lfloor(d-1)/2\rfloor>1$, the vector $e_1$ belongs to $W_n$, and $R q_*$ belongs to $A_n$. Indeed $\Psi z=BJz\in W$ and $\Psi v=B(B-\gamma)1\in A$. No integral direct sum is assumed.

## 2. Rank and slope sum tests

Assume $r\ge2$ and $g>1$. For each rational summand $L$ reduce the saturated lattice $L\cap\mathbf Z_p^n$, writing $\bar L$ for its image in $\mathbf F_p^n$. It has dimension $\dim L$ by elementary divisors. In this section $C$ denotes the leading $n$ by $n$ matrix and $\bar q$ the leading column. Stability under $S,S^{-1}$ gives the following rules.
* $W_n$ contains $e_1$ and $pS^{-1}e_1=D_*^{-1}e_1$. The reduction thus contains $e_1,C^{-1}e_1$.
* $A_n$ contains $S^{-1}R q_*=D_*^{-1}q_*$. Its reduction contains $C^{-1}\bar q$.
* If $C\bar L$ has some nonzero first coordinate then $e_1\in\bar L$ by $S/p$. If $\bar L$ has some nonzero last coordinate then $C^{-1}e_n\in\bar L$ by $p^n S^{-1}$.

Apply the last rule repeatedly. The two resulting lower bounds on dimension must sum to at most $n$, even when the reductions intersect.

For any candidate $\bar L$ of the full required dimension, let $I$ be the coordinate pivots found from the right on $\bar L$, and $J'$ the coordinate pivots found from the left on $C\bar L$, both listed in increasing order. Then
$$
  I_i\le J'_i,\qquad \sum_{j\in I}j\le\delta_L\le\sum_{j\in J'}j,    \tag{2}
$$
where $\delta_L$ is the slope sum on $L$. Indeed for an integral basis matrix $V$ of the saturated lattice, $S V=V M$. Each set of row indices $I'$ of size $\dim L$ gives
$$
 \delta_L+v_p(\det V_{I'})=\sum_{j\in I'}j+v_p(\det(D_* V)_{I'}).
$$
Use $I$ and $J'$ to get the two sum bounds. For the componentwise bound, if the first $i$ rows of $D_*V$ have rank $b$ modulo $p$, select $b$ columns with a unit minor in these rows. After multiplication by $R$ their first $i$ coordinates have elementary divisor orders at most $i$ since the chosen square submatrix has inverse of norm at most $p^i$. Saturate these projected columns. The lift of each resulting basis vector costs at most $i$ digits, so all later coordinates of the lift vanish modulo $p$. This gives at least $b$ independent reductions in $\bar L$ supported in the first $i$ positions.

For a $k$-dimensional $A_n$ the Hodge polygon, polarization and the simple unit slope give $\delta_{A_n}\ge 2+\cdots+(k+1)$ when $r\ge2$. For a $k$-dimensional $W_n$ the full triangular bound is $H_k$. If all slopes are at least two one can also impose $2k$ on either side.

**Two reusable obstructions.** At any odd prime with $r\ge2$ the following implications use only the leading matrix and first normalized seed, in addition to the unit-minor and dimension assumptions of §1.

1. Put $b=C^{-1}\bar q$ and $w=C^{-1}e_1$. If $\bar q_1\ne0$ and $b_n,w_n$ are units, both reductions contain $e_1,C^{-1}e_n$. Hence if the two ranks obtained by adjoining $b$ and $w$ separately have sum greater than $n$, this gap is impossible. In particular at $n=5$ independence of each of these two triples suffices.
2. Suppose $n=6$, $\bar q_1\ne0$, $b_6=w_6=0$, $b_5w_5\ne0$ and $Ce_1$ starts at index four. Then the gap is impossible. This follows from the index sum argument at the end of §3, which uses only these hypotheses. The same calculation applies if the first nonzero index is two or three.

## 3. The mixed case at gap two and prime seven

Assume $p=7$, no deletions, $d>50$, at least one nonhalf orbit and $r=2$. Let $k$ denote the number of halves, $x$ the multiplicity of residue two (also of six) and $y$ the multiplicity of residue three (also of five). The case $7\mid k,x,y$ is handled at all gaps in [mixed.md](mixed.md). We prove the required estimate in every remaining case.

Use the [three-row test](../hodge-gap-all-orders-at-five-2026-12-21/five-empty.md) §§1–2, valid at every odd prime. We only need the cases
$$
 C_{11}=C_{12}C_{21}=0,\qquad
 (\bar q_1,C_{12}\bar q_2)\ne(0,0),\qquad m_3=0,
$$
where $m_i$ denotes the normalized uncentered principal determinant modulo seven through $i$. For these cases the first or second seed has exact order $1$ or $3$, respectively. In the second alternative $\bar q_1=0$ and the normalized first row gives the assertion by $C_{12}\bar q_2\ne0$. Hence the [cofactor estimate](../hodge-gap-all-orders-at-five-2026-12-21/left-spectrum.md) at two forces $\ell_2=0$, so all positive slopes are at least two.

The first test is **test2** in [mixed_scan.py](mixed_scan.py). Its representatives through row six and the flag extension test are justified in mixed.md §§1–2. More explicitly, if the lower bound from that test on the positive slopes of $A$ is $h$, a unit $m_i$ gives
$$
       \operatorname{ord}Y_s\ge ts-\tbinom t2+\max(0,ti-H_i),\qquad 1\le t\le h.
$$
Use $t=\min(i+s,h)$ at $s=1,2$ and take maxima over unit indices. If the first bound reaches two then the same bound for all $s$ gives $2s$, using $t\ge2$ (the term $i=0,t=1$ only gives one). A seed coefficient contradicting the first bound also eliminates the case. If $\bar q_1\ne0$, the second bound $b$ forces $C_{j1}=0$ whenever $j+1<b$, by the first term of $Tv$. These tests leave 77 representatives.

For four of them all six positive minors vanish. The [singular case](singular.md) excludes them. On the other 73 use §§1–2 for each available unit index $1\le n\le6$. The [exact check](spaces.py) eliminates 49 by dimension at $n=4$ and ten more at $n=5$. For each remaining test with dimension deficit zero or one, enumerate the possible completions of the reduced summands. With one dimension missing this is the set of projective points of the quotient by the known span, using its nonpivot coordinates and fixing the first nonzero value to one. Impose (2) and the slope sum bounds separately, with total $H_n$. Lower and upper bounds may be used independently on the two reductions, since even their possible intersections are allowed. The three remaining triples are
$$
                  (43,3,0),\qquad (1,23,6),\qquad (1,24,5).
$$

For $(43,3,0)$ take $n=6$. Both $\bar L$ contain $e_1$, and the reductions of $D_*^{-1}q_*,D_*^{-1}e_1$ respectively are
$$
       (3,1,1,3,6,0),\qquad (6,0,6,4,4,0).
$$
Denote the corresponding exact vector by $u$. In $C\bar L$ we have a vector beginning at index one from $D_*u$, a vector beginning at four from $Ce_1$, and a vector beginning at five from $D_*p^5 S^{-1}u=p^5 R^{-1}u$. The last vector is integral since $u_6=0\bmod p$. Hence each side has dimension three and slope sum at most $1+4+5=10$. Their total must be 21, a contradiction.

## 4. The two five-dimensional systems

For $(1,23,6)$ and $(1,24,5)$ use the five-dimensional quotient. Write
$$
   a=R q_*/p,\quad u=D_*^{-1}q_*,\quad w=D_*^{-1}e_1,\quad c=C_{51}.
$$
Here the letter $a$ denotes a vector. The first column of $C$ is $ce_5$ with $c\ne0$. The vectors $a,u$ are in $A_5$ and $e_1,w$ in $W_5$. Each pair gives two independent reductions, since $q_{*,1},u_5,w_5$ are units. On a two-dimensional side the right and left pivot sets both equal $\{1,5\}$, giving slope sum six. Thus the three-dimensional side has slope sum nine.

A further constraint comes from the difference between the two inverse images. Each of the following belongs to the corresponding integral lattice:
$$
 \frac1p\left(p^5 S^{-1}\frac{u}{u_5}-\frac{a}{c q_{*,1}}\right),
 \qquad
 \frac1p\left(p^5 S^{-1}\frac{w}{w_5}-\frac{e_1}{c}\right),
$$
taking the same lift of $c$ on each side. Indeed $C^{-1}e_5=e_1/c$ modulo $p$. Subtract and reduce. Therefore
$$
       (u_4/u_5-w_4/w_5) C^{-1}e_4
          - \frac{\bar q_2}{c\bar q_1} e_2\ \in\ \bar A_5+\bar W_5.       \tag{3}
$$
The coefficient of $e_5$ in the inputs of the two inverse images cancels exactly. No unknown lift of $C$ occurs in this test.

In order the vectors in (3) are $(1,6,4,5,4)$ and $(1,4,2,5,5)$. Enumerating the possible extra line as before, with (2), slope sum nine and (3), gives no extension on the $A$ side. On the $W$ side exactly one is possible in each case. Both pivot sets are $\{1,3,5\}$. Thus $A_5$ is spanned by $a,u$ and $W_5$ has an integral basis
$$
         e_1,\quad w,\quad f=(0,H,1,pJ,0)^t .
$$
Indeed the minor on $1,3,5$ is a unit and $w_5$ is a unit, so we may use the vector with pivot coordinates $0,1,0$. Its fourth coordinate vanishes modulo $p$ by the right pivots. The reductions of $H$ are $6,1$ respectively.

Let $D=D_*$ at this index, $q=q_*$. Since the $A$ side is stable, $Sa=pL a+p^5Y u$ for integral $L,Y$. Indeed, first write $Sa=\alpha a+\beta u$ in the integral basis $a,u$. The fifth coordinate implies $p^4\mid\beta$, the first implies $p\mid\alpha$, and the fifth then gives $p^5\mid\beta$. Set $L=\alpha/p$, $Y=\beta/p^5$. Therefore
$$
         (Da)_i=Lq_i+p^{5-i}Y u_i\qquad(1\le i\le5).                \tag{4}
$$
Solve rows one and five for $L,Y$ using the unit determinant. This leaves three tests.

For the $W$ side put $V=(w_2-Hw_3)/w_5$ and $R'=(w_4-pJw_3)/w_5$. Membership of $Se_1,Sf$ in the span of $e_1,w,f$ implies
$$
          b_2=pH b_3+p^3 V b_5,\qquad
          b_4=J b_3+p R' b_5,\qquad b=De_1,Df.                   \tag{5}
$$
The third coordinate of $Df$ is a unit, so (5) fixes $J$ modulo $p$ as $3,0$, respectively.

## 5. An additional condition in dimension six

Both cases have $m_6\ne0$. The rank rules at six give $\dim A_6\ge3$, while $\dim W_6\ge3$ by projection to $W_5$. Thus $W_6$ projects isomorphically to $W_5$ and has the same slope sum nine. Let $D^{(6)}$ denote the compressed matrix at six and $w'= (D^{(6)})^{-1}e_1$. Then
$$
                              w'_6=0\bmod p^2.                     \tag{6}
$$
Indeed $w'_5$ is a unit and $w'_6$ vanishes modulo $p$ by direct reduction. The whole of $\bar W_6$ has sixth coordinate zero. Otherwise the right pivots include $6,5,1$ by the two vectors $w',e_1$, contradicting the slope sum. The map from the sixth quotient to the fifth in these coordinates is the identity on the first five basis vectors and integral on $e_6$, by (1) and the nesting of the slope kernels. Thus reduction on $W_6$ identifies its first five coordinates with $\bar W_5$.

Use a basis of $W_6$ normalized on coordinates $1,3,5$, the first vector being $e_1$. Write the sixth coordinate on this space as $F$ times the third plus $G$ times the fifth, with $F,G=0\bmod p$. Apply the relation to the image under $S$ at six of the basis vector with pivot three. Its third output divided by $p^3$ is a unit by the preceding five-dimensional calculation. Hence $p^3\mid F$ since all sixth outputs are divisible by $p^6$. Next use $Se_1$. Its third coordinate costs at least four digits, its fifth exactly five and its sixth at least seven since $C_{61}=0$. Thus $p^2\mid G$. This implies (6).

For a shorter independent check, put $E=(D^{(6)})^{-1}$. In both cases $E_{65}=0\bmod p$ and $E_{66}$ is a unit. If $w'_6/p$ were a unit then $p^5 S^{-1}w'$ at six would be integral with unit last coordinate. The three vectors $e_1,w',p^5 S^{-1}w'$ would have a unit minor on $1,5,6$, contradicting (2). See [the independent lift check](AUDIT-BRIDGE.md).

## 6. The finite lifting check

The [lift computation](lift.py) uses the orbit multiplicities
$$
       (x_2,x_3,x_4,x_5,x_6)=(k,y-V_0,x-V_0-W_0,V_0,W_0).
$$
At precision $p^h$ it keeps $k,x,y,H,J$ modulo $p^h$, and $V_0,W_0$ modulo $p^{h-1}$. Keep the phase $x+2k$ fixed modulo six in addition. For the cases here $x\ge7$ and $x\equiv2,3\bmod7$, hence $x\ge9$. Thus all weights at digits two and higher belong to $(p,X)^9$. They do not contribute to any required entry. We need $n=5,h=2,3$ and $n=6,h=2$. The maximal index is seven and the maximal sum of index and required precision is eight.

For clarity, the normalized matrix before compression is obtained by subtracting the normalized constant column times $\lambda(z^j)$ from each column $j$. The program uses $h$ normalized iterations for $\lambda$ from evaluation at zero, accurate by contraction. The [digit routine](mixed_digits.py) interpolates at fourteen integers, keeping the extra factorial precision as in [mixed.md](mixed.md). To check the exponent periods, the weights at digits zero and one for the free orbits are units in the unscaled variable $X$. The quotient of the orbit-five weight by the product for three and four, and of six by four, is one modulo $p$ by the equal residue lists. Consequently changing either split by a multiple of $p^{h-1}$ preserves precision $p^h$. For the first three counts the phase makes the combined constant factor one modulo $p$, and their changes are multiples of $p^h$. After normalization of each unit by its constant term, the binomial theorem gives precision $p^h$ through degree six and $p^{h-1}$ in degree seven. The loss in degree seven is harmless because that row is used only with an additional factor $p$ or more in (1). This proof also applies to negative exponent differences by inversion.

For a lift from $h-1$ to $h$, the new digits enter affinely over $\mathbf F_p$ after dividing the residuals by $p^{h-1}$. Indeed at each row $i$ the precision needed before (1) is $h-\max(0,i-n)$. A one-digit increment preserves one less digit, and all products of two increments vanish at the required precision. At row seven when $h=2$ there is a potential exception. That row is only used modulo $p$ after multiplication by $p$ in the six-dimensional compression. Test (6) is evaluated separately, directly on **every** successful lift at $h=2$. For $n=5,h=2$ the largest row is six. At $n=5,h=3$ row seven carries $p^2$ and is already fixed modulo $p$. The normalized iterations, the maps (1), and (4)–(5) only use integral polynomial operations and inverses of units with these row weights. Therefore computing the affine coefficients at zero and on each standard digit is sufficient.

In both cases the initial seven equations (4)–(5) after elimination have rank six on the seven new digits. At $h=2$ each case has seven solutions before (6). The first has none after (6), the second has only
$$
             (k,x,y,V_0,W_0,H,J)=(8,31,19,3,3,15,0)
$$
at the stated precisions. At $h=3$ there are no solutions of (4)–(5) for this lift. This exhausts the gap-two test. The [first calculation](spaces.txt) and the [lift output](lift.txt) can be reproduced with **python -B spaces.py** and **python -B lift.py**.
