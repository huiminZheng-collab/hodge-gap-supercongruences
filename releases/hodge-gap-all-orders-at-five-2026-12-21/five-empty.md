# The no-deletion estimates at five

Throughout, assume the local geometric and ordinarity hypotheses of descent.md with argument $+1$, and all lower parameters one. Sections 1–4 reduce the two-digit assertion to three progressions, treated in the companion stable-image argument. Sections 5–10 prove the full gap estimate for every mixed list of gap at least three. Here mixed means the list has at least one nonhalf pair, allowing zero half entries.

**Proposition.** Let $p=5$. Suppose there is no upper parameter in $5\mathbf Z_5$ and $d>50$. The list consists of $k$ halves, $u$ primitive orbits of denominator three and $v$ primitive orbits of denominator four. If the geometric gap satisfies $r\ge2$, then
$$
              F(N5^s)-\gamma F(N5^{s-1})\in 5^{2s}\mathbf Z_5
              \quad(N,s\ge1)
$$
except possibly in the following progressions.

| $u$ | $v$ | allowed $k\bmod100$ for a possible obstruction |
|---:|---:|---:|
| 0 | 1 | 23 |
| 1 | 0 | 23 |
| 1 | 2 | 1 |

In the three displayed progressions the first-layer bound already fails for some multiplier. Thus the question there is whether a geometric gap at least two can occur. The proposition does not assert the stronger exponent $rs$ when $r>2$.

## 1. The common normalized sequence

In this section take any odd prime $p$, using $U$ on the Tate unit ball $\mathcal O$ as in the descent notes. Here $U$ reduces modulo $p$ to the constant-valued functional $g\mapsto\sum_{b=0}^{p-1}A_b g(b)$. The value at $1$ is a unit by ordinarity. Iteration of $\lambda\mapsto\lambda U/(\lambda U1)$ on integral functionals normalized at $1$ is a strict contraction, since differences kill constants. Its fixed point satisfies $\lambda U=\gamma\lambda$ and $\lambda(z^j)\equiv q_{0j}/q_{00}\bmod p$, where $q_{ij}=p^{-i}[z^i]U z^j\bmod p$. The operator on $\ker\lambda$ is strictly contracting, identifying $\gamma$ with the ordinary unit root.

Put $Z=z\mathcal O$, $cg=g-g(0)$, $Jg=g-\lambda(g)$, $T=cUJ$, and $v_*=cU1$. Write
$$
 Y_0=1,\quad Y_s=(U^s-\gamma U^{s-1})1=J T^{s-1}v_* \quad(s\ge1).
$$
This follows from $JT=UJ$ and $Jv_*=(U-\gamma)1$. Define the integral entries and their reductions by
$$
 D_{ij}=p^{-i}[z^i]Tz^j,\qquad C_{ij}=D_{ij}\bmod p
        =q_{ij}-q_{i0}q_{0j}/q_{00}\quad(i,j\ge1).
$$

Assume $r\ge2$. The cofactor estimates used in ternary-theorem.md §§2–3 apply at $p$ with no removed initial positive slopes. To recall the proof, let $I(T')=P_A(T')\prod_{j\ge d}(1-p^jT')/(1-\gamma T')$ in a fresh variable $T'$. The coefficient in degree $s$ of $I(T')\sum_{i\ge0}Y_i (T')^i$ has Gauss order at least $qs-\binom q2$ for $q=2,3$. This follows for every integral coefficient functional by the unrestricted cofactor bound $s(s+1)/2$ and entire division by $P_{H/A}$ of constant term one. The positive slopes in $I$ are at least two, the first two positive slopes of $I$ (including the tail) sum to at least five, and the tail begins at $d$. Use the Hodge polygon, distinct degrees and polarization as in the ternary argument. Thus
$$
 \operatorname{ord} Y_s\ge2s-1,\quad
 I(t/p^2)\equiv1-\rho t\bmod p
$$
for some $\rho\in\mathbf F_p$. In particular with $y_s=p^{1-2s}cY_s$ for $s\ge1$ and $y_0=0$, one has
$$
 y_s=(T/p^2)^{s-1}(v_*/p),\qquad
 [t^s]\ I(t/p^2)\sum_{i\ge0}y_i t^i\ \in\ p^{s-2}Z\quad(s\ge2).
$$

**Lattice consequence.** Suppose a lattice $L$ between $pZ$ and $Z$ contains $v_*/p$ and is preserved by $T/p^2$. Then
$$
                 y_s\equiv\rho y_{s-1}\pmod{pL}\qquad(s\ge4).          \tag{1}
$$
Indeed $p^{s-2}Z\subseteq pL$ for these $s$, and all terms from $I(t/p^2)-(1-\rho t)$ are in $pL$. If the reduced seed lies in a subspace where $T/p^2$ acts invertibly modulo $pL$, then the seed itself must be an eigenvector or zero. This is a constraint on a single orbit even when the lattice does not come from an integral projector.

## 2. A sufficient test with three rows

Write
$$
      q=q_{10},\quad r_0=q_{20},\qquad
      (C_{ij})_{1\le i,j\le3}=\begin{pmatrix} A&B&C\\ D&E&F\\ G&H&I\end{pmatrix}.
$$
The symbols in this matrix refer only to entries, separately from the names of spaces and polynomials.

If $A\ne0$, the bound actually improves to $\operatorname{ord}Y_s\ge2s$. Otherwise take a first increment below two for the orders of $T^{s-1}v_*$, starting with initial order zero before $s=1$. This increment equals one by the row bounds. The new primitive vector reduces to a unit times $z$, so all subsequent increments equal one by $A\ne0$. This contradicts $\operatorname{ord}(cY_s)\ge2s-1$.

Assume $A=0$. Use these lattices:
$$
 L_1=\mathbf Z_p z+pz^2\mathcal O,\qquad
 L_2=\mathbf Z_p z+\mathbf Z_p z^2+pz^3\mathcal O .
$$
Then $TL_1\subset p^2 L_2$ and $TL_2\subset p L_1$. The second coefficient of $Tg/p^2$ on $L_1$ modulo $p$ is $D[z]g$, and the first coefficient of $Tg/p$ on $L_2$ modulo $p$ is $B[z^2]g$.

* When $BD\ne0$, a unit coefficient of $z$ on $L_1$ forces a unit coefficient there after $T^2/p^3$. Hence $q=0$, since otherwise iteration from $v_*/p$ contradicts the bound $2s-1$. Now $v_*/p^2\in L_2$ and a nonzero $r_0$ would give the same contradiction after one step into $L_1$. Thus $v_*/p^2\in L_1$. Any later increment one would regenerate that forbidden sequence from a primitive vector reducing to a nonzero multiple of $z$. Therefore all increments are at least two.
* If $B=0$, then $T/p^2$ preserves $L_2$. If $D=0$, then it preserves $L_1$. Consequently $q=0$ and $Br_0=0$ suffice when $BD=0$, since $v_*/p^2$ then belongs to the indicated stable lattice.
* Suppose $BD=0$ but $q\ne0$ or $Br_0\ne0$. An invertible three-row matrix excludes $r\ge2$. Indeed for $B=0$ use $L_2$ in coordinates $z,z^2,pz^3,pz^4,\ldots$. For $B\ne0,D=0$ use $L_1$ in coordinates $z,pz^2,pz^3,pz^4,\ldots$. In both cases the reduction of $T/p^2$ has image in the first three coordinates. The restricted matrices and seeds in these two cases are
$$
 \begin{array}{c|c|c}
 &\text{restricted matrix}&v_*/p\\ \hline
 L_2&\begin{pmatrix}x&y&C\\ D&E&0\\G&H&0\end{pmatrix}&(q,0,0)^t\\[3pt]
 L_1&\begin{pmatrix}x&B&C\\ y&E&F\\G&0&0\end{pmatrix}&(q,r_0,0)^t .
 \end{array}
$$
Here $x=D_{11}/p\bmod p$, while $y=D_{12}/p\bmod p$ or $D_{21}/p\bmod p$, respectively. Each displayed determinant equals $\det(C_{ij})_{1\le i,j\le3}$. In the first case a nonzero determinant forces $(D,G)\ne(0,0)$, and in the second $G\ne0$. Thus the seed is not an eigenvector. In the second case with $q=0$, use $Br_0\ne0$ instead. This contradicts (1).

In every case where the increments are at least two, $\operatorname{ord}Y_s\ge2s$ follows by integrality of $J$. Applying $\mathcal L_N$ gives the all-multiplier conclusion.

## 3. Residue classes at five

A denominator $m>5$ prime to five would contain the primitive numerator five. Thus the stated three orbit types exhaust all no-deletion data. Put $t=u+v$. Both nonhalf pairs have residues $2,4$, so all first-digit tests depend only on $k,t$. For $t\ge4$, at scaled variable $X$ the digits at least two vanish through degree three modulo five. For $0\le t\le3$ and $k\ge4$ the digits at least three vanish through degree three. The remaining half factors are units on those digits. More explicitly one may use the translated polynomial of descent.md (8), whose factors per half and per pair are respectively
$$
 (1+X)(1+X/2),\qquad (1+X)^2(1+X/2)(1+X/3).
$$
The prefactor $(1-X^4)^{-d/2}$ does not change the first four rows. For $t\ge4$ only translations by zero and one contribute, and both factors have nonzero value there. Hence $k,t\bmod20$ suffice in this range because a unit of $\mathbf F_5[X]/X^4$ has twentieth power one. In the smaller range keep $t$ fixed and take $k\bmod20$, using the nonzero half factor at translation two as well.

The [script](five_empty.py) reconstructs the digit coefficients by [finite differences](transfer_check.py) and applies §2. The resulting counts are

| $t$ | nonordinary | $A\ne0$ | $BD\ne0$ | stable seed | invertible matrix | remaining |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 5 | 12 | 0 | 3 | 0 | 0 |
| 1 | 5 | 12 | 2 | 0 | 0 | 1 |
| 2 | 5 | 12 | 2 | 0 | 1 | 0 |
| 3 | 5 | 12 | 1 | 0 | 1 | 1 |
| $\ge4$ | 100 | 240 | 32 | 4 | 24 | 0 |

The remaining cases are $t=1,k=3+20j$ and $t=3,k=1+20j$. Their data $(q,r_0)$ and first matrices $(C_{ij})$ are
$$
 (2,0),\quad\begin{pmatrix}0&2&2\\0&0&0\\0&0&0\end{pmatrix},
 \qquad
 (1,2),\quad\begin{pmatrix}0&0&1\\2&0&2\\0&0&0\end{pmatrix}.
$$
In each case the seed for the lattice of §2 is a nonzero first coordinate alone. The first two coordinates form an invariant plane. The determinant there is $-2y$, where the computed extra digits $y$ are
$$
 \begin{array}{c|ccccc}
 j\bmod5&0&1&2&3&4\\\hline
 t=1,\ D_{21}/5&3&0&2&4&1\\
 t=3,\ D_{12}/5&0&2&4&1&3 .
 \end{array}
$$
They are the same for each split $u+v=t$, checked separately. When $y\ne0$, (1) again fails on the invariant plane. Thus only $t=1,k\equiv23\bmod100$ and $t=3,k\equiv1\bmod100$ remain.

Here is justification that the second digit used in the table depends only on this residue. In the **unscaled** variable $X$, a unit modulo $(25,X^3)$ has hundredth power one. Its constant term has order dividing 20, and the two positive-degree binomial coefficients are divisible by 25. Digits three and four include at least $k+t\ge4$ factors in $(5,X)$ and hence vanish through degree two modulo 25 in the two progressions. At the other digits the half factors are units. For $\lambda(z^j)$ modulo 25, two normalized iterations from evaluation at zero suffice by contraction. Rows of degree at least two vanish at this precision in the **scaled** variable. Therefore the claimed periodicity holds, including at the small representatives $k=1,3$. The script works to precision $5^5$ on scaled rows and uses only entries with normalized precision at least two.

## 4. The split when $t=3$

Put $X_s=U^s1$, $f_s=X_s/X_s(0)$ and $b_s=5^{1-2s}(f_s-f_{s-1})$. The exact identity
$$
 X_s(0)b_s=5^{1-2s}\big(Y_s-f_{s-1}Y_s(0)\big)
$$
shows integrality under the proposed gap. As in §1, reduction of the full normalized cofactor gives a common ratio for $b_s$ from $s=3$ modulo five. Here $X_s(0)\equiv F(5)^s\bmod5$ and $f_s\equiv1\bmod5$, so the ratio is $\rho/F(5)$.

If $\rho\ne0$ then the slope two is simple and all remaining slopes are at least three. Dividing out the latter at radius three gives $\operatorname{ord}(Y_4-\xi Y_3)\ge9$ for the slope-two root $\xi$. Since $X_4(0)/X_3(0)\equiv\gamma\bmod25$ and $f_3\equiv f_2\bmod25$, this implies
$$
                      b_4\equiv\frac{\xi}{25\gamma} b_3\bmod25.
$$
If $\rho=0$ there is no slope two and the minimum slope is at least $5/2$. Indeed a smaller one between two and $5/2$ would be unique by the two-slope sum bound, and hence a valuation of a rational $5$-adic number. At radius $5/2$ the cofactor bound is $\frac52 s-2$, by maximizing $\frac52 i-i(i+1)/2$ over integers and using the same division with a square root of five adjoined. Thus $b_5\equiv0\bmod25$.

For $k=1+100j$ and $d=k+6>50$, compute the three shortened digits $0,1,2$. Omitted weights are multiples of $5^{k+t}$, beyond the required $5^{11}$. Each half contributes a unit at each retained digit in the scaled variable. Its hundredth power is one modulo $5^3$. As in ternary-theorem.md §5 this gives a degree-three integer-valued polynomial in $j$ modulo $5^{11}$ for each coefficient of each normalized difference $f_s-f_{s-1}$ through $s=5$. This argument applies to products of weights along words by composing with the translated inputs, and to normalization by unit constants via geometric expansion. Shortened values are used even on small representatives outside the cutoff. Divisibility at four consecutive values permits division by $5^{2s-1}$ throughout this binomial polynomial to obtain a representative modulo 25. Seven consecutive values suffice for a determinant of degree six.

The script finds the following. Write $a_s=([z]b_s,[z^2]b_s)$.

* If $u=0,2$, respectively, the first coordinate of $a_3$ is nonzero modulo five. Thus $\rho\ne0$. But $\det(a_3,a_4)$ is respectively $15,20$ modulo 25 for every $j$, violating the common ratio.
* If $u=3$, the second coordinates of $a_2,a_3$ are $3,0$ modulo five. Thus $\rho=0$. But $[z^2]b_5=5\bmod25$ for every $j$.

The remaining case $u=1$ has not been eliminated here. The displayed progressions in the proposition have $q\ne0$. In fact $Y_1$ has $z$ coefficient $5q\bmod25$ and all higher coefficients zero modulo 25, so $Y_1(0)$ and $Y_1(1)$ cannot both vanish modulo 25. Both $A_0,A_1$ are units, proving the first-layer assertion.

Run `python -B five_empty.py` in this directory with assertions enabled. Its [output](five_empty.txt) is a finite check over the indicated classes. No formal or external verification is claimed.

## 5. All three digits per layer in the mixed case

**Further proposition.** In the same setting, if $u+v>0$ and $r\ge3$, then $F(N5^s)-\gamma F(N5^{s-1})$ belongs to $5^{3s}\mathbf Z_5$ for all $N,s\ge1$ without exceptions.

First $q=0$. Indeed $q\ne0$ forces failure of the two-digit bound for some multiplier, so §3 and §4 leave just the three displayed progressions. In all three cases the first coordinate of the seed of §2 is a unit and stays a unit under the displayed lattice matrix. For $t=1$ the seed is $(2,0,0)$ with $x=2,y=0$, an eigenvector. For $t=3,u=1$ the seed is $(1,0,0)$ with $x=1,y=0$, and it maps to the fixed vector $(1,2,0)$. The extra digits $x$ are checked in the script at the same precision as $y$. Hence $\operatorname{ord}(cY_s)=2s-1$ for all $s$, incompatible with the order bound $3s-3$ for $r\ge3$.

Suppose the leading $n\times n$ minor of $(C_{ij})$ is nonzero for $n=2$ or $3$. The normalized initial $(n+1)$-square of $U$ is then invertible by its Schur complement using the unit $q_{00}$. The first $n$ nonunit slopes sum to $n(n+1)/2$ by the row polygon and are at most $n$ each. Indeed the characteristic coefficient at this vertex has exactly the indicated valuation, the earlier row bounds lie above the corresponding convex lower polygon, and each later slope is at least $n+1$. Every one of these slopes $\alpha<3$ occurs on the removed quotient. Thus the radius-three loss of three in the cofactor is entirely removed since
$$
                     \sum_{i=1}^n(3-\alpha_i)=3
$$
for either $n$. Inverting $I$ at radius three gives $\operatorname{ord}Y_s\ge3s$.

For the mixed data with $q=0$ and both minors zero the [finite calculation](five_empty.py) leaves $(k,t)$ represented by $(22,1)$ and, in the range $t\ge4$, by $(13,7),(8,12),(23,17),(18,22)$ modulo 20. Each has $A\ne0$, so the first nonunit slope is one and is removed. The radius-three bound is thus at least $3s-1$. Put $g_s=5^{1-3s}cY_s\in Z$. Since $Tg_s=5^3g_{s+1}$, the normalized first row of $T$ kills $\bar g_s$ for every $s$.

For $t\ge4$ the entries satisfy $A=B=1$ and $G=H=4$. The reduction of $g_1=v_*/25$ has degree at most two. When $\bar g_s$ has degree at most two, the first-row condition implies that it is a multiple of $z^2-z$. The normalized third row then vanishes on $\bar g_s$ since $G=H$. Thus $g_{s+1}=Tg_s/125$ again has degree at most two modulo five. By induction all reduced vectors vanish at zero and one. These are the only unit-weight digits because $t>0$. Consequently $\lambda(g_s)\equiv0\bmod5$, and $\mathcal L_N Jg_s\equiv0\bmod5$ for every $N$. This gives the desired extra digit on the truncation errors.

For $(22,1)$ we have $r_0=0$, $A=4$ and $D=E=F=0$. Thus $\bar g_1$ has degree at most one, and the first-row condition kills it. Also $g_1/5$ has degree at most three modulo five. Suppose $g_s=5h_s$ with $\deg\bar h_s\le3$. Then $g_{s+1}=Th_s/25$ has degree at most two modulo five, and its quadratic coefficient vanishes by $D=E=F=0$. Again the first-row condition kills the linear coefficient. The row bounds give $\deg\overline{g_{s+1}/5}\le3$, and induction proves $\operatorname{ord}Y_s\ge3s$ here as well.

This argument establishes three digits per layer in the mixed case. It does not infer existence of the proposed geometric gap or prove the full exponent in cases $r>3$.

## 6. Three digits per layer for the all-half case

**Completion of the three-digit result.** The conclusion of §5 holds for $u=v=0$ as well. Thus every ordinary no-deletion list in order $d>50$ with $r\ge3$ has $v_5(E_{N,s})\ge3s$ for all $N,s$.

Keep the notation of §§2 and 5. The same first minors leave only the following representatives of $k\bmod20$. All have $q=0$. The first column of numbers is the second seed coefficient $r_0$.

| $k$ | $r_0$ | $A$ | $B$ | $C$ | $D$ | $E$ | $F$ | $G$ | $H$ | $I$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0 | 1 | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 |
| 11 | 3 | 1 | 2 | 1 | 0 | 0 | 0 | 3 | 1 | 2 |
| 16 | 2 | 0 | 0 | 3 | 0 | 0 | 0 | 2 | 4 | 3 |
| 18 | 1 | 2 | 4 | 3 | 0 | 0 | 0 | 4 | 3 | 1 |
| 22 | 2 | 0 | 0 | 0 | 0 | 4 | 2 | 4 | 3 | 4 |
| 23 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 3 | 1 | 1 |

The case $4$ is handled by the last induction of §5 for the class $(22,1)$. At $22$ the operator $T/25$ preserves $L_2$ with reduced second row $(0,4,0,\ldots)$. The seed $v_*/25$ in that lattice has unit second coordinate, so $\operatorname{ord}(cY_s)=2s$ at every layer. This contradicts $r\ge3$.

At $16,23$ the operator $T/25$ preserves $L_1$, so every nonunit slope is at least two. The coefficient of degree two in its Fredholm determinant is nonzero modulo five by the displayed matrix of §2 on $L_1$. Indeed $A=B=D=E=0$ and $CG\ne0$, so the sum of its principal minors of size two reduces to $-CG$. No further coordinates enter since the reduced image is in the first three. The nonunit spectrum of $U$ is that of $T$, as $J$ identifies $Z$ with the kernel of the unit functional. Hence two slopes equal two and are removed for $r\ge3$. Both the lattice and the ordinary Gauss norm give the same Fredholm determinant since the change of coordinates and its inverse are bounded over $\mathbf Q_5$.

For $23$ put $g_s=5^{1-3s}cY_s$ as in §5. These are integral by the two removed slopes. Modulo five each has degree at most three, by the row bounds for $T$ and the starting formula for $g_1$. Since $Tg_s\in125 Z$, the normalized first row forces $[z^3]g_s\equiv0\bmod5$ using $C=2$. Applying this also at $s+1$ yields
$$
                  G[z]g_s+H[z^2]g_s\equiv0\bmod5.
$$
In particular $g_1$ vanishes modulo five by $r_0=0$ and $G\ne0$. If $g_s=5h_s$ with $\deg\bar h_s\le3$, then the second row $D=E=F=0$ implies $[z^2]g_{s+1}\equiv0\bmod5$ as in §5. The displayed relation kills the linear term, and the row bound gives the same inductive hypotheses at $s+1$. This proves the sharp three-digit result in the class $23$.

Finally consider $11,16,18$. For $11,18$ the first slope one is removed as in §5. For $16$ the preceding two slopes of valuation two are removed. The losses in the cofactor at scales three and four are therefore at most one and three, respectively. Exactly as in §1 this gives a common ratio modulo five for
$$
        d_s=5^{1-3s}(f_s-f_{s-1})\qquad(s\ge3\text{ compared with }s-1).
$$
In detail, $I(t/125)$ reduces modulo five to a linear polynomial by the first two positive slopes summing to at least seven. The normalized product has coefficient order at least $s-2$ by the scale-four bound. Passing to normalized differences divides the ratio by $F(5)$ modulo five, just as in §4. Writing $e_s=[z^2]d_s$, this implies $e_2e_4-e_3^2=0\bmod5$.

For $k=k_0+20j$ in each of these three classes compute the shortened digits zero through two modulo $5^{12}$. The omitted weights have order at least $k>50$. Each retained half weight has twentieth power congruent to one modulo $5^2$, so the normalized differences have degree at most five in $j$ in the binomial interpolation argument of §4. Six evaluations therefore verify the divisibilities allowing the rescaling of $e_s$ through $s=4$. The reduced determinant is represented by an integer-valued polynomial of degree at most ten. The script checks eleven consecutive values and obtains constant residues $1,4,1$ in the three respective classes. The nonzero determinants exclude these last classes.

## 7. Four digits per layer in the mixed case

**Proposition.** In the setting of §5, assume $r\ge4$. Then $v_5(E_{N,s})\ge4s$ for all positive $N,s$.

Again $q=0$ by §5. In normalized rows of $U$ write $m_n$ for the determinant on indices $0,\ldots,n$ modulo five. If $m_3$ or $m_4$ is nonzero, the proof of §5 at radius four applies verbatim, with the sum of removed slope savings at least $4n-n(n+1)/2=6$ for $n=3,4$. This proves the result in those cases.

In the other cases a finite computation through degree four suffices. For $t\ge5$ only translations by zero and one survive to that degree in the reduced digit formula. For $1\le t\le4$ our assumption $d>50$ ensures $k\ge5$, so translations beyond two vanish. The period $20$ of §3 is still valid at degree four because every unit in $\mathbf F_5[X]/X^5$ has twentieth power one. The extra factor $(1-X^4)^{-d/2}$ requires only $d\bmod5$. The [script](five_mixed_four.py) computes initial minors from the actual digit weights and finds just
$$
                     (k_0,t,K)=(22,1,3),(24,1,1),(18,2,1)
$$
where $k=k_0+20j$, $j\ge0$. Here $K=1$ if $m_2\ne0$, removing the first two positive slopes with total three, and otherwise $K=3$ because $m_1\ne0$. The same cofactor argument then gives
$$
              f_s-f_{s-1}\equiv0\bmod5^{4s-K}\mathcal O.            \tag{2}
$$
In these classes the digits three and four may be omitted since their weights have order at least $k+t>40$ for $d>50$. The shortened operator can be used on every representative in the interpolation.

Fix a last layer $S\le4$ and put $P=4S-K$, $n=\lfloor(P-1)/2\rfloor$. Through precision $5^P$ the coefficients of each normalized difference in (2) are binomial polynomials of degree at most $n$ in $j$, as in §6. The coefficient of $\binom ji$ has valuation at least $2i$, so these representatives are integral also in the monomial basis. Compute at $j=0,\ldots,n$ with working precision $P+v_5(n!)$ and use finite differences. For each binomial coefficient division by $i!$ is now safe. More explicitly the infinite binomial expansion has all coefficients divisible by $5^{2i}$, since the property is stable under sums, products and inversion at a unit. Terms above degree $n$ vanish at the sample points and, in the binomial basis, are zero modulo $5^P$ at every integer. The retained coefficients are therefore recovered in the ordinary basis to the required precision. Only output indices $1\le i<4s-K$ need checking by row divisibility.

To solve the resulting system of ordinary integral polynomials, discard any congruence already identically zero coefficientwise. For the others divide out the common powers of five in the coefficients and modulus. Test the five residues of $j$ on every normalized congruence modulo five. For each common root $j_0$, substitute $j=j_0+5x$ and repeat. Each still active polynomial has then gained at least one common power of five, so recursion terminates. This includes singular roots.

At $(24,1)$ and $(18,2)$ no residue survives layer two for any split of $t$. At $(22,1)$ the surviving residues of $j$ at layer three are $2174$ and $2839$ modulo $3125$ for $u=0,1$ respectively. Neither has a surviving lift at layer four. This proves (2) impossible in the remaining classes. The [recorded output](five_mixed_four.txt) is reproduced with `python -B five_mixed_four.py` beside the preceding scripts.

## 8. Five and six digits per layer in the mixed case

**Proposition.** In the setting of §5, put $R=5$ or $6$ and suppose $r\ge R$. Then $v_5(E_{N,s})\ge Rs$ for all positive $N,s$.

For $R=5$, a unit minor $m_4$ removes the entire loss $10$. If $m_4$ vanishes then §7 has already excluded the classes with $m_3=0$. The remaining classes are
$$
 (k,t)=(17,3),(6,7),(23,8),(21,12),(18,13),(16,17),(13,18),(11,22),(8,23)
$$
with representatives as in §7, including $t\ge5$ represented modulo 20 by $5,\ldots,24$. In every case $q_{20}$ or $q_{30}$ is nonzero. But $m_3\ne0$ saves $15-6=9$ at scale five, forcing $\operatorname{ord}Y_1\ge4$. This contradicts either nonzero coefficient.

For $R=6$ we have thus reduced to $m_4\ne0$. This saves $24-10=14$ at scale six. Therefore
$$
 \operatorname{ord}Y_s\ge6s-1,\qquad
       [X^i]V_0(X)\equiv0\bmod5^{5-i}\quad(1\le i\le4),
 \qquad V_0(5z)=U1.
$$
The table in the [script](five_mixed_four.py) shows that $q_{i0}=0$ for $1\le i\le4$ requires $5\mid k$ and $5\mid t$. Write $K=k/5$, $T_0=t/5$.

Use the following further tests.
1. Check the coefficients through degrees $1,2,3$ of $V_0$ modulo 25.
2. Check $C_{55}$ modulo five. In rows one through four column five of $C$ vanishes, since $(X+b)^5\equiv X^5+b$ modulo five and each surviving weight modulo five is a series in $X^5$ through degree four. Thus $m_5\ne0$ if $C_{55}\ne0$, removing the entire loss at scale six.

These tests depend only on $K\bmod20$, $T_0=1$ or $T_0\ge2$ modulo 20 in the latter range, and $u\bmod5$. Indeed at digits zero and one the half and both pair weights are units in the unscaled variable. Their hundredth powers are one modulo $(25,X^4)$ and modulo $(5,X^6)$. The two pair weights are equal modulo five, so changing five pairs of one type into five pairs of the other preserves both precisions. At digit two the weight is in $(5,X)^t$, so only $t=5$ can affect these tests and then only in degree five modulo five, where the types again coincide and the half factor is a unit. Digits three and four vanish at both precisions by $k+t\ge10$, also true for our representatives $K=1,\ldots,20$ and $T_0=1,\ldots,21$. This covers $k=0$ in the large-$t$ case. The constant term of a half factor at digit two is one modulo five.

For those passing the first test with $C_{55}=0$, the only representatives $(K,T_0,u\bmod5)$ are
$$
               (1,19,0),(6,14,0),(11,9,0),(16,4,0).
$$
They have $q_{50}=0$. Also the first five normalized rows $C_{ij}$ on input degrees one through six kill both $z^5$ and $z^6-3z$. These identities need only weights through degree five modulo five. As the initial four-square is invertible, these two vectors span the common kernel of the first **four** normalized rows on those six columns.

To finish, put $g_s=5^{1-6s}cY_s$. The starting vector $g_1=v_*/5^5$ has degree at most five modulo five and is killed by the first four rows since $Tg_1\in5^6 Z$. Its fifth coefficient reduces to $q_{50}=0$, so $g_1=5h_1$ with $\deg\bar h_1\le6$. If $g_s=5h_s$ with $\deg\bar h_s\le6$, then $Th_s=5^5g_{s+1}$. Hence $\bar h_s$ lies in the common kernel of the first four rows and is also killed by the fifth row. Consequently $\bar g_{s+1}$ has degree at most four. It is killed by the same first four rows, so vanishes. Row divisibility now bounds the degree of $\overline{g_{s+1}/5}$ by six. Induction proves the sharp six-digit bound.

The checks are reproduced by the same command as for §7. Only the three reduced parameters and the indicated low-degree digit coefficients enter this step.

## 9. Excluding the singular fifth minor for mixed lists of gap at least seven

Suppose $t>0$ and $r\ge7$. Then $m_5\ne0$.

Assume the contrary. Use §8, including its four exceptional classes, in which $t\ge20$. The unit $m_4$ saves $28-10=18$ at scale seven, leaving loss three. By §8 the first layer already has order at least six. Thus the successive normalized differences $\Delta_s=f_s-f_{s-1}$ satisfy
$$
  \operatorname{ord}\Delta_s\ge D_s,\qquad (D_1,D_2,D_3,D_4)=(6,11,18,25).
$$
The following calculation uses these necessary conditions. Only digits zero and one matter through precision $5^{18}$.

Write $u=5U_0$. By $\operatorname{ord}\Delta_1\ge6$ we have $[X^i]V_0(X)\equiv0\bmod125$ for $1\le i\le3$. These tests depend only on $K,T_0\bmod100$ and $U_0\bmod5$. Indeed, in the unscaled variable the unit weights to the five-hundredth power are one modulo $(125,X^4)$, and the quotient of the two pair weights to the twenty-fifth power is one modulo $125$ by (8) of descent.md. Checking the $4\cdot5^3$ lifts gives exactly
$$
     K=1,6,\ldots,96,\qquad T_0=100-K,\qquad U_0=0
$$
as representatives. Hence for integers $h,n,b\ge0$,
$$
        k=5(1+5h),\qquad k+t=500n,\qquad u=25b.
$$

For digit $i=0,1$ let $D_{m,i}=\phi_i^{(m)}(5z)$ denote the scaled weight of a single orbit of denominator $m$. Use shortened weights
$$
 W_i=(D_{2,i}/D_{4,i})^{5(1+5h)}
         D_{4,i}^{500n}(D_{3,i}/D_{4,i})^{25b}.
$$
Each ratio used here is one modulo five. The factor with exponent $500n$ gains at least four digits per unit of the increment in $n$, since the fourth power is one modulo five and $500=4\cdot125$. Indeed the scaled weights of a single orbit reduce to 1 at digit zero and 3 at digit one. In particular, incrementing any of $h,n,b$ by $5^e$ multiplies each $W_i$ by an element of $1+5^{3+e}\mathcal O$. The formula using quotients also defines the shortened weights on every interpolation point, including those for which the original multiplicities would be negative.

On a box $(h,n,b)=x+5^e(X,Y,Z)$ expand these three multiplicative factors by the binomial theorem. Modulo $5^P$, each coefficient of a normalized difference for the shortened operator has a polynomial representative of total degree at most $\lfloor(P-1)/(3+e)\rfloor$ on nonnegative integers $X,Y,Z$. Products preserve the degree bound at every precision by adding orders, as does the geometric series for the inverse of a normalizing constant, whose variation has order at least $3+e$. All degrees used below are at most three. Thus the representatives are integral in the ordinary monomial basis as well. They are recovered by finite differences from the simplex of nonnegative triples with sum at most that degree. For each layer $s$ under consideration impose only the coefficient equations of indices $1,\ldots,D_s-1$. Higher coefficients vanish by the row bounds.

The elimination proceeds as follows. Express all congruences with a common modulus $5^M$ by multiplying each row of monomial coefficients by the required power of five. Select a coefficient of least valuation, scale that row by a unit to make the pivot a power of five, and eliminate the pivot column from all remaining rows. Retain the pivot equation and iterate on the remaining rows. Divide common powers of five out of each retained equation and its modulus. Test all 125 triples modulo five simultaneously against the reduced system. Any solution must pass these tests. For a surviving triple $y$ replace the three variables by $y+5(X',Y',Z')$ and repeat the process, or recompute the polynomials in the smaller box at higher precision.

| $e$ at start | $x$ at start | $P$ | layers required | successive possible triples |
|---:|---|---:|---|---|
| 0 | $(0,0,0)$ | 11 | 1,2 | $(4,0,0),(4,0,0)$ |
| 2 | $(24,0,0)$ | 18 | 1,2,3 | $(4,0,0),(4,0,0),(3,0,0),(3,0,0)$ |
| 6 | $(11874,0,0)$ | 25 | 1,2,3,4 | none |

Before the final step $k\equiv296855$ and $t\equiv93770\bmod390625$. Thus all omitted digits have order at least 25 on the original data at that step too. The contradiction is reproduced by [five_mixed_seven.py](five_mixed_seven.py) with the [recorded output](five_mixed_seven.txt).

## 10. All larger gaps for mixed lists

**Theorem.** If $t>0$ and $r\ge7$, the estimate $\operatorname{ord}Y_s\ge rs$ holds at every positive layer. In particular the congruence holds for every positive multiplier.

Put $e=\min(v_5(k),v_5(t))\ge1$, using $v_5(0)=+\infty$, and $f=\min(e,1+v_5(u))$. By §§8–9 the minor $m_5$ is a unit, and $\operatorname{ord}Y_1\ge6$. We prove
$$
                       f\ge2,\qquad \operatorname{ord}Y_1\le f+4.       \tag{3}
$$

For $m=2,3,4$ and $i=0,1$ normalize the **unscaled** digit weight by its constant term and put $\ell_{m,i}=\log(\phi_i^{(m)}(X)/\phi_i^{(m)}(0))$. Only degrees one through three are used. They are integral since the denominators in the logarithmic series through degree three are units. By (8) of descent.md the two pair weights are equal modulo five for each digit, so the same holds for their logarithms. In the ordered columns $2,4,(3-4)/5$, define $M_i$ with rows given by the coefficients of degrees $1,2,3$ of
$$
       \ell_{2,i},\quad\ell_{4,i},\quad (\ell_{3,i}-\ell_{4,i})/5.
$$
Let $x=(k,t,5u)^t$, and let $c$ be the exact aggregate constant of digit one. Then the digit zero and one contribution to $V_0(X)$ through degree three equals
$$
                 \exp(M_0x)+c\exp(M_1x),
$$
identifying each column vector with a series of degrees one through three and discarding all terms of degree four or higher. Write $w=3^{k+t}\bmod5$. Since $t>0$ the other digits have constant terms divisible by five, so $c\equiv w\bmod5$ and ordinarity gives $w=1,2,3$.

Here are the low logarithms modulo 125, each triple listing the three coefficients.

| $m$ | $\ell_{m,0}$ | $\ell_{m,1}$ |
|---:|---|---|
| 2 | $(89,0,31)$ | $(90,61,75)$ |
| 3 | $(97,0,124)$ | $(37,11,97)$ |
| 4 | $(17,0,29)$ | $(62,6,52)$ |

For $J_w=M_0+wM_1$ this gives $\det J_1,\det J_2,\det J_3\equiv20,24,4\bmod25$ respectively, and
$$
                 J_1\equiv
   \begin{pmatrix}4&4&11\\11&6&1\\6&6&3\end{pmatrix}\pmod{25}.
$$
The [arithmetic check](five_mixed_log.py) recovers the table using only the exact orbit coefficients at integers.

First assume $f=1$. All terms of degree one through three of $V_0$ vanish modulo $125$ by the bound on $Y_1$. The digits beyond one contribute zero modulo 25 in these degrees, since each weight is in $(5,X)^t$ and $t\ge5$. Reducing the exponential expression modulo 25 now forces $J_w(x/5)\equiv0\bmod5$. Because $x/5$ is primitive, $w=1$ and the right kernel gives
$$
      x/5\equiv(K,-K,0)^t\bmod5,\qquad K=k/5\not\equiv0\bmod5.
$$
In particular $5\mid u$, so $c\equiv1\bmod25$ since all three multiplicities are divisible by five and the three single-orbit constants have the same residue. Digits beyond one contribute zero even modulo $125$ in the first three degrees. This follows at once when $t\ge10$. At $t=5$, all five pairs have the same type, so their weight is a fifth power of a series with constant divisible by five. In degrees at most three its binomial expansion gives the extra factor of five.

Apply $H=(4,3,1)$, a left kernel row of $J_1$ modulo five, to the first three coefficients of $V_0$ divided by 25. More precisely the linear part contributes $HJ_1x/25\equiv3K\bmod5$. The two first-order logarithms $M_0x/5,M_1x/5$ are opposite modulo five and the former has first two coefficients $(2K,0)$. Thus the two quadratic terms together contribute $H(0,4K^2,0)^t=2K^2\bmod5$. Cubic terms vanish at this precision. This proves
$$
                         3K+2K^2=0\bmod5.
$$
It follows that $K\equiv1\bmod5$. Since $K+T_0\equiv0\bmod5$ and $w=1$ implies $4\mid K+T_0$, these are precisely the four classes of §8 with $m_5=0$. This contradicts §9.

We have proved $f\ge2$. Digits two through four vanish in the first three degrees modulo $5^{f+2}$ since $t\ge5^e$. The quadratic and higher terms vanish at this precision since $2f\ge f+2$. If all first three coefficients vanished modulo $5^{f+2}$, then $(M_0+cM_1)x$ would be zero to the same precision. Its matrix has determinant of valuation at most one. Indeed $w\ne1$ gives a unit, and for $w=1$ all multiplicities are divisible by five, which gives $c\equiv1\bmod25$ as above. Multiplication by the adjugate would force $x\in5^{f+1}\mathbf Z_5^3$, impossible. Some coefficient therefore has valuation at most $f+1$ in the unscaled variable. Passing to $5z$ costs at most three digits. This proves (3).

Finally put $L=5^e$. For each digit the total unscaled weight is a series in $X^L$ modulo five, since the two pair types agree modulo five and $L$ divides $k,t$. On degrees $0,\ldots,L-1$ the normalized matrix is upper triangular with diagonal $q_{00}$, by translating each input $(X+b)^j$. Thus every $m_n$ with $n<L$ is a unit. If $r>L$, the cofactor estimate at radius $L$ using $m_{L-1}$ gives $\operatorname{ord}Y_1\ge L$, contradicting (3) since $5^e>e+4$ for $e\ge2$. Consequently $r\le L$, and the same argument at radius $r$ with $m_{r-1}$ gives $\operatorname{ord}Y_s\ge rs$ as claimed.

For $d\le50$ the earlier projection theorem, §2 case 2 of hodge-gap-projection-at-one-2026-12-20, already covers all allowed ordinary lists at five with $h\le50$. The no-deletion exception at order 25 is nonordinary. For dimension two and $d=6$ the explicit endpoint proof is §6 of bands.md in hodge-gap-kernel-at-one-2026-12-20. These are local geometric results. No auxiliary rational realization is required here.
