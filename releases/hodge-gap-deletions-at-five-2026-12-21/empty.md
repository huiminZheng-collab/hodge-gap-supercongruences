# A local exclusion for denominators 2, 3 and 4 at five

Work at $+1$ with lower entries one. Write $O_m$ for the complete primitive orbit of denominator $m$, and put
$$
 \mathcal A=xO_2+yO_3+zO_4,\quad w=y+z,\quad N=x+w,\quad
 d=x+2w,\quad G=\lfloor(d-1)/2\rfloor .
$$
Use the local assumptions at 5 of the [uncentered projection lemma, §1](framework.md), in particular the filtered transfer realization, the opposite flag and an actual stable polarized extreme summand containing the endpoint classes. Its first positive grade is $r$. All multiplicities are nonnegative integers.

**Theorem.** If $w\ge6$, $y>0$ and $N\not\equiv2\bmod4$, then $r=1$. The result uses only 5. There is no upper bound on the multiplicities. The [assembly](README.md) treats the other cases under the indicated comparison assumptions.

**Strategy.** At five the deletion count of this list is zero. The precision supplied by the deletion count in the [mixed-modulus approach](snf/AUDIT.md) disappears. We retain its requirement that a single labeling separates 0 from 1 and that every entry crossing the separation imposes a condition. A unit leading block now supplies the integral projector. By dividing each transfer row by its own power of 5 and factoring powers out of *differences* of weights, we can read the first remaining base-5 digits, including after arbitrarily many zero digits. We keep both the right and left commutation equations. The linear systems needed after this reduction have at most three unknowns.

## 1. The finite quotient and its precision

Write $A_m(j)=\prod_{\alpha\in O_m}((\alpha)_j/j!)$. Use the [integral digit weights](../hodge-gap-descent-at-one-2026-12-20/descent.md), with
$$
 \phi_{m,b}(5n)=A_m(5n+b)/A_m(n),\qquad
 D_b(X)=\phi_{2,b}(X)^x\phi_{3,b}(X)^y\phi_{4,b}(X)^z .
$$
The transfer on polynomials is given before finite reduction by
$$
 U f(T)=\sum_{b=0}^4 D_b(5T) f(5T+b).
$$
The actual finite matrix $B$ on degrees $0,\ldots,d-2$ differs from $U$ by entries in $5^G$ on polynomial inputs. Row $i$ has valuation at least $\min(i,G)$. At $b\ge2$ every $O_3$ or $O_4$ factor evaluated at $5T$ is divisible by 5 in the integral Tate algebra. Thus the omitted shifts $b\ge2$ cost at least $w$ digits on every monomial. The active shift constants are 1 and $a=D_1(0)\equiv c=3^N\bmod5$, so the ordinary condition is $1+c\ne0$.

For $k\le G$ write $R=\operatorname{diag}(1,5,\ldots,5^{k-1})$, and split $B$ after its first $k$ rows and columns. When $M=R^{-1}B_{11}$ is invertible over $\mathbf Z_5$, the uncentered lemma gives the quotient
$$
 \pi=(I,H),\quad S=B_{11}+HB_{21},\quad
 H=M^{-1}\big(R^{-1}B_{12}+R^{-1}H(B_{22}-B_{21}H)\big).
                                                               \tag{1}
$$
The iteration is contractive by a factor at most $1/5$. The induced projector $E$ is integral upper triangular with diagonal $\chi_i\in\{0,1\}$ and commutes with $S$. Put $D=R^{-1}S$, $\Xi=\operatorname{diag}(\chi_i)$. Then
$$
 D E=R^{-1} E R D,\qquad
 \bar D=\bar M,\qquad \bar E=\bar D^{-1}\Xi\bar D.                    \tag{2}
$$
For a gap $r\ge2$ one must have $\chi_0=1,\chi_1=0$. The same labels are used across all tests on the same flag.

We record a comparison principle. These calculations hold also using powers of $T+\eta$, $\eta\in\mathbf Z_5$, as coordinates. Translation preserves the flag, and higher rows contribute to lower rows only with their original powers of 5. In the contraction argument the first $k$ translated monomials still belong to the pure part and give a basis on the quotient. For an auxiliary finite matrix with the same row bounds we can use (1) without any geometric assertion. Suppose two inputs to (1) differ in the first $k$ rows by $5^{i+s}$ in row $i$ and in the remaining rows by $5^{s+k-1}$, $s\ge1$. By simultaneous iteration $H-H_*\in5^s$. Consequently
$$
 D-D_*\in5^s,\qquad
 (D-D_*)_{ij}\equiv 5^{-i}(B-B_*)_{ij}\pmod{5^{s+1}}\quad(i\le k-2).
                                                                    \tag{3}
$$
The last formula also holds for $i=k-1$ if the tail difference is in $5^{s+k}$. Indeed $(H-H_*)B_{21}$ has order at least $s+k$ and the other error is $H_*(B_{21}-B_{*,21})$.

If an integral upper triangular $E_*$ commuting with $S_*$ has the same diagonal, then $E-E_*\in5^s$. To see this, subtract the equations (2). A first nonzero digit of the strictly upper triangular difference before precision $s$ would be killed by the invertible $\bar D$, since conjugating the difference by $R$ gains a digit. In particular if $E_*=\Xi$ and $D_*$ commutes with $\Xi$, then
$$
 \bar D_*\,Z=[\Xi,\Delta],\qquad Z=\overline{(E-\Xi)/5^s},\quad
 \Delta=\overline{(D-D_*)/5^s}.                                     \tag{4}
$$
Here $Z$ must be strictly upper triangular. We use this observation even when the matrix $D_*$ is not diagonal.

## 2. The first two digits of commutation

The finite calculations below are supplied in [check_empty.py](check_empty.py) with [output](check_empty.txt). In the original monomial coordinates set
$$
 C_{ij}=[X^i]\sum_{b=0,1}D_b(X)(X+b)^j .
$$
For the first five rows modulo 5 we can ignore other shifts. The two active weights of $O_3$ and $O_4$ are equal modulo $(5,X^6)$. The individual active constants for shift one are all 3 modulo 5. Frobenius makes the coefficients through degree four depend only on $x\bmod5,N\bmod20$, with the constant phase fixed.

For each of the 75 ordinary classes, take the largest $2\le k\le5$ with invertible leading $C$-square modulo 5. Such a $k$ exists in every class. Test whether (2) gives an upper triangular $\bar E$ with the prescribed diagonal, for some choice of the remaining labels. The survivors have
$$
    (x\bmod5,N\bmod20)\in
    \{(0,0),(0,5),(0,15),(1,0),(2,0),(2,1),(2,19),(3,0),(4,0)\}.
                                                                    \tag{5}
$$
The following refinements use the specified sizes, which need not be maximal.

* For $x\equiv0\bmod5$ in (5), size four is invertible.
* For $N\equiv0\bmod20$ and $5\nmid x$, use size four except for $x\equiv3\bmod5$, where we use size five. The only labels are $1010$ and $10101$, respectively.
* For $x\equiv2\bmod5$, $N\equiv1,19\bmod20$, use size five. The only labeling is $10111$.

Consider the last two classes. Here $G\ge6$ and $w\ge6$. Modulo 25 we need $C_{ij}$ through $i=4$ and modulo 5 through $i=5$, including column 5. The errors in $U$ cost at least six digits. Write $C_0$ for the leading square of size five and $h_0=(\bar C_0^{-1}\bar C_{[0,5),5})_4$. Equation (1) gives
$$
           D_{ij}\equiv C_{ij}+5[i=4] h_0 C_{5j}\pmod{25}
                \qquad(0\le i,j<5).                                \tag{6}
$$
Indeed $H\bmod5$ is determined by the first term in (1). Rows starting at six contribute zero in this calculation.

The complementary image of $E$ has dimension one and is generated by $T-\lambda$, since the flag through degree one is preserved. It is $S$-stable. From rows zero and one, writing $a_0=D_{01}/D_{00}$,
$$
 \lambda\equiv\big(D_{01}+5a_0(D_{11}-a_0D_{10})\big)/D_{00}\pmod{25}.
$$
The right eigenvector and the first column of (2) now impose
$$
  D_{i1}-\lambda D_{i0}\equiv0\pmod{25}\quad(i=2,3,4),\qquad
  D_{10}-5\bar E_{12}D_{20}\equiv0\pmod{25}.                        \tag{7}
$$
The second constraint uses $E_{11}=0$. The first three conditions alone leave four candidates per phase.

The tests are periodic in $x,w$ modulo 100, and in $y$ modulo 5. Indeed replace the weights by $\phi_{2,b}^x\phi_{4,b}^w(\phi_{3,b}/\phi_{4,b})^y$. On the two shifts each hundredth power is 1 modulo $(25,X^5)$ and modulo $(5,X^6)$ by the binomial theorem and the order of the constant. The ratio is 1 modulo $(5,X^6)$, so its fifth power is 1 at the required precision. We may use $0\le x<100$, $6\le w\le105$, $0\le y<5$ as representatives. For each of the two phases the first failures in the order $2,3,4,1$ in (7) have counts $400,80,16,4$, respectively, accounting for all 500 triples.

## 3. Precision after extracting a common power

We detail the estimates used for the remaining classes. For $b=0,1$ put $R_b=\phi_{3,b}/\phi_{4,b}$ in the unscaled variable $X$. The following are the positive-degree coefficients through degree three of the logarithms normalized by their constants, and the constant through cubic coefficients of $(R_b-1)/5$, all reduced modulo 5.
$$
\begin{array}{c|c|c|c}
 b& \log\phi_{2,b} &\log\phi_{4,b}&(R_b-1)/5\\ \hline
 0&(4,0,1)&(2,0,4)&(0,1,0,4)\\
 1&(0,1,0)&(2,1,2)&(3,0,1,4)
\end{array}                                                         \tag{8}
$$
Use $R_b\equiv1\bmod(5,X^6)$, also verified from the individual weights. To verify all required data one can interpolate $\phi_{m,b}(5T)$ from the 16 rational samples at $0,\ldots,15$. Terms of degree 16 or above have order at least 16 on these samples. Newton interpolation loses at most $v_5(15!)=3$, then undoing the substitution through degree five loses at most five more. Hence all six unscaled coefficients used modulo 25 are valid.

Let $s\ge1$. For a normalized integral unit $f(X)$ with constant one raised to a nonnegative exponent divisible by $5^s$, the positive coefficient of degree $i$ after $X=5T$ has order at least $s+i-\lfloor\log_5 i\rfloor$. This follows from $v_5\binom{n}{j}\ge v_5(n)-v_5(j)$ for $1\le j\le i$. For $R_b^y$ with $5^{s-1}\mid y$, its constant differs from 1 by order at least $s$, and positive coefficients have the same bound for $i\le5$ because the positive part through degree five is divisible by 5 before substitution. For $i\ge6$ one may lose one further digit, giving order at least $s+4$. These bounds hold also for differences multiplied by an integral analytic factor in $5T$ or an input monomial $(5T+b)^j$. Thus every row of index at least four of the difference costs at least $s+4$. In degrees one through three the first digit after division by $5^{s+i}$ is obtained by linearizing the powers in (8). Higher powers of the logarithm cost an additional digit in these degrees. For $R_b^y$ this uses the column including its constant in (8). After normalizing $R_b$ by its constant, omit that entry. A translation of the output variable by an integral constant does not change these first positive digits, because higher rows have an extra factor 5.

## 4. Three unknown digits and the cuts of a four-dimensional flag

Suppose $5\mid x,w$. Put $t=\min(v_5(x),v_5(w))\ge1$, $v_5(0)=+\infty$, and
$$
 s=\min(t,1+v_5(y)),\qquad (X_0,W_0,Y_0)=(x/5^s,w/5^s,y/5^{s-1}).
$$
Their reductions are not all zero. Since $w\ge6$ and $w\ge5^s$, $\min(G,w)\ge s+4$. On the first four coordinates compare with the constant model
$$
                V f(T)= f(5T)+a f(5T+1),\qquad a=D_1(0).
$$
It maps each initial degree flag to itself. In the monic eigenbasis $P_j(T)$, $j=0,1,2,3$, the quotient is exactly $(1+a)R$. These eigenpolynomials are integral, since solving downward in degree and dividing row $i<j$ by $5^i$ leaves diagonal difference $(1+a)(1-5^{j-i})$, a unit. Their reductions $p_j$ satisfy
$$
        p_j(X)+c p_j(X+1)=(1+c)X^j .
$$
Indeed compare all coefficients below $j$ in the scaled eigenvector equation. The change of basis is upper unitriangular. Conjugation on rows after scaling adds to row $i$ only higher rows times $5^{l-i}$ for $l>i$.

In this basis apply (3)–(4) with $E_*=\Xi$. On the first four rows the constant model has zero variation in row zero, and the other differences have the required bounds by §3, since $a$ includes the full constant. For $0\le j<i\le3$ every edge with $\chi_i\ne\chi_j$ forces the linear form
$$
 [X^i]\sum_{b=0,1} c^b p_j(X+b)
     (X_0 L_{2,b}(X)+W_0 L_{4,b}(X)+Y_0 L_{R,b}(X))=0              \tag{9}
$$
in $\mathbf F_5$, where the three $L$'s are the polynomials of (8) with their constants removed. This follows since $\bar D_*=(1+c)I$ and $Z$ is strictly upper triangular.

For clarity the coefficient rows of (9) are as follows. Read each triple in the order $X_0,W_0,Y_0$.
$$
\begin{array}{c|ccc}
 (i,j)&c=1&c=2&c=3\\ \hline
 (1,0)&441&411&431\\
 (2,0)&111&222&333\\
 (2,1)&224&300&103\\
 (3,0)&113&132&101\\
 (3,1)&301&342&143\\
 (3,2)&002&004&440
\end{array}
$$
Testing the four cuts $(1,0,\chi_2,\chi_3)$ gives no nonzero vector for $c=2,3$. For $c=1$ a nonzero vector requires $\chi_3=0$ and lies on $(X_0,W_0,Y_0)=(u,-u,0)$. This small elimination is checked exhaustively in the script. In particular $N$ is divisible by 20.

## 5. A second reduction about the reflection

We are left with $20\mid N$. Set
$$
  e=\min(v_5(N),1+v_5(y)),\quad M=N/5^e,\quad Y=y/5^{e-1}.
$$
At least one of $M,Y$ is a unit. Here $\min(w,G)\ge e+4$. Indeed $e\le1+\lfloor\log_5 w\rfloor$ since $0<y\le w$, and $G\ge w-1$. The inequality for $w=6$ follows separately from $N\ge20$.

Use the exact reflection of [the active weights, §1](reflection.md). Put $g_b(T)=\phi_{4,b}(5T)/\phi_{2,b}(5T)$ for $b=0,1$. Then $g_0(T)=g_1(-1/4-T)$. The comparison transfer
$$
       V_* f(T)=\sum_{b=0,1}g_b(T)^w f(5T+b)
$$
commutes with reflection $T\mapsto-1/4-T$. Use powers of $T+1/8$ and truncate $V_*$ there to the first $d-1$ degrees. This preserves the symmetry, the required row bounds and the reflection diagonal with entries $(-1)^i$. Its quotient (1) has the same symmetry by uniqueness of the fixed point. In particular it commutes with the parity projector $\Xi_{\rm ev}$ onto even degrees.

The actual weights on these shifts differ by the multipliers
$$
                    \phi_{2,b}(5T)^N R_b(5T)^y .
$$
Their constant difference from 1 is divisible by $5^e$, because $4\mid N$ and $5^e\mid N$. The half factor alone contributes nothing to the constant at precision $5^{e+1}$. Section 3 applies with $s=e$. Thus the two transfers have the same invertible leading reduction for the chosen $k$. The normalized quotient differences through row three are given by (3). All those entries can be computed in the centered variable by
$$
  \Delta_{ij}=[X^i]\sum_{b=0,1} G_b(X)^w
        (X+b-1/2)^j \big(M L_{2,b}(X)+Y (R_b(X)-1)/5\big),
   \quad G_b(X)=1+3(-1)^b X+2X^2 .                                   \tag{10}
$$
The expression is in $\mathbf F_5$, through degree three. Here $G_b$ is the cubic truncation of the reduction of the active ratio, obtained by dividing the orbit weights, and the centered input is exact since $5T+b+1/8=5(T+1/8)+b-1/2$. The upper degree terms do not enter by the precision estimate. The variation of the constant of $R_1$ must now be included.

For $5\nmid w$ take $k=4$ except at $w\equiv2\bmod5$, where $k=5$. The labels in §2 give $\Xi=\Xi_{\rm ev}$. Apply (4). Column zero has $Z e_0=0$, so $\Delta_{10}=\Delta_{30}=0$. At $w\equiv2$, use also column one. It has only $Z_{01}$ possibly nonzero. Rows zero and two give
$$
                  \Delta_{21}-(\bar D_{*,20}/\bar D_{*,00})\Delta_{01}=0.
$$
Here the ratio equals $1/2$ by $G_0^2+G_1^2$.

When $5\mid w$, §4 gives $\chi_3=0$ and $k=4$. If $\chi_2=1$ we again have the parity projector. If $\chi_2=0$, the projector has rank one and image spanned by 1. Thus $S1$ is constant. The comparison sends 1 to an even polynomial on the quotient. Subtraction again gives $\Delta_{10}=\Delta_{30}=0$.

The following table gives the two vanishing rows, using the column-one condition in place of row three for $w\equiv2$.
$$
\begin{array}{c|cc}
 w\bmod5& \text{first}&\text{second}\\ \hline
 0&(4,1)&(1,3)\\
 1&(4,2)&(1,2)\\
 2&(4,3)&(0,3)\\
 3&(4,4)&(4,3)\\
 4&(4,0)&(2,3)
\end{array}
$$
Every pair is independent modulo 5. This contradicts the choice of $e$ and completes the proof. $\square$
