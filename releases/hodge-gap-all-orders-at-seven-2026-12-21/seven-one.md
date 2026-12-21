# One deletion at seven in large order

Assume the local geometric input of [the left spectrum argument](../hodge-gap-all-orders-at-five-2026-12-21/left-spectrum.md), with $p=7$, argument $+1$, all lower entries one, and upper entries a multiset of complete primitive rational orbits with denominators prime to seven. Assume $d>50$ and write the individual multiplicities modulo seven as
$$
                        (1,1,t,u,k,u,t).
$$

**Proposition.** The first positive Hodge degree $r$ of the actual stable extreme subspace $A$ is at most two. Hence for all positive $N,s$ one has
$$
                v_7(F(N7^s)-\gamma F(N7^{s-1}))\ge rs
$$
by the [short-block criterion](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) §4.

Suppose for contradiction that $r\ge3$. Use $U,T=cUJ,v_*=cU1,Y_s=JT^{s-1}v_*$ as in the left spectrum argument. Thus $c$ removes the constant and $Jg=g-\lambda(g)$ on zero-constant series, with $\lambda U=\gamma\lambda$, $\lambda(1)=1$. Write
$$
 q_i=7^{-i}[z^i]U1,\quad D_{ij}=7^{-i}[z^i]Tz^j,\quad
 C_i=(-1)^i7^{-H_i}[x^i]\det(1-xT),\qquad H_i=\binom{i+1}2 .
$$
Here $i,j>0$ in the normalized matrix and $C_0=1$. Write $m_i=\det\bar D_{1\ldots i,1\ldots i}=C_i\bmod7$. Since $U$ reduces to evaluation at zero, $\bar D$ is the positive block of the normalized digit matrix modulo seven.

## 1. First screen

For any positive integer $a\le7$ such that $A$ has no positive slope below $a$, the left spectrum bound gives
$$
      \operatorname{ord}Y_s\ge
        a(s+j)-\binom a2-H_j-v_7(C_j)\qquad(j\ge0).              \tag{1}
$$
Weak admissibility and the pairing allow $a\le3$. For higher tests, the primitive left row for a slope $\sigma=v_7(\xi)$ on $A$ satisfies
$$
    b_1=b_2=0,\qquad v_7(b_i)\ge i-\sigma,\qquad
    \sum_{i\ge3} b_iD_{ij}=\xi7^{-j}b_j.                         \tag{2}
$$
The bound $d>50$ puts every application below the slope of the even-order residue line. Reduction of this equation always uses the residue field of an extension containing the eigenvalue.

Starting at $Q=3$, increase $Q$ by one whenever the block of $\bar D$ on rows $3,\ldots,Q$ and columns $1,\ldots,Q-1$ has full row rank, stopping at seven or at the first failure. At $Q=3$ the condition $D_{33}\equiv D_{43}\equiv0\bmod7$ also permits the increase. In fact on $[3,4)$ the coefficient $b_3$ is a unit, and column three would have left side of order at least one while its right side has order less than one. The resulting $Q$ excludes every positive slope below it.

For $i\le6$ use the [translation formula](../hodge-gap-descent-at-one-2026-12-20/descent.md) (8) in $X=7z$. The prefactor is $1+(d/2)X^6$ to this precision. Positive digits $1,\ldots,4$ vanish modulo seven to orders
$$
                  1,\quad 1+t,\quad 1+t+u,\quad 1+t+u+k.
$$
Digits four and later can be dropped since $d>50$. When $t>0$ put $\mu=5^t4^k\bmod7$. The first test is $(1+\mu)(2t+3u+3k+\mu)=0\bmod7$, by (1) with $a=2,j=s=1$ since these factors are $m_1$ and $\bar q_1$. For all $t$, if some $\bar q_i$ is nonzero take the smallest such $i\le6$. This gives $\operatorname{ord}Y_1\le i$. Test (1) for all $a\le Q$ and $1\le j\le6$ with $m_j\ne0$.

For $t\ge3$ use $3,4,5$ exactly or $6,\ldots,47$ for larger $t$. Use $u=0,1,2$ exactly or $3,\ldots,44$ for larger $u$, and $k\bmod42$. The power $42$ of a unit in $\mathbf F_7[[X]]$ is one through degree six. Where a change in a count affects a vanishing factor, the relevant digit is already zero through degree six. Indeed digit two can only matter at $t<6$ and digit three requires $t+u<6$. On digits zero through three the half weight is a unit.

The [finite computation](seven_one.py) excludes 84,960 of 85,050 representatives. The 90 remaining representatives have just two forms.

| Type | $(t,u,k)\bmod7$ | $t+2k\bmod6$ | representatives |
|---|---|---:|---:|
| I | $(0,0,0)$ | 3 | 42 |
| II | $(4,5,6)$ | 0 | 48 |

The cases $0\le t\le2$ are treated in §6.

## 2. Orbits and precision for the two types

The single nonfree orbit is one of
$$
               8,9,10,11,12,13,16,18,20,24,30 .
$$
Indeed $m>49$ of denominator prime to seven has at least two deletions from the indices $1,7<m/7$, and enumeration gives the displayed list. Let $t_0,u_0,k_0$ be the nonfree counts. For free multiplicities $x_2,\ldots,x_6$ use the coordinates
$$
     t=t_0+x_4+x_5+x_6,\quad u=u_0+x_3+x_5,\quad k=k_0+x_2,
                  \qquad V=x_5,\quad W=x_6 .
$$
For tests on digits zero and one at precision $7^h$ we use $t,u,k\bmod7^h$, $V,W\bmod7^{h-1}$ and the phase $t+2k\bmod6$.

Here and below only the indicated low rows are being compared. At each retained digit the five free weights are units. The weight for denominator five divided by the product for three and four, and the weight for six divided by that for four, are one modulo seven coefficientwise by equality of the residue multisets. This proves the periods in $V,W$. For the three total counts, the combined constant has residue one under the phase constraint. Indeed the digit-one constants of the orbits $4,3,2$ reduce to $5,1,4$. With the changes divisible by $7^h$, the combined constant is one modulo $7^h$. After removing constants, the binomial theorem gives precision $7^h$ through degree six and $7^{h-1}$ through degree ten. Inverses of units give the same conclusions for negative changes.

Scaling $X=7z$ preserves the operator and hence $\lambda$ modulo $7^h$. In positive columns the potential loss in degree seven is absorbed at digit zero by the constant $-\lambda(z^j)$ of the centered input, divisible by seven, and at digit one by the weight in $(7,X)$. Thus the rows of $D$ through seven are fixed modulo $7^h$, and through ten modulo $7^{h-1}$. For $C_i$ a set of positive indices $I$ of size $i$ carries a factor $7^{\sum I-H_i}$. Only excesses below $h$ enter, and the largest index is at most $i+h-1$. In particular these periods suffice for $C_i$, $i\le7$, $h\le4$, whenever discarded digits have enough zeros.

Each lift in these coordinates adds
$$
       (7^{h-1}a,7^{h-1}b,7^{h-1}c,7^{h-2}e,7^{h-2}f),
                    \qquad (a,b,c,e,f)\in\mathbf F_7^5,
$$
with the phase restored by changing $t$ by a multiple of $7^h$. The tests on the next digit of rows through six, including $C_i$ for $i\le6$, are affine. Indeed with $h$ replaced by $h-1$, one change of a multiplier differs from one by order at least $h-1$ through degree six. A product of two differences costs $2(h-1)\ge h$. The full-digit periods just proved handle carries. The normalized iteration giving $\lambda$ uses only products, sums and inverses of units, so preserves this affine dependence. For determinants of size at most six the terms of positive excess are fixed to the necessary lower precision. The check evaluates the affine system at zero and at each unit vector, solves by elimination, then recomputes each retained solution.

## 3. Type I

Here $t\ge7$. Through degree six modulo seven the two weights are $1,-X/(1+X)$. Thus
$$
       q_1=-1,\quad q_2=1,\qquad
       \sum_{i=1}^6 D_{ij}X^i=X^j-X(1+X)^{j-1}\bmod(7,X^7).       \tag{3}
$$
The normalized matrix is strictly upper triangular on these rows and columns, and $Q=4$ is available as in §1. Since $\operatorname{ord}Y_1=1$, (1) at $a=4$ forces $49\mid C_2,C_3,C_4,C_5$. Set $x=D_{11}/7\bmod7$. If $x\ne0$, the trace has order two by $7\mid D_{22}$. Thus (1) at $a=3,j=1,s=2$ gives $\operatorname{ord}Y_2\ge4$. But
$$
                  [z]Tv_*/7^3\equiv -x-1\bmod7 .
$$
Consequently $x=0$ or $6$. At $x=0$ we have $\operatorname{ord}Y_2=3$ by (1) at $a=3,j=0,s=2$.

Use the first lift $h=2$ with the five tests $x,C_2/7,\ldots,C_5/7$ modulo seven. The omitted digits lie in $(7,X)^{1+t}$, sufficient through row six modulo 49 and row seven modulo seven. For each nonfree denominator and each allowed $x$ there is one solution. All satisfy
$$
 \begin{gathered}
       v_7(D_{32})=1,\qquad D_{32}+D_{42}=0\bmod49,\\
       \big((D_{33}+D_{43})/7,C_6/7\big)
          =\begin{cases}(0,0)&x=0,\\(3,1)&x=6\end{cases}
                         \quad\bmod7 .
 \end{gathered}
$$
These data exclude all slopes in $[4,5)$. In (2) divide column two by seven and reduce. The term at row five disappears because $7\mid D_{52}$ and $v_7(b_5)>0$. Rows six and later have $v_7(b_i)>1$. We get $b_3=b_4\ne0$ in the residue field. Column four now forces $\sigma=4$ and $\xi/7^4=-3\bmod7$ since $D_{34}=-3\bmod7$. Column three divided by seven would give $(D_{33}+D_{43})/7=-3\bmod7$, contrary to both computed values.

Thus (1) at $a=5,s=1$ requires $49\mid C_6$, excluding $x=6$. All remaining solutions have $t,u,k\equiv0\bmod49$ and therefore $t\ge49$. At $a=5,s=2$ we now need
$$
     (v_7(C_2),\ldots,v_7(C_7))\ge(4,6,7,7,6,4).
$$
Lift using $C_2,\ldots,C_6$ modulo $7^3$, then $7^4$, testing $C_7$ separately at each solution. The discarded digits now have at least fifty zeros in $(7,X)$. At the first of these lifts the five equations have one solution per orbit and $C_7$ eliminates all except denominator $16$. At the last lift the unique coordinates are $(392,1862,1813,146,241)$ and $C_7\equiv1029\bmod2401$. This is impossible.

## 4. Type II has just one slope four on the extreme factor

Here $t=4$ or $t\ge18$. In either case the data through degree four modulo seven are
$$
     (q_1,q_2,q_3,q_4)=(0,0,1,6),\qquad
     D_{1\ldots4,1\ldots5}=
      \begin{pmatrix}
       2&1&1&1&1\\
       3&6&6&0&1\\
       5&4&4&2&2\\
       4&6&6&4&5
      \end{pmatrix}.
$$
The first screen verifies $m_5\ne0$ and the full row rank test at five, including all classes with $t=4$. There is no positive slope below four on $A$ and none in $[5,6)$. In $[4,5)$ column one of (2) forces $b_3=2b_4\ne0$ modulo the maximal ideal. Column four forces $\sigma=4$ and $\xi/7^4=1$ in the residue field.

In fact the total multiplicity of slope four on $A$ is at most one. Work over a finite splitting field. Take the whole generalized left eigenspace for slope four on $A$. Extend by zero on $A^\perp$ and lift to $H$ in the generalized slope-four space. For even order this last extension is unique since the quotient line has a different slope, by triangular block elimination. Pull back by $\Psi=\Pi UJ$ as in left-spectrum.md. This is injective on the space in question. Indeed $\Psi(ch)=Bh$ for $h\in H\cap\ker\lambda$, and every row in the space vanishes on the unit eigenline, complementary to that kernel. Every pulled-back row annihilates $z,z^2$ by the opposite flag.

Represent each such functional $\eta$ by $b_i=7^i\eta(z^i)$, a sequence tending to zero. On this finite-dimensional invariant subspace the normalized dual action is
$$
             b'_j=7^{j-4}\sum_i b_iD_{ij}.
$$
Intersect the subspace with the unit ball in the sequence norm. This gives a lattice by finite dimensionality, and reduction is injective into coordinatewise reduction by saturation. Every sequence in the subspace satisfies $b_1=b_2=0$ and $\sum b_iD_{i1}=0$ by invariance. For an integral sequence all $b'_j$ with $j\ge4$ are integral, and the same relation on $b'$ determines $b'_3$ integrally since $D_{31}$ is a unit. Thus the lattice is stable. Modulo the maximal ideal the image is determined by $b'_4$ alone, since all $b'_j$ for $j>4$ vanish. The determinant of the action is a unit by the slope assumption, so the reduction is invertible. This proves the multiplicity claim without assuming semisimplicity.

If slope four were absent, (1) at $a=6,j=5,s=1$ would give $\operatorname{ord}Y_1\ge6$, contrary to $q_3$. Thus there is exactly one such eigenvalue $\xi$, necessarily rational over $\mathbf Q_7$. The same estimates give
$$
       \operatorname{ord}Y_1=3,\qquad
       \operatorname{ord}Y_2\ge7,\qquad
       \operatorname{ord}(Y_2-\xi Y_1)\ge10.                    \tag{4}
$$
For the first two use (1) at $a=4,j=5$. For the last, use the cofactor proof at scale six with the extra factor $1-\xi x$ retained on the error series. All remaining nonunit slopes on $A$ are at least six. The negative Gauss order of the centered determinant at this scale is at least $6\cdot5-H_5=15$ since $m_5\ne0$. Exactly $6-4=2$ of this comes from $\xi$, leaving at least 13 on $H/A$. The coefficient bound is therefore $6\cdot2-\binom62+13=10$.

## 5. Left and right tests in type II

The first two parts of (4) give $q_1\equiv0\bmod49$ and $q_2\equiv0\bmod7$. The first two normalized rows of $Tv_*/7^3$ vanish modulo seven. Applying the displayed two-by-two block to the unknowns $q_1/49,q_2/7$ with third input $q_3=1$ yields
$$
                    q_2\equiv-7\bmod49.
$$

For the left test normalize $b_4=1$. The following procedure works whenever $D_{31}$ and $\rho=D_{34}b_3+D_{44}\bmod7$ below are units. First compute
$$
    b_3=-D_{41}/D_{31}\bmod7,\qquad
    \rho=D_{34}b_3+D_{44}\bmod7,\qquad
    b_5=7(b_3D_{35}+D_{45})/\rho\bmod49.
$$
Indeed (2) forces $\sigma=4$ and $\xi/7^4\equiv\rho\bmod7$ as soon as $\rho$ is nonzero. Now recompute $b_3=-(D_{41}+b_5D_{51})/D_{31}\bmod49$. Rows six and higher disappear at this precision. The two remaining necessary relations are
$$
       b_3D_{32}+D_{42}+b_5D_{52}=0,\qquad
       b_3D_{33}+D_{43}+b_5D_{53}=7\rho b_3\quad\bmod49.          \tag{5}
$$

In type II we have $\rho=1$. By the last part of (4), for each $i=1,2,3,4$ we need
$$
     D_{i1}y+D_{i2}z+D_{i3}q_3+7D_{i4}q_4-7q_i=0\bmod49,
                \qquad y=q_1/49,\quad z=q_2/7.                  \tag{6}
$$
This follows from the coefficient of degree $i$ in $(T-\xi)v_*$ after division by $7^{i+3}$. Treat $y,z$ as arbitrary unknowns. Solve the first two equations since $m_2\ne0$, then test the other two.

For $t\ge18$ the two seed congruences modulo 49 and (5) form four affine conditions on the five lift digits of §2. The formula for $b_3$ uses only a unit inverse and $b_5$ is fixed at this precision. The system leaves seven solutions per nonfree orbit. None of the 77 passes (6).

For $t=4$, enumerate $V,W\ge0$ with $V+W\le4-t_0$ and set $x_4=4-t_0-V-W$. Here $u\ge5$. Digit two has order five in $(7,X)$, so it does not affect the seed tests but must be included in (5) and (6). Later digits have order at least ten. Use $u=5+7i$, $k=6+7j$ modulo 49 and fix $k\equiv1\bmod3$. At digit two the constants of the free factors with variable exponents $x_2,x_3$ have order dividing six modulo seven. The half contributes $(1/2)(3/2)/2=3/8$ and the orbit of denominator three contributes $-1$ modulo seven. The tests at this digit only need the leading weight terms of total order five, hence the constants modulo seven suffice. Use $u$ modulo 98 and $k$ modulo 294, testing both possible parities of each after the seed tests. This gives 468 seed solutions. Eight pass (5) and none passes (6).

## 6. Small $t$

Take $t=0,1,2$. Apply §1 with $u=0,\ldots,8$ exactly or $u=9,\ldots,50$ for larger $u$, and $k\bmod42$. The case $t=u=0$ cannot occur by the orbit table. For each surviving class and orbit enumerate $V,W$ as in §5 with $t$ in place of four, requiring $u\ge u_0+V$. The remaining multiplicities are $x_3=u-u_0-V$ and $x_2=k-k_0$. Representatives can be raised by the periods to make $x_2$ nonnegative. There are 408 initial cases.

At stages $h=2,3$ lift $k$ to all residues modulo $6\cdot7^h$ and do the same for $u$ if $u\ge9$. Retain digits zero through three. The half weight is a unit on all these digits. The denominator-three weight is a unit on digits zero through two, and if $u\ge9$ the third digit has order at least ten in $(7,X)$. Thus through unscaled degree six the weights and $q_i$ are fixed modulo $7^h$, and through degree eight modulo $7^{h-1}$. As in §2, $D$ is fixed through row seven modulo $7^h$, through row eight modulo $7^{h-1}$, and $C_1,\ldots,C_6$ are fixed modulo $7^h$. At $u=9$, row eight of the third digit has the required two digits even at the last stage.

Use the following upgrades of $Q$ before (1).

* If the initial $Q=3$, then $D_{31},D_{32}$ vanish modulo seven. For $\sigma\in[3,4)$ the entry $b_3$ is a unit. If some $D_{4j}$ with $j=1,2$ is a unit, then column $j$ forces $v_7(b_4)\ge1$, and $7\mid D_{33}$ makes column three impossible. Alternatively $v_7(D_{3j})=1$ and $7\mid D_{4j}$ give a unique minimum in column $j$, also impossible.
* If $D_{33}$ is a unit at $Q=3$, normalize $b_3=1$. Column three forces $\sigma=3$ and $g=\xi/7^3\equiv D_{33}\bmod7$. Determine the rows through precision $7^h$ by
  $$
        b_j=7^{j-3}\sum_i b_iD_{ij}/g\quad(j\ge4),\qquad
        g=\sum_i b_iD_{i3}.
  $$
  Rows $j\ge h+3$ vanish. Start with the indicated reduction and replace the higher rows successively, then $g$. Each pass adds at least one digit since $j-3\ge1$. If either of columns one and two fails modulo $7^h$, the interval is excluded. In a ramified extension the normalized solution is still integral, and $b_j$ has order at least $j-3$ for $j\ge4$ once $\sigma=3$ is known. The initial difference from the base-field approximation is therefore divisible by seven. The unit denominator and the factors $7^{j-3}$ improve agreement by a full power of seven per pass, so the same base-field computation tests every such solution.
* After excluding $[3,4)$ resume the rank test up to seven. In the cases $t=0$, $u\equiv6\bmod7$ with $Q=4$ apply (5), first checking its two unit requirements, and increase $Q$ if it fails.

For clarity, the following describes the finite valuation tests exactly. Write $L_s$ for the maximum on the right of (1) over $a=1,\ldots,Q$, $j=0,\ldots,6$, using only coefficients known to be nonzero modulo $7^h$. If $m_1\ne0$ and $7\mid q_2$, the first row of $Tv_*$ already requires $49\mid q_1$ since $L_2\ge5$. This is the linear test. The seed test requires the coefficients $v_j=7^jq_j$ through $j=8$ to vanish modulo $7^{L_1}$ to their known precisions $j+h-\mathbf1_{j\ge7}$.

For $1\le i\le7$, $i<L_2$, test row $R=D_{i,*}$ starting at $j_0=1$. When $D_{11}$ is a unit and $i\ge2$, also test $R=D_{i,*}-(D_{i1}/D_{11})D_{1,*}$ starting at $j_0=2$. In either case the combination of normalized coefficients of $Tv_*$ must have order at least $L_2-i$. With the known precisions it suffices to test
$$
      \sum_{j=j_0}^8 R_j v_j\equiv0\bmod7^b,\qquad
 b=\min\left\{L_2-i,L_1+h,9,
   \min_{j_0\le j\le8}\big(\max(L_1,j+h-\mathbf1_{j\ge7})+v_7(R_j\bmod7^h)\big)\right\}.
$$
Indeed the unknown row correction costs $h$ in addition to $L_1$. After the seed test, the unknown input correction costs at least the maximum of its known precision and $L_1$. Terms beyond eight cost at least nine, and the first column in the combination cancels exactly.

The four tests at stage two exclude $5508,10133,35,4$ cases respectively, leaving 28. At stage three they exclude $0,1196,7,1$, leaving none. This proves the proposition.

## Reproduction

Run python -B seven_one.py with assertions enabled. The [script](seven_one.py) is self-contained and uses only the standard library. The [output](seven_one.txt) includes all the later lifts of type I. Digit interpolation uses the exact ratios $A_{7z+b}/A_z$ at $z=0,\ldots,13$ modulo $7^{15}$. One guard digit pays for $13!$. Reduction modulo the monic polynomial of the fourteen nodes preserves the divisibility of the scaled tail by $7^{14}$. This leaves four digits through unscaled row ten. Normalized iteration of the left functional from evaluation at zero uses four steps and only scaled rows zero through three at that precision. Every principal determinant is computed by integer elimination before reduction.
