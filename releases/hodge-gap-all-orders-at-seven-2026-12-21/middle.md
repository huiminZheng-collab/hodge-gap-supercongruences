# Three, four and five deletions at seven

Use the [local hypotheses](README.md), with $p=7$, $N,s\ge1$. Denote the residue counts by $(a,a,t,u,k,u,t)$ in order $0,\ldots,6$. Write $E_{N,s}=F(N7^s)-\gamma F(N7^{s-1})$.

**Proposition.** For $3\le a\le5$ one has $v_7(E_{N,s})\ge rs$ at every layer and multiplier.

## 1. Reduction by the normalized rows

If $r\le a+2$, the [tail estimate](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) suffices since $\binom{3}{2}\le a$. Suppose $r\ge a+3$. Write $m_i$ for the determinant of the leading normalized uncentered matrix through index $i$ modulo seven. If $m_i\ne0$, the negative Gauss order of the nonunit characteristic series at radius $7^r$ satisfies $\ell_r\ge ri-i(i+1)/2$ by the principal coefficient at size $i+1$ and removal of the unit factor. Thus if $i\ge r$ and $i-r\le2$, the loss $K=\binom r2-\ell_r$ is at most three, and the same tail estimate proves the claim. If $i<r$, the [cofactor inequality](../hodge-gap-all-orders-at-five-2026-12-21/left-spectrum.md) (2) at $q=i+1\le r$ forces $\operatorname{ord}Y_1\ge i+1$, so every positive normalized seed row through $i$ vanishes modulo seven.

Set $P(z)=\phi_0(7z)$. By the initial triangular block we always have $\operatorname{ord}Y_s\ge as$ from the cofactor estimate at $q=a$. Hence $P(z)\equiv1\bmod 7^a$ since all positive digits have that divisibility. In particular $2t+3u+3k=0\bmod7$ by the linear coefficient of $\bar\phi_0$.

For a finite first test write $f=\bar\phi_0$, computed from [the retained counts](odd-residues.md) (1). In $\mathbf F_7[[X]]$ put
$$
 R_b=\prod_{x=2}^6\left(\frac{(X+x)_b}{(X+1)_b}\right)^{n_x}
                   \quad (1\le b\le6).
$$
A deleted pair contributes $X/(X+b)$, by telescoping. Thus the seed row at $a+j$ is
$$
 q_{a+j}=[X^{a+j}]f+[X^j]f\sum_{b=1}^6 R_b/(X+b)^a.
$$
For $m_{a+j}$ take the determinant of the coefficients in degrees $0,\ldots,j$ of the columns
$$
         X^i+\sum_{b=1}^6R_b(X)(X+b)^i,\qquad 0\le i\le j .
$$
This removes the first $a$ rows and columns, whose leading block has determinant one and whose upper right block vanishes. Division of the remaining rows by the common series $f$ preserves the determinant.

The [screen](screen.py) checks $0\le j\le5$. All three counts are represented by $0,\ldots,6$ exactly and $7,\ldots,48$ for larger counts modulo 42. Indeed any unit of $\mathbf F_7[X]/X^7$ has exponent dividing 42 and powers of a nonunit from seven onward vanish there. We only use $f$ through degree six, also using $[X^8]f=0$ if $a\ge4$ since $f(X)f(-X)=1$ and $f\equiv1\bmod X^a$. For $a=4$ the degree-four coefficient first vanishes by the same identity. Other unknown coefficients are never used for exclusion.

For any $m_{a+j}\ne0$ an observed nonzero seed row through $a+j$ settles the case. Indeed either $r\le a+j$ and the loss is at most three, or $r>a+j$ contradicts the seed bound. When $t=0$, necessarily $u\ge a$ since only the nonfree denominators $8,10,12$ are possible and each contributes one pair of residues three and five. For enumeration, the cost of $m>7$ prime to seven is the number of positive integers $j<m/7$ coprime to $m$. If $m>7^{a+1}$ then $1,7,\ldots,7^a$ already cost more than $a$.

Leaving aside $t>0$ with $7\mid t,u,k$, the [output](screen.txt) consists only of $a=3$, $t=1$, $u=0$, $k\equiv4\bmod42$. Among nonfree denominators of cost at most three only $9,15$ can have $u=0$. Each has $t=1$, respectively costing one and two. Hence no such list has total cost three. This disposes of the first test.

## 2. Removing all five free multiplicities

Now $7\mid t,u,k$ and $t>0$. The [uniform proposition](two-columns.md) applies, since $7\nmid a(a+1)$. It gives $49\mid t,u,k$, $G(0)=0\bmod49$ and the five corrected inverse moments $E_j=0\bmod343$ for $1\le j\le5$. Put
$$
 \Pi_*(z)=\prod_\nu(z+\nu/7)=\sum_i z_i z^i,\qquad
 Q_1(z)=\Pi_*(z) A_* W(z),\quad
 W(z)=(1+7z)^{-d}\prod_{\alpha\not\equiv0\bmod7}(1+7z/\alpha)
$$
where $A_*=\prod_{\alpha\not\equiv0\bmod7}\alpha=-1\bmod7$. Here $Q_1$ is the ratio of digit one to digit zero divided by $7^a$. Each later ratio after this division costs at least $t\ge49$ digits.

Write $g=cU1/7^a$, $b=Tg/7^a$. For $1\le i<a$, the argument of §4 of the uniform proposition gives $v_7(g_i),v_7(b_i)\ge a-i$, with subscripts denoting coefficients. In addition
$$
    g_i\equiv-7^{a-i}z_i\bmod7^{a-i+1}.                          \tag{1}
$$
To see this take degree $i$ of $Tg/7^a$ modulo seven. The zero digit gives $7^{i-a}g_i$ since $P\equiv1\bmod7^a$. The digit one gives $-z_i g(1)=z_i\bmod7$, because $g\equiv-z^a\bmod7$. The centering correction costs at least $a$ digits after division, and $b_i$ vanishes modulo seven. This proves (1).

Use [the block logarithm](large-deletions.md) in the form
$$
 [z]\log P=-7C,\quad [z^3]\log P=7^3 h_3 L_3,\quad h_3\equiv 2\bmod7.
$$
An orbit of denominator $m$ contributes $\sum_{d'\mid m}\mu(m/d')d'\log((d')^6)/7$ to $C$ and $\sum_{d'\mid m}\mu(m/d')((d')^3-d')$ to $L_3$, where $\mu$ here is the Möbius function. For $h_3$ pair the six units in a block. The logarithm of the product has linear term $49(1/6+1/10+1/12) i(i+1)$ in the variable $i(i+1)$. Summation from $0$ through $z-1$ gives cubic coefficient $7^3/60$. The quadratic term costs at least four digits after summing since its degree in $i$ is four. For powers $n\ge3$ the lower bound $2n-v_7(n)-\lfloor\log_7(2n+1)\rfloor$ is at least five by expansion in falling factorials. This proves the stated value of $h_3$.

Since $\log P$ is odd and $P\equiv1\bmod7^a$, the positive even coefficients of $P$ have order at least $2a$. Taking the seed in even degrees $2\le i<a$ first gives $z_i=0\bmod7$, then (1) gives $[z^i]Q_1=0\bmod7^{a-i+1}$. The sums
$$
 S_j=\sum_{\alpha\not\equiv0\bmod7}\alpha^{-j}-d
      =-a+E_j-\sum_\nu((1+\nu)^{-j}-1)
$$
satisfy $S_1=-a+7z_{a-1}\bmod49$, $S_2=-a\bmod7$. Expansion of $W$ gives the tests
$$
 z_i+(-7a+49z_{a-1})z_{i-1}+49\binom{a+1}2 z_{i-2}
       =0\bmod7^{\min(3,a-i+1)}.                               \tag{2}
$$
The linear and cubic rows of $g=c(P/7^a+P\sum Q_j)$ give
$$
 C\equiv-7^{a-1}z_1\bmod343,\qquad
 2L_3\equiv 7^{a-3}z_3\bmod 7^{a-2}\quad(a=4,5).                 \tag{3}
$$
For the cubic congruence first note $7^{a-3}\mid L_3$ from $\log P$. Thus the residue of $h_3$ suffices.

For a nonfree list let $F_i$ be the column of five inverse moments contributed by a single additional free orbit $i=2,\ldots,6$. In the transformed coordinates
$$
 (x_2,\ x_3+x_5,\ x_4+x_5+x_6,\ 7x_5,\ 7x_6)
$$
the last two columns are $(F_5-F_3-F_4)/7$ and $(F_6-F_4)/7$. They are integral since the corresponding residue lists agree. The matrix modulo seven is
$$
 \begin{pmatrix}
 1&6&1&3&4\\3&4&1&4&2\\0&3&5&3&1\\1&4&3&4&6\\3&6&6&0&0
 \end{pmatrix}
$$
and is invertible. Solving modulo 343 determines the transformed coordinates. A choice of the top digit of the divided columns is immaterial since the corresponding coordinates are multiples of seven. The same residue dependencies hold for $C,L_3$ modulo seven, checked on the five individual orbits, so (3) is determined. For $C$ compute $\log(d^6)/7$ modulo $M=343$ as $(d^{6M}-1)/(7M)$ by expansion of the exponential.

The [calculation](middle.py) tests all nonfree lists even if some could not belong to this branch. No bound on the free multiplicities occurs. The counts are as follows.

| $a$ | Lists | Even coefficients mod 7 | After (2) | Linear | After (3) |
|---|---:|---:|---:|---:|---:|
| 3 | 430 | 68 | 9 | 1 | 1 |
| 4 | 2010 | 324 | 6 | 1 | 0 |
| 5 | 8323 | 46 | 0 | 0 | 0 |

## 3. The final class

The remaining multiset is $(18,20,20)$. Representatives of its five free counts are $(94,339,148,1,44)$ with the precision just specified. The phase of the product must separately be $-1$ modulo seven. The following contradiction uses that phase and holds throughout the class.

Here $\Pi_*=(z+1/18)(z+1/20)^2$, giving $(z_0,z_1,z_2)=(114,95,84)\bmod343$ and $z_2=427\bmod2401$. Write $\pi_i=7^{3-i}z_i$ for the coefficients of $\Pi$. Thus $\pi_2=588\bmod2401$ and $\pi_1=196\bmod343$. From (3) and the computed class, $C=147\bmod343$ and $L_3=294\bmod343$. Consequently $P_1=1372\bmod2401$, $P_2=P_1^2/2$ and $P_3/343=0\bmod49$.

By (2) of the uniform proposition and $\pi_2=0\bmod49$, $A_*=-1\bmod49$. Since
$$
 S_1=-3+\pi_2+2\pi_1\bmod343,\qquad S_2=-3\bmod49,
$$
the first two coefficients of $W$ after its constant are $2037,294\bmod2401$. The coefficient of degree two of $\Pi_*W$ is divisible by 49, so
$$
 [z^2]Q_1\equiv-(427+2037\cdot95+294\cdot114)\equiv637\bmod2401.
$$
Also $[z]Q_1=3\bmod7$, and $[z^3]Q_1=-1\bmod49$ by the linear term of $W$ and $7\mid z_2$. Hence
$$
 g_2\equiv637+1372\cdot3+P_1^2/(2\cdot343)\equiv294\bmod2401,
 \quad g_3\equiv-1,\quad g_4\equiv21\bmod49 .
$$
For $g_4$ use the fourth row of the seed modulo seven after normalization. All other positive coefficients of $g$ are divisible by 49 by the low and high bounds.

Write $D'_{ij}=[X^i]\mathcal U(z^j)$ before centering. In row two $D'_{22}=1\bmod49$ and other positive columns vanish modulo 49. Indeed $\pi_0,\pi_1,\pi_2$ are all multiples of 49, as is $[X]\phi_0$. Also $D'_{20}=7g_2$. By (5) of the uniform proof, $[X^2]\mathcal U\Pi=0\bmod2401$, since the low coefficients of $\Pi$ and $G$ each cost at least two digits. This gives $D'_{23}=-\pi_2\bmod2401$. Similarly
$$
 \mathcal U(z\Pi)=\phi_0\Pi((1+X)G-1)+O((7,X)^{3+t})
$$
gives $D'_{24}=-\pi_2-\pi_1=245\bmod343$. Since $\lambda(g)$ costs three digits,
$$
     7b_2=\sum_{j\ge1}D'_{2j}g_j-D'_{20}\lambda(g)
          \equiv 294+588+245\cdot21\equiv1225\bmod2401.           \tag{4}
$$
But $b\in7Z$ by the low rows, row three in §4 of the uniform proof, and the higher row weights. We have $cY_3=7^6Tb$ and $\operatorname{ord}Y_3\ge12$ by the cofactor bound at $q=6$ with the initial two positive slopes $1,2$. Thus $7^{-2}[z^2]Tb$ vanishes modulo $7^4$. Modulo $343$ this same expression equals $b_2$, which contradicts (4). This proves the proposition.

## Reproduction

Use Python 3.10 or later with assertions enabled. Run **screen.py**, **middle.py** and **last.py** here. The [last check](last.py) uses three phase-correct representatives and direct digit interpolation independently of the symbolic computation. At nine points the possible denominator cost is one from $8!$. Modulo $7^{12}$ this retains at least eleven digits for the coefficients of the interpolating polynomial. Higher powers starting in degree nine contribute zero modulo $7^9$ by monic reduction and the row bound, so the precision suffices. This finite example checks (4). The proof for all lifts is the coefficient argument above.
