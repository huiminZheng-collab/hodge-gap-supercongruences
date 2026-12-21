# One deletion at five with at most nine pairs of residues two and four

Assume the local hypotheses of [the left spectrum argument](left-spectrum.md) at $p=5$, argument $+1$, lower entries one, complete primitive rational orbits in the upper list, and $d>50$. Write $a,t,h$ for the multiplicities of the residues $0,4,3$ respectively. By symmetry the multiplicities of $1,2$ are $a,t$. In particular $d=2a+2t+h$.

**Proposition.** If $a=1$ and $0\le t\le9$, then $r\le2$. Consequently the [tail estimate](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) §4 gives
$$
      F(N5^s)-\gamma F(N5^{s-1})\in5^{rs}\mathbf Z_5
                         \qquad(N,s\ge1).
$$

## 1. Necessary conditions

Assume $r\ge3$. Use $v_*=cU1$, $T=cUJ$, $cY_s=T^{s-1}v_*$ as in the left spectrum argument. Write
$$
  q_i=5^{-i}[z^i]v_*,\quad D_{ij}=5^{-i}[z^i]Tz^j\quad(i,j\ge1),
  \qquad C_i=[X^i]\det(1-XT).
$$
There is one deletion, so $U$ reduces to evaluation at zero and $m_j=\det(\bar D_{1\ldots j,1\ldots j})$ in the notation of that argument.

For $1\le j\le6$ the finite check tests each successive $j$ with
$$
 m_j\ne0,\qquad
 \operatorname{rank}_{\mathbf F_5}\bar D_{3\ldots i,1\ldots i-1}=i-2
                         \qquad(3\le i\le j).
$$
All these slope intervals are within the permitted range. By the left spectrum argument no positive slope of $A$ is at most $j$, and $\operatorname{ord}Y_s\ge(j+1)s$. In particular
$$
                   q_i\equiv0\bmod5^{j+1-i}\qquad (1\le i\le j).    \tag{1}
$$
We test (1) only to precision two for $i\le4$ and one for larger $i$. At $j=2$ with $5\mid D_{11}$, also use $\operatorname{ord}Y_2\ge6$. Since $25\mid q_1$ and $5\mid q_2$, the coefficient of $z$ in $Tv_*$ gives
$$
                  D_{12}(q_2/5)+D_{13}q_3\equiv0\bmod5.           \tag{2}
$$

The [finite check](few_pairs.py) of §5 leaves only $t=0$ and $(t,h\bmod20)=(1,3),(5,5)$. We use the following two consequences of the left spectrum argument.

* The inequality
$$
          \operatorname{ord}Y_s+v_5(C_i)\ge Q(s+i)-\binom Q2        \tag{3}
$$
holds for $Q=3$, and also for $Q=4$ if all slopes in $[3,4)$ are excluded on $A$.
* If $j=1$ or $2$ satisfies $v_5(D_{3j})=1$ and $5\mid D_{4j}$, then the interval $[3,4)$ is excluded. Indeed for such a slope $\sigma$, the normalized left eigenvector in equation (1) of that argument has $b_1=b_2=0$, $b_3$ a unit, $v_5(b_4)>0$ and $v_5(b_i)>1$ for $i\ge5$. Column $j$ gives $\sum_i b_iD_{ij}=0$, with a unique term of valuation one, which is impossible.

## 2. No pair

Here the exceptional classes after the first test have the following data. Orders below refer to $5$-adic valuations.

* For $h\equiv5,17\bmod20$, $q_1$ is a unit, $5\mid D_{12}$, $v_5(D_{11})=1$ and $D_{11}/5+D_{22}$ is a unit. Thus $v_5(C_1)=2$ and $[z]Tv_*$ has order three. This contradicts (3) at $Q=3,s=2,i=1$.
* For $h\equiv22\bmod100$, $D_{11}$ is a unit, $v_5(q_1)=1$ and $5\mid q_2$. Thus $v_5(C_1)=1$ and $[z]Tv_*$ again has order three, giving the same contradiction.
* In the last two classes $h\equiv24,44\bmod100$ respectively. Both $D_{11}$ and $D_{22}$ are units, $5\mid D_{21}$, $25\mid q_1$, $5\mid q_3$ and $v_5(q_2)=1$. Then $m_2\ne0$ and $\operatorname{ord}Y_2\ge6$. But $[z^2]Tv_*$ has order exactly five, from the second input column alone.

## 3. One pair

For $t=1$, $h\equiv3\bmod20$, the data are
$$
 (q_1,q_2,q_3)\equiv(0,2,0),\qquad
 D_{1\ldots4,1\ldots4}\equiv
 \begin{pmatrix}2&1&1&1\\2&1&3&3\\0&0&0&0\\0&0&0&0\end{pmatrix}\pmod5.
$$
Since $v_5(C_1)=1$, equation (3) at $Q=3,s=2,i=1$ gives $\operatorname{ord}Y_2\ge5$. The linear coefficient of $Tv_*$ divided by $125$ therefore gives
$$
                   D_{11}(q_1/5)+D_{12}q_2=0\bmod5 .             \tag{4}
$$
In all seven surviving classes the arithmetic gives
$$
             v_5(D_{31})=1,\qquad v_5(B)=1,\qquad
             B=D_{22}-D_{21}D_{12}/D_{11}.
$$
Thus $Q=4$ is available in (3). Also $v_5(C_2)=4$. Indeed the principal minor on $1,2$ is $5^3D_{11}B$, the minor on $1,3$ vanishes modulo $5^5$ by row three, and all others have order at least five by row divisibility. Equation (3) at $s=i=2$ gives $\operatorname{ord}Y_2\ge6$. But
$$
  5^{-2}[z^2]Tv_*-\frac{D_{21}}{D_{11}}5^{-1}[z]Tv_*
             \equiv 25 B q_2\bmod 5^4.
$$
The first input column cancels exactly and the third contributes zero at this precision since $5\mid q_3$. The right side has order three, contradicting the bound on $Y_2$.

## 4. Five pairs

For $t=5$, $h\equiv5\bmod20$, the data are
$$
 (q_1,q_2,q_3)\equiv(4,1,4),\qquad
 D_{1\ldots4,1\ldots4}\equiv
 \begin{pmatrix}0&4&4&4\\0&0&3&2\\0&0&0&2\\0&0&0&0\end{pmatrix}
 \pmod5,\qquad 5\mid D_{51}.
$$
Thus $\operatorname{ord}Y_1=1$ since $Y_1=Jv_*$. For $i=2,3,4$, the principal minor in $C_i$ of least row sum $H_i=i(i+1)/2$ is on $1,\ldots,i$. The only other index set of row sum at most $H_i+1$ is $1,\ldots,i-1,i+1$, whose normalized first column vanishes modulo five. In the first $i$ rows the determinant modulo 25, up to sign, is
$$
                 D_{i1}\prod_{j=1}^{i-1}D_{j,j+1}.
$$
Indeed its last row vanishes modulo five and only the first cofactor of that row survives. Hence $v_5(D_{i1})=1$ implies $v_5(C_i)=H_i+1$.

For $i=2,3$ this contradicts (3) at $Q=3,s=1$, which requires $v_5(C_i)\ge3i-1$. The seven remaining classes have $25\mid D_{21},D_{31}$ and $v_5(D_{32})=v_5(D_{41})=1$. Use column two in §1 to permit $Q=4$. Then (3) at $s=1,i=4$ gives $v_5(C_4)\ge13$, whereas the preceding determinant gives 11. This proves the proposition.

## 5. Scope and reproduction

For a denominator $m>5$ prime to five the number of deletions is
$$
                 a_m=\#\{1\le j<m/5:\ (j,m)=1\}.
$$
It is positive. Thus there is exactly one such orbit. To see the finite range for $a_m=1$, inclusion-exclusion gives $\varphi(m)\le5(1+2^{\omega(m)})$. If $\omega(m)\ge4$, the product $\varphi(m)/2^{\omega(m)}$ is at least $(1/2)\cdot1\cdot3\cdot5=15/2$ by using $2,3,7,11$, and the upper bound is at most $5(1+1/16)$. Hence $\omega(m)\le3$, $\varphi(m)\le45$, and $m/\varphi(m)\le7/2$. Checking $6\le m\le157$ gives the following complete table.

| $m$ | 6 | 7 | 8 | 9 | 12 | 14 | 18 | 24 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $t_m$ | 0 | 1 | 1 | 1 | 0 | 2 | 2 | 2 |
| $h_m$ | 0 | 2 | 0 | 2 | 2 | 0 | 0 | 2 |

The other orbit multiplicities $k,u,w$ for $2,3,4$ obey $u+w=t-t_m$ and $k=h-h_m$. There are $8t-1$ choices of $(m,u,w)$ at each $t\ge1$ and two choices at $t=0$. Checking all hundred residues of $h$ gives 35,300 cases.

Here $h\ge31$ since $d>50$. The omitted digits $3,4$ each contain at least $h+1$ numerator factors in $(5,X)$ in the unscaled variable. At the retained digits $0,1,2$, the single-half weight is a unit modulo $(25,X^5)$ and modulo $(5,X^7)$. In both rings each unit has hundredth power one, by expanding the positive-degree part separately from the constant. Thus $k\bmod100$ suffices at the precisions in §1, even when using a small representative for the shortened sum.

Run **python -B few_pairs.py** with assertions enabled. The [output](few_pairs.txt) counts each case at its first contradiction. Columns m1 through m6 refer to (1), next to (2), z1 and z2 to the linear and quadratic coefficient tests in §2, first and second to (4) and the end of §3, and det2 through det4 to §4. The script interpolates digit weights from their defining Pochhammer ratios at $z=0,\ldots,6$. Modulo $5^7$ all terms of degree at least seven in the scaled variable vanish by the row bounds. Reduction by the monic product of the seven linear factors preserves integrality. The script retains one guard digit since $v_5(6!)=1$. Expanding $(5z+b)^j$ gives the normalized rows of $Uz^j$. Finally $\lambda(z^j)\equiv(Uz^j)(0)\bmod25$ for $j\ge1$ by the digit normalization since $U$ reduces to evaluation at zero. This yields the stated $D$ to the required precisions.
