# A finite exclusion for at least five quinary deletions

Assume the setting and asymptotic hypothesis (1) of [the moment argument](../hodge-gap-all-orders-at-three-2026-12-21/moment-obstruction.md) with $p=5$. The upper parameters form complete primitive rational orbits with multiplicities, each denominator is prime to five, the lower parameters are all one and the argument is $+1$. Let $a$ count entries in $5\mathbf Z_5$.

**Claim.** If $a\ge5$, then $r<a$. Thus the centered-iterate bound gives $v_5(E_{N,s})\ge rs+1$ for every $N,s\ge1$. This is a conditional result with an integer finite check. It uses neither an upper bound on the number of copies of the denominator-$2,3,4$ orbits nor any assumption on their parity.

Suppose $r\ge a$. Use $P(z)=\phi_0(5z)$, $w_i=(cU)^i1$, $cf=f-f(0)$, in $\mathcal O=\mathbf Z_5\langle z\rangle$. The moment argument §1 and [the centered-iterate argument](../hodge-gap-all-orders-at-three-2026-12-21/jordan-and-iterates.md) §1, both valid for every odd prime, give
$$
 P\equiv1\bmod5^a,\qquad
 w_i\in 5^{ai}\mathcal O,\qquad w_i(5z)\in5^{a(i+1)}\mathcal O.       \tag{1}
$$

## 1. Four consecutive odd moments

Write $C_d,\Lambda,L_j$ as in the moment argument. The factorial formula after removing multiples of five yields
$$
 \log P(z)=-5Cz+\sum_d C_d H(dz),\quad C=\sum_d C_d d\frac{\log(d^4)}5,
\qquad
 H(t)=\sum_{j\ge1}\frac{(-1)^{j-1}25^j}{j}(4^{-j}+6^{-j})S_j(t),
$$
where $S_j(t)=\sum_{i=0}^{t-1}(i(i+1))^j$ by polynomial continuation. Indeed
$$
 \prod_{b=1}^4\frac{5i+b}{b}
 =\left(1+\frac{25i(i+1)}4\right)\left(1+\frac{25i(i+1)}6\right).
$$
The factorial powers and constant block products disappear since $L_1=0$. The formula extends from nonnegative integers by the same convergence argument as in the moment proof. Each $S_j$ is odd because its defining difference is unchanged under $i\mapsto-1-i$ and $S_j(0)=0$. Thus $\log P$ is odd and
$$
       [z^{2j}]P\in5^{2a}\mathbf Z_5\qquad(j\ge1).                  \tag{2}
$$
This follows by expanding $\exp(\log P)$ and using (1) and the factorial bounds.

The exact valuations of the coefficients of $H$ at degrees $3,5,7,9$ are respectively $3,3,7,8$. The first five terms were calculated by rational finite-difference inversion in [quinary_moments.py](quinary_moments.py). Terms with $j\ge6$ have order at least $2j-v_5(j)-\lfloor\log_5(2j+1)\rfloor>8$, by summation in the falling-factorial basis. The linear part of $H$ drops out since $L_1=0$. Therefore
$$
  v_5(C)\ge a-1,\qquad v_5(L_3),v_5(L_5)\ge a-3,\qquad
  v_5(L_7)\ge a-7,\quad v_5(L_9)\ge a-8.                       \tag{3}
$$

## 2. Two quantities independent of the free multiplicities

Only denominators $2,3,4$ have zero cost. Denote their multiplicities by $x=(x_2,x_3,x_4)^t$. Write $a_m=\#\{0<i<m/5:(i,m)=1\}$ for the cost of $m\ge6$. All quantities that are sums over orbits may also be evaluated on an individual orbit by writing $(m)$ after the symbol.

First put
$$
 F(t)=\prod_{j=-4}^4(t+j),\qquad
 D=L_9-30L_7+273L_5-820L_3,\qquad
 D(m)=\sum_{d\mid m}\mu(m/d)F(d).
$$
The formulas agree by expanding $F$. Hence $D(m)=0$ for $m=2,3,4$. For every other orbit, $0<D(m)<2m^9$. For a proper divisor $d$, $0\le F(d)/F(m)\le(d/m)^9$, and the sum of these upper bounds is at most $\sum_{j\ge2}j^{-9}\le1/8$. All $F(d)$ are divisible by $5\cdot9!$ for $5\nmid d$. The nine consecutive integers contain two multiples of five in that case. Thus
$$
 D'=\sum_{m\ge6} D(m)/(5\cdot9!)\equiv0\bmod 5^{\max(a-10,0)}.   \tag{4}
$$

Next put
$$
 R=(L_5-5C)/25,\qquad T=(L_7-L_3)/5,\qquad V=(C,L_3,R,T)^t .
$$
Both new rows are integral. For $R$ use $d^4-1\equiv\log(d^4)\bmod25$, and for $T$ use Fermat's theorem. Let $B$ consist of the first three entries of each of the columns $V(2),V(3),V(4)$. Its determinant is $4\bmod5$. The last quantity needed for the initial sieve is
$$
 E(m)=\det(V(2),V(3),V(4),V(m)),\qquad
 \sum_{m\ge6}E(m)\equiv0\bmod 5^{\max(a-8,0)}.                   \tag{5}
$$
Indeed the four rows of the total column have valuations at least $a-1,a-3,a-5,a-8$ by (3), and the other columns are integral.

The computation uses
$$
 \frac{\log(d^4)}5\equiv
 \frac{d^{4\cdot5^K}-1}{5^{K+1}}\bmod5^K
$$
with $K=47$, taking the numerator modulo $5^{2K+1}$. This follows by expanding the logarithm of $d^{4\cdot5^K}$. Forming $R$ loses at most one digit, leaving ample precision.

## 3. Finite range and coverage

For $5\nmid m$ we have $\varphi(m)\ge m^{3/4}/2$ and $\varphi(m)/2^{\omega(m)}\ge m^{1/3}/4$ by multiplying prime-power factors. For the first estimate the worst product of local constants is $2/6^{3/4}>1/2$ from two and three. For the second it is $1/(2\sqrt[3]6)>1/4$. Möbius inversion of $\lfloor m/5\rfloor$ gives
$$
 |a_m-\varphi(m)/5|\le (3/10)\,2^{\omega(m)}
$$
by centering the possible nonzero residues at $5/2$. Consequently $a_m\ge\varphi(m)/8$ for $m\ge4096$, and the same bound was tested directly at each smaller admissible $m\ge6$. It follows that
$$
 m\le (16a_m)^{4/3},\qquad 0<D<2(16a)^{12}.
$$
Condition (4) requires $D\ge (9!/5)5^{a-8}$. This is impossible at $a=52$ and above by the integer comparison at $52$ and $53^{12}<5\cdot52^{12}$. For $a\le51$ it suffices to check denominators up to $8000$.

The [moment program](quinary_moments.py) finds 377 types of positive cost at most 51, with largest denominator 924. Exact maxima of $D'$ at each cost exclude all $a\ge37$ in this range. To check costs up to 36, order types by increasing cost then denominator. Traverse each multiset in reverse order until the remaining cost is at most six. All remaining suffixes are tabulated by exact cost, residues and highest type. The index restriction allows repetitions and prevents duplications. A branch is skipped only if the exact maximum possible additional $D'$ is less than the distance to the next strictly larger multiple in (4). Strict positivity justifies this even when the current sum is divisible. The [counts](quinary_moments.txt) show that (4) alone excludes every $a\ge23$ and (4)–(5) together exclude every $a\ge15$.

## 4. Even coefficients and all free exponents

Put
$$
 Q_b(z)=5^{-a}\prod_{\alpha}\frac{(5z+\alpha)_b}{(5z+1)_b},
 \qquad 1\le b\le4,\qquad Q=\sum_{b=1}^4Q_b .
$$
Each is integral. By $U1=P(1+5^a Q)$ and (1)–(2),
$$
 [z^j]Q\equiv0\bmod5^{a-j}\qquad(2\le j<a,\ j\ {\rm even}).    \tag{6}
$$
Let $r_0$ count nonfree parameters congruent to four modulo five. All $Q_b$ for $b\ge2$ are divisible by $5^{r_0+x_3+x_4}$. After removal of a constant unit from $Q_1$, its reduction is $\prod_{\nu\equiv0}(z+\nu/5)$. This gives a first test modulo five if $r_0>0$.

Write $u$ for the first three entries of the sum of the nonfree $V(m)$. By (3)
$$
 x\equiv-B^{-1}u\bmod5^{a-5}.
$$
The free factors in $Q_1$ normalized by their constant terms belong to $1+5\mathcal O$. Thus the above class determines $Q_1$ up to a constant unit modulo $5^{a-4}$. Taking the least nonnegative representatives $x_i^*$ gives a lower bound $r_0+x_3^*+x_4^*$ for the order of the other terms. The [even-coefficient program](quinary_even.py) imposes (6) to the minimum of these precisions and $a-j$ for $a\ge6$. For $a=5$ use just the first modulo five test before (7).

The [next program](quinary_lift.py) uses all 25 possibilities
$$
 x\equiv-B^{-1}u+B^{-1}(0,0,5^{a-5}t)^t\bmod 5^{a-3},
                \qquad 0\le t<25.                            \tag{7}
$$
This uses the sharper precision in the first two rows of (3). If $r_0+x_3+x_4\ge a-2$, only $Q_1$ is needed up to a constant unit modulo $5^{a-2}$. Otherwise $x_3,x_4$ are their least representatives, since $5^{a-3}>a-2$. For large $x_2$ only $Q_1,Q_2$ remain. The two factors of a half are units at these digits and constants modulo five. The four lifts of $x_2$ modulo $4\cdot5^{a-3}$ therefore suffice for both weights. If digit three is also relevant, $x_2$ is itself the least representative since every half contributes another factor of five at that digit. The program checks all four terms in this finite case. This covers the unbounded free multiplicities.

| $a$ | (4) and (5) | First modulo five test | Before (7) | After (7), nonfree rows |
|---:|---:|---:|---:|---:|
| 14 | 4 | 0 | 0 | 0 |
| 13 | 49 | 5 | 0 | 0 |
| 12 | 524 | 0 | 0 | 0 |
| 11 | 5,357 | 544 | 0 | 0 |
| 10 | 11,199 | 145 | 0 | 0 |
| 9 | 22,930 | 2,839 | 0 | 0 |
| 8 | 44,878 | 12 | 0 | 0 |
| 7 | 16,823 | 494 | 2 | 0 |
| 6 | 5,978 | 287 | 12 | 1 |
| 5 | 1,992 | 101 | 101 | 4 |

## 5. The 25 remaining classes at cost six

At $a=6$ only nonfree denominators $(7,8,12,12,12,12)$ remain. There are 25 surviving classes modulo 125 in (7). For every class the [cost-six calculation](quinary_last.py) verifies
$$
 r_0+x_3^*+x_4^*\ge4,\qquad
 [z^3]Q_1\equiv0\bmod5,\qquad v_5([z^4]Q_1)=3.
$$
The last two properties are independent of the unknown constant unit, since changing the free counts by multiples of 125 changes each normalized unit by a factor one modulo 625.

Put $Y=w_1/5^6$. By (1), $Y(5z)\in5^6\mathcal O$ and $w_2/5^{12}$ has fourth coefficient divisible by 25. Expand it as
$$
 \frac{w_2}{5^{12}}
   =c\left(P(z)\left(5^{-6}Y(5z)+
                       \sum_{b=1}^4 Q_b(z)Y(5z+b)\right)\right).
$$
The bracket is integral, so $P$ may be dropped modulo 25. In the fourth coefficient of the sum all terms with $b\ge2$ vanish modulo 25. At $b=1$ the constant term of the shifted input multiplies $[z^4]Q_1$, the linear term is divisible by five and multiplies $[z^3]Q_1$, and every higher term is divisible by 25. This forces $[z^4]Y\equiv0\bmod625$. Yet (2) gives $[z^4]Y\equiv[z^4]Q\bmod5^6$ and this coefficient has valuation three.

## 6. Cost five

The [cost-five calculation](quinary_five.py) checks 53 residual branches. In 50 of them the nonfree denominators are $(13,26)$ or $(16,48)$, with $r_0+x_3+x_4\ge3$. Thus all $Q_b$ for $b\ge2$ vanish modulo $125$. In every such branch $[z^3]Q_1\equiv0\bmod5$ and $[z^4]Q_1$ has valuation one or two. These conditions are fixed up to a constant unit by (7), which now determines the free counts modulo 25.

Let $Y_i=w_i/5^{5i}$. Then $Y_i(5z)\in5^5\mathcal O$ and $[z^4]Y_i\equiv0\bmod5$ by (1). The analogue of the preceding recurrence gives for $i=1,2$
$$
 [z^4]Y_{i+1}\equiv [z^4]Y_i/5+
 [z^4]\bigl(Q_1(z)Y_i(5z+1)\bigr)\pmod{25}.
$$
The second term vanishes modulo five. Thus $[z^4]Y_1$ and $[z^4]Y_2$ both vanish modulo 25. By (2) we have $[z^4]Y_1\equiv[z^4]Q_1\bmod125$. Consequently the second term now vanishes modulo 25 as well, since the linear coefficient of $Y_i(5z+1)$ is divisible by five and $[z^3]Q_1\equiv0\bmod5$. Taking $i=1$ forces $[z^4]Y_1\equiv0\bmod125$, a contradiction.

In the remaining three branches $x_3=x_4=0$ exactly, and the nonfree row consists of five copies of $m=6$ or five copies of $m=12$. One branch is finite with $m=6$ and $x_2=0$, already impossible since $C\equiv500\bmod625$. In the other two, (3) gives $x_2\equiv125,240\bmod625$ respectively, using that $C(2)$ is a unit. This gives $L_3\equiv25,75\bmod125$ respectively.

On the other hand all $Q_b$ have zero cubic coefficient modulo five. Each nonfree orbit has cost one and its five copies give the fifth power of an integral polynomial after removing the five common factors of five. The free factors are constants modulo five. Thus $[z^3]w_1\equiv[z^3]\log P\bmod5^6$, by (1) and the estimate on the nonlinear terms in the exponential. By (1) the left side is divisible by $5^{10-3}$. The right side has valuation $3+v_5(L_3)$, so $L_3\equiv0\bmod125$, again impossible. This completes the proof.

## Reproduction and scope

Run the following in the directory of this note with Python 3.9 or later and assertions enabled. Only the standard library is needed.

~~~text
python -B quinary_moments.py
python -B quinary_even.py
python -B quinary_lift.py
python -B quinary_last.py
python -B quinary_five.py
~~~

The logs are [moments](quinary_moments.txt), [even coefficients](quinary_even.txt), [lifts](quinary_lift.txt), [cost six](quinary_last.txt), [cost five](quinary_five.txt). The calculations are part of this research draft.
