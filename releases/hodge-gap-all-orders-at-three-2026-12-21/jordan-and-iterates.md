# Excluding a gap at least the deletion count for three or more ternary deletions

Use the notation and assumptions of [the moment argument](moment-obstruction.md). In particular, assume its asymptotic hypothesis (1) for every fixed multiplier $N$. Write $a$ for the number of upper parameters divisible by $p$. Complete primitive orbits, argument $+1$ and lower parameters all one are understood.

**Theorem.** For $p=3$ and $a\ge3$ the asymptotic hypothesis forces $r<a$. Consequently
$$
                 E_{N,s}\in 3^{rs+1}\mathbf Z_3
                 \qquad (N,s\ge1).
$$
Under the geometric assumptions of descent.md this applies to the gap of the actual extreme factor. The proof uses a bound for each complete orbit followed by finite integer calculations. Arbitrarily many copies of $1/2$ are allowed.

## 1. Centering every iterate

First let $p$ be any odd prime with $a\ge1$. Set $L=\min(a,r)$, $Z=z\mathbf Z_p\langle z\rangle$, $cf=f-f(0)$ and
$$
       W=cU,\qquad w_i=W^i1\quad(i\ge1).
$$
We claim the following simultaneous bounds in the Gauss norm:
$$
 T^{i-1}v\in p^{Li} Z,\qquad w_i\in p^{Li} Z,\qquad
                       w_i(pz)\in p^{L(i+1)} Z.                  \tag{A}
$$

For the first bound use induction and the compactness argument of the moment note §1, starting at the first failed step. Indeed set $g=T^{i-1}v/p^{L(i-1)}$. If $i=1$ this is $v$. If $i>1$, it is $T$ applied to an integral series in $Z$ by induction. In both cases its row $j$ has valuation at least $j$. If $b=\operatorname{ord}(g)<L$, then $g/p^b$ is primitive with support modulo $p$ contained in degrees one through $b$. On any such vector $T$ has output of order at most $b$ since $T f\equiv P(pz)f(pz)\bmod p^a$. After normalization the support condition persists by the row valuations. Hence every subsequent valuation increment is at most $b<r$. The normalized primitive vectors have tails bounded by $v_p([z^j]f)\ge j-b$ and have a primitive limit along a subsequence. The asymptotic hypothesis makes $\mathcal L_N J$ vanish on this limit for every fixed $N$. Taking differences in $N$ forces the analytic function $Jf$ to vanish at every nonnegative integer, contrary to $cJf=f$ and primitivity. This proves the induction.

The integral span of $T^{i-1}v/p^{Li}$ for $i\ge1$ is stable under $T/p^L$ and contains $v/p^L$. Since $Wg=Tg+v\lambda(g)$ on $Z$, this span is also stable under $W/p^L$, giving the second bound. For the third, apply $W$ to $w_i/p^{Li}$. The output belongs to $p^L Z$ by the second bound. On $Z$ one has $Wg\equiv P(pz)g(pz)\bmod p^a$ since each positive digit is divisible by $p^a$. The unit $P(pz)$ can be removed, proving (A). In particular $E_{N,s}\in p^{Ls+1}\mathbf Z_p$ by $\mathcal L_N JZ\subset p\mathbf Z_p$ and the first bound.

## 2. A finite list from the fifth moment

Now take $p=3$, suppose $r\ge a\ge3$, and separate out the $k\ge0$ copies of $1/2$. The remaining primitive orbit denominators $m>2$ are prime to three and contribute
$$
 a_m=\#\{1\le i<m/3:(i,m)=1\},\qquad
 D_m=J_5(m)-5J_3(m)+4\varphi(m).
$$
Then $a=\sum_m a_m$ and $D=\sum_m D_m=L_5-5L_3$ because the half contribution cancels. The necessary divisibility from the moment note (5) is $v_3(D)\ge a-4$.

Here $0<D_m<m^5$. Indeed $J_5(m)/J_3(m)\ge m^2$ by the product formula and $J_3(m)>\varphi(m)$. Moreover $360\mid D_m$. In its Möbius sum each term without the Möbius sign is
$$
        d(d^2-1)(d^2-4)=(d-2)(d-1)d(d+1)(d+2)
$$
with $3\nmid d$. This product of five consecutive integers is divisible by $120$ and has two factors divisible by three.

Write $\chi$ for the nontrivial character modulo three. Möbius inversion of $\lfloor m/3\rfloor$ gives
$$
     a_m=\varphi(m)/3+\chi(m)\prod_{q\mid m}(1-\chi(q))/6,
$$
where $q$ ranges over prime divisors. Since $m>2$ and $3\nmid m$, $\varphi(m)\ge 2^{\omega(m)}$. This follows from the prime-power factors, with any prime at least five compensating the possible loss at a single factor of two. Thus $a_m\ge\varphi(m)/6$. Also $\varphi(m)\ge(m/8)^{3/4}$, and in fact $\varphi(m)\ge m^{3/4}/2^{3/4}$ since $q^{1/4}(1-1/q)>1$ for $q\ge5$. We use the weaker bound
$$
         m\le 8(6a_m)^{4/3},\qquad D< 8^5(6a)^{20/3}.
$$
The last expression is less than $3^{a-4}$ for $a\ge48$ by checking $a=48$ after cubing and using $(49/48)^{20}<27$. This leaves $a\le47$, hence $m<16000$.

The script jordan_filter.py scans that interval. Exactly 153 orbit types have $a_m\le47$, with largest denominator 350. It forms the largest possible $D/360$ for each total $a$ by adding each item $(a_m,D_m/360)$ arbitrarily often. For $a\ge25$ in this range that maximum falls short of $3^{a-6}$. For smaller $a$ it enumerates lists in nonincreasing order of $(D_m/360)/a_m$. At a node with sum $d$ and remaining budget $b$, if the largest permitted ratio times $b$ is strictly less than the distance from $d$ to the next strictly larger multiple of $3^{a-6}$, no completion with $b>0$ is possible. Ratios are compared exactly. For $a\le6$ the divisor is taken as one.

No list survives at $a\ge18$. The bound is sharp for this moment alone, since $(35,26,8,7,5,5)$ survives at $a=17$. The optional further tests $v_3(L_7-21L_3)\ge a-5$ and $v_3(L_9-85L_3)\ge a-6$ leave no list at $a\ge12$. The proof below uses only the fifth-moment filter.

## 3. Exhausting all half multiplicities

Fix one of the lists from §2, of retained order $h_0=\sum_m\varphi(m)-2a$. Adding $k$ halves gives retained order $h=h_0+k$. For a chosen depth $I$ the tests from (A) are
$$
          w_i(3z)\equiv0\bmod3^{(i+1)a}
                \qquad (1\le i\le I,\quad z=1,2,3,4).           \tag{B}
$$
For $h<aI$ only finitely many $k$ occur, and (B) uses the full operator. Otherwise digit two can be omitted, since its weight contains at least $a+h$ factors divisible by three as a series in $z$ at $3z$. This is at least $(I+1)a$. All operations are integral, so all iterates through depth $I$ are unchanged to the required precision.

For the shortened operator, suppose $k'>k$ have the same parity. Write $\Delta=k'-k$ and $d=v_3(\Delta)$. Temporarily let $W_k,w_{i,k}$ denote the shortened centered operator and its iterates. We have
$$
 (W_{k'}-W_k)f\equiv3\Delta z f(0)\bmod3^{d+2}Z,\qquad
                    W_k g\equiv 3z[z]g\bmod9Z\quad(g\in Z).     \tag{C}
$$
In fact each additional half multiplies the weight of digit zero by $1+3z\bmod9$, by the initial factor formula in descent.md (8). It multiplies the digit one weight by a series congruent to $-1\bmod3$. Its $\Delta$-th power is therefore one modulo $3^{d+1}$, and that weight already contains $3^a$. The binomial theorem gives the first congruence, and the second uses $a\ge2$.

Inductively $w_{i,k}\in3^i Z$ by the row bounds, and
$$
             w_{i,k'}-w_{i,k}\equiv3^i\Delta z\bmod3^{d+i+1}Z.    \tag{D}
$$
Indeed this holds for $i=1$ by (C). At the next step apply $W_{k'}$ to the difference, using its action on $z$ and its factor of three on $Z$. The remaining term $(W_{k'}-W_k)w_{i,k}$ gains $d+2$ digits by (C) since $w_{i,k}(0)=0$. Evaluating (D) at $3z$ gains another digit throughout. Thus for $z=1$, $w_{i,k}(3)/3^{i+1}$ is an isometry as $k$ varies in one parity. For all four sample points the tests at level $i$ depend only on $k\bmod 2\cdot 3^{(a-1)(i+1)}$.

The script iterate_filter.py lifts the two parities by one ternary digit at a time. When lifting from exponent $j$ to $j+1$ it checks $w_{i,k}(3)\bmod3^{i+2+j}$ on the three lifts. At most one lift passes by (D). Once the target exponent $(a-1)(i+1)$ is reached, all four points are tested. Earlier tests remain valid by the same congruence. When increasing $I$ the finite range and the lifting for each surviving orbit list are recomputed from scratch, since the cutoff for the finite range changes.

Each factor of every digit weight at an integer $n$ is obtained directly as $A_{3n+b}/A_n$ for that orbit. Numerator and denominator powers of three are kept separately from unit parts modulo $3^{34}$, enough for every test. The output records the following passing counts, with no passing finite values at the last tested depth for any list.

| $a$ | input lists | surviving residue classes after successive depths |
|---:|---:|:---|
| 3 | 24 | 22, 6, 2, 1, 0 |
| 4 | 59 | 4, 0 |
| 5 | 125 | 1, 0 |
| 6 | 267 | 0 |
| 7 through 17 | 162, 115, 80, 51, 31, 16, 8, 2, 3, 0, 1 | 0 at depth one for each $a$ |

The last surviving class at $a=3$, depth four, is $(20,4)$ with $k\equiv17510\bmod118098$. It fails at depth five. This contradicts (B) in every case, proving the theorem.

## 4. Independent arithmetic verification

The second implementation verify_iterates.py imports neither of the preceding scripts. It generates the orbit costs by divisor summation, prunes in denominator order by a bound using $m^5$ in place of $D_m$, and obtains the same 944 nonhalf lists in the range $3\le a\le47$. This time it evaluates the factorial formula in the moment note §2 by Möbius inversion and computes $H_i(n)=U^i1(n)$ by direct summation of $A_{3^i n+t}/A_n$ over all allowed digit words $t$. To recover $w_i$ it uses
$$
    d_0=1,\qquad d_j=-\sum_{b<j}d_b H_{j-b}(0),\qquad
    w_i(n)=\sum_{j=0}^i d_j H_{i-j}(n).
$$
The formula follows by induction from $w_i=cUw_{i-1}$. The next ternary digit is computed linearly from (D). Every one of the 944 lists is checked at the full required depth, without using the intermediate elimination results of iterate_filter.py. The output again has no surviving cases.
