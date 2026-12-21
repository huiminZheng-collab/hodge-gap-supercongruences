# One quinary deletion and at least ten pairs of residues two and four

Use the hypotheses of [left-spectrum.md](left-spectrum.md) for $p=5$, $d>50$. Write $a,t,k$ for the multiplicities of residues $0,4,3$. Their complementary residues $1,2$ have multiplicities $a,t$ respectively. Suppose $a=1$ and $t\ge10$.

**Proposition.** The geometric gap is at most two. Hence all layers have the claimed precision by [the tail estimate](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) §4. The case $0\le t\le9$ is handled [separately](few-pairs.md).

## 1. Two necessary tests

Assume $r\ge3$. Write $q_i=5^{-i}[z^i]U1$, $D_{ij}=5^{-i}[z^i]Tz^j$, $C_i=[t^i]\det(1-tT)$, $H_i=i(i+1)/2$, $c_i=(-1)^i C_i/5^{H_i}$. Lower-case $c_i$ is a normalized principal sum, distinct from a centering operator. Since reduction of $U$ is evaluation at zero, $m_j=\det\bar D_{[1,j],[1,j]}$. All slopes discussed below concern $B|_A$ unless specified.

Whenever $m_j\ne0$ and $\bar D_{[3,i],[1,i-1]}$ has rank $i-2$ for $3\le i\le j$, there is no positive slope at most $j$. Thus $q_1,\ldots,q_j$ all vanish modulo five by [the left spectrum argument](left-spectrum.md). This applies also to $j=1,2$ by the original gap. More generally if there is no positive slope below $Q$, that argument gives
$$
 v_5(c_i)\ge Q(s+i)-\binom Q2-H_i-\operatorname{ord}Y_s.        \tag{1}
$$
The first test with $j\le4$ eliminates respectively $240,112,32,8$ of the $400$ residue pairs $(t,k)\bmod20$, in order of first elimination. Use the translated digit formula in [descent](../hodge-gap-descent-at-one-2026-12-20/descent.md) (8). The two surviving digit weights have free factors that are units at zero and one. In degrees through four modulo five their period divides 20. Digits beyond one have at least $t+1$ factors in $(5,X)$ in the unscaled variable $X$. The eight remaining classes have $t+k\equiv2\bmod4$ and are of two types.
$$
             \mathrm{I}:\ (t,k)\equiv(2,3)\bmod5,\qquad
             \mathrm{II}:\ (t,k)\equiv(0,0)\bmod5 .
$$

## 2. Type I

In every lift, $m_2\ne0$, $\bar q_3=2$, $(\bar D_{11},\bar D_{12},\bar D_{13})=(0,4,4)$, and the row tests in §1 pass through $i=6$. Therefore (1) holds at $Q=6$. If $m_6\ne0$ then the nonzero third coefficient is already a contradiction. The second minor ensures $\operatorname{ord}Y_s\ge 3s$. Thus $q_1\equiv0\bmod25$, $5\mid q_2$ and $\operatorname{ord}Y_1=3$. In $v_*/125\bmod5$ only degrees one through three occur. The first normalized row of $T$ kills this vector because $Tv_*=cY_2$. Hence $q_2/5\equiv-2\bmod5$ and $q_2\equiv15\bmod25$. By (1) with $s=1$ we need $c_4,c_5\equiv0\bmod25$. For each of the eight possible nonfree orbits, the only lift modulo $(25,25,5)$ in §4 left before this last test has $(t,k)\equiv(22,3)\bmod25$. The values of $(c_4,c_5)\bmod25$ are, in increasing order of the nonfree denominator,
$$
       (15,0),(0,5),(20,15),(5,20),(0,5),(5,20),(20,15),(5,20).
$$
Thus there is no lift.

## 3. Type II

Here $(q_1,q_2,D_{11},D_{12},D_{21})\equiv(4,1,0,4,0)\bmod5$. In particular $\operatorname{ord}Y_1=1$. Apply (1) at $Q=3$ with $s=1$ to obtain $c_2,c_3\equiv0\bmod25$. Set $x=D_{11}/5\bmod5$. If $x\ne0$, the trace of $T$ has order exactly two since $D_{22}$ vanishes modulo five in these four classes. Hence $\ell_3\ge1$, so $\operatorname{ord}Y_2\ge4$. Yet
$$
          [z]Tv_*/125\equiv4x+4\bmod5.
$$
Thus $x=0$ or $4$. For each nonfree denominator the remaining lifts have $(t,k,x)=(0,0,0)$ or $(5,10,4)$ with the counts reduced modulo 25. Both have $v_5(D_{32})=1$ and $5\mid D_{42}$.

This last pair of entries excludes every slope $3\le\sigma<4$. In (1) of left-spectrum.md the vector has $b_1=b_2=0$, $b_3$ a unit, $v_5(b_4)>0$, $v_5(b_i)>1$ for $i\ge5$. In column two the summand $b_3D_{32}$ is therefore the unique term of minimum order one, but the right side is zero. This is impossible.

We may now use $Q=4$ in (1). At $s=1$ it forces $v_5(c_4)\ge3$. The branch $x=4$ has $c_4\equiv20\bmod25$. In the branch $x=0$ we have $\operatorname{ord}Y_2=3$ by the displayed first coordinate and the scale-three bound. Formula (1) at $s=2$ requires
$$
         (v_5(c_2),v_5(c_3),v_5(c_4),v_5(c_5))\ge(4,5,5,4)
$$
componentwise. At both subsequent lifts only one triple per nonfree denominator has the three initial coefficients zero to the required truncated precision $5^3$ and then $5^4$. The values $c_5\bmod625$ at the last eight triples are
$$
        375,\ 550,\ 75,\ 575,\ 200,\ 300,\ 450,\ 150 .
$$
All fail the last requirement. This proves the proposition.

## 4. Exhaustion and precision

Exactly one nonfree denominator occurs. By [the cost bound](quinary-gap.md) §3 and direct enumeration to 4095 it belongs to $6,7,8,9,12,14,18,24$. If its contributions to $t,k$ are $t_0,k_0$ and the number of denominator-three orbits is $u$, the free counts in denominator order $2,3,4$ are $k-k_0,u,t-t_0-u$.

For $2\le h\le4$ the tests of $c_i\bmod5^h$ for $i\le5$ depend only on
$$
         t,k\bmod5^h,\qquad u\bmod5^{h-1},\qquad t+k\bmod4 .
$$
Indeed the unscaled free weights for digits zero and one are units. Their constants reduce respectively to $1$ and $3$ for all three free types, so changing $t,k$ by multiples of $5^h$ at fixed phase changes the aggregate constants by a factor $1\bmod 5^h$. For the unit series normalized at zero, such a power is $1$ modulo $5^h$ through degree four and modulo $5^{h-1}$ through degree eight, by the binomial coefficients. Exchanging $5^{h-1}$ free pairs of the two types preserves the whole series modulo $5^h$ since the two weights agree modulo five. The same estimates hold for negative changes using unit inverses.

After $X=5z$, the change preserves the entire operator modulo $5^h$ and hence preserves $\lambda$ to that precision by normalized iteration. Now each centered input $(X+b)^j-\lambda(z^j)$ for $j>0$ has constant divisible by five at digit zero. At digit one the nonfree orbit already has weight in $(5,X)$. This absorbs the possible lost digit in **degree five** of the free factors. Thus $D$ is fixed through row five modulo $5^h$, and through row eight modulo $5^{h-1}$. The same precision without the centering gain suffices for $q_1,q_2,q_3$. A discarded digit has weight in $(5,X)^{t+1}$ and cannot affect these precisions. The size-$i$ principal sum for $c_i$ carries the extra factor $5^{\sum j-H_i}$ for the selected indices $j$. Indices beyond $i+h-1$ have no effect, and every index beyond five costs at least one extra digit when $i\le5$. This also supplies row six modulo five for the type I check at $h=2$.

The [script](one_large.py) uses [rational digit interpolation](transfer_check.py) and [the initial translated matrix](five_rows.py). The scaled rows are computed modulo $5^{13}$ before row division through degree eight. Four normalized iterations from evaluation at zero recover $\lambda\bmod625$ by contraction. Dropping rows above eight before iteration is harmless at this precision. For each of the types the first lift uses all $5^3$ choices and adjusts $k$ by a multiple of 25 to impose the phase. Each subsequent lift varies the counts by $(5^h i,5^h j,5^{h-1}l)$ with $0\le i,j,l<5$, then corrects the phase by a multiple of $5^{h+1}$. Increasing $t$ by four times this last power allows nonnegative representatives. The [table](one_large.txt) records the intermediate classes and final coefficients. Use Python 3.9 or later with assertions enabled.
