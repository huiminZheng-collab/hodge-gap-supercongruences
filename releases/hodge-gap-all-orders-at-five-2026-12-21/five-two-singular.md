# Two deletions at five in the singular residue classes

Assume the local geometric hypotheses of [the left-eigenvector test](left-spectrum.md) at $p=5$ with argument $+1$, all lower parameters one, and total order $d>50$. Use the operators $U,\lambda,J,T=cUJ$, the seed $v_*=cU1$ and the errors $Y_s$ there. Write
$$
 a=\#\{\alpha_i\equiv0\},\qquad t=\#\{\alpha_i\equiv4\},\qquad
 k=\#\{\alpha_i\equiv3\},
$$
where the residues are modulo five. Assume
$$
             a=2,\quad t\ge5,\quad k\equiv t\equiv0\bmod5,\qquad
                     k+t\equiv2\bmod4.                            \tag{1}
$$

**Proposition.** Under (1) the actual geometric gap satisfies $r\le3$. For every positive $N,s$,
$$
            F(N5^s)-\gamma F(N5^{s-1})\in5^{rs}\mathbf Z_5 .
$$

## 1. Two extra digits and two excluded slope intervals

Every positive $n$ has $A_n\in25\mathbf Z_5$. Indeed a nonzero digit $b$ gives $\phi_b(5z)\in25\mathcal O$ by the two deleted parameters. Apply the digit identity successively down to a nonzero digit. Also $\lambda(g)\equiv g(0)\bmod25$ for every $g$ in the Tate ball $\mathcal O$. Normalized iteration from evaluation at zero preserves this property since $(Ug)(0)\equiv g(0)\bmod25$. Thus
$$
         \mathcal L_N Jg\in25\mathbf Z_5\qquad(g\in Z=z\mathcal O).
$$
In particular the desired valuation at every layer is at least $\operatorname{ord}Y_s+2$ since $Y_s=JcY_s$ for $s\ge1$.

In the unscaled variable $X=5z$, the weights at digits zero and one modulo $(5,X^5)$ are
$$
                      1,\qquad -X^2+2X^3+2X^4 .
$$
To see this, the reduced digit product of descent (8) is
$$
 (1-X^4)^{-d/2}\big(1-(X+b)^4\big)^2 H(X+b)^k Q(X+b)^t
$$
at digit $b$, with $H(Y)=(1+Y)(1+Y/2)$ and $Q(Y)=(1+Y)^2(1+Y/2)(1+Y/3)$. The two powers of multiplicities $k,t$ contribute only constants through degree four by Frobenius. At digit one these constants have product $3^{k+t}=-1$. Each digit $b\ge2$ has weight in $(5,X)^{2+t}$, by the numerator factors from residues zero and four. Consequently
$$
 q_{10}=0,\quad q_{20}=4,\quad
 (D_{11},D_{12},D_{31},D_{41})\equiv(1,0,1,4)\bmod5,
 \qquad D_{ij}=5^{-i}[z^i]Tz^j .
$$
The first positive slope is one, so $\ell_q\ge q-1$ in (2) of left-spectrum.md.

For $r\le2$ use that estimate at $q=r$ and the two extra digits above. If $r\ge3$, the one-row test using $D_{31}$ rules out positive slopes in $[3,4)$ on $A$. Its positive slopes below three are already excluded by the Hodge bound. Thus
$$
                    \operatorname{ord}Y_s\ge4s-3 .               \tag{2}
$$
With the two extra digits this proves the result at $r=3$.

## 2. Necessary conditions for a gap at least four

Assume $r\ge4$. Now $D_{41}$ rules out $[4,5)$ in exactly the same way. Write
$$
          B_i=(-1)^i5^{-i(i+1)/2}[x^i]\det(1-xT).
$$
One has $\operatorname{ord}Y_1=2$ by $q_{10},q_{20}$ and $Y_1=Jv_*$. Taking $q=5,s=1$ in (2) of left-spectrum.md gives
$$
      v_5(B_i)\ge5i-7-\frac{i(i+1)}2,\qquad
       B_3\equiv0\bmod25,\qquad B_4,B_5\equiv0\bmod125 .          \tag{3}
$$
Two more tests are
$$
       [z]U1\equiv0\bmod125,\qquad
       \Delta_2=\frac{U^21}{(U^21)(0)}-\frac{U1}{(U1)(0)}
                                 \in5^5\mathcal O.               \tag{4}
$$
Indeed the reduction of $v_*/25$ has degree at most two. If its linear coefficient were nonzero, $T/5$ would map it to a nonzero multiple of $z$ modulo five by $D_{11}=1,D_{12}=0$ there. All iterates would remain nonzero, contradicting (2) for $cY_s=T^{s-1}v_*$. The second test is immediate from (2) at $s=2$, by subtracting the two normalized series using $Y_2$.

## 3. Finite residue calculation

The [script](five_two_singular.py) uses [the digit interpolation](transfer_check.py). For an orbit of denominator $m$ prime to five, the cost in deletions is the number of $0<i<m/5$ prime to $m$. No $m>125$ has cost at most two, by the three indices $1,5,25$. Checking the rest gives the two lists of positive costs
$$
 \begin{array}{c|l}
 1& 6,7,8,9,12,14,18,24\\
 2&11,13,16,22,42 .
 \end{array}
$$
There are 41 multisets of total cost two. The free multiplicities $x,u,v$ are those of denominators $2,3,4$ respectively. For each fixed multiset with retained counts $k_0,t_0$, use
$$
                   k=k_0+x,\qquad t=t_0+u+v .
$$

Here is the matrix computation. For weights $A(X)=\phi_0(X)$ and $B(X)=\phi_1(X)$ and $j>0$ we have
$$
 D_{ij}\equiv [X^i]\left\{
 A(X)X^j+B(X)(1+X)^j-B(0)(A(X)+B(X))
                 \right\} \pmod {5^\nu} .                      \tag{5}
$$
In the first stage use $\nu=\min(2,7-i)$ for $i\le6$. In the second use $\nu=\min(3,8-i)$ for $i\le7$ once $t\ge25$ has been established. The omitted weights in $(5,X)^{2+t}$ vanish at these precisions. For the centering term, $\lambda(z^j)\equiv B(0)\bmod125$ since $\gamma\equiv1\bmod5$, $B(0)\equiv0\bmod25$ and $\lambda(Uz^j)-(Uz^j)(0)$ has order at least three, by the extra digits of §1 and the positive row bounds.

For $h=i(i+1)/2$ compute
$$
          B_i\equiv
 \sum_{\substack{I\subset\mathbf Z_{>0},\ |I|=i\\ \sum I<h+l}}
  5^{\sum I-h}\det D_{I,I}\pmod{5^l}.
$$
The maximum index in such an $I$ is $i+l-1$, and its excess above $i$ costs at least that many digits in the power of five. Thus the precisions of (5) suffice for $i=3,4,5$ at $l=2$, and for $i=4,5$ at $l=3$. Only the specified low precision of (5) is used even when its integer representatives have more digits.

**First stage.** Enumerate $x\bmod25,\ u\bmod5,\ v\bmod25$ subject to the two congruences modulo five in (1), adding a multiple of 25 to $v$ to obtain $k+t\equiv2\bmod4$. Test the first condition of (4), followed by (3) at precision 25. The counts are
$$
           5125\ \longrightarrow\ 1025
           \xrightarrow{B_3,B_4}41\ \xrightarrow{B_5}7 .
$$
All seven classes have $k\equiv t\equiv0\bmod25$, so $t\ge25$ follows from (1).

**Second stage.** For each retained triple take
$$
   (x,u,v)\longmapsto(x+25a',u+5b',v-25a'-5b'+100c')
$$
with $0\le a',b',c'<5$, reducing the last coordinate modulo 500. Test (3) for $B_4,B_5$ modulo 125, then the second condition of (4). The counts are
$$
                   875\ \xrightarrow{B_4}175
                    \xrightarrow{B_5}35\ \xrightarrow{\Delta_2}0.
$$
The [recorded output](five_two_singular.txt) includes the seven intermediate classes. Representatives use only digits zero and one even when their own sizes are small.

## 4. Why the two stages cover all multiplicities

In stage $j=1,2$, equivalent multiplicities differ by a sum of integer multiples of
$$
  (5^{j+1},0,-5^{j+1}),\qquad (0,5^j,-5^j),\qquad
  (0,0,4\cdot5^{j+1}).
$$
These are exact periods for all the tests at the specified precisions. Indeed for each of digits zero and one the three single-orbit weights $H_2,H_3,H_4$ of the free denominators are units in $\mathbf Z_5[[X]]$. They have the same constant residue, and $H_3/H_4\equiv1\bmod5$ coefficientwise. Thus the second period multiplies the weight by $1$ modulo $5^{j+1}$. For the other two periods the multipliers are $5^{j+1}$-th powers of units with constant residue one. Their difference from one has coefficients through degree four divisible by $5^{j+1}$, and coefficients through degree seven divisible by $5^j$, by the binomial theorem.

This proves the periods in (5) also for degree five. At digit zero the factor $X^b$ of a positive input of degree $b\ge1$ shifts the possible loss to degree six or higher. At digit one a contribution from degree five multiplies $B(0)\in25\mathbf Z_5$. The centering term has this same scalar factor, whose own variation is zero at the required precision. Rows six and seven require at most $5^j$ in the respective stages. The first condition of (4) uses only degree one in the unscaled variable modulo 25.

For $\Delta_2$ in stage two the shortened operators for equivalent multiplicities differ by a map into $5^4\mathcal O$. The first and third periods have this property already in the scaled unit weights since their base units are one modulo five. For the second period the difference of the multiplier from one has order at least three. At digit zero its constant coefficient vanishes, so scaling adds another digit, and at digit one the weight already contributes two. Omitted digits have order at least $2+t\ge27$ on the actual data.

Finally put $R_U(g)=Ug/(Ug)(0)$ for $g\equiv1\bmod5$. The positive row bounds give
$$
    R_U(g)-R_U(g')\in 5^{m+1}\mathcal O
          \quad\text{if }g-g'\in5^m\mathcal O.
$$
If $U'-U$ maps the ball into $5^4\mathcal O$, the formula for the difference of the two normalized ratios also gives
$$
         R_{U'}(g)-R_U(g)\equiv
              R_{U'}(1)-R_U(1)\pmod{5^5\mathcal O}.
$$
Indeed each numerator term of that difference contains $U'-U$ once, and all factors apart from it can be reduced modulo five. Taking $g=R_U(1)$ and using the preceding contraction for the input variation proves invariance of $\Delta_2$ modulo $5^5$. This completes the finite exclusion and the proof.
