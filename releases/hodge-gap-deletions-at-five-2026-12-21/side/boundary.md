# One to four half parameters and arbitrary paired multiplicities

Use the [low quotient test](two-orbits.md) on $\mathcal A=xO_2+yO_3+zO_4$, $w=y+z\ge1$, $1\le x\le4$, $d=x+2w\ge5$ with the same hypotheses on the actual polarized extreme factor and the flag. Here the largest allowed leading square has size $G=\lfloor(d-1)/2\rfloor$. The matrix uses exponent $-d/2$ in the output factor.

**Theorem.** Under the comparison at 5 one has $r=1$ for every $w\ge4$. For $w<4$ the same holds with the additional comparisons at 7, 11 and 13 for the same Hodge degrees, using only the prime needed in the table below. There is no requirement of ordinarity.

## 1. Small squares

At 5 let $B(T)=(1+T)(1+T/2)$ and use $D_*(T)$ of [the previous proof](two-orbits.md). These are the digit polynomials for the half orbit and for each paired orbit respectively. Write $A_i=H_{i0}$ and, whenever $A_0\ne0$, $C_i=H_{i1}-\lambda H_{i0}$ with $\lambda=H_{01}/A_0$. A unit leading square of size $k$ containing a row $i$ with $A_iC_i\ne0$ excludes $r\ge2$.

With $k\le\min(G,4)$, represent $w\ge4$ by $4,\ldots,23$ modulo 20. The period on unit shifts and vanishing on all other shifts of $D_*^w$ follow exactly as in the previous proof. The full table of cases passing the necessary tests is

| $x$ | small $w$ | $w$ modulo 20 for $w\ge4$ |
|---|---|---|
| 1 | 3 | 19 |
| 2 | none | 17, 18, 19 |
| 3 | 1 | 17 |
| 4 | 1 | 16 |

For the small cases use the same test with $k\le\min(G,4)$ at the primes $11,7,7,7$ for $x=1$ in increasing order of $y=0,\ldots,3$, at $7,13$ for $x=3$ and at $11,7$ for $x=4$ in the order $y=0,1$.

For $x=2$ and $w\equiv17\bmod20$, use $k\le7$ at 5. Here $D_*^{100}$ on active shifts is 1 through degree six and the output unit $(1-T^4)^{-1-w}$ is unchanged to this precision on increasing $w$ by 100. At other shifts the order is at least $w\ge17$. For representatives $17,37,57,77,97$ the respective witnesses $(k,i)$ are $(6,5),(7,6),(6,5),(6,5),(6,5)$.

## 2. One digit after a long string

In all remaining cases write $w=QU-s$ where
$$
 (x,s)\in\{(1,1),(2,1),(2,2),(3,3),(4,4)\},\qquad
 Q=5^{v_5(w+s)}\ge5,\qquad 4\mid U,\quad 5\nmid U .
$$
Thus $w\ge4Q-4$ and $G\ge w$. In the order of the five listed cases put $j=2,1,0,0,1$ respectively. Take
$$
                     i=Q+j,\qquad k=i+1\le G .
$$
Through degree $i$ the only shifts are $0,1$. Put $\alpha=(1+T)/(1-T)$ and $\beta=(1+T/2)/(1+T)$. The two weights from the paired orbit alone, including its output factor $(1-T^4)^{-w}$, are based on $\alpha$ and $3\beta$ as in the previous proof. Since $4\mid U$ the powers $\alpha^{QU},(3\beta)^{QU}$ agree with $1+2U T^Q$ through degree $i<2Q$. Thus the normalized matrix action through this degree is
$$
 (1+2U T^Q)(1-T^4)^{-x/2} E f,\quad
 E f=a(T)f(T)+b(T)f(T+1),\qquad
 a=B^x\alpha^{-s},\quad b=B(T+1)^x(3\beta)^{-s}.                    \tag{1}
$$
For $s=x$, the two polynomials are $a=(1+2T+2T^2)^x$ and $b=a(-T)$. For $(x,s)=(2,1)$ they are
$$
        a=(1+T/2)^2(1-T^2),\qquad b=3(1+T)(1+T/2)(1+T/3)^2.
$$

In (1) take $f=1$ and $T-\lambda$. Here $\lambda=1/2$ for $s=x$, and $\lambda=2$ in the remaining case. Let $R=(Q-1)/4$ and $c_l=[Z^l](1-Z)^{-x/2}$. Multiplication in the field gives

| $(x,s)$ | $j$ | $A_i$ | $C_i$ |
|---|---:|---|---|
| $(1,1)$ | 2 | $8U$ | $4c_R$ |
| $(2,1)$ | 1 | $2$ | $6U$ |
| $(2,2)$ | 0 | $4U$ | $1$ |
| $(3,3)$ | 0 | $4U$ | $c_R+3c_{R-1}$ |
| $(4,4)$ | 1 | $4$ | $8U$ |

For verification use $E(T-\lambda)=T(a+b)+b-\lambda(a+b)$. In the second row it reduces to $3T(1-T^4)$ before multiplying by the output unit. In the fourth row it is $T+4T^3+3T^5+T^7$. For $x=1$, the series $(1-Z)^{-1/2}$ is $\prod_{\ell\ge0}(1-Z^{5^\ell})^2$ and all digits of $R$ equal one, so $c_R\ne0$. For $x=3$, the analogous product has exponent one in the first factor and two subsequently, so $c_R=4c_{R-1}\ne0$. Thus all five certificates have $A_i C_i\ne0$.

## 3. Uniform nonsingularity

In each case $a,b$ split over the field, have degree $2x$ and the sum of their leading coefficients is nonzero. The operator $E$ raises degrees by $2x$. Its image contains $(T^5-T)^{2x}\mathbf F_5[T]$. Indeed the determinant of the five cyclic translates of $E$ is the sum of the two products over the translates of $a$ and $b$. This equals $(T^5-T)^{2x}$ times the sum of the leading coefficients. The adjugate argument of [the two-orbit proof](two-orbits.md) applies unchanged.

The leading square is invertible exactly when the classes of $T^k,\ldots,T^{k+2x-1}$ are independent modulo the image. For $Q\ge25$ we have $T^Q\equiv T^{25}\bmod (T^5-T)^{2x}$ since $2x\le8<25$. Thus only $Q=5,25$ need checking. In both cases, in the same order as above, the five leading determinants of $E$ are $1,2,1,4,4$ modulo 5. Equation (1) does not change them. This completes the proof. $\square$

[The standard-library check](boundary.py) uses [shadow.py](shadow.py) for the original matrices and elimination. It verifies all small cases and the two required determinant sizes and checks the required nonvanishing from the two actual columns at $Q=5,25,125$ and $U=4,8,12,16$. See [the transcript](boundary.txt).
