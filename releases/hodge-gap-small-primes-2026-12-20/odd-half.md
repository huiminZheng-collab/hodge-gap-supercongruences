# Nonordinary auxiliary primes for odd all-half data

**Proposition.** Assume the rational compatible polarized setting over $\mathbf Q$ at $+1$, with the geometric input from *Geometric descent for hypergeometric truncations at one*. For odd $d\ge5$ take all $d$ upper parameters equal to $1/2$. The extreme factor has Hodge gap $r=1$ whenever
$$
       3\nmid d,\qquad\text{or}\qquad 31\nmid d\ \text{ and }\ d\not\equiv3\bmod30 .
$$
In particular this covers **all nine orders $13,15,\ldots,29$**. The assertion concerns the gap over rational coefficients. It does not imply simplicity or exclude a further splitting after changing coefficients.

The only compatibility needed is that the factor containing the top line has an actual weakly admissible realization in the pure part at the indicated auxiliary prime, with the given Hodge degrees, and that the full pure part is weakly admissible. The auxiliary prime is deliberately nonordinary. No quotient with a nonunit denominator is used there.

## 1. A slope obstruction

Use odd $d$, $w=d-1$. Write $A_n$ for the series coefficients and $F(N)=\sum_{n<N}A_n$. Let $p$ be an allowed auxiliary prime, $U$ the digit transfer, and
$$
      q_{ij}=p^{-i}[z^i]U(z^j)\bmod p .
$$
A sufficient condition for $r=1$ is
$$
              q_{00}=0,\qquad q_{01}q_{10}\ne0 .                         \tag{1}
$$

Indeed write $\mathscr A(T)=\det(1-TU)$. The coefficient of $T$ vanishes modulo $p$, and that of $T^2$ divided by $p$ reduces to $-q_{01}q_{10}$, since only the principal minor on $0,1$ contributes. Higher coefficients of degree $j$ have valuation at least $\binom j2$. Hence the first two Newton slopes are both $1/2$ and there are no more slopes equal to $1/2$. For odd $d$ the geometric transfer identity is
$$
      \mathscr A(T)=\det(1-TB\mid V)\prod_{j\ge d}(1-p^jT),
      \qquad B=p^w\Phi^{-1},
$$
where $V$ is the full pure part. Its pairing identifies the characteristic polynomials of $B$ and $\Phi$. The two slopes $1/2$ therefore occur on $V$ for $\Phi$.

Let $A\subset V$ be the actual extreme factor. By symmetry $A$ contains the unique bottom Hodge degree as well as the top. The quotient with its induced filtration is weakly admissible and has Hodge degrees at least one. All its Newton slopes are therefore at least one. Thus both slopes $1/2$ occur on $A$. At abscissa two the Newton polygon lies on or above the Hodge polygon, giving $1\ge 0+r$. This proves (1) as a sufficient condition.

For an equivalent numerical check under $q_{00}=0$, use $\mathcal L_N U=\mathcal L_{pN}$ and $U1(z)\equiv F(p)+p q_{10}z\bmod p^2$. Then
$$
 \frac{F(p^2)}p\equiv q_{01}q_{10}\pmod p,\qquad
 \frac{(F(2p)-F(p))/A_1-F(p)}p\equiv q_{10}\pmod p
$$
where the second equality assumes $A_1$ is a unit. The first uses $F(p)^2\equiv0\bmod p^2$ and the second uses $(U1)(1)=(F(2p)-F(p))/A_1$.

## 2. Two short sums

Now $A_n=(4^{-n}\binom{2n}{n})^d$. Suppose $p\equiv3\bmod4$, put $h=(p-1)/2$, and set $H_b=\sum_{j=1}^b1/j$ in $\mathbf F_p$. For the residue $a=d\bmod(p-1)$, $1\le a\le p-2$, define
$$
 M_a=\sum_{b=0}^h b(-1)^b\binom hb^a,\qquad
 S_a=-2\sum_{b=0}^h(-1)^b\binom hb^a H_b .
$$
Then
$$
               q_{00}=0,\qquad q_{01}=M_a,\qquad q_{10}=dS_a .          \tag{2}
$$

In fact by the translation formula the rows zero and one on a polynomial $f$ are the corresponding coefficients in
$$
             \sum_{b=0}^{p-1}D(X+b)^d f(X+b),\qquad
             D(Y)=\binom{Y+h}h .
$$
The common prefactor $(1-X^{p-1})^{-d/2}$ is one modulo $X^2$ even at three. For $b>h$, $D(b)=0$, so the actual power $d\ge5$ annihilates these translates through the first derivative. Only now reduce the exponent on nonzero field elements modulo $p-1$. In particular a residue $a=1$ never reintroduces a derivative at a root. For $b\le h$,
$$
 D(b)=(-1)^b\binom hb,\qquad
 D'(b)/D(b)=H_{b+h}-H_b=H_{h-b}-H_b .
$$
Since $h$ and $d$ are odd, the weights at $b$ and $h-b$ are opposite. This proves (2). The derivative retains the factor $d$ modulo $p$ independently of the residue $a$.

At $p=3$ one has $M_1=S_1=-1$, sufficient for all odd $d\ge5$ with $3\nmid d$. At $p=31$ the complete list is
$$
\begin{array}{c|rrrrrrrrrrrrrrr}
 a&1&3&5&7&9&11&13&15&17&19&21&23&25&27&29\\\hline
 M_a&0&12&17&15&27&0&18&22&28&16&25&28&27&21&3\\
 S_a&27&0&28&19&2&3&12&21&7&29&12&27&23&13&14
\end{array}
$$
Thus $M_aS_a$ vanishes only at $a=1,3,11$. The classes $1,11$ already have $3\nmid d$. This proves the proposition.

## 3. Reproduction

Run **python -B odd_half.py** from this directory using Python 3.10 or later. The [script](odd_half.py) checks the harmonic sums against translated polynomial derivatives. It also evaluates the truncations modulo $p^2$ using exact central binomial coefficients, without the digit matrix. It checks two actual exponents in each residue class and each of the nine stated orders. The [output](odd_half.txt) gives respectively
$$
       F(31^2)/31\bmod31=18,\ 17,\ 15,\ 12,\ 7,\ 28,\ 25,\ 24,\ 9
$$
for $d=13,15,\ldots,29$. The infinite families follow from (2) and the finite table.
