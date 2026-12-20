# Low prime simplifications in the three-row test

Here $p$ is odd, the upper parameters are a full multiset of primitive rational orbits with denominators prime to $p$, and $F(p)$ is a unit. Assume the two vanishing principal determinants in *A multiplier obstruction for hypergeometric truncations at one*,
$$
          q_{00}q_{11}=q_{01}q_{10},\qquad \det q=0,\qquad
 q_{ij}=[X^i]\,(1-X^{p-1})^{-d/2}
                   \sum_{t\in\mathbf F_p} D(X+t)(X+t)^j\quad(0\le i,j\le2),
$$
where $D(Y)=\prod_{u\in\alpha}\binom{Y+[u-1]_p}{[u-1]_p}$. The determinant assumptions hold in the remaining geometric case $r=2$, $K=1$. Let $m_0=\#\{u\in\alpha:u\equiv0\bmod p\}$. In the geometric application $m_0>0$ is covered by the short-block criterion. Assume henceforth $m_0=0$, equivalently all denominators are $<p$ since a larger denominator $m$ brings $p/m$ in its orbit. Set $b_*=\min_{u\in\alpha}[-u]_p$. The nonzero values $D(t)=A_t\bmod p$ occur precisely for $0\le t\le b_*$.

## 1. When one multiplier suffices

For $p=3,5,7$, the standard tests at $N=1$ through the second layer suffice for all multipliers and all layers. In fact $q_{01}$ is always nonzero.

If $b_*=1$ then $q_{01}=A_1\ne0$. For all half parameters put $h=(p-1)/2$, so
$$
              D(h-Y)=(-1)^{hd}D(Y).
$$
The sign is positive by ordinarity. Thus $q_{01}=(h/2)q_{00}\ne0$ and $q_{10}=0$, since the translate sum for the constant monomial is even in $X$. The translate sum for $Y(Y-h)$ is also even, giving $q_{12}=h q_{11}$. The preliminary determinant now implies $q_{11}=q_{12}=0$. Hence in the all-half case the full conclusion follows under the preliminary assumptions at every odd prime.

At $p=3$ there is only the all-half case. At $p=5$ every other possibility has $b_*=1$. At $p=7$ the orbits with denominator $4,5,6$ all give threshold one. If $b_*>1$ and the data are mixed or contain a denominator three, only denominators two and three occur, with at least one pair of thirds. Then $b_*=2$, and each half and each pair of thirds contributes $-1$ to the ratio $A_2/A_1\bmod7$. Consequently $q_{01}=A_1(1\pm2)\ne0$. The result follows by the three-row test.

Even for $p=7$ the first standard layer alone does not suffice under the two determinant assumptions. Take thirteen halves, five pairs of thirds and three pairs of quarters. Directly from the displayed formula above,
$$
              q=\begin{pmatrix}4&3&3\\0&0&2\\4&3&6\end{pmatrix}.
$$
Indeed $D(Y)=\binom{Y+3}{3}^{13}
(\binom{Y+2}{2}\binom{Y+4}{4})^5
(\binom{Y+1}{1}\binom{Y+5}{5})^3$ and only the translates $t=0,1$ contribute through degree two. Thus $q_{11}=0$ but $q_{12}q_{21}\ne0$. No claim of geometric gap two is made for this example.

## 2. A first-layer classification at five

Suppose $p=5$, $d\ge3$ and the parameters contain $a$ halves and $b>0$ pairs of thirds or quarters combined. The following are equivalent under the preliminary assumptions.

1. The congruence of precision $2s$ holds for $N=1,s=1$.
2. It holds at every $N,s\ge1$.
3. $a\equiv1\bmod5$, $b\equiv4\bmod5$ and $a+b\equiv0\bmod4$.

The third condition alone also forces ordinarity and the two preliminary vanishing determinants. Its smallest possible dimension is $d=24$.

**Proof.** Work in $\mathbf F_5$. Write $x=A_1=3^{a+b}$ and
$$
 D(Y)=(1+Y)^{a+2b}(1+Y/2)^{a+b}(1+Y/3)^b,\qquad
 u=D'(0)=-a+2b,\qquad v=D'(1)/x=2b .
$$
Since $q_{00}=1+x\ne0$ and $q_{01}=x\ne0$, the standard first-layer assertion is equivalent to $q_{11}=q_{10}=0$ by the preliminary determinant.

If $b=1$, then $a\ge1$ and only $t=0,1,2$ contribute through first order. Directly $D'(2)=1$, whence $q_{11}=1+x+xv+2=3(1+x)\ne0$. For $b\ge2$ only $t=0,1$ contribute through first order. Thus
$$
              q_{10}=u+xv,\quad q_{11}=1+x+xv,\quad q_{12}=2x+xv .
$$
If $q_{11}=q_{10}=0$, then $u=1+x$, $v=-(1+x)/x$ and $q_{12}=x-1$. The case $b=2$ is impossible since $v=4$ would give $1+x+xv=1$.

For $b\ge3$ the two translates $0,1$ also suffice through degree two. Let $u_2=[X^2]D(X)$ and $v_2=x^{-1}[X^2]D(1+X)$. Expanding the three factors gives
$$
               2u_2=u^2,\qquad 2v_2=v^2-3(a+b).
$$
Indeed the sums of the squares of the linear factors after normalization at $0,1$ are respectively $0$ and $3(a+b)$. Under $q_{10}=q_{11}=0$ we have $q_{20}=u_2+xv_2$ and $q_{21}=xv_2$. Therefore $\det q=0$ implies $(x-1)x(u_2-v_2)=0$. Ordinarity excludes $x=4$. For $x=2,3$ the values $(a,b)$ modulo five are respectively $(3,3),(3,1)$ by $u=1+x$, $v=-(1+x)/x$. These give $2(u_2-v_2)=1,4$ respectively, impossible. This leaves $x=1$, forcing the stated residues. Conversely those residues imply $x=1$, $q_{00}=2$ and $q_{10}=q_{11}=q_{12}=0$, proving all assertions by the three-row criterion.

Finally $a=1+5i$, $b=4+5j$ with $i,j\ge0$ require $i+j\equiv3\bmod4$. The smallest $a+2b$ is attained at $(i,j)=(3,0)$.

## 3. Finite checks

Run **python -B endpoint_check.py** with Python 3.10 or later. The [script](endpoint_check.py) and [recorded output](endpoint_check.txt) use only the standard library. For five the powers of each polynomial factor at each translate are periodic of period dividing 20 once the exponent reaches 3, in $\mathbf F_5[X]/X^3$. The script includes representatives $0,\ldots,22$ for the halves and $1,\ldots,22$ for the pairs, omitting $d<3$. It also verifies the example at seven.

For [the quotient determinant](quotient.md) the same script tests $p=5,7,11$ and $p+2\le d\le p+4$. It enumerates every complementary threshold multiset, independently evaluates the translated power sums, and checks the normalized row patterns. Separately it enumerates symmetric Hodge index sets with gap two and the possible output indices in the quotient determinant expansion. The sole exceptional pattern requiring a basis correction at $d=p+3$ occurs for 1, 2 and 8 index pairs respectively. These finite checks support the symbolic arguments. They do not assert that every tested Hodge index set is realized by a geometric splitting.
