# The first kernel for every retained order at three

The short-interval proof uses an explicit first kernel. The following gives a rank calculation outside its range as well, including odd order. It concerns the first digit only.

Put $h=2e+\epsilon$ with $\epsilon=0,1$, $g=e+\epsilon-1$. Use the low square on the retained list at $p=3$, after deleting all pairs with residues $0,1$. For $h\ge3$ all its upper residues are $2$. The nullity of the original low square equals that of the retained square by the initial invertible triangle of center.md in the earlier projection notes.

**Proposition.** For $h\ge3$ the nullity equals $\nu_\epsilon(e)$, the nullity over $\mathbf F_3$ of the Hankel matrix
$$
       H_e(i,j)=[i+j+1+\epsilon\text{ is a power of three}],
                            \qquad 0\le i,j<e.
$$
Include $1$ as a power. Set $\nu_\epsilon(0)=0$. For $e>0$ take $Q$ the largest power of three at most $2e+\epsilon-1$, and $L=Q-\epsilon$. Then
$$
       \nu_\epsilon(e)=
       \begin{cases}
          e-L,& e\ge L,\\
          \nu_\epsilon(L-e),&e<L .
       \end{cases}                                                     \tag{1}
$$
In particular, whenever this gives zero, integral projection holds for the actual transfer. Indeed the low columns span the full low output space, and all sums of two low indices are below the pairing degree. Thus the central vanishing condition of center.md (1) forces $Z=0$ for a putative denominator. This argument applies to the filtered self-adjoint commutant with integral graded action.

## 1. Translation and truncation

Work in characteristic three. For a low input $f$ of degree $<g$ set
$$
               R(X)=X^h f(X-1),\qquad Y=X^3-X .
$$
By the digit formula in the [introduction](README.md), vanishing of the low output is equivalent to vanishing modulo $X^g$ of the sum of the three translates of $R$. The prefactor is a unit and the digit numerator is $(X+1)^h$. Write $R=C(Y)+XD(Y)+X^2 B(Y)$ uniquely by monic division. The translation sum is $-B(Y)$. Since $\deg R\le3e+2\epsilon-2$, one has $\deg B<g$, so this sum vanishes to order at least $g$ only if $B=0$.

The remaining conditions are precisely $\deg C<e+\epsilon$, $\deg D<e$ and $X^h\mid C(Y)+XD(Y)$. Indeed these degree bounds also imply $\deg R\le h+g-1$. In formal series,
$$
              X=-J(Y),\qquad J(Y)=\sum_{r\ge0}Y^{3^r},
$$
by telescoping, and $Y$ has order one. Therefore $C-JD$ must be divisible by $Y^h$. The first $e+\epsilon$ coefficients determine $C$. The next $e$ give the matrix in the proposition on the reversed coefficients of $D$. All steps are reversible.

## 2. Recursion

If $e\ge L$ then the active square has size $L$ with a full antidiagonal of ones and zeros beyond. The remaining rows and columns are zero. This includes $L=0$. Otherwise $0<d=L-e<e$ and $Q\ge3$. The entries for the highest power $Q$ occupy just the antidiagonal of the final principal block on $[d,e)$. All other entries have index sum at most $M=Q/3-1-\epsilon$.

This final block is invertible. To eliminate the entries below the leading square of size $d$, solve the lower block equations with an arbitrary vector on the first $d$ coordinates. The contribution from that vector is supported on rows at most $M$. The solution in the final block is therefore supported on indices at least $L-1-M$, by antidiagonal reversal. In fact reversal followed by negation alone solves those equations, since $L-1-M>M$, and all entries for smaller powers kill that solution. It makes no contribution to the first $d$ rows either. The remaining equations are thus exactly $H_d$, proving (1).

## 3. Reflected orders

Fix $P=3^t$, $t\ge1$, $1\le b\le (P+\epsilon)/2$, and $n=P+\epsilon-2b$. In the following two orders the first kernel has dimension $b$ and is given by
$$
 \begin{array}{c|c}
        h&\ker U_{\rm low}\\ \hline
  2P-\epsilon+2b & (z+1)^n\,\mathbf F_3[z^3-z]_{<b}\\
  4P+\epsilon-2b & ((z+1)^2-1)^n\,\mathbf F_3[z^3-z]_{<b}.
 \end{array}
$$
The assertion concerns retained inputs. In the first row $Q=P$ and $e=P-\epsilon+b$. In the second row, if $h>3P$ then $Q=3P$ and $L-e=P-\epsilon+b$, so (1) gives the same answer. When $h=3P$ the two rows coincide and $n=0$. The leading degrees are respectively $n+3j$ and $2n+3j$ for $0\le j<b$, all below the corresponding $g$. The input $R$ from §1 becomes $X^{3P}Y^j$ and $X^{3P}Y^{n+j}$ respectively. Both translation sums vanish because the three translates of $X^{3P}$ add to zero. Dimension now proves the formulas.

The equal nullities alone give no identification of the two filtrations or the actual second digits. For example at $P=27$, $b=13$, $\epsilon=0$, the orders $80,82$ have first missing degrees $1,2$ respectively. The main short-interval argument applies to the former. The recursion is checked against a [direct calculation](check_hankel.py) in the [table](check_hankel.txt).
