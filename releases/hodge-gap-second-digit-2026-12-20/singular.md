# Two rows detect four singular families

Use the notation and hypotheses of [the growing-kernel argument](growing.md), except that its invertibility assumption on $K_b$ is replaced by the following choices.

**Theorem.** Let $A=3^u$ with $u\ge2$. Take
$$
 b\in\{A+1,A+2,2A-2,2A-1\},\qquad
 k=\lceil\log_3 b\rceil,\quad P=3^t,\quad t\ge\max(3,2k).
$$
At three, suppose that removal of every pair of residues $(0,1)$ leaves order $h=2P+2b$. Every filtered self-adjoint endomorphism commuting with the actual transfer and integral on the graded pieces is integral on the self-dual lattice. Here the low square has nullity $b$ and its Bockstein has nullity $1,2,2,1$ respectively. The same geometric corollaries as in the growing-kernel argument apply.

## 1. A left kernel from the commutation equation

Write $e=P+b$, $g=e-1$, $n=P-2b$ and $D=2g$. All matrices without an extra subscript for the original order refer to the retained data. Assume there is a denominator. By the central reduction the matrix $Z$ is nonzero and alternating. The low rows $U$ have full row rank, $U_{\rm low}$ denotes their first $g$ columns as a square matrix, and $U_j$ denotes a single column with index $j$. Use $N=C_*U^t ZU$ and $D_1$ from [the second-digit calculation](second.md). Write $\partial$ for the Bockstein from $\ker U_{\rm low}$ to $\operatorname{coker} U_{\rm low}$ on the retained square.

Up to the point just before (10) of the growing-kernel argument, no invertibility of $K_b$ was used. In particular
$$
 N_j=0\quad(0\le j\le n),\qquad
 D_1=\operatorname{diag}(\theta_{i\bmod2})_{i<g},\qquad
 \partial(N_j)=0\quad(j<g).                                            \tag{1}
$$
For a low column, $N_j$ is identified with its low coordinates. Put
$$
 \mathcal W=\ker U_{\rm low}^t,\qquad f(w)=C_*U^t w\quad(w\in\mathcal W).
$$
The vector $f(w)$ is low, and this map identifies $\mathcal W$ with $\ker U_{\rm low}$ by full row rank, isotropy and dimension. For every $j<g$, the covector $\lambda_j=Z U_j$ belongs to $\mathcal W$, since $f(\lambda_j)=N_j$ is low. We claim
$$
                   \lambda_j^t\partial(v)=0\qquad(v\in\ker U_{\rm low}). \tag{2}
$$

Indeed the form $w^t\partial(f(w'))$ on $\mathcal W$ is symmetric. Before deletion this follows from (4) in the second-digit calculation, with $\eta=-1$ and both vectors low. To check the same statement after $s>0$ deletions, lift $w,w'$ to covectors $w_d,w'_d$ for the original order whose last $g$ entries are $w,w'$ and which annihilate the first $s$ columns. The initial triangle and the central shift show that these lifts exist uniquely and kill all original low columns. Their corresponding low polynomials are $\chi z^s f(w),\chi z^s f(w')$ with $\chi=(-1)^s$, by reversal and vanishing of their initial $s$ coefficients. Formula (7) in the second-digit calculation now gives
$$
              w_d^t\partial_d(f_d(w'_d))=\chi\, w^t\partial(f(w')) .
$$
The error in that formula uses only original low columns since $\deg(z^{s-1} f(w'))\le s+g-2$. This proves symmetry. Taking $w'=\lambda_j$ in (1) and using symmetry gives (2).

## 2. Two rows where the covectors vanish

For $m=1,2$ choose
$$
                  l_m=mP/3-2,\qquad i_m=b+l_m.
$$
Here $P\ge9b$, so $b\le l_m$ and $i_m\le n$. In particular $N_{i_m}=0$. The positive integer $y=g-i_m=(3-m)P/3+1$ satisfies
$$
                    3\nmid y,\qquad v_3(y+a)<a\quad(a\ge1).             \tag{3}
$$
If $a+1<P/3$, use $v_3(y+a)=v_3(a+1)<a$. Otherwise $a\ge8$ and $y+a\le3(a+1)<3^a$.

In fact $Z_{i,i_m}=0$ for **every** $0\le i<g$. Apply the two linear sums and the vanished quadratic term in (3) of [the single-entry argument](single-entry.md). In the second sum every strict upper multiplier in column $i_m$ has valuation at least its distance to the diagonal since $N_{i_m}=0$. Thus (7) of that argument and (3) above kill the off-diagonal terms. In the first sum all correction entries in column $i_m$ are integral by the same estimate. All strict upper multipliers in any column $i$ are divisible by three, since (1) kills the first superdiagonal, larger distances already give this divisibility, and the exterior rows satisfy it by the central reduction. The two remaining diagonal terms cancel modulo three. Indeed the unshifted logarithmic coefficient vanishes unless $D-i-i_m$ is even, in which case the two diagonal residues are equal by (1). Thus
$$
                  (\lambda_j)_{i_1}=(\lambda_j)_{i_2}=0\qquad(j<g).     \tag{4}
$$

## 3. Interpolation coordinates for the dual test

Every retained complementary pair of half residues has the same parameter polynomial as two halves modulo nine. In particular the calculation in [the interpolation note](bockstein.md) applies. Write $h_j$ for the interpolation kernel vectors of that note, and $H_a=\sum_{j<b}a_j h_j$ for $a\in\mathbf F_3^b$. By its §§1–2, all covectors in (2), meaning all elements of $\mathcal W$ annihilating $\operatorname{im}\partial$, are obtained by pairing $H_a$ with the interpolation output, with $a\in\ker K_b$. Indeed the pairing between the cokernel of the symmetric interpolation matrix and its kernel is perfect, and its paired Bockstein is $K_b$. The transformation on the input kernel is invertible. On the output side the common unit of (2) in the interpolation note reduces to the scalar $(-1)^e$. Ignoring this global unit, a test on the output polynomial $v$ uses the vector with entries
$$
                 (-1)^k[y^k]\frac{v(y-1)}{(y-1)^e},\qquad 0\le k<e,
$$
since the polynomial $L$ of that note reduces to $z^e$.

Take $v(X)=X^{b+l}$ with $b\le l<P-1$. The entries just displayed are $(-1)^{l-P}\binom{l-P}k$. Since $(1+y)^{l-P}=(1+y)^l/(1+y^P)$, the value on $h_j$ after removal of the row scalar $(-1)^{l-P}$ is
$$
       -\binom lj+\sum_{\substack{k<P\\ k-j\ {\rm odd}}}\binom kj\binom lk
       =\binom lj\left(-1+2^{l-j-1}\right)
       =[l+j\ {\rm even}]\binom lj\quad\text{in }\mathbf F_3 .
$$
Here $l>j$ and the middle equality sums all odd coefficients in the binomial expansion of degree $l-j$. For $l=l_m$ the binomial is $(-1)^j(j+1)$ since $j<b<P/3$. Thus (4) tests the vector $a$ against the two functionals
$$
                \sum_{\substack{j<b\\ j\ {\rm odd}}}(-1)^j(j+1)a_j,
       \qquad   \sum_{\substack{j<b\\ j\ {\rm even}}}(-1)^j(j+1)a_j .    \tag{5}
$$

## 4. The two functionals separate the radical

Put $B=A/3$. Use the matrices $C_{2B}(i,j)=[i+j\ {\rm even}]\binom{i+j}i$ for $i,j<2B$ and $K_3$ of [the nullity calculation](nullity.md). Let $v$ of length $2B$ have entries one at odd indices $1,3,\ldots,B$ and zero elsewhere. We have
$$
                C_{2B}v=2e_{2B-1},\qquad K_{2A}=C_{2B}\otimes K_3.     \tag{6}
$$
For the first identity only odd rows occur. At $i<B$ odd, the terms with odd $j<B$ sum to $-2^{B-2-i}=-1$ since $\binom{i+j}i=(-1)^j\binom{B-1-i}j$ in the field. The $j=B$ term adds one. At $i=B+i'$ with $i'$ even and $i'<B-1$, the corresponding sum for $j<B$ is $-2^{B-2-i'}=1$, and $j=B$ adds two. This uses $(1+X)^B=1+X^B$. At $i'=B-1$ only the last contribution survives. The second identity in (6) is the last-digit formula (4) of the interpolation note.

With $e_0,e_1,e_2$ now the three coordinate vectors, take
$$
             x=v\otimes e_0,\qquad y=v\otimes e_1,\qquad
             z=v\otimes(e_0+e_2).
$$
The following vectors are supported within the first $b$ coordinates. Equation (6) shows that their images under $K_{2A}$ are supported outside these coordinates, since $K_3 e_0=2e_0+e_2$, $K_3 e_1=2e_1$ and $K_3(e_0+e_2)=e_2$.

| $b$ | Basis of $\ker K_b$ after truncation |
|---|---|
| $A+1$ | $x$ |
| $A+2$ | $x,y$ |
| $2A-2$ | $z,y$ |
| $2A-1$ | $z$ |

These are bases by independence and the nullities in (1) of the nullity calculation, since $A\ge9$. The odd functional of (5) takes the same nonzero value $-(B+1)/2$ on $x$ and $z$, and kills $y$. Indeed the additional indices of $z$ are $2$ modulo three. The even functional kills $x,z$ and gives $2(B+1)/2$ on $y$, also nonzero. This proves the required separation.

Consequently (2) and (4) give $\lambda_j=0$ for every $j<g$, hence $N_j=0$ there as well. This is exactly (10) of the growing-kernel argument. Its §3 applies without further use of the invertibility of $K_b$, giving $Z=0$ and the contradiction.

Run `python -B detect.py` with Python 3.9 or later. The [check](detect.py) constructs $K_b$ from its binomials, verifies the proposed bases, and directly contracts the interpolation columns against the two chosen outputs at $A=9,27,81$ with $t=2k$. The [table](detect.txt) lists all twelve evaluations after removing the row scalars. These checks are independent of the proof of the preconditions on the transfer.
