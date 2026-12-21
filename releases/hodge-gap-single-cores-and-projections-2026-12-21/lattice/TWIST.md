# Nonlinear constraints on the finite slope quotient

Assume the comparison, filtration, actual stable polarized extreme summand and opposite flag in the [local hypotheses](../../hodge-gap-deletions-at-five-2026-12-21/framework.md) at the indicated odd prime. Take argument $+1$, complete primitive upper orbits and lower parameters one. Write $d\ge5$ for the number of upper entries and $G=\lfloor(d-1)/2\rfloor$. Use the digit formula and the bounded polynomial reduction maps of [descent, §2](../../hodge-gap-descent-at-one-2026-12-20/descent.md). No ordinarity is required for the exclusion below.

**Result.** At an invertible normalized leading square of size $2\le k\le G$, *all* flag-preserving commuting projectors on the compressed quotient are controlled by a single graph. The graph comes from a unipotent column operation independent of the labels. Its entries at any precision satisfy weighted finite-difference bounds in the multiplicities. This gives a test at higher orders, including cases where the first effective edge is quadratic. The full self-dual pure lattice need not be this quotient. Its integrality outside this quotient has not been established by this argument.

## 1. Compressing the genuine digit series to arbitrary precision

Let $\mathcal T=\mathbf Q_p\langle T\rangle$. Use
$$
  U f(T)=\sum_{b=0}^{p-1}\phi_b(pT) f(pT+b),\qquad
  R=\operatorname{diag}(1,p,\ldots,p^{k-1}).
$$
Split the coefficient matrix of $U$ after the first $k$ rows and columns. Assume $A=R^{-1}U_{11}$ is invertible over $\mathbf Z_p$. All rows $i$ of $U$ are divisible by $p^i$, starting with row zero. The fixed point
$$
 H=A^{-1}\{R^{-1}U_{12}+R^{-1}H(U_{22}-U_{21}H)\},
 \qquad D=A+R^{-1}HU_{21},\qquad S=RD
$$
exists and is unique on the unit ball of bounded maps from the Tate tail to the initial coordinates. Indeed both bottom blocks have valuation at least $k$, so the contraction gains a digit. Thus $D\equiv A\bmod p$ and $\pi=(I,H)$ satisfies $\pi U=S\pi$. The kernel contracts with order $k$ per step by the formula for its tail. Conversely if $U^n f$ has order at least $kn+O(1)$ then $\pi f=S^{-n}\pi U^n f=0$ by $\|S^{-1}\|\le p^{k-1}$.

This is the exact quotient, even beyond the precision of a direct $B-U$ comparison. Indeed write $\mathcal D$ for the difference operator in the descent argument, with $U\mathcal D=p^d\mathcal D V$ for integral $V$. Then
$$
 \pi\mathcal D=S^{-n}p^{dn}\pi\mathcal D V^n\longrightarrow0 .
$$
On polynomials of degree $<d-1$, $B=\Pi U$ and $U-B=\mathcal D\Delta U$. Hence $\pi B=S\pi$ there. Also $\Pi U\mathcal D=0$, whence $B^n f=(\Pi U)U^{n-1}f$ on this polynomial space by induction and the same digit identity. Here $\Pi U$ is bounded, as proved in the descent note. Thus the kernel on this space is exactly the set for which $B^n f$ has order at least $kn+O(1)$. The geometric projection preserves this kernel on the pure part by commutation. Since the first $k$ monomials belong to the pure part and map to the standard basis, the induced projection $E$ is upper triangular with the original first $k$ diagonal labels $\chi_i$.

**Finite precision.** To compute $D\bmod p^N$ for $N\ge1$, put $n=k+N-1$. Use only the leading $n$ rows and columns, taking row $i$ modulo $p^{N+\min(i,k-1)}$. Discarded output rows cost at least $n$ and the contraction loses at most $k-1$ there. In every iteration a retained column needs discarded columns of $H$ only multiplied by discarded output rows. Hence the prescription is exact by induction. Equivalently, one can iterate
$$
 H\longmapsto (A+R^{-1}HU_{21})^{-1}(R^{-1}U_{12}+R^{-1}HU_{22}).
$$
This second formula also gains a digit and has the same fixed point. Starting at $H=0$, its $N$-th iterate is given by the first $k$ rows of $U^N$, left-multiplied by the inverse of their first $k$ columns. The formula is unchanged by an initial invertible row operation. Either iteration on the truncated square supplies the answer in $N$ steps.

## 2. One triangular basis for all labels

For any upper triangular $P$ put $\theta(P)=R^{-1}PR$. On its strict upper part $\theta$ gains a digit. The relation on a projector is
$$
                  DE=\theta(E)D.                                      \tag{1}
$$
Even if initially rational, $E$ is integral because $D$ is a unit matrix and the diagonal is integral. Otherwise the minimal rescaling to clear denominators makes the right side zero on reduction and leaves the left side nonzero.

Choose a row order $\sigma$ so the submatrices of $D$ on columns $0,\ldots,j$ and rows $\sigma(0),\ldots,\sigma(j)$ all have unit determinant. Ordinary pivoting modulo $p$ suffices. For any $Y\equiv D\bmod p$ there is a unique upper unitriangular $W(Y)$ such that
$$
                 (Y W(Y))_{\sigma(i),j}=0\qquad(i<j).
$$
Indeed each column solves a unit linear system on the earlier rows and columns. This map preserves congruences. Define
$$
            P=W(\theta(P^{-1})D),\qquad F=\theta(P^{-1})DP .            \tag{2}
$$
This is a contraction on integral upper unitriangular matrices because the diagonal of a difference is zero. It gives $F_{\sigma(i),j}=0$ for $i<j$ with unit pivots.

**Lemma.** For any $N\ge1$ and any prescribed diagonal $\Xi$, the integral upper triangular solutions of (1) modulo $p^N$ are precisely
$$
               E=P\Xi P^{-1},\qquad
               (\chi_i-\chi_j)F_{ij}=0\pmod {p^N}\quad\text{for all }i,j . \tag{3}
$$
The same statement holds over $\mathbf Z_p$. Here (1) is the *normalized* equation. The unnormalized equation modulo $p^N$ alone may give fewer constraints.

To prove this, put $E'=P^{-1}EP$. Then $FE'=\theta(E')F$. Suppose the strict upper part is divisible by $p^s$, starting with $s=0$. In column $j$, on rows $\sigma(i)$ with $i<j$, the diagonal term on the right vanishes and all other terms cost at least $s+1$. On the left the unit submatrix in the previous columns multiplies the first $j$ entries of the same column of $E'$. Thus these entries gain a digit until $s=N$. This proves (3), including the converse by direct substitution. For binary labels idempotence is automatic in this representation.

Connect $i$ to $j$ when either $F_{ij}$ or $F_{ji}$ fails to vanish at the required precision. Therefore $0$ connected to $1$ excludes an actual gap $r\ge2$. For the exact graph nonzero means nonzero in $\mathbf Z_p$. The construction does not enumerate label words. It also applies to integral triangular endomorphisms with arbitrary prescribed diagonal.

## 3. Propagation of finite differences

The parameter cells of interest are affine lattices $C+G_0 z$, $z\in\mathbf Z_p^s$, of free orbit multiplicities. Each unit constant phase modulo $p$ is fixed separately, for instance by specifying the multiplicities modulo $p-1$. The $p$-adic variable then controls only the principal unit part of a constant. Fix a precision $N$. Omit digits whose total valuation in the Tate algebra is at least $N+k-1$ throughout the actual integer branch. For a free orbit causing a zero factor at a digit, split its multiplicity into fixed small values and a large range where the digit is omitted. On every remaining digit all *free* orbit weights are units at zero. Fixed orbit factors may be nonunits.

For direction $j$ let $t_j=\min_m v_p((G_0)_{mj})$ and assume
$$
       h_j=t_j-\lfloor\log_p(k-1)\rfloor\ \ge1 .
$$
Constant directions may be dropped. For every matrix entry of $D,P,F$ in (2) and for the candidate $P\Xi P^{-1}$ for fixed $\Xi$,
$$
      v_p(\Delta^\nu f(0))\ \ge\ \min(N,\sum_j h_j\nu_j).                \tag{4}
$$
Assume just one unit leading square at the cell origin. Its reduction is constant by the same argument, so every pivot is valid throughout the cell. Formula (4) refers to the digit model with the indicated omissions and applies modulo $p^N$ to actual points. It does not require the omitted terms to interpolate at noninteger parameters.

Indeed for the product
$$
    L_j(T)=\prod_m (\omega_{m,b}^{-1}\phi_{m,b}(pT))^{(G_0)_{mj}}-1
$$
where $\omega_{m,b}$ is the Teichmüller lift of the constant residue, the constant has order at least $t_j+1$. The coefficient at $T^u$ for $u>0$ has order at least $t_j+u-\lfloor\log_p u\rfloor$. For one factor divide first by its full constant and use $v_p\binom{x}{v}\ge v_p(x)-v_p(v)$ for $1\le v\le u$. In a product all the remaining unscaled factors are integral. The bound implies $h_j+\min(u,k-1)$ by monotonicity of $u-\lfloor\log_p u\rfloor$. A difference $\Delta^\nu$ of the weight at the origin multiplies it by $\prod_j L_j(T)^{\nu_j}$. Since $\sum_i\min(u_i,k-1)\ge\min(\sum_i u_i,k-1)$, the row of $U$ *after* division by $p^{\min(i,k-1)}$ satisfies (4).

Functions satisfying (4) on the cell form a ring modulo $p^N$. One proof expands in the multivariate binomial basis. A product of two basis polynomials has integral binomial coefficients, with each resulting index bounded coordinatewise by the sum of the two initial indices. The expansions are finite modulo $p^N$. Equivalently use the finite-difference product rule at each point. Units modulo $p$ have constant reduction and their inverses follow by a finite geometric series. Thus matrices with unit determinant admit inverses over this ring. The iteration for $H$ only needs the row divisions already allowed and integral factors $p^{k-1-i}$, and (2) only uses such ring operations and unit pivots. This proves (4). In particular if $N\le2\min_j h_j$ all entries are affine modulo $p^N$ and the affine selection method applies independently of the label count. At higher precision one keeps the terms of weighted degree $<N$. For an entire cell, the sharp common number of digits of $f$ is the minimum valuation of its nonconstant differences capped at $N$, by binomial inversion in both directions. This last sharpness need not survive further restrictions on the points.

## 4. A quadratic edge at thirteen

Take $p=13$, $k=3$, $t\ge1$ an integer, $e=v_{13}(t)$. For all $2\le m\le12$ allow arbitrary nonnegative orbit counts with
$$
 c_m\equiv156\,t\, a_m\pmod{12\cdot13^{e+4}},\qquad
 a_3=1,\quad a_5=2,\quad a_7=167,\quad a_{11}=112,
 \qquad a_m=0\ \text{otherwise}.                                    \tag{5}
$$
There are no further orbits. Under the stated comparison and actual extreme summand at thirteen the first positive grade is $r=1$. This uses no other auxiliary prime.

Indeed $c_{11}\ge156\cdot13^e$ since its valuation is $e+1$ and it is divisible by 12. The digit ratio for $O_{11}$ has a zero numerator modulo 13 at every $b\ge2$ since $2/11=-1\bmod13$. Thus these shifts are negligible at the precision $N=e+4$ including the two extra digits used in row divisions. For $b=0,1$ the weights of every denominator considered are units at zero. By §3 a change of the multiplicities from $156t\,a_m$ to (5) does not alter $F\bmod 13^{e+4}$, since the constant phases are fixed and $k-1<13$.

Keep just shifts zero and one with exponents $156t\,a_m$ and extend this model to $t\in\mathbf Z_{13}$. At $t=0$ its action is $f(13T)+f(13T+1)$, preserving the initial flag. Thus $D$ is upper triangular with diagonal 2 there and $\sigma$ can be taken to be the identity everywhere. The lower entries of $F$ at zero vanish. This model has (4) at every precision with $h=1$. Write $f(t)=(F_{10},F_{20},F_{21})$ in that order. The required constant-size computation is
$$
\begin{array}{c|rrr}
 t &F_{10}&F_{20}&F_{21}\\\hline
 1&19773&2028&9295\\
 2&17576&5915&25181\\
 3&21970&11661&19097
\end{array}\qquad\bmod13^4 .
$$
These values give $\Delta f(0)=(19773,2028,9295)$, $\Delta^2 f(0)=(6591,1859,6591)$, $\Delta^3 f(0)=0$ modulo $13^4$. Therefore
$$
          f(t)\equiv13^2(0,-t^2,3t)\pmod{13^3}.
$$
For a unit $t$ the two edges $0$–$2$ and $2$–$1$ give the contradiction. At this precision the $0$–$2$ entry has zero ordinary linear term.

If $e\ge1$ then $v_{13}\binom{t}{j}\ge e-v_{13}(j)$. All terms of orders $j\ge4$ have valuation at least $e+4$ by $j-v_{13}(j)\ge4$, and the third difference has the extra digit in the table. Hence
$$
        F_{10}(t)\equiv13^3\big(9t+3\binom t2\big)
                  \equiv 13^3 t\pmod{13^{e+4}},
$$
using $9-3/2\equiv1\bmod13$. This connects $0$ and $1$ directly.

**Why keep the tail?** At $t=6$ the lower triple modulo $13^3$ is $(0,507,845)$. Using just $A$ in place of $D$ would give $(0,0,845)$, leaving $0$ separated on this quotient test. The tail is needed even at this low dimension.

**Reproduction.** Run `python -B nonlinear.py` and `python -B check_thirteen.py` from this directory. The first uses [twist.py](twist.py) with direct Pochhammer ratios, Lagrange interpolation, the first contraction and twisted pivoting. It compares larger squares and samples changes in all eleven multiplicities. The second is a [standalone certificate](check_thirteen.py) using factorial ratios for prime orbit denominators, falling-factorial interpolation, the top rows of the fourth matrix power and explicit triangular witnesses. For $N=4$ the leading six rows and columns suffice. Interpolating at $0,\ldots,5$ modulo $13^6$ uses only unit denominators and higher powers have valuation at least six. The general routine uses more nodes $L$ if needed, requiring $L-v_p((L-1)!)\ge k+N-1$ (or the enlarged size). Its outputs at the model values are checked against the table. No construction of a geometric summand is inferred.
