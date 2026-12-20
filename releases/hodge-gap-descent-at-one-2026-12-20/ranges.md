# Consequences at one and checks of the small primes

We work in the compatible rational polarized realization of [the descent theorem](descent.md). The statements distinguishing **simple** factors use rational coefficients, with ranks and polarizations compatible in the Betti and prime-adic realizations as in [the certificate note](challenge/README.md). We do not infer a projector from a reducible local polynomial. The symbol $d$ counts upper parameters, including repetitions, rather than the dimension of the extreme factor. The ordinary condition $F(p)\in\mathbf Z_p^\times$ and $p\nmid m$ are imposed throughout for the one-step congruences and quotient statements.

## 1. Results obtained by combining the arguments

For the special value $+1$ and every full orbit multiset with $3\le d\le12$, the predicted congruence holds for all allowed ordinary primes, all positive layers and all positive multipliers in this setting. There are 1414 such multisets. The same conclusion holds for all-half even data through $d=24$. More precisely the gap in these ranges is given by

| Parameters | $r$ |
| --- | ---: |
| $d=3$, all four multisets | 2 |
| $d=4$, all fourteen multisets | 3 |
| $5\le d\le12$, apart from all-half even data | 1 |
| $d=6$, all half | 5 |
| $d=8,10,\ldots,24$, all half | 2 |

For every even all-half datum in arbitrary rank $d\ge6$, a nonzero pure factor of rank $2\lfloor(d-2)/4\rfloor$ is proved to cancel. The bound $2s$ holds in all those ranks. This alone does not identify a possibly larger gap if the other block were to split further beyond the range of the certificates.

**Proof.** At $d=3,4$ the pure part has exactly the two extremal Hodge lines, so it is the only possible polarized rational factor containing the endpoints. The descent theorem handles $p\ge d$. There is no allowed prime smaller than 3 for $d=3$ since there is a half parameter. For $d=4$ the remaining cases are in §2 below. The extra [dyadic argument](dyadic.md) also works at 2.

For $5\le d\le12$ the [1392 certificates](challenge/witnesses.tsv) prove that the indicated pure parts outside the four exceptional cases do not have a proper nonzero polarized rational subfactor, even after finite base field extension. The first positive Hodge degree is then 1 by the flag calculation. Apply the all-prime test with empty initial range. For the remaining even all-half cases, use the explicit involution in [the parity note](parity/parity.md). Its two blocks are polarized, and their Hodge degrees and their distinct geometric meanings follow by acting on the actual de Rham basis. The [separate ten certificates](challenge/half.tsv) prove no further rational polarized splitting of either block in the indicated ranks. Their identifications can be checked directly by the reflection on the finite digit matrix as in [the half-factor check](parity/check_half.py). The first positive degree in the extreme block is 5 for $d=6$ and 2 for the listed higher ranks. For $d=6$ apply the large-prime theorem and §2. For $d\ge8$ the short contraction proof in the parity note works for all odd primes. This proves the claims.

In the geometric setting the pairing and absolute values entering the arithmetic certificates follow on the pure part from good reduction and the proper terms in the [comparison](geometry.md). The finite determinant formula in the descent theorem identifies its polynomial after removing the tail and the indicated line. Alternatively use the independent character-sum normalization of the certificate note. The conclusions on simplicity concern the stated compatible rational objects, not unrestricted subspaces after changing coefficients.

## 2. Two small-prime algorithms

For $d=4$ the remaining pairs are $p=2$ with denominator lists $(5),(3,3)$, and $p=3$ with $(5),(8),(10),(4,4),(2,2,4),(2,2,2,2)$. Here one denominator denotes its whole primitive orbit. For $d=6$ all half the remaining primes are 3 and 5. All ten pairs are ordinary. To apply the finite test we use $1\le s\le 2r-2$, giving 48 parameter-layer pairs.

For clarity, to compute $\gamma\bmod p^n$ one may use
$$
             \gamma\equiv F(p^n)/F(p^{n-1})\pmod {p^n}.
$$
This only uses the slope-one digit bound. On $1+pz\mathbf Z_p\langle z\rangle$, the map $h\mapsto Uh/(Uh)(0)$ has unit denominator and contracts differences by at least $p^{-1}$, since all nonconstant rows carry a factor of $p$. Its fixed vector has unit eigenvalue, which equals $\gamma$ by uniqueness in the descent theorem. Successive normalized iterates from 1 differ by multiples of $p^s$ at step $s$ and the value of the next denominator at step $s-1$ differs from the limiting scalar by a multiple of $p^s$. This argument uses no supercongruence input.

**First implementation.** [small.py](small.py) uses rational rising factorials and a monomial digit matrix to precision $n=(2r-2)r+2$. At nodes $0,\ldots,n-1$ it computes the image of each power via $A_{pi+b}/A_i$. Interpolation by finite differences allows $v_p((n-1)!)$ extra digits. The true terms of degree $\ge n$ have coefficients divisible by $p^n$, and reduction modulo the monic node polynomial preserves that divisibility. Thus the leading matrix modulo $p^n$ is correct. The omitted paths through rows of index $\ge n$ are zero modulo $p^n$. The first two sums are also checked by direct summation.

At each layer set $J=rs$, $g=(U^s-\gamma U^{s-1})1$. Its degree is $<J$ modulo $p^J$. By §5 of the descent theorem it suffices to check $A_jg(j)$ at $0\le j<p^J$. We reduce this further to $J$ nodes. Choose $j_i$ for $0\le i<J$ successively to minimize
$$
           v_p(A_j)+\sum_{k<i}v_p(j-j_k)
$$
over that interval. The nodes are distinct. In the Newton basis $\prod_{k<i}(z-j_k)$ the coefficients are integral. If the weighted values vanish at all those nodes modulo $p^J$, induction gives the same for each individual Newton term at every integer in the interval. Indeed, at $j_i$ the later terms vanish and the earlier terms are already certified, while the chosen node minimizes the valuation cost of the current basis element. This proof works with any choices of minimizers.

The search tree branches from the low digits. Among the currently unused children of an occupied prefix only the smallest unused child, with subsequent digits zero, needs to be tried. All differences to previously selected nodes have the same valuations throughout those unused children, and that choice minimizes every residue simultaneously in the threshold-count formula for $v_p(A_j)$. The weighted test uses 600 nodes in total. The [output](small.txt) also records a separate check of the normalized rows of §4 of the descent theorem. For those checks $n=2d+6$, and the possible loss on retained coefficients is bounded by $v_p((d+2(n-1-w))!)$. The tail bound of §4 and the extra interpolation precision suffice for the check modulo $p$ after normalization. Counts of these auxiliary row checks include overlapping test lists.

**Second implementation.** [small_independent.py](small_independent.py) works only with values, at precision $P=(2r-2)r$. The weights at node $i$ are built by a running product of the unit factors of the complete length-$p$ blocks followed by the remaining $b$ factors. In each complete block both the numerator and denominator multiples of $p$ are omitted before multiplying the units. In particular omitting $a+k$ omits its whole fraction. On the consecutive nodes $0,\ldots,P-1$ the Lagrange weights at every nonnegative integer are integers. For $x\ge P$ they are
$$
             (-1)^{P-1-j}\binom{x}{j}\binom{x-j-1}{P-j-1}.
$$
Use these to interpolate the vectors of values in the orbit from 1. This is valid modulo $p^P$ by the degree bound on $U$ outputs and integrality of the displayed weights. For each residue $t$ the first $P$ values of $g(t+pk)$ therefore control all nonnegative $k$. Include only the first digit contribution to $v_p(A_{t+pk})$, namely the number of $a$ with $t>[-a]_p$. The resulting lower bound already suffices in every case. The [second output](small_independent.txt) records 3616 checks. The two implementations certify identical unit roots at their common precision.

## 3. A further sufficient condition for arbitrary rank

Let $a$ be the number of upper parameters that reduce to zero modulo $p$. If $a\ge r$ the sharp bound follows for all $N,s$ without the small-prime tests. Indeed the first $a$ rows of $p^{-i}U_{ij}\bmod p$ agree with the coefficient rows of multiplication by $\phi_0(X)$, as every nonzero digit term contains $X^a$ modulo $p$. Their leading principal blocks are lower triangular with diagonal 1. For $1\le k\le a$ the first principal minor thus realizes the unique minimum row sum $k(k-1)/2$. Together with all subsequent minor bounds this gives the initial slopes $0,\ldots,a-1$ of $U$. The slopes from 1 through $r-1$ must be on $H/A$, so $\ell=\binom r2$ and $K=0$. This general observation is also the low-slope part of the separate argument at two.

For odd $p=d-1$ the [endpoint calculation](challenge/small-extension.md) controls the last defective row directly. It leaves just a first-layer test for possible rank-two factors at that endpoint. For unclassified data with $2<p<d$, the all-prime test of the main argument remains available when the gap is known.

The [short-block criterion](challenge/small-extension.md) §4 strengthens this observation. It is enough that $a\ge K$, with $K$ as in the descent theorem. In particular $a\ge r-1$ suffices. At gap 2 any primitive denominator greater than $p$ already guarantees the condition. At two the dyadic argument covers even the remaining rank-two case. The direct enumeration of possible rank-two subspaces at 2 in [its §7](dyadic.md) is an additional independent check.
