# Paths and depth in the preliminary sieve

We check the two-step paths and use the [logarithmic and moment conditions](../support.md). The validity of those implications requires the specified filtered geometric comparison and a stable polarized summand with both endpoints at the auxiliary prime. Use full primitive upper orbits, lower entries one, the argument $+1$, $d\ge5$ and all denominators prime to five. If changing primes one needs compatibility of the Hodge grades. No separate derivative shortcut is used here.

Write $a=a_5$, $g=\lfloor(d-1)/2\rfloor$ and $b=\min(a,g)$. At each orbit, the map $j\mapsto5j$ gives the bijection from primitive numerators $j<m/5$ to numerators giving the residue zero modulo five. Complementarity pairs zero and one, hence $2a\le d$. If $a\ge2$, then $b\ge2$ since $d\ge5$. The local reduction is ordinary as the positive digits of the transfer are divisible by $5^a$. When $d>2a$ one has $b=a$. When $d=2a$ one has only $b=a-1$. The latter boundary appears, for example, for $k O_6$ with $x=y=z=0$. Here $M_6=6^2 2^2 3=432$, $v_5(M_6^4-1)=3$, and $v_5(M_6^{4k}-1)=3+v_5(k)<k$ for $k\ge4$, excluding those $k$ by the depth obstruction. The strict inequality follows from $5^{k-3}>k$ for $k\ge4$. The mixed cut always needs $a\ge2$. At $C=\varnothing$ it gives no information.

## 1. Edge and bottleneck check

For $u=5,9,\ldots,29$ put $e_u=v_5(u-1)$. The Jordan term satisfies
$$
 J_u(m)-\varphi(m)
    =\sum_{s\mid m}\mu(m/s)s(s^{u-1}-1)\equiv0\bmod5^{1+e_u}
$$
by Euler's theorem for the units modulo $5^{1+e_u}$. It follows that $T_u$ has valuation at least $1+e_u$. For an edge $j\leftrightarrow j+u$ the exact cost including the starting index is
$$
                 j+u-1-e_u+v_5(T_u)\ \ge j+u .
$$
Any cost strictly below $b$ therefore stays in the first $b$ degrees, and the endpoint indicators agree by [the commutator and coefficient formulas](../support.md). The row cost used there comes from the zero-digit logarithmic derivative after factoring out the positive shifts of order $5^a$. The use of a commuting integral compressed projection is legitimate because $b\le g$, its leading scaled square is lower triangular with unit diagonal, and the last discarded row has order at least $b$. No assumption about integrality of the original projection is necessary. If the gap is at least two, $\chi_0=1,\chi_1=0$, so every path from zero to one must have an edge costing at least $b$.

The [independent checker](check_paths.py) reads [the supplied paths](paths.txt) and verifies their edge sets, values, and optimality for the two-step bottleneck. For a threshold $L$ on the loss without $v_5(T_u)$, all possible edges have both endpoints in $[0,L+2]$ since $e_u\le1$. Thus exact finite connectivity suffices. All 19 claimed paths connect at $L$ and fail to connect at $L-1$, both in the supplied convention and if every $e_u$ is replaced by zero. See [the transcript](check_paths.txt).

## 2. What survives the branch reduction

The original path gives $\max(v_5(T_u),v_5(T_v))\ge b-\ell(u,v)$. Taking $u_0$ minimizing the first valuation over $K_j$ therefore yields precisely the claimed row inequalities on its coprime neighbors. The same minimizer need not have been specified for every $j$. Moreover, the matrix alone imposes no minimum-valuation or common-solution condition between its surviving branches. The row scaling unifies the individual congruences within a branch, with exponent
$$
                   (a-1)-(b-\ell)=a-b+\ell-1 .
$$
Thus $5^{\ell-1}$ is correct when $d>2a$, and costs one extra factor of five when $d=2a$. The depth row is $\sum k_m \log(M_m^4)/5=0\bmod5^{a-1}$. It follows from the ordinary depth obstruction since the logarithm is isometric on $1+5\mathbf Z_5$. If the diagonalization is only known modulo $5^{220}$, it suffices to require $a-1\le220$, as is guaranteed by [the elementary range bound](../snf/range.md). A test survivor is only a compatible right hand side for a necessary linear system. In particular survival of $(9,22)$ in a mixed-core screen gives no counterexample to an upper bound on genuine geometric gaps.

One can supplement the original conditions by minimizing $v_5(T_u)-e_u$ instead. The preceding connectivity check with uncorrected losses gives
$$
           v_5(T_v)\ge b-\ell(u_0,v)+e_v\qquad((u_0,v)=1).
$$
Relative to the same choice of index this gains one digit on the row $v=21$. The new minimizer may differ from the old one, so the two screens must be applied with their own existential branch choices. More generally if the low-cost edges are available in a connected subgraph, one can test all partitions with $\chi_0\ne\chi_1$ rather than retain a pair only. This variant motivates the [empty-core calculation](../empty.md).

This note audits the path and depth theory. It does not certify the numerical Smith computations of section 66.
