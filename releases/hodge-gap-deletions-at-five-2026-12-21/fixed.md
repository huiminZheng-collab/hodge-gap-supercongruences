# Combining mixed moduli with digit reduction for a fixed core

Fix $C$ and a finite set of odd primes containing five, all prime to 12 and to every denominator in $C$. Use [compatible comparisons](framework.md) there and choose positive integers $K_p\ge2$, $h_p\ge1$. The following procedure either excludes $r\ge2$ for every triple $x,y,z$ or gives a finite union of congruence classes with coordinate cutoffs passing these tests, together with a finite list of exceptions. An individual surviving class is a condition on necessary tests only.

At each $p$ test every leading size $2\le k\le\min(K_p,G)$ with invertible normalized reduction. Use the normalized commutation equation through $h_p$ digits whenever the precision is available. At five additionally impose all the crossing congruences from [the odd-step proof](snf/ODD-STEPS.md) for indices below $b=\min(a,G)$ and the logarithmic row at $a\ge2$. In the logarithmic row use $a-1$ digits. Here $a=a_5(C)$ is independent of the triple.

## 1. Finite actual matrices

Write $h=h_p$, $L=k+h-1$. If $G\ge L$, form the first $L$ rows and columns of the actual transfer $U$ modulo $p^L$, discarding all other rows. Its quotient of size $k$ computes $D=R^{-1}S$ modulo $p^h$. Indeed, first keep all original columns, set rows from $L$ onwards to zero, and change the other rows by $O(p^L)$ from $B$ to $U$. By [the comparison, (3)](empty.md), with $s=h$, the normalized quotient changes by $O(p^h)$. The first $L$ coordinate subspace of the modified matrix is invariant, so restriction of the fixed point equation for $H$ gives the quotient by the $L$-square alone. In particular the necessary tail correction for $(k,h)=(5,2)$ comes from row five with indices starting at zero.

All the individual weights $\phi_{m,b}(pT)$ to this precision are computable from their rational samples at $T=0,\ldots,2L-1$. The power series tail at degree $2L$ is in $p^{2L}$ on integral inputs, and the Lagrange denominator loss is at most $v_p((2L-1)!)<L$ for odd $p$. The samples have their actual orbit meaning. No discrete choice of an interpolant to arbitrary local solutions is being made.

## 2. One set of labels and one set of exponents

For candidate labels $\chi_0=1,\chi_1=0,\ldots$ initialize $\Xi=\operatorname{diag}(\chi_i)$. Modulo $p$ the projection must equal $D^{-1}\Xi D$. At every stage reject a wrong diagonal or a nonzero entry below it. Given a strictly upper approximation $W$ to $E-\Xi$ modulo $p^j$, the next digit of $E$ is forced by
$$
                  E\equiv D^{-1}(\Xi+R^{-1} W R)D\pmod {p^{j+1}} .
$$
Conjugation by $R$ on the strictly upper part gains a digit. One may also check the idempotent equation and equality on the shared initial flag in overlapping sizes. Use the same labels at every comparison. Matrix entries are compared across sizes at a given prime, not across primes.

At five for each odd $u\ge3$ with a crossing in the first $b$ labels retain the first crossing $j_u$. Its row on the common variables $(x,y,z)$ has coefficients $t_u(2),t_u(3),t_u(4)$ and constant $\sum k_m t_u(m)$. It must vanish modulo $5^{b-j_u-c_u}$ if the exponent is positive. Combine with the logarithmic row using the genuine $L(m)$ of [the independent audit](snf/AUDIT.md). If $a\ge2$ the uniform modulus is $5^{a-1}$ and the row multiplier is $5^{a-1-b+j_u+c_u}$. This keeps the same triple in every row. The augmented-minor test can first discard entire label choices before lifting the variables. Congruences on the variables already obtained from the digit tests can be appended to the linear system with their own precisions.

## 3. Termination and scope

Put $L_p=K_p+h_p-1$. Lists with $G<\max(\{a\}\cup\{L_p\})$ form a finite set of triples since $d=x+2y+2z+|C|$. For these lists, use only the available sizes and precisions, or list the cases separately. For the remaining triples choose a common threshold at least $\max L_p$, large enough also that any one coordinate at the threshold implies this dimension bound.

At a shift where the constant term of an individual digit factor is a nonunit the whole factor after substitution $X=pT$ lies in $p$. Thus its powers vanish modulo $p^{L_p}$ at and above the threshold. At a unit shift the $(p-1)$st power lies in $1+p\mathbf Z_p\langle T\rangle$. The period $(p-1)p^{L_p-1}$ suffices. Take the least common multiple over $p$ and include $5^{\max(a-1,0)}$ for the mixed rows. For each variable use all exact small values and one sufficiently large representative of each residue. This proves the finite assertion. Using prime-specific periods and joining compatible residues as in [the one-deletion proof](one.md) often makes it much smaller. The direct residue-field period $p(p-1)$ for leading sizes $k\le p$ is a further reduction when $h=1$.

The theorem does not provide a uniform choice of cutoffs excluding all cores. The [sixth-orbit example](o6/README.md) exhibits infinitely many simultaneous survivors of specific small cutoffs and [the enlarged proof](six.md) excludes them. With empty core the mixed rows disappear, and fixed depth alone loses the first nonzero digit of arbitrarily high powers. Sections 4–5 of [the ordinary proof](empty.md) instead divide out those powers before applying simultaneous label constraints.
