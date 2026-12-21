# Further checks for cores with at least two high denominators

Use the local comparison and notation of the [small determinant lemma](MIXED-LOW.md). Assume at least one parameter has residue 4 modulo five, so that the first correction theorem applies. Keep its polynomial $Q$, largest index $h$ and prescribed labels. Every orbit denominator is prime to five. These computations use only homogeneous congruences and the support restrictions of that theorem. They cover the long branch $h\ge9$ at $a=10,11,12$ and the short branch $h\le8$ at $a=12,13$. In particular the two calculations together with the preceding long-branch check at 13 exclude every such core at 12 and 13.

## 1. Long patterns at 10 through 12

Run `python -B ten_twelve.py` in the directory containing [two_rows.py](two_rows.py) and [mixed_low.py](mixed_low.py). The [driver](ten_twelve.py) reuses the two necessary congruences and the enumeration by first multiplicity. At 10 the positive congruence has modulus one, so every multiset passes it. After the two rows, retain $h\ge9$, $Q_2=0$, the parity restriction and the additional minors of the preceding calculation.

| $a$ | positive row | both rows | after support and minors |
|---:|---:|---:|---:|
| 12 | 305102 | 12169 | 7 |
| 11 | 664226 | 26536 | 513 |
| 10 | 280426 | 56108 | 0 |

Use the refined homogeneous cost $c_u-v_5(u)$ from the logarithm of the zero-digit multiplier. For step 5 this cost is three. Equivalently the estimate follows directly by taking the degree-five logarithmic coefficient on the fixed prefix, where all lower coefficients of $P-1$ have valuation at least $a-\delta$. The three rows $L,t_3,t_5$ now vanish modulo $5^{a-\delta-3}$. Their coefficient determinant on $2,3,4$ has valuation two. Cramer's rule therefore locks the three free multiplicities modulo $5^{a-\delta-5}$. In the two nonempty rows this is $5^6$.

Form the lower bounds $X_0,W_0$ from the three individual least residues and the core as in [the earlier calculation](MIXED-LOW.md). Put $e=\min(v_5(X_0),v_5(W_0))$. Every surviving case has $e<6$, so it fixes the actual $q=5^e$ and the side of the dichotomy $s=2,3$. The [transcript](ten_twelve.txt) gives the following counts.

| $a$ | $h$ | $q$ | $s$ | cores |
|---:|---:|---:|---:|---:|
| 12 | 10 | 25 | 2 | 7 |
| 11 | 9 | 25 | 2 | 389 |
| 11 | 9 | 125 | 2 | 104 |
| 11 | 9 | 125 | 3 | 20 |

In every case $q>a$, $W_0\ge sq$ and either $X_0>0$ or $W_0>sq$. Thus $G\ge a+sq$ for the actual list, and the small determinant lemma gives a contradiction. For instance the core $(7,8,11,12,14,22,36)$ at 11 has $X_0=1875$, $W_0=250$ when one keeps just five digits. The six-digit free residues $(1865,6373,6367)$ instead give $W_0=12750$, sufficient for $s=3$ and $q=125$. This illustrates the need to justify the size on the actual list.

## 2. Independent enumeration of short patterns

The second calculation uses [central.py](central.py) and [two_rows.py](two_rows.py). Run `python -B central.py`. The [record](central.txt) gives totals both for cores and for their surviving systems.

For a high denominator $m$, record the vector $z(m)$ of the five multiplicities of $\overline{\alpha/5}$ among the parameters of residue zero. The sum of its coordinates is the positive weight $a_m$. Enumerate all nonnegative vectors $z$ summing to $a$ by choosing four separators among $a+4$ positions. Form $Q(T)=\prod_{r=0}^4(T+r)^{z_r}$ modulo five. Retain $h\le8$ with $Q_2=0$ and all nonzero coefficients of degrees from 2 to $a-1$ of the same parity. Use $h=0$ for empty support in that range. This step only imposes necessary conditions.

For each such vector every multiset is sorted by denominator. Replace a denominator of weight $w$ by a consecutive interval of $w$ units. Mark the entry containing the $\lceil a/2\rceil$-th unit. Both the portion before it and the portion after it have weight at most $\lfloor a/2\rfloor$. The program builds a table of all these smaller lists with their vectors, including the empty list. For each possible marked denominator and left-hand vector, the residual right-hand vector is now fixed. Use the two tables with the ordering inequalities at the joins and require that the marked interval contains the specified unit. Equal denominators on either side are allowed. Each multiset appears once because the marked position is intrinsic. The smallest and largest denominators must be distinct.

The only realizable profiles surviving these conditions are at $h=3$ for $a=13$ and $h=8$ for $a=12$. There are 18 and 4204 candidate cores respectively. For each such $h$, append all possible suffixes to its required label prefix. For every odd step $3\le u<a$ record the first crossing index $j_u$, assigning row loss $\ell_u=j_u+c_u-v_5(u)$ or a vacuous row if there is no crossing. Include $L$ with loss one. Keep the componentwise maximal loss vectors since every other vector implies all the homogeneous equations of a retained one.

For a chosen system let $A$ have the free columns $2,3,4$ and $R$ the core column. With $\sigma$ the minimum of
$$
     v_5(\det A_{I,J})-\sum_{i\in I}(a-\ell_i)
$$
over all square minors including the empty minor, require every corresponding expression using the core and any subset of free columns to be at least $\sigma$. This is the integer-lattice criterion obtained by scaling rows by $5^{\ell_i}$ and appending $5^a I$ before comparing the column lattices with and without $R$. It tests the same free variables in all rows. All logarithmic entries are integer lifts known modulo $5^{35}$, more than sufficient for this finite computation.

For each free coordinate separately, choose a triple of rows maximizing the guaranteed precision
$$
 n_i=\min_{j}\left(a-\ell_j+v_5(\operatorname{cof}_{ji}A_*)\right)
             -v_5(\det A_*),
$$
where $A_*$ is the nonsingular three-row square. This follows by applying the adjugate to each error column before division by the determinant. The triples can differ because every true solution must obey them all. The checker takes each least residue at its own precision, then uses $n=\min_i n_i$ to control the valuations of $X,W$. Every selected determinant is certified nonzero at the working precision. Equivalently one may regard the integer lifts themselves as the matrix in all congruences of the system.

| $a$ | cores before minors | distinct cores after minors | systems with a core | $(n,q,s)$ and number of systems |
|---:|---:|---:|---:|---|
| 13 | 18 | 6 | 11 | $(5,25,3)$ 3, $(5,125,2)$ 2, $(6,25,2)$ 4, $(8,25,2)$ 2 |
| 12 | 4204 | 166 | 166 | $(6,25,2)$ 131, $(6,125,2)$ 28, $(6,625,2)$ 7 |

In each case $q<5^n$, $q>a$, $W_0\ge sq$ and $G\ge a+sq$. Thus every listed system leads to the contradiction from the small determinant lemma. These numbers refer to homogeneous systems. Imposing the first nonzero digit in each equation can reduce the intermediate counts.
