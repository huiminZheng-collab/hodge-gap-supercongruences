# Independent audit of the preliminary mixed-modulus sieve

We audit the earlier sieve under the hypotheses of [the local calculation](../support.md). In particular we use a polarized extreme summand, the compatible degree flag, argument $+1$, lower parameters one, order at least five and complete primitive upper orbits $O_m$ with $5\nmid m$.

Write the list as $xO_2+yO_3+zO_4+C$, with $C=\sum_{m>5}k_m O_m$. Let $a_m=\#\{1\le j<m/5:(j,m)=1\}$, $a=\sum k_m a_m$ and $b=\min(a,\lfloor(d-1)/2\rfloor)$. The necessary congruences concern the case $r\ge2$. We write
$$
 L(m)=\frac{\log(M_m^4)}5,\quad t_u(m)=J_u(m)-\varphi(m),\quad
 T_u=x t_u(2)+y t_u(3)+z t_u(4)+\sum_{m>5} k_m t_u(m).
$$
For $a\ge2$ the logarithmic row on the whole list is zero modulo $5^{a-1}$. This uses the genuine orbit logarithm.

## Precision and quantifiers

1. If $b=a$, placing a test $v_5(T_u)\ge a-\ell$ into the common modulus $5^{a-1}$ costs exactly the multiplier $5^{\ell-1}$. If $b\ne a$, the general multiplier is $5^{a-1-b+\ell}$. Vacuous rows can be retained. The current data with $m>6$ through 30 satisfy $2a_m+1\le\varphi(m)$, so $b=a$ when any such orbit occurs. For $C=k O_6$ with no other orbit, $b=a-1$ and $v_5(k L(6))=2+v_5(k)<k-1$ for $k\ge4$. This case is already excluded. With at least one additional low parameter, $b=a$.
2. If the elimination matrices are only certified modulo $5^N$, one may apply them modulo $5^E$ for $E\le N$. For general $E$ one must increase precision, or invoke exact integral Smith reduction. The actual finite sweep uses at most $E=207$.
3. The Python logarithm routine in the preliminary sieve reduces powers modulo $5^{220}$ before dividing by the summation index and finally by 5. It guarantees **216 digits** for $L(m)$. Indeed each summation index below 500 loses at most three digits. Every omitted power after the first zero residue also vanishes modulo $5^{220}$ before division. Terms of index $i\ge500$ have valuation at least $i-v_5(i)-1>220$ after both divisions. The reconstruction in [bounds.py](bounds.py), compared with the independent first-difference calculation below, shows that 216 is sharp already for $m=2,3,4$. The Smith identity for the matrix of the chosen lifts can still hold modulo $5^{220}$. The original PARI computation uses one more digit before dividing its native logarithm by 5.
4. A surviving core means that for **each** prefix $K_j$ there exists **at least one** branch whose linear system has a solution. These solutions may differ with $j$. Neither the minimizing condition for the branch nor a common solution to the different prefixes is tested. For $(k_6,k_8)=(9,22)$ the passing indices $u_0$ are $\{5,9,13\},\{13\},\{13,21\},\{13,21,25\},\{13,21,25,29\}$ for $j=3,\ldots,7$. So the original statement about passing all branches fails literally. This example refutes only the sufficiency of these separate filters for proving $a\le30$. It does not refute a geometric bound. The [enlarged sieve](ODD-STEPS.md) excludes it.

## Recalculation without Smith reduction

The [independent driver](audit.py) uses $J_u(m)=m^u-\sum_{j\mid m,\ j<m}J_u(j)$ and $M_m=m^m/\prod_{j\mid m,\ j<m}M_j$. These follow from the standard divisor sum and the orbit Möbius product, respectively. At precision $N=224$ we compute
$$
     L(m)\equiv\frac{M_m^{4\cdot5^N}-1}{5^{N+1}}\pmod {5^N}
$$
by modular exponentiation modulo $5^{2N+1}$. The exponentiated logarithm has argument of valuation at least $N+1$, so every term after the linear one has valuation at least $2N+2$ before division. A second computation at $N=220$ is checked as well. The two-step costs are obtained by a least-bottleneck path search on nonnegative integers. All 19 printed costs agree with the prior table.

For a branch, set the row losses $\ell_0=1$ for the logarithmic row and $\ell_u=\ell(u_0,u)$ otherwise. Let $A$ have the three unscaled columns of orbit values for $m=2,3,4$ and $R$ the core column. Set
$$
 \sigma_j=\min_{|I|=|J|=j}\left(\sum_{i\in I}\ell_i+
 v_5(\det A_{I,J})\right),\qquad \sigma_0=0 .
$$
Define $\mu_j$ likewise with the determinant including $R$ and $j-1$ columns from $A$. Zero determinants and missing sizes have infinite cost. Solvability of the branch over $\mathbb Z_5$ is exactly
$$
                \min_{1\le j\le4}(\mu_j-ja)\ \ge\
                \min_{0\le j\le3}(\sigma_j-ja).                         \tag{1}
$$

Indeed scale rows by $5^{\ell_i-1}$ and append $5^{a-1}$ times the identity. The resulting column lattice has full rank. Adjoining the scaled core column leaves this lattice unchanged exactly when the index does not decrease. Over a discrete valuation ring the index exponent equals the least valuation of a full minor, by the top exterior power or ordinary elimination. Expanding those minors along the appended coordinate columns gives (1) after subtracting the common cost $m'(a-1)$ where $m'$ counts rows. Exact integer representatives of all entries suffice since the column lattice already contains $5^{a-1}$ times the standard lattice. Repeating the entire core $k$ times adds $v_5(k)$ to every finite $\mu_j$.

The [transcript](audit.txt) reproduces all twenty survivor counts, maximum $30$, the special maxima $28$ and $20$, zero of the 600 equal-multiplicity pairs, and exactly 32 of 949 positive unequal-or-equal $(k_6,k_8)$ pairs in the tested rectangle. As in the preliminary sieve, that last sample includes the diagonal. It also reproduces the three unpadded valuation examples using factorial ratios. At index $j$ the three orbit weights are $\binom{2j}{j}/4^j$, $(3j)!/(j!^3 27^j)$ and $(4j)!/((2j)!j!^2 64^j)$.
